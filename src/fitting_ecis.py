"""ECIS model fitting with multi-start strategy."""
import numpy as np
from scipy.optimize import curve_fit
from .models_ecis import ecis_z, ecis_real_imag, ecis_to_rc


def estimate_p0_ecis(freq, z_real, z_imag):
    """Heuristic initial guess for ECIS model.

    Returns: (R_s, R_tj, log10_Q_m, alpha_m, R_ep, log10_Q_ep, alpha_ep)
    """
    freq = np.asarray(freq, dtype=float)
    z_real = np.asarray(z_real, dtype=float)
    z_imag = np.asarray(z_imag, dtype=float)

    n = len(freq)
    n_high = max(n // 10, 3)
    n_low = max(n // 10, 3)

    # R_s = high-frequency asymptote (same as R_inf in Cole-Cole)
    R_s = max(np.median(z_real[-n_high:]), 0.1)

    # R_tj = low-frequency minus R_s minus R_ep estimate
    # At low freq, Z ≈ R_s + R_tj + R_ep
    z_lf = np.median(z_real[:n_low])
    R_ep_est = max(z_lf * 0.95, 100.0)  # assume mostly EP at low freq
    R_tj_est = max(z_lf - R_s - R_ep_est * 0.3, 1.0)

    # Membrane CPE: at mid-high freq, CPE dominates
    f_mid = np.sqrt(freq[0] * freq[-1])
    C_m_est = 1.0 / (2.0 * np.pi * f_mid * R_tj_est)
    Q_m_est = C_m_est  # approximate as ideal cap initially
    log10_Q_m = np.log10(max(Q_m_est, 1e-20))
    alpha_m = 0.80

    # Electrode CPE
    z_imag_low = z_imag[:n_low]
    ratio = np.median(np.abs(z_imag_low)) / (np.median(np.abs(z_real[:n_low] - R_s - R_tj_est)) + 1e-12)
    alpha_ep = np.clip(2.0 / np.pi * np.arctan(ratio), 0.5, 0.98)

    C_ep_est = 1.0 / (2.0 * np.pi * freq[0] * 0.3 * R_ep_est)
    Q_ep_est = C_ep_est
    log10_Q_ep = np.log10(max(Q_ep_est, 1e-20))

    return (R_s, R_tj_est, log10_Q_m, alpha_m, R_ep_est, log10_Q_ep, alpha_ep)


def _calc_r2(z_data, z_fit_complex):
    """R² from concatenated real+imag data."""
    z_fc = np.concatenate([z_fit_complex.real, z_fit_complex.imag])
    ss_res = np.sum((z_data - z_fc) ** 2)
    ss_tot = np.sum((z_data - np.mean(z_data)) ** 2)
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0


def _try_fit_ecis(freq, z_data, p0, lower, upper):
    """Single curve_fit attempt. Returns dict or None."""
    try:
        popt, pcov = curve_fit(
            ecis_real_imag, freq, z_data,
            p0=tuple(p0), bounds=(lower, upper),
            maxfev=200000, method='trf',
            xtol=1e-12, ftol=1e-12,
        )
        # Convert log10_Q back to linear Q
        params_lin = (popt[0], popt[1], 10.0**popt[2], popt[3],
                      popt[4], 10.0**popt[5], popt[6])
        z_fit = ecis_z(freq, *params_lin)
        r_sq = _calc_r2(z_data, z_fit)
        perr = np.sqrt(np.diag(pcov))
        return {'popt': popt, 'pcov': pcov, 'z_fit': z_fit, 'r_sq': r_sq, 'perr': perr}
    except Exception:
        return None


def fit_ecis(freq, z_real, z_imag):
    """Fit ECIS model with multi-start strategy.

    Parameter order: (R_s, R_tj, log10_Q_m, alpha_m, R_ep, log10_Q_ep, alpha_ep)

    Returns dict with params (linear Q), stderr, r_squared, Z_fit.
    """
    freq = np.asarray(freq, dtype=float)
    z_real = np.asarray(z_real, dtype=float)
    z_imag = np.asarray(z_imag, dtype=float)

    p0_lin = estimate_p0_ecis(freq, z_real, z_imag)
    p0 = list(p0_lin)

    # Bounds: wide but physical
    f_min, f_max = freq[0], freq[-1]
    lower = [
        0.0,       # R_s
        0.0,       # R_tj
        np.log10(1e-20),  # log10_Q_m
        0.1,       # alpha_m
        0.0,       # R_ep
        np.log10(1e-20),  # log10_Q_ep
        0.4,       # alpha_ep
    ]
    upper = [
        1e5,       # R_s
        1e5,       # R_tj
        np.log10(1e2),    # log10_Q_m
        1.0,       # alpha_m
        1e7,       # R_ep
        np.log10(1e2),    # log10_Q_ep
        1.0,       # alpha_ep
    ]

    z_data = np.concatenate([z_real, z_imag])

    best_r2 = -np.inf
    best_result = None

    # Multi-start: vary alpha_m and alpha_ep
    alphas_m = [p0_lin[3], 0.6, 0.75, 0.9, 0.5]
    alphas_ep = [p0_lin[6], 0.7, 0.85, 0.95, 0.6]

    for am in alphas_m:
        for ae in alphas_ep:
            p0_v = list(p0)
            p0_v[3] = am
            p0_v[6] = ae
            result = _try_fit_ecis(freq, z_data, p0_v, lower, upper)
            if result is None:
                continue
            if result['r_sq'] > best_r2:
                best_r2 = result['r_sq']
                best_result = result

    # Rescue: if R² < 0.999, try more extreme alphas
    if best_result is not None and best_r2 < 0.999:
        rescue_alphas = [0.35, 0.45, 0.55, 0.65, 0.85, 0.95]
        for am in rescue_alphas:
            for ae in [p0_lin[6], 0.8]:
                p0_v = list(p0)
                p0_v[3] = am
                p0_v[6] = ae
                result = _try_fit_ecis(freq, z_data, p0_v, lower, upper)
                if result is None:
                    continue
                if result['r_sq'] > best_r2:
                    best_r2 = result['r_sq']
                    best_result = result

    if best_result is None:
        # Fallback
        params_lin = (p0_lin[0], p0_lin[1], 10.0**p0_lin[2], p0_lin[3],
                      p0_lin[4], 10.0**p0_lin[5], p0_lin[6])
        z_fit = ecis_z(freq, *params_lin)
        r_sq = _calc_r2(z_data, z_fit)
        perr = np.full(7, np.inf)
        popt = tuple(p0)
        p0_linear = params_lin
    else:
        popt = best_result['popt']
        perr = best_result['perr']
        z_fit = best_result['z_fit']
        r_sq = best_result['r_sq']
        p0_linear = (popt[0], popt[1], 10.0**popt[2], popt[3],
                     popt[4], 10.0**popt[5], popt[6])

    # Error propagation for log10_Q
    stderr = (
        perr[0], perr[1],
        perr[2] * 10.0**popt[2] * np.log(10),  # Q_m
        perr[3],
        perr[4],
        perr[5] * 10.0**popt[5] * np.log(10),  # Q_ep
        perr[6],
    )

    return {
        'params': tuple(p0_linear),
        'stderr': tuple(stderr),
        'r_squared': r_sq,
        'Z_fit': z_fit,
    }
