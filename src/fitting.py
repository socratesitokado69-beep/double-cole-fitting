import numpy as np
from scipy.optimize import curve_fit

from .models import (
    double_cole_real_imag_logtau, double_cole_z_logtau, double_cole_z,
    single_cole_real_imag_logtau, single_cole_z,
)


def estimate_p0(freq, z_real, z_imag):
    """Generate physically-informed initial parameter guess.
    Returns: (R_inf, R_0ep, tau_ep, alpha_ep, R_2, tau, alpha)
    """
    freq = np.asarray(freq, dtype=float)
    z_real = np.asarray(z_real, dtype=float)

    n = len(freq)
    n_low = max(n // 10, 3)
    n_high = max(n // 10, 3)

    R_inf = np.median(z_real[-n_high:])
    R_inf = max(R_inf, 0.1)

    mid = n // 2
    z_real_mid_high = z_real[mid:mid + n_high] if mid + n_high <= n else z_real[mid:]
    R_2_est = max(np.median(z_real_mid_high) - R_inf, 1.0)

    f_mid_geo = np.sqrt(freq[0] * freq[-1])
    tau_est = 1.0 / (2.0 * np.pi * f_mid_geo)

    z_real_low = z_real[:n_low]

    z_real_ep_low = z_real_low - R_inf - R_2_est
    z_imag_ep_low = z_imag[:n_low]

    ratio = np.median(np.abs(z_imag_ep_low)) / (np.median(np.abs(z_real_ep_low)) + 1e-12)
    alpha_ep_est = np.clip(2.0 / np.pi * np.arctan(ratio), 0.5, 0.98)

    tau_ep_est = 1.0 / (2.0 * np.pi * freq[0] * 0.3)

    w_low = 2.0 * np.pi * freq[:n_low]
    cpe_factor = np.median((w_low * tau_ep_est) ** (-alpha_ep_est))
    sin_term = np.sin(alpha_ep_est * np.pi / 2.0)
    R_0ep_est = np.median(np.abs(z_imag_ep_low)) / (cpe_factor * sin_term + 1e-12)
    R_0ep_est = max(R_0ep_est, 100.0)

    alpha_mem_est = 0.80

    return (R_inf, R_0ep_est, tau_ep_est, alpha_ep_est,
            R_2_est, tau_est, alpha_mem_est)


def fit_sus_ep(freq, z_real, z_imag):
    """Fit single Cole-Cole to sus (cell-free) data for EP baseline.
    Returns dict with EP parameters: R_inf, R_0ep, tau_ep, alpha_ep.
    """
    freq = np.asarray(freq, dtype=float)
    z_real = np.asarray(z_real, dtype=float)
    z_imag = np.asarray(z_imag, dtype=float)

    n = len(freq)
    n_high = max(n // 10, 3)

    R_inf_0 = max(np.median(z_real[-n_high:]), 0.1)

    # For sus data, the entire low-freq response is EP
    z_real_low = z_real[:max(n // 10, 3)]
    z_imag_low = z_imag[:max(n // 10, 3)]
    R_0ep_0 = max(np.median(z_real_low) - R_inf_0, 100.0)

    # EP alpha from low-freq slope
    ratio = np.median(np.abs(z_imag_low)) / (np.median(np.abs(z_real_low - R_inf_0)) + 1e-12)
    alpha_ep_0 = np.clip(2.0 / np.pi * np.arctan(ratio), 0.6, 0.98)

    tau_ep_0 = 1.0 / (2.0 * np.pi * freq[0] * 0.1)

    log_tep0 = np.log10(max(tau_ep_0, 1e-15))

    f_min = freq[0]
    log_tep_min = np.log10(0.1 / (np.pi * f_min))
    log_tep_max = np.log10(50000.0 / (np.pi * f_min))

    lower = [0.0, 0.0, log_tep_min, 0.4]
    upper = [1e7, 1e7, log_tep_max, 1.0]

    z_data = np.concatenate([z_real, z_imag])

    best_r2 = -np.inf
    best_popt = None
    best_z_fit = None

    variants = [alpha_ep_0, 0.75, 0.90, 0.85]

    for aep0 in variants:
        try:
            p0 = (R_inf_0, R_0ep_0, log_tep0, aep0)
            popt, _ = curve_fit(
                single_cole_real_imag_logtau, freq, z_data,
                p0=p0, bounds=(lower, upper),
                maxfev=100000, method='trf',
                xtol=1e-12, ftol=1e-12,
            )
            params_lin = (popt[0], popt[1], 10.0 ** popt[2], popt[3])
            z_fit = single_cole_z(freq, *params_lin)
            z_fc = np.concatenate([z_fit.real, z_fit.imag])
            ss_res = np.sum((z_data - z_fc) ** 2)
            ss_tot = np.sum((z_data - np.mean(z_data)) ** 2)
            r_sq = 1.0 - ss_res / ss_tot

            if r_sq > best_r2:
                best_r2 = r_sq
                best_popt = popt
                best_z_fit = z_fit
        except Exception:
            continue

    if best_popt is None:
        params_lin = (R_inf_0, R_0ep_0, tau_ep_0, alpha_ep_0)
        z_fit = single_cole_z(freq, *params_lin)
        z_fc = np.concatenate([z_fit.real, z_fit.imag])
        ss_res = np.sum((z_data - z_fc) ** 2)
        ss_tot = np.sum((z_data - np.mean(z_data)) ** 2)
        best_r2 = 1.0 - ss_res / ss_tot
        best_popt = (R_inf_0, R_0ep_0, log_tep0, alpha_ep_0)
        best_z_fit = z_fit

    # [R_inf, R_0ep, tau_ep, alpha_ep]
    ep_params = (
        best_popt[0], best_popt[1], 10.0 ** best_popt[2], best_popt[3],
    )
    return {
        'params': ep_params,
        'r_squared': best_r2,
        'Z_fit': best_z_fit,
    }


def _build_bounds(freq, ep_ref):
    """Build parameter bounds for double Cole-Cole fit.

    Uses wide physical bounds regardless of ep_ref. The sus-derived EP
    parameters inform the initial guess (p0) but do not constrain the fit —
    the electrode interface changes significantly when cells are present
    (proteins adsorb, cells contact, etc.), and tight sus-based constraints
    prevent the fit from capturing this.

    Key constraints:
    - R_0ep capped at 1e7 (fitting bound; QC masks >5e6 as suspicious)
    - tau_ep upper bound widened (50000) to avoid boundary saturation
    - tau_ep lower bound raised to 1/(pi*f_min) to enforce τ_ep > τ ordering
    """
    f_min, f_max = freq[0], freq[-1]

    log_tep_min = np.log10(1.0 / (np.pi * f_min))
    log_tep_max = np.log10(50000.0 / (np.pi * f_min))

    log_t_min = np.log10(0.2 / (np.pi * f_max))
    log_t_max = np.log10(5000.0 / (np.pi * f_max))

    lower = [0.0, 0.0, log_tep_min, 0.4, 0.0, log_t_min, 0.1]
    upper = [1e5, 1e7, log_tep_max, 1.0, 1e5, log_t_max, 1.0]

    return lower, upper


def _calc_r2(z_data, z_fit_complex):
    """Calculate R² from concatenated real+imag data and complex Z_fit."""
    z_fc = np.concatenate([z_fit_complex.real, z_fit_complex.imag])
    ss_res = np.sum((z_data - z_fc) ** 2)
    ss_tot = np.sum((z_data - np.mean(z_data)) ** 2)
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0


def _try_fit(freq, z_data, p0, lower, upper):
    """Attempt a single curve_fit, return dict with popt, pcov, z_fit, r_sq, score or None."""
    try:
        popt, pcov = curve_fit(
            double_cole_real_imag_logtau, freq, z_data,
            p0=tuple(p0), bounds=(lower, upper),
            maxfev=200000, method='trf',
            xtol=1e-12, ftol=1e-12,
        )
        params_lin = (
            popt[0], popt[1], 10.0 ** popt[2], popt[3],
            popt[4], 10.0 ** popt[5], popt[6],
        )
        z_fit = double_cole_z(freq, *params_lin)
        r_sq = _calc_r2(z_data, z_fit)
        score = _confidence_score(popt, pcov)
        return {'popt': popt, 'pcov': pcov, 'z_fit': z_fit,
                'r_sq': r_sq, 'score': score}
    except Exception:
        return None


def _confidence_score(popt, pcov):
    """Compute parameter uncertainty score (lower = narrower CI, better).

    Shi 2019: "Parameters were determined with the narrowest 95%
    confidence interval." This score sums the relative standard errors
    across all 7 parameters so the optimizer selects the most stable
    solution among candidates with similar R².

    For log-tau parameters, SE in log-space is directly a relative SE.
    """
    perr = np.sqrt(np.diag(pcov))
    rel_errs = []
    for i in range(7):
        if i in (2, 5):  # log₁₀(tau_ep), log₁₀(tau) — already log-relative
            rel = perr[i] / max(abs(popt[i]), 1e-15)
        elif i in (0, 1, 4):  # R parameters
            rel = perr[i] / max(abs(popt[i]), 1e-3)
        else:  # alpha parameters
            rel = perr[i] / max(abs(popt[i]), 0.01)
        rel_errs.append(min(rel, 10.0))  # cap extreme relative errors
    return float(np.sum(rel_errs))


def _enforce_branch_order(popt_log, z_data, freq, lower, upper):
    """If τ_ep < τ (branches swapped), swap them back and re-evaluate.

    The physical constraint is τ_ep > τ: electrode polarization is a
    slower (lower-frequency) process than membrane relaxation.

    Returns (popt_log, z_fit, r_sq) — either the original or the swapped version.
    """
    tau_ep = 10.0 ** popt_log[2]
    tau_mem = 10.0 ** popt_log[5]

    if tau_ep >= tau_mem:
        # Already correct ordering
        params_lin = (
            popt_log[0], popt_log[1], tau_ep, popt_log[3],
            popt_log[4], tau_mem, popt_log[6],
        )
        z_fit = double_cole_z(freq, *params_lin)
        r_sq = _calc_r2(z_data, z_fit)
        return popt_log, z_fit, r_sq

    # Swap branches: (R_0ep, log_tep, alpha_ep) <-> (R_2, log_t, alpha)
    swapped = list(popt_log)
    swapped[1], swapped[4] = popt_log[4], popt_log[1]   # R_0ep <-> R_2
    swapped[2], swapped[5] = popt_log[5], popt_log[2]   # log_tep <-> log_t
    swapped[3], swapped[6] = popt_log[6], popt_log[3]   # alpha_ep <-> alpha
    swapped = tuple(swapped)

    # Re-fit from the swapped position to let the optimizer settle
    result = _try_fit(freq, z_data, swapped, lower, upper)
    if result is not None:
        sw_popt = result['popt']
        sw_z_fit = result['z_fit']
        sw_r_sq = result['r_sq']
        # Check that ordering is now correct after re-fit
        if 10.0 ** sw_popt[2] >= 10.0 ** sw_popt[5]:
            return sw_popt, sw_z_fit, sw_r_sq

    # If re-fit failed or still swapped, just compute R² for the raw swap
    tau_ep_s = 10.0 ** swapped[2]
    tau_mem_s = 10.0 ** swapped[5]
    params_lin_s = (
        swapped[0], swapped[1], tau_ep_s, swapped[3],
        swapped[4], tau_mem_s, swapped[6],
    )
    z_fit_s = double_cole_z(freq, *params_lin_s)
    r_sq_s = _calc_r2(z_data, z_fit_s)
    return swapped, z_fit_s, r_sq_s


def fit_double_cole(freq, z_real, z_imag, ep_ref=None):
    """Fit double Cole-Cole model with log-tau, physical bounds, multi-start.

    Parameter order: [R_inf, R_0ep, tau_ep, alpha_ep, R_2, tau, alpha]

    τ_ep > τ enforced: electrode polarization relaxes slower than the cell
    membrane.  When the optimizer swaps the branches, they are corrected
    post-hoc with a re-fit from the swapped position.

    If ep_ref=(R_inf, R_0ep, tau_ep, alpha_ep) from sus fit, EP parameters
    are used as the initial guess (p0) but do not constrain the bounds.
    """
    freq = np.asarray(freq, dtype=float)
    z_real = np.asarray(z_real, dtype=float)
    z_imag = np.asarray(z_imag, dtype=float)

    p0_lin = estimate_p0(freq, z_real, z_imag)

    # Use ep_ref as p0 if available (better than heuristic)
    if ep_ref is not None:
        if isinstance(ep_ref, dict):
            ep_ref_params = ep_ref['params']
        else:
            ep_ref_params = ep_ref
        p0_lin = (
            ep_ref_params[0], ep_ref_params[1], ep_ref_params[2], ep_ref_params[3],
            p0_lin[4], p0_lin[5], p0_lin[6],
        )

    log_tep0 = np.log10(max(p0_lin[2], 1e-15))
    log_t0 = np.log10(max(p0_lin[5], 1e-15))
    p0 = (p0_lin[0], p0_lin[1], log_tep0, p0_lin[3],
          p0_lin[4], log_t0, p0_lin[6])

    lower, upper = _build_bounds(freq, ep_ref)

    z_data = np.concatenate([z_real, z_imag])

    # Candidate tracking: keep ALL results with R² ≥ 0.999 to select
    # the most stable (narrowest CI) one per Shi 2019 methodology.
    # Also track the highest-R² result as fallback.
    best_r2 = -np.inf
    best_popt = None
    best_pcov = None
    best_z_fit = None
    best_score = np.inf
    good_candidates = []  # list of result dicts with R² ≥ 0.999

    aep0 = p0_lin[3]
    a0 = p0_lin[6]

    # ── Pass 1: 3 alpha variants (handles ~97% of sweeps) ──────────
    variants_pass1 = [
        (aep0, a0),
        (min(aep0 + 0.1, 1.0), max(a0 - 0.1, 0.1)),
        (max(aep0 - 0.1, 0.4), min(a0 + 0.1, 1.0)),
    ]

    for aep_var, a_var in variants_pass1:
        p0_v = list(p0)
        p0_v[3] = aep_var
        p0_v[6] = a_var
        result = _try_fit(freq, z_data, p0_v, lower, upper)
        if result is None:
            continue
        popt, pcov, z_fit, r_sq, score = (result['popt'], result['pcov'],
                                           result['z_fit'], result['r_sq'], result['score'])

        # Enforce branch ordering
        popt, z_fit, r_sq = _enforce_branch_order(popt, z_data, freq, lower, upper)

        if r_sq > best_r2:
            best_r2, best_popt, best_pcov, best_z_fit = r_sq, popt, pcov, z_fit
        if r_sq >= 0.999:
            good_candidates.append({'popt': popt, 'pcov': pcov, 'z_fit': z_fit,
                                     'r_sq': r_sq, 'score': score})

    # ── Pass 2: wider alpha spread for stuck/suspect sweeps ────────
    if best_popt is not None:
        alpha_fitted = best_popt[6]
        alpha_stuck = abs(alpha_fitted - a0) < 0.005

        if alpha_stuck or best_r2 < 0.999:
            rescue_alphas = [0.35, 0.50, 0.65, 0.75, 0.85, 0.95]
            for a_rescue in rescue_alphas:
                p0_v = list(p0)
                p0_v[3] = aep0
                p0_v[6] = a_rescue
                result = _try_fit(freq, z_data, p0_v, lower, upper)
                if result is None:
                    continue
                popt, pcov, z_fit, r_sq, score = (result['popt'], result['pcov'],
                                                   result['z_fit'], result['r_sq'], result['score'])
                popt, z_fit, r_sq = _enforce_branch_order(popt, z_data, freq, lower, upper)

                if r_sq > best_r2:
                    best_r2, best_popt, best_pcov, best_z_fit = r_sq, popt, pcov, z_fit
                if r_sq >= 0.999:
                    good_candidates.append({'popt': popt, 'pcov': pcov, 'z_fit': z_fit,
                                             'r_sq': r_sq, 'score': score})

    # ── Pass 3: targeted rescue for persistent failures ─────────────
    if best_popt is not None:
        log_tep_max = upper[2]
        log_tep_hit_boundary = (best_popt[2] >= log_tep_max * 0.98)
        alpha_ep_at_boundary = (best_popt[3] >= 0.999)
        alpha_still_stuck = abs(best_popt[6] - a0) < 0.005
        needs_rescue = (
            best_r2 < 0.99 or log_tep_hit_boundary or
            alpha_still_stuck or alpha_ep_at_boundary
        )

        if needs_rescue:
            if log_tep_hit_boundary:
                shifted_log_tep = log_tep_max - 1.5
                for aep_r in [0.6, 0.7, 0.8, 0.9]:
                    for a_r in [0.4, 0.5, 0.6, 0.7]:
                        p0_v = list(p0)
                        p0_v[2] = shifted_log_tep
                        p0_v[3] = aep_r
                        p0_v[6] = a_r
                        result = _try_fit(freq, z_data, p0_v, lower, upper)
                        if result is None:
                            continue
                        popt, pcov, z_fit, r_sq, score = (result['popt'], result['pcov'],
                                                           result['z_fit'], result['r_sq'], result['score'])
                        popt, z_fit, r_sq = _enforce_branch_order(popt, z_data, freq, lower, upper)

                        if r_sq > best_r2:
                            best_r2, best_popt, best_pcov, best_z_fit = r_sq, popt, pcov, z_fit
                        if r_sq >= 0.999:
                            good_candidates.append({'popt': popt, 'pcov': pcov,
                                                     'z_fit': z_fit, 'r_sq': r_sq, 'score': score})

            if alpha_ep_at_boundary or best_popt[3] >= 0.999:
                for aep_r in [0.5, 0.6, 0.7, 0.8]:
                    for a_r in [0.3, 0.5, 0.7, 0.85]:
                        p0_v = list(p0)
                        p0_v[3] = aep_r
                        p0_v[6] = a_r
                        result = _try_fit(freq, z_data, p0_v, lower, upper)
                        if result is None:
                            continue
                        popt, pcov, z_fit, r_sq, score = (result['popt'], result['pcov'],
                                                           result['z_fit'], result['r_sq'], result['score'])
                        popt, z_fit, r_sq = _enforce_branch_order(popt, z_data, freq, lower, upper)

                        if r_sq > best_r2:
                            best_r2, best_popt, best_pcov, best_z_fit = r_sq, popt, pcov, z_fit
                        if r_sq >= 0.999:
                            good_candidates.append({'popt': popt, 'pcov': pcov,
                                                     'z_fit': z_fit, 'r_sq': r_sq, 'score': score})

    # ── Fallback ───────────────────────────────────────────────────
    if best_popt is None:
        params_lin = (
            p0_lin[0], p0_lin[1], p0_lin[2], p0_lin[3],
            p0_lin[4], p0_lin[5], p0_lin[6],
        )
        z_fit = double_cole_z(freq, *params_lin)
        r_sq = _calc_r2(z_data, z_fit)
        best_popt, best_pcov = p0, np.full((7, 7), np.inf)
        best_z_fit, best_r2 = z_fit, r_sq

    # ── Shi 2019 selection: narrowest CI among R² ≥ 0.999 candidates ─
    if good_candidates:
        # Sort by confidence score (lower = more certain), then by R²
        good_candidates.sort(key=lambda c: (c['score'], -c['r_sq']))
        chosen = good_candidates[0]
        best_popt, best_pcov, best_z_fit, best_r2, best_score = (
            chosen['popt'], chosen['pcov'], chosen['z_fit'],
            chosen['r_sq'], chosen['score'])
    elif best_popt is not None:
        # No R² ≥ 0.999 candidate; use highest R² as fallback
        # Recompute score for the fallback
        best_score = _confidence_score(best_popt, best_pcov)
    else:
        best_score = np.inf

    # ── Final safety: ensure τ_ep > τ ──────────────────────────────
    best_popt, best_z_fit, best_r2 = _enforce_branch_order(
        best_popt, z_data, freq, lower, upper)

    # ── Build return values ────────────────────────────────────────
    perr = np.sqrt(np.diag(best_pcov))

    popt_linear = (
        best_popt[0], best_popt[1], 10.0 ** best_popt[2], best_popt[3],
        best_popt[4], 10.0 ** best_popt[5], best_popt[6],
    )
    perr_linear = (
        perr[0], perr[1],
        perr[2] * 10.0 ** best_popt[2] * np.log(10),
        perr[3],
        perr[4],
        perr[5] * 10.0 ** best_popt[5] * np.log(10),
        perr[6],
    )

    return {
        'params': tuple(popt_linear),
        'stderr': tuple(perr_linear),
        'r_squared': best_r2,
        'Z_fit': best_z_fit,
    }
