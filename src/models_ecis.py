"""ECIS (Electric Cell-substrate Impedance Sensing) model for cell monolayers.

Giaever & Keese (1991): current flows through solution resistance R_s,
then splits into paracellular (R_tj = tight junction) and transcellular
(CPE_mem = membrane capacitance) pathways, plus electrode polarization Z_ep.

Z = R_s + [1/R_tj + Q_m·(jω)^α_m]^(-1) + [1/R_ep + Q_ep·(jω)^α_ep]^(-1)

Key advantage over double Cole-Cole:
- R_tj directly quantifies tight junction barrier (paracellular)
- CPE_mem directly quantifies membrane capacitance (transcellular)
- No R//CPE mixing of the two pathways
"""
import numpy as np


def ecis_z(freq, R_s, R_tj, Q_m, alpha_m, R_ep, Q_ep, alpha_ep):
    """ECIS model complex impedance.
    Returns complex Z array at given frequencies.

    Parameters
    ----------
    freq : array, Hz
    R_s : float, solution resistance (Ω)
    R_tj : float, tight junction / paracellular resistance (Ω)
    Q_m : float, membrane CPE coefficient (Ω⁻¹·s^α)
    alpha_m : float, membrane CPE exponent
    R_ep : float, electrode polarization resistance (Ω)
    Q_ep : float, electrode CPE coefficient (Ω⁻¹·s^α)
    alpha_ep : float, electrode CPE exponent
    """
    omega = 2.0 * np.pi * np.asarray(freq, dtype=float)
    jw = 1j * omega

    # Cell layer: R_tj || CPE_mem
    Y_cell = 1.0 / max(R_tj, 1e-12) + Q_m * jw ** alpha_m
    Z_cell = 1.0 / Y_cell

    # Electrode: R_ep || CPE_ep
    Y_ep = 1.0 / max(R_ep, 1e-12) + Q_ep * jw ** alpha_ep
    Z_ep = 1.0 / Y_ep

    return R_s + Z_cell + Z_ep


def ecis_real_imag(freq, R_s, R_tj, log10_Q_m, alpha_m,
                   R_ep, log10_Q_ep, alpha_ep):
    """ECIS model returning concatenated [Z_real, Z_imag] for curve_fit.

    Q_m and Q_ep are parameterized as log10 to handle wide dynamic range.
    """
    Q_m = 10.0 ** log10_Q_m
    Q_ep = 10.0 ** log10_Q_ep
    Z = ecis_z(freq, R_s, R_tj, Q_m, alpha_m, R_ep, Q_ep, alpha_ep)
    return np.concatenate([Z.real, Z.imag])


# ── Parameter conversion ────────────────────────────
def ecis_to_rc(R_s, R_tj, Q_m, alpha_m, R_ep, Q_ep, alpha_ep):
    """Convert ECIS parameters to biologically meaningful RC metrics.

    Returns dict with:
    - C_mem_eff : effective membrane capacitance at fc_mem (nF)
    - fc_mem : membrane characteristic frequency (kHz)
    - C_ep_eff : effective electrode capacitance at fc_ep (μF)
    - fc_ep : electrode characteristic frequency (Hz)
    - R_total : total DC resistance (Ω)
    - R_0 : bio-side DC resistance = R_s + R_tj (Ω)
    - EP_ratio : bio signal fraction
    """
    # Membrane: CPE in parallel with R_tj
    # Characteristic frequency: where |Z_CPE| = R_tj, i.e. 1/(Q_m·ω^α_m) = R_tj
    # ω = (1/(Q_m·R_tj))^(1/α_m)
    if Q_m > 0 and R_tj > 0:
        omega_c_m = (1.0 / (Q_m * R_tj)) ** (1.0 / alpha_m)
        fc_mem = omega_c_m / (2.0 * np.pi) / 1e3  # kHz
        C_mem_eff = Q_m * omega_c_m ** (alpha_m - 1.0) * 1e9  # nF
    else:
        fc_mem = np.nan
        C_mem_eff = np.nan

    # Electrode: CPE in parallel with R_ep
    if Q_ep > 0 and R_ep > 0:
        omega_c_ep = (1.0 / (Q_ep * R_ep)) ** (1.0 / alpha_ep)
        fc_ep = omega_c_ep / (2.0 * np.pi)  # Hz
        C_ep_eff = Q_ep * omega_c_ep ** (alpha_ep - 1.0) * 1e6  # μF
    else:
        fc_ep = np.nan
        C_ep_eff = np.nan

    R_total = R_s + R_tj + R_ep
    R_0 = R_s + R_tj
    EP_ratio = R_0 / R_total if R_total > 0 else np.nan

    return {
        'C_mem (nF)': C_mem_eff,
        'fc_mem (kHz)': fc_mem,
        'C_ep (uF)': C_ep_eff,
        'fc_ep (Hz)': fc_ep,
        'R_total (Ohm)': R_total,
        'R_0 (Ohm)': R_0,
        'EP_ratio': EP_ratio,
    }
