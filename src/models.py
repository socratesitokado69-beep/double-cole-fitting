import numpy as np


def single_cole_z(freq, R_inf, R_0ep, tau_ep, alpha_ep):
    """Single Cole-Cole model for EP-only fitting (sus/calibration data)."""
    w = 2.0 * np.pi * np.asarray(freq)
    return R_inf + R_0ep / (1.0 + (1j * w * tau_ep) ** alpha_ep)


def single_cole_z_logtau(freq, R_inf, R_0ep, log_tau_ep, alpha_ep):
    return single_cole_z(freq, R_inf, R_0ep, 10.0 ** log_tau_ep, alpha_ep)


def single_cole_real_imag_logtau(freq, *params):
    Z = single_cole_z_logtau(freq, *params)
    return np.concatenate([Z.real, Z.imag])


def double_cole_z(freq, R_inf, R_0ep, tau_ep, alpha_ep, R_2, tau, alpha):
    """Double Cole-Cole model with R_2 parameterization (guarantees >= 0)."""
    w = 2.0 * np.pi * np.asarray(freq)
    Z_ep = R_0ep / (1.0 + (1j * w * tau_ep) ** alpha_ep)
    Z_mem = R_2 / (1.0 + (1j * w * tau) ** alpha)
    return R_inf + Z_ep + Z_mem


def double_cole_real_imag(freq, *params):
    Z = double_cole_z(freq, *params)
    return np.concatenate([Z.real, Z.imag])


def double_cole_z_logtau(freq, R_inf, R_0ep, log_tau_ep, alpha_ep, R_2, log_tau, alpha):
    return double_cole_z(
        freq, R_inf, R_0ep, 10.0 ** log_tau_ep, alpha_ep,
        R_2, 10.0 ** log_tau, alpha
    )


def double_cole_real_imag_logtau(freq, *params):
    Z = double_cole_z_logtau(freq, *params)
    return np.concatenate([Z.real, Z.imag])
