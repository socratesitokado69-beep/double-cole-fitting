import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot_nyquist(z_real, z_imag, z_fit, sample_name, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(z_real, -z_imag, s=12, c='#1f77b4', label='Experiment', zorder=5)
    ax.plot(z_fit.real, -z_fit.imag, '-', color='#d62728', linewidth=1.5, label='Fit')

    ax.set_xlabel("Z' (Ohms)")
    ax.set_ylabel("-Z'' (Ohms)")
    ax.set_title(f'{sample_name} — Nyquist Plot')
    ax.set_aspect('equal')
    ax.legend()
    ax.grid(True, alpha=0.3)

    out_path = os.path.join(output_dir, f'{sample_name}_nyquist.png')
    fig.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return out_path


def plot_bode(freq, z_real, z_imag, z_fit, sample_name, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    z_exp = np.sqrt(z_real ** 2 + z_imag ** 2)
    phase_exp = np.rad2deg(np.arctan2(z_imag, z_real))

    z_fit_mag = np.abs(z_fit)
    phase_fit = np.rad2deg(np.angle(z_fit))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)

    ax1.loglog(freq, z_exp, 'o', markersize=5, color='#1f77b4', label='Experiment')
    ax1.loglog(freq, z_fit_mag, '-', color='#d62728', linewidth=1.5, label='Fit')
    ax1.set_ylabel('|Z| (Ohms)')
    ax1.set_title(f'{sample_name} — Bode Plot')
    ax1.legend()
    ax1.grid(True, alpha=0.3)

    ax2.semilogx(freq, phase_exp, 'o', markersize=5, color='#1f77b4', label='Experiment')
    ax2.semilogx(freq, phase_fit, '-', color='#d62728', linewidth=1.5, label='Fit')
    ax2.set_xlabel('Frequency (Hz)')
    ax2.set_ylabel('Phase (°)')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    out_path = os.path.join(output_dir, f'{sample_name}_bode.png')
    fig.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return out_path
