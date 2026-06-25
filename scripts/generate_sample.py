import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.models import double_cole_z

# Known parameters (physically realistic for cell suspension)
TRUE_PARAMS = {
    'R_inf': 200.0,
    'R_0ep': 800.0,
    'tau_ep': 3.0e-4,
    'alpha_ep': 0.88,
    'R_0': 600.0,
    'tau': 1.5e-6,
    'alpha': 0.92,
}

# Frequency range: 100 Hz – 10 MHz, log-spaced
freq = np.logspace(2, 7, 200)

# Generate noise-free impedance
Z_true = double_cole_z(freq, **TRUE_PARAMS)

# Add 1% Gaussian noise
rng = np.random.RandomState(42)
noise_scale = np.abs(Z_true) * 0.01
Z_noisy = Z_true + noise_scale * (rng.randn(len(freq)) + 1j * rng.randn(len(freq)))

# Build DataFrame
df = pd.DataFrame({
    'Frequency (Hz)': freq,
    "Z' (Ohms)": Z_noisy.real,
    "-Z'' (Ohms)": -Z_noisy.imag,
})

data_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data')
os.makedirs(data_dir, exist_ok=True)
out_path = os.path.join(data_dir, 'synthetic_sample.xlsx')
df.to_excel(out_path, index=False)
print(f"Synthetic data saved to: {out_path}")
print(f"True parameters: {TRUE_PARAMS}")
