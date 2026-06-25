import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import pandas as pd
import numpy as np

df = pd.read_excel(r'e:\Projects\double-cole-fitting\output\all_params_summary.xlsx')

mask = df['qc_alpha_stuck'] | df['qc_low_r2'] | df['qc_boundary'] | df['qc_low_r2_mem']
problems = df[mask]

print("=== Problem sweeps detail ===")
for _, row in problems.iterrows():
    r2 = row['R_squared']
    a = row['alpha']
    r2_mem = row['R_2 (Ohm)']
    flags = []
    if row['qc_alpha_stuck']: flags.append('alpha_stuck')
    if row['qc_low_r2']: flags.append(f'low_r2={r2:.4f}')
    if row['qc_boundary']: flags.append('boundary')
    if row['qc_low_r2_mem']: flags.append(f'low_R2={r2_mem:.1f}')
    print(f"  {row['Electrode']}/{row['sample']}: alpha={a:.6f}, R2={r2:.6f}, R_2={r2_mem:.1f} [{', '.join(flags)}]")

# Check U2OS 1-C specifically
print("\n=== U2OS电极1-C: alpha distribution ===")
u1c = df[df['Electrode'] == 'U2OS电极1-C']
print(f"Alpha range: {u1c['alpha'].min():.6f} - {u1c['alpha'].max():.6f}")
print(f"R^2 range: {u1c['R_squared'].min():.6f} - {u1c['R_squared'].max():.6f}")
print(f"R_2 range: {u1c['R_2 (Ohm)'].min():.1f} - {u1c['R_2 (Ohm)'].max():.1f}")
print("\nAlpha values:")
print(u1c['alpha'].value_counts().sort_index().to_string())

print("\n=== U2OS电极2-PH: alpha distribution ===")
u2p = df[df['Electrode'] == 'U2OS电极2-PH']
print(f"Alpha range: {u2p['alpha'].min():.6f} - {u2p['alpha'].max():.6f}")
print(f"R^2 range: {u2p['R_squared'].min():.6f} - {u2p['R_squared'].max():.6f}")
print(f"R_2 range: {u2p['R_2 (Ohm)'].min():.1f} - {u2p['R_2 (Ohm)'].max():.1f}")
print("\nAlpha values:")
print(u2p['alpha'].value_counts().sort_index().to_string())
