"""Collect existing per-sweep param xlsx files into summary, no re-fitting."""
import os, re, sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

import numpy as np
import pandas as pd

OUTPUT_DIR = r'e:\Projects\double-cole-fitting\output'
SUMMARY_PATH = os.path.join(OUTPUT_DIR, 'all_params_summary.xlsx')

CELL_MAP = {'HaCaT': 'HaCaT', 'HSF': 'HSF', 'U2OS': 'U2OS'}

rows = []
for subdir in sorted(os.listdir(OUTPUT_DIR)):
    subpath = os.path.join(OUTPUT_DIR, subdir)
    if not os.path.isdir(subpath):
        continue
    for fname in sorted(os.listdir(subpath)):
        if not fname.endswith('_params.xlsx'):
            continue
        fpath = os.path.join(subpath, fname)
        sample = fname.replace('_params.xlsx', '')  # e.g. "1_0h-23h"
        parts = sample.split('_', 1)
        sheet = parts[0]
        time_label = parts[1] if len(parts) > 1 else sample

        try:
            dfp = pd.read_excel(fpath, engine='openpyxl')
            vals = {}
            for _, row in dfp.iterrows():
                vals[row['Parameter']] = row['Value']
        except Exception:
            continue

        # Parse cell type from electrode name
        electrode = subdir
        cell_type = ''
        for key in CELL_MAP:
            if electrode.startswith(key):
                cell_type = key
                break
        # Parse treatment
        treatment = ''
        m = re.search(r'电极\d+-(.+)$', electrode)
        if m:
            treatment = m.group(1)

        row_data = {
            'Cell Type': cell_type,
            'Electrode': electrode,
            'Time Point': time_label,
            'Treatment': treatment,
            'R_inf (Ohm)': vals.get('R_inf', np.nan),
            'R_0ep (Ohm)': vals.get('R_0ep', np.nan),
            'tau_ep (s)': vals.get('tau_ep', np.nan),
            'alpha_ep': vals.get('alpha_ep', np.nan),
            'R_2 (Ohm)': vals.get('R_2', np.nan),
            'tau (s)': vals.get('tau', np.nan),
            'alpha': vals.get('alpha', np.nan),
            'R_squared': vals.get('R_squared', np.nan),
            'sheet': sheet,
            'sample': sample,
        }
        rows.append(row_data)

df = pd.DataFrame(rows)

# ============================================================
# RC电路转化参数
# ============================================================
tau_ep = df['tau_ep (s)']
tau_mem = df['tau (s)']
r_0ep = df['R_0ep (Ohm)']
r_2 = df['R_2 (Ohm)']

# 特征频率
df['fc_ep (Hz)'] = 1.0 / (2.0 * np.pi * tau_ep)
df['fc_mem (kHz)'] = 1.0 / (2.0 * np.pi * tau_mem) / 1e3

# 有效电容 C_eff = tau / R (在特征频率处的等效电容)
df['C_ep (uF)'] = tau_ep / r_0ep * 1e6       # EP界面有效电容, μF
df['C_mem (nF)'] = tau_mem / r_2 * 1e9       # 细胞膜有效电容, nF

# CPE伪电容系数 Q = tau^alpha / R
df['Q_ep (F*s^(a-1))'] = tau_ep ** df['alpha_ep'] / r_0ep
df['Q_mem (F*s^(a-1))'] = tau_mem ** df['alpha'] / r_2

# 直流电阻
df['R_0 (Ohm)'] = df['R_inf (Ohm)'] + r_2           # 不含EP的直流电阻
df['R_total (Ohm)'] = df['R_inf (Ohm)'] + r_0ep + r_2  # 总直流电阻

# QC flags — 分层面标记
# 1. alpha 卡在初值 p0=0.8（拟合未收敛）
df['qc_alpha_stuck'] = (
    (df['alpha'] >= 0.798) & (df['alpha'] <= 0.802) &
    (df['R_squared'] < 0.999)
)
# 2. 整体拟合 R² 偏低
df['qc_low_r2'] = df['R_squared'] < 0.99
# 3. 膜 alpha 撞边界（物理退化：0.1→纯电阻, 1.0→理想电容）
df['qc_alpha_boundary'] = (df['alpha'] >= 0.999) | (df['alpha'] <= 0.101)
# 4. EP alpha 撞上界（理想电极界面，非严重问题）
df['qc_alpha_ep_ideal'] = df['alpha_ep'] >= 0.999
# 5. R_2 过低（膜信号弱，alpha 可能不可辨识）
df['qc_low_r2_mem'] = df['R_2 (Ohm)'] < 30

col_order = ['Cell Type', 'Electrode', 'Time Point', 'Treatment',
             # 核心拟合参数
             'R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)', 'alpha_ep',
             'R_2 (Ohm)', 'tau (s)', 'alpha', 'R_squared',
             # RC电路转化
             'fc_ep (Hz)', 'C_ep (uF)', 'Q_ep (F*s^(a-1))',
             'fc_mem (kHz)', 'C_mem (nF)', 'Q_mem (F*s^(a-1))',
             'R_0 (Ohm)', 'R_total (Ohm)',
             # QC标签
             'qc_alpha_stuck', 'qc_low_r2', 'qc_alpha_boundary',
             'qc_alpha_ep_ideal', 'qc_low_r2_mem',
             'sheet', 'sample']
df = df[[c for c in col_order if c in df.columns]]

os.makedirs(OUTPUT_DIR, exist_ok=True)
df.to_excel(SUMMARY_PATH, index=False, engine='openpyxl')

n_stuck = df['qc_alpha_stuck'].sum()
n_low_r2 = df['qc_low_r2'].sum()
n_alpha_bound = df['qc_alpha_boundary'].sum()
n_ep_ideal = df['qc_alpha_ep_ideal'].sum()
n_low_mem = df['qc_low_r2_mem'].sum()

print(f"Summary: {len(df)} sweeps from {df['Electrode'].nunique()} electrodes")
print(f"  alpha 卡在 p0=0.8: {n_stuck}")
print(f"  R^2 < 0.99: {n_low_r2}")
print(f"  alpha 撞边界 (0.1/1.0): {n_alpha_bound}")
print(f"  alpha_ep=1.0 (理想电极): {n_ep_ideal}")
print(f"  R_2 < 30 Ohm (膜信号弱): {n_low_mem}")
print(f"Saved to: {SUMMARY_PATH}")
