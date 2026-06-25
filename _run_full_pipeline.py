"""Full pipeline: fit all 15 files with adaptive strategy + RC conversion + QC."""
import sys, os, re, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

PROJECT_ROOT = r'e:\Projects\double-cole-fitting'
sys.path.insert(0, PROJECT_ROOT)

import numpy as np
import pandas as pd
from src.io import load_sweep_data, discover_sweeps, save_results
from src.fitting import fit_double_cole, fit_sus_ep

TEMP_DATA = os.path.join(PROJECT_ROOT, 'temp_data')
OUTPUT_DIR = os.path.join(PROJECT_ROOT, 'output')

xlsx_files = sorted([f for f in os.listdir(TEMP_DATA) if f.endswith('.xlsx') and not f.startswith('~$')])
print(f"Found {len(xlsx_files)} files to process\n")

CELL_MAP = {'HaCaT': 'HaCaT', 'HSF': 'HSF', 'U2OS': 'U2OS'}
all_rows = []

for fi, fname in enumerate(xlsx_files):
    fp = os.path.join(TEMP_DATA, fname)
    electrode = fname.replace('.xlsx', '')
    print(f"[{fi+1}/{len(xlsx_files)}] {electrode}")

    # Parse cell type & treatment
    cell_type = ''
    for key in CELL_MAP:
        if electrode.startswith(key):
            cell_type = key
            break
    treatment = ''
    m = re.search(r'电极\d+-(.+)$', electrode)
    if m:
        treatment = m.group(1)

    sweeps = discover_sweeps(fp)
    sus_sweeps = [sw for sw in sweeps if sw['time_label'] == 'sus']
    bio_sweeps = [sw for sw in sweeps if sw['time_label'] != 'sus']

    # Fit sus for EP reference
    ep_refs = {}
    for sw in sus_sweeps:
        freq, z_real, z_imag = load_sweep_data(fp, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col'])
        result = fit_sus_ep(freq, z_real, z_imag)
        r2_sus = result['r_squared']
        ep = result['params']
        tep_bound = 5000.0 / (np.pi * freq[0])
        at_bound = (ep[2] >= tep_bound * 0.99)
        if r2_sus >= 0.95 and not at_bound:
            ep_refs[sw['sheet']] = ep

    # Fit bio sweeps
    out_dir = os.path.join(OUTPUT_DIR, electrode)
    n_ok = 0
    for sw in bio_sweeps:
        freq, z_real, z_imag = load_sweep_data(fp, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col'])
        ep_ref = ep_refs.get(sw['sheet'])
        sample_name = f"{sw['sheet']}_{sw['time_label']}"
        result = fit_double_cole(freq, z_real, z_imag, ep_ref=ep_ref)
        params = result['params']
        stderr = result['stderr']
        r_sq = result['r_squared']
        save_results(params, stderr, r_sq, sample_name, out_dir)

        if r_sq >= 0.999:
            n_ok += 1

        # Build row with RC conversions
        R_inf, R_0ep, tau_ep, alpha_ep, R_2, tau, alpha = params
        fc_ep = 1.0 / (2.0 * np.pi * tau_ep)
        fc_mem = 1.0 / (2.0 * np.pi * tau) / 1e3
        C_ep = tau_ep / R_0ep * 1e6
        C_mem = tau / R_2 * 1e9
        Q_ep = tau_ep ** alpha_ep / R_0ep
        Q_mem = tau ** alpha / R_2
        R_0 = R_inf + R_2
        R_total = R_inf + R_0ep + R_2

        all_rows.append({
            'Cell Type': cell_type, 'Electrode': electrode,
            'Time Point': sw['time_label'], 'Treatment': treatment,
            'R_inf (Ohm)': R_inf, 'R_0ep (Ohm)': R_0ep,
            'tau_ep (s)': tau_ep, 'alpha_ep': alpha_ep,
            'R_2 (Ohm)': R_2, 'tau (s)': tau, 'alpha': alpha,
            'R_squared': r_sq,
            'fc_ep (Hz)': fc_ep, 'C_ep (uF)': C_ep, 'Q_ep (F*s^(a-1))': Q_ep,
            'fc_mem (kHz)': fc_mem, 'C_mem (nF)': C_mem, 'Q_mem (F*s^(a-1))': Q_mem,
            'R_0 (Ohm)': R_0, 'R_total (Ohm)': R_total,
            'EP_ratio': R_0 / R_total if R_total > 0 else np.nan,
            'sheet': sw['sheet'], 'sample': sample_name,
        })

    print(f"  {len(bio_sweeps)} sweeps, {n_ok} R²>=0.999")
    sys.stdout.flush()

# Build DataFrame
df = pd.DataFrame(all_rows)

# QC flags
df['qc_alpha_stuck'] = ((df['alpha'] >= 0.798) & (df['alpha'] <= 0.802) & (df['R_squared'] < 0.999))
df['qc_low_r2'] = df['R_squared'] < 0.99
df['qc_alpha_boundary'] = (df['alpha'] >= 0.999) | (df['alpha'] <= 0.101)
df['qc_alpha_ep_ideal'] = df['alpha_ep'] >= 0.999
df['qc_low_r2_mem'] = df['R_2 (Ohm)'] < 30

col_order = ['Cell Type', 'Electrode', 'Time Point', 'Treatment',
             'R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)', 'alpha_ep',
             'R_2 (Ohm)', 'tau (s)', 'alpha', 'R_squared',
             'fc_ep (Hz)', 'C_ep (uF)', 'Q_ep (F*s^(a-1))',
             'fc_mem (kHz)', 'C_mem (nF)', 'Q_mem (F*s^(a-1))',
             'R_0 (Ohm)', 'R_total (Ohm)', 'EP_ratio',
             'qc_alpha_stuck', 'qc_low_r2', 'qc_alpha_boundary',
             'qc_alpha_ep_ideal', 'qc_low_r2_mem',
             'sheet', 'sample']
df = df[[c for c in col_order if c in df.columns]]

summary_path = os.path.join(OUTPUT_DIR, 'all_params_summary.xlsx')
os.makedirs(OUTPUT_DIR, exist_ok=True)
df.to_excel(summary_path, index=False, engine='openpyxl')

print(f"\n{'='*60}")
print(f"Done: {len(df)} sweeps from {df['Electrode'].nunique()} electrodes")
print(f"  R² >= 0.999: {(df['R_squared']>=0.999).sum()}")
print(f"  R² < 0.99: {df['qc_low_r2'].sum()}")
print(f"  alpha stuck: {df['qc_alpha_stuck'].sum()}")
print(f"  alpha boundary: {df['qc_alpha_boundary'].sum()}")
print(f"  alpha_ep=1.0: {df['qc_alpha_ep_ideal'].sum()}")
print(f"  R_2 < 30Ω: {df['qc_low_r2_mem'].sum()}")
print(f"\nSample RC conversions (first sweep):")
r = df.iloc[0]
print(f"  C_ep = {r['C_ep (uF)']:.3f} μF, C_mem = {r['C_mem (nF)']:.3f} nF")
print(f"  fc_ep = {r['fc_ep (Hz)']:.1f} Hz, fc_mem = {r['fc_mem (kHz)']:.1f} kHz")
print(f"Saved: {summary_path}")
