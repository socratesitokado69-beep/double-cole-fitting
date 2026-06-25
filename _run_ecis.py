"""Fit all sweeps with ECIS model, save separate results file.

Does NOT modify existing Cole-Cole results.
"""
import sys, os, re, io, glob
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

PROJECT_ROOT = r'e:\Projects\double-cole-fitting'
sys.path.insert(0, PROJECT_ROOT)

import numpy as np
import pandas as pd
from src.io import load_sweep_data, discover_sweeps, save_results
from src.fitting_ecis import fit_ecis
from src.models_ecis import ecis_to_rc

TEMP_DATA = os.path.join(PROJECT_ROOT, 'temp_data')
OUTPUT_DIR = os.path.join(PROJECT_ROOT, 'output')

xlsx_files = sorted([f for f in os.listdir(TEMP_DATA)
                     if f.endswith('.xlsx') and not f.startswith('~$')])
print(f"ECIS model: {len(xlsx_files)} files\n")

CELL_MAP = {'HaCaT': 'HaCaT', 'HSF': 'HSF', 'U2OS': 'U2OS'}
all_rows = []

for fi, fname in enumerate(xlsx_files):
    fp = os.path.join(TEMP_DATA, fname)
    electrode = fname.replace('.xlsx', '')
    print(f"[{fi+1}/{len(xlsx_files)}] {electrode}")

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
    bio_sweeps = [sw for sw in sweeps if sw['time_label'] != 'sus']

    n_ok = 0
    for sw in bio_sweeps:
        freq, z_real, z_imag = load_sweep_data(
            fp, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col'])
        result = fit_ecis(freq, z_real, z_imag)
        params = result['params']
        stderr = result['stderr']
        r_sq = result['r_squared']

        if r_sq >= 0.999:
            n_ok += 1

        R_s, R_tj, Q_m, alpha_m, R_ep, Q_ep, alpha_ep = params

        # RC conversion
        rc = ecis_to_rc(R_s, R_tj, Q_m, alpha_m, R_ep, Q_ep, alpha_ep)

        all_rows.append({
            'Cell Type': cell_type,
            'Electrode': electrode,
            'Time Point': sw['time_label'],
            'Treatment': treatment,
            'R_s (Ohm)': R_s,
            'R_tj (Ohm)': R_tj,
            'Q_m (F*s^(a-1))': Q_m,
            'alpha_m': alpha_m,
            'R_ep (Ohm)': R_ep,
            'Q_ep (F*s^(a-1))': Q_ep,
            'alpha_ep': alpha_ep,
            'R_squared': r_sq,
            'C_mem (nF)': rc['C_mem (nF)'],
            'fc_mem (kHz)': rc['fc_mem (kHz)'],
            'C_ep (uF)': rc['C_ep (uF)'],
            'fc_ep (Hz)': rc['fc_ep (Hz)'],
            'R_total (Ohm)': rc['R_total (Ohm)'],
            'R_0 (Ohm)': rc['R_0 (Ohm)'],
            'EP_ratio': rc['EP_ratio'],
            'sheet': sw['sheet'],
            'sample': f"{sw['sheet']}_{sw['time_label']}",
        })

    print(f"  {len(bio_sweeps)} sweeps, {n_ok} R²>=0.999")
    sys.stdout.flush()

df = pd.DataFrame(all_rows)

# QC flags
df['qc_low_r2'] = df['R_squared'] < 0.99
df['qc_alpha_m_boundary'] = (df['alpha_m'] >= 0.999) | (df['alpha_m'] <= 0.101)
df['qc_alpha_ep_ideal'] = df['alpha_ep'] >= 0.999

# RC quality gates
r_tj_ok = (df['R_tj (Ohm)'] >= 5) & (df['R_tj (Ohm)'] <= 5000)
df.loc[~r_tj_ok, ['C_mem (nF)', 'fc_mem (kHz)']] = np.nan
df['qc_rc_masked'] = ~r_tj_ok

SAVE_PATH = os.path.join(OUTPUT_DIR, 'all_params_ecis.xlsx')
df.to_excel(SAVE_PATH, index=False, engine='openpyxl')

print(f"\n{'='*60}")
print(f"ECIS Done: {len(df)} sweeps")
print(f"  R² >= 0.999: {(df['R_squared']>=0.999).sum()}")
print(f"  R² < 0.99: {df['qc_low_r2'].sum()}")
print(f"Saved: {SAVE_PATH}")
print(f"\nOriginal Cole-Cole results unchanged: output/all_params_summary.xlsx")
