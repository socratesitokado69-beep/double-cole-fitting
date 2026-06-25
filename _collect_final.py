"""Collect from per-sweep dirs — no re-fitting. RC params with quality gates."""
import sys,os,re
import numpy as np
import pandas as pd

OUT = r'e:\Projects\double-cole-fitting\output'
SAVE = os.path.join(OUT, 'all_params_summary.xlsx')
CM = {'HaCaT':'HaCaT','HSF':'HSF','U2OS':'U2OS'}
rows = []

for sd in sorted(os.listdir(OUT)):
    sp = os.path.join(OUT, sd)
    if not os.path.isdir(sp) or sd == 'figures':
        continue
    for fn in sorted(os.listdir(sp)):
        if not fn.endswith('_params.xlsx'):
            continue
        fp = os.path.join(sp, fn)
        sample = fn.replace('_params.xlsx', '')
        parts = sample.split('_', 1)
        sheet = parts[0]
        tl = parts[1] if len(parts) > 1 else sample
        try:
            dfp = pd.read_excel(fp, engine='openpyxl')
            vals = {}
            for _, rw in dfp.iterrows():
                vals[rw['Parameter']] = rw['Value']
        except Exception:
            continue

        el = sd
        ct = ''
        for k in CM:
            if el.startswith(k):
                ct = k
                break
        trt = ''
        m = re.search(r'电极\d+-(.+)$', el)
        if m:
            trt = m.group(1)

        Ri = vals.get('R_inf', np.nan)
        R0 = vals.get('R_0ep', np.nan)
        te = vals.get('tau_ep', np.nan)
        ae = vals.get('alpha_ep', np.nan)
        R2 = vals.get('R_2', np.nan)
        t = vals.get('tau', np.nan)
        a = vals.get('alpha', np.nan)
        rs = vals.get('R_squared', np.nan)

        # ---- RC quality gates ----
        # Membrance parameters unreliable when R_2 too low (weak signal)
        # or R_2 extremely high (likely fit artifact)
        mem_valid = (not np.isnan(R2)) and (30.0 <= R2 <= 5000.0)
        # Electrode parameters unreliable when R_0ep extremely high
        ep_valid = (not np.isnan(R0)) and (R0 > 0) and (R0 <= 5e6)

        # Membrane RC (masked when unreliable)
        fc_mem = 1/(2*np.pi*t)/1e3 if (t > 0 and mem_valid) else np.nan
        C_mem  = t/R2*1e9 if (R2 > 0 and mem_valid) else np.nan
        Q_mem  = t**a/R2 if (R2 > 0 and mem_valid) else np.nan

        # Electrode RC (masked when unreliable)
        fc_ep = 1/(2*np.pi*te) if (te > 0 and ep_valid) else np.nan
        C_ep  = te/R0*1e6 if (R0 > 0 and ep_valid) else np.nan
        Q_ep  = te**ae/R0 if (R0 > 0 and ep_valid) else np.nan

        R_0_val = Ri + R2
        R_total_val = Ri + R0 + R2
        EP_ratio = R_0_val / R_total_val if R_total_val > 0 else np.nan

        rows.append({
            'Cell Type': ct, 'Electrode': el,
            'Time Point': tl, 'Treatment': trt,
            'R_inf (Ohm)': Ri, 'R_0ep (Ohm)': R0,
            'tau_ep (s)': te, 'alpha_ep': ae,
            'R_2 (Ohm)': R2, 'tau (s)': t, 'alpha': a,
            'R_squared': rs,
            'fc_ep (Hz)': fc_ep, 'C_ep (uF)': C_ep,
            'Q_ep (F*s^(a-1))': Q_ep,
            'fc_mem (kHz)': fc_mem, 'C_mem (nF)': C_mem,
            'Q_mem (F*s^(a-1))': Q_mem,
            'R_0 (Ohm)': R_0_val, 'R_total (Ohm)': R_total_val,
            'EP_ratio': EP_ratio,
            'sheet': sheet, 'sample': sample,
        })

df = pd.DataFrame(rows)

# ================================================================
# QC flags
# ================================================================
df['qc_alpha_stuck'] = ((df['alpha']>=0.798)&(df['alpha']<=0.802)&(df['R_squared']<0.999))
df['qc_low_r2'] = df['R_squared'] < 0.99
df['qc_alpha_boundary'] = (df['alpha']>=0.999)|(df['alpha']<=0.101)
df['qc_alpha_ep_ideal'] = df['alpha_ep']>=0.999
df['qc_rc_masked'] = df['C_mem (nF)'].isna()   # RC params masked due to quality gate
df['qc_ep_masked'] = df['C_ep (uF)'].isna()    # EP params masked

co = ['Cell Type','Electrode','Time Point','Treatment',
      'R_inf (Ohm)','R_0ep (Ohm)','tau_ep (s)','alpha_ep',
      'R_2 (Ohm)','tau (s)','alpha','R_squared',
      'fc_ep (Hz)','C_ep (uF)','Q_ep (F*s^(a-1))',
      'fc_mem (kHz)','C_mem (nF)','Q_mem (F*s^(a-1))',
      'R_0 (Ohm)','R_total (Ohm)','EP_ratio',
      'qc_alpha_stuck','qc_low_r2','qc_alpha_boundary',
      'qc_alpha_ep_ideal','qc_rc_masked','qc_ep_masked',
      'sheet','sample']
df = df[[c for c in co if c in df.columns]]

try:
    df.to_excel(SAVE, index=False, engine='openpyxl')
    print(f'Saved: {SAVE}')
except PermissionError:
    alt = SAVE.replace('.xlsx', '_NEW.xlsx')
    df.to_excel(alt, index=False, engine='openpyxl')
    print(f'*** LOCKED — saved to: {alt}')

# Report
good_rc = df['C_mem (nF)'].notna()
print(f'Summary: {len(df)} sweeps from {df["Electrode"].nunique()} electrodes')
print(f'  RC valid (membrane): {good_rc.sum()}  |  RC masked: {(~good_rc).sum()}')
print(f'  EP valid: {df["C_ep (uF)"].notna().sum()}  |  EP masked: {df["C_ep (uF)"].isna().sum()}')
print(f'  alpha stuck: {df["qc_alpha_stuck"].sum()}  |  R^2<0.99: {df["qc_low_r2"].sum()}')
print(f'  EP_ratio median: {df["EP_ratio"].median():.4f} (1.0=no EP, 0.0=all EP)')
print(f'  EP_ratio < 0.5 (EP dominates): {(df["EP_ratio"] < 0.5).sum()} sweeps')
print(f'  EP_ratio < 0.1 (bio signal buried): {(df["EP_ratio"] < 0.1).sum()} sweeps')
