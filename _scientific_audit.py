import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import pandas as pd
import numpy as np

df = pd.read_excel(r'e:\Projects\double-cole-fitting\output\all_params_summary.xlsx')
df = df[df['Cell Type'] != 'Cell Type'].copy()
for c in df.columns[4:]:
    df[c] = pd.to_numeric(df[c], errors='coerce')

COL = {
    'alpha': 'alpha', 'alpha_ep': 'alpha_ep',
    'dR_mem': 'R_2 (Ohm)', 'R_inf': 'R_inf (Ohm)',
    'R_0ep': 'R_0ep (Ohm)', 'tau_ep': 'tau_ep (s)',
    'tau': 'tau (s)', 'r2': 'R_squared',
}

# ===== 1. PHYSICAL PARAMETER SANITY =====
print("=" * 65)
print("1. PHYSICAL SANITY — do parameters make biophysical sense?")
print("=" * 65)

# R_inf should be similar across all sweeps (solution resistance ~200-400 Ω)
rinf = df[COL['R_inf']]
print(f"\nR_inf (solution resistance): {rinf.min():.0f}–{rinf.max():.0f} Ω")
print(f"  Expected ~200-400 Ω for physiological saline with microelectrodes")
print(f"  CV = {rinf.std()/rinf.mean()*100:.1f}% — should be <20% for same buffer")

# tau_ep should be >> tau (EP at much lower freq)
ratio = df[COL['tau_ep']] / df[COL['tau']]
print(f"\ntau_ep/tau separation: median={ratio.median():.0f}×, min={ratio.min():.0f}×")
print(f"  Expected >>10× for clean EP/membrane separation")
n_poor = (ratio < 50).sum()
if n_poor > 0:
    print(f"  *** {n_poor} sweeps with tau_ep/tau < 50 — weak EP/membrane separation")

# alpha should be in [0.3, 0.95] for biological tissue
a = df[COL['alpha']]
n_very_low = (a < 0.3).sum()
n_high = (a > 0.95).sum()
print(f"\nalpha (membrane CPE): {a.min():.3f}–{a.max():.3f}, mean={a.mean():.3f}")
print(f"  Expected 0.3–0.95 for biological membranes")
if n_very_low > 0:
    print(f"  *** {n_very_low} sweeps with alpha < 0.3 — suspiciously depressed")
if n_high > 0:
    print(f"  *** {n_high} sweeps with alpha > 0.95 — near-ideal capacitor, unphysical")

# alpha_ep should be in [0.7, 1.0] for electrode interface
aep = df[COL['alpha_ep']]
print(f"\nalpha_ep (electrode CPE): {aep.min():.3f}–{aep.max():.3f}, mean={aep.mean():.3f}")
print(f"  Expected 0.7–1.0 for microelectrode interface")
n_aep_low = (aep < 0.7).sum()
if n_aep_low > 0:
    print(f"  *** {n_aep_low} sweeps with alpha_ep < 0.7 — unusually heterogeneous electrode")

# Membrane fc should be in kHz-MHz range (beta dispersion)
fc_mem = 1.0 / (2.0 * np.pi * df[COL['tau']])
print(f"\nfc_mem (membrane char freq): {fc_mem.min()/1e3:.1f} kHz – {fc_mem.max()/1e6:.1f} MHz")
print(f"  Expected: kHz–MHz for beta dispersion of cell membranes")
n_too_low = (fc_mem < 1000).sum()
if n_too_low > 0:
    print(f"  *** {n_too_low} sweeps with fc_mem < 1 kHz — too slow for membrane β-dispersion")

# dR_mem should be 50-2000 Ω for microelectrodes (cell-covered)
dr = df[COL['dR_mem']]
print(f"\nR_2 (membrane resistance): {dr.min():.0f}–{dr.max():.0f} Ω, mean={dr.mean():.0f}")
n_tiny = (dr < 30).sum()
if n_tiny > 0:
    print(f"  *** {n_tiny} sweeps with dR_mem < 30 Ω — near-zero membrane, possible cell lysis/detachment")

# ===== 2. TREATMENT EFFECT SIGNIFICANCE =====
print("\n" + "=" * 65)
print("2. TREATMENT EFFECTS — are differences biologically meaningful?")
print("=" * 65)

for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    ctrl = sub[sub['Treatment'] == 'C']
    if len(ctrl) == 0:
        continue
    ctrl_dr = ctrl[COL['dR_mem']].mean()
    ctrl_a = ctrl[COL['alpha']].mean()
    print(f"\n{ct} (vs Control: dR={ctrl_dr:.0f}Ω, α={ctrl_a:.3f}):")
    for trt in ['CS', 'H', 'P', 'PH']:
        tdf = sub[sub['Treatment'] == trt]
        if len(tdf) == 0:
            continue
        dr_diff = (tdf[COL['dR_mem']].mean() - ctrl_dr) / ctrl_dr * 100
        a_diff = tdf[COL['alpha']].mean() - ctrl_a
        flag = ""
        if abs(dr_diff) > 50:
            flag += " [LARGE dR CHANGE]"
        if abs(a_diff) > 0.1:
            flag += " [LARGE α SHIFT]"
        print(f"  {trt}: dR_mem {dr_diff:+.0f}%, α {a_diff:+.3f}{flag}")

# ===== 3. TIME-COURSE CONSISTENCY =====
print("\n" + "=" * 65)
print("3. TIME-COURSE ANALYSIS — do parameters evolve smoothly?")
print("=" * 65)

# Define time order
time_order = ['sus', 'bef', '0h', '3h', '6h', '9h', 'bef1-22h', '0h-23h',
              '1h-24h', '4h-27h', '7h-30h', '10h-33h',
              '22h-45h', '25h-48h', '28h-51h', '31h-54h']

for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    print(f"\n{ct}:")
    for elec in sorted(sub['Electrode'].unique()):
        edf = sub[sub['Electrode'] == elec].copy()
        tp_order = [t for t in time_order if t in edf['Time Point'].values]
        if len(tp_order) < 3:
            continue
        # Map time points to order
        edf['tp_idx'] = edf['Time Point'].apply(lambda x: tp_order.index(x) if x in tp_order else 999)
        edf = edf.sort_values('tp_idx')
        dr_vals = edf[COL['dR_mem']].values
        a_vals = edf[COL['alpha']].values
        # Check for monotonic trends (e.g., membrane degradation)
        # Spearman rank correlation of dR_mem with time
        if len(dr_vals) >= 4:
            from scipy.stats import spearmanr
            rho_dr, p_dr = spearmanr(range(len(dr_vals)), dr_vals)
            if p_dr < 0.05 and abs(rho_dr) > 0.6:
                direction = "DECREASING" if rho_dr < 0 else "INCREASING"
                pct = (dr_vals[-1] - dr_vals[0]) / dr_vals[0] * 100
                print(f"  {elec}: dR_mem {direction} over time (ρ={rho_dr:.2f}, p={p_dr:.3f}, {pct:+.0f}%)")

# ===== 4. INTER-ELECTRODE VARIABILITY =====
print("\n" + "=" * 65)
print("4. INTER-ELECTRODE REPRODUCIBILITY")
print("=" * 65)

for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    ctrl = sub[sub['Treatment'] == 'C']
    if len(ctrl) < 2:
        continue
    # Compare alpha and dR_mem across electrodes for control
    elec_stats = ctrl.groupby('Electrode').agg({
        COL['alpha']: ['mean', 'std'],
        COL['dR_mem']: ['mean', 'std'],
        COL['r2']: 'min',
    })
    # CV across electrodes
    elec_means = ctrl.groupby('Electrode')[COL['alpha']].mean()
    cv_a = elec_means.std() / elec_means.mean() * 100
    elec_means_dr = ctrl.groupby('Electrode')[COL['dR_mem']].mean()
    cv_dr = elec_means_dr.std() / elec_means_dr.mean() * 100
    print(f"\n{ct} Control cross-electrode CV:")
    print(f"  alpha: CV={cv_a:.1f}%, range=[{elec_means.min():.3f}, {elec_means.max():.3f}]")
    print(f"  dR_mem: CV={cv_dr:.1f}%, range=[{elec_means_dr.min():.0f}, {elec_means_dr.max():.0f}] Ω")
    if cv_dr > 30:
        print(f"  *** High inter-electrode variability in dR_mem (>30%)")

# ===== 5. MODEL ADEQUACY: RESIDUAL PATTERNS =====
print("\n" + "=" * 65)
print("5. MODEL ADEQUACY — systematic fitting failures?")
print("=" * 65)

# Sweeps with alpha at boundary
n_alpha_1 = (df[COL['alpha']] >= 0.9999).sum()
n_alpha_low = (df[COL['alpha']] < 0.2).sum()
print(f"alpha at 1.0 bound: {n_alpha_1} — model collapses to ideal capacitor")
print(f"alpha < 0.2: {n_alpha_low} — model struggles with highly depressed semicircle")

# Worst R² by cell type and treatment
print(f"\nSweeps with R² < 0.999 by cell type:")
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    bad = sub[sub[COL['r2']] < 0.999]
    print(f"  {ct}: {len(bad)}/{len(sub)} ({len(bad)/len(sub)*100:.1f}%)")
    if len(bad) > 0:
        # Check if they cluster by electrode or treatment
        by_elec = bad.groupby('Electrode').size()
        print(f"    Clustered on: {dict(by_elec)}")

# Check if low R² correlates with low dR_mem
lo_r2 = df[df[COL['r2']] < 0.999]
hi_r2 = df[df[COL['r2']] >= 0.999]
print(f"\nLow R² (<0.999): dR_mem mean={lo_r2[COL['dR_mem']].mean():.0f} Ω, alpha mean={lo_r2[COL['alpha']].mean():.3f}")
print(f"High R² (≥0.999): dR_mem mean={hi_r2[COL['dR_mem']].mean():.0f} Ω, alpha mean={hi_r2[COL['alpha']].mean():.3f}")

# ===== 6. SPECIFIC CONCERN: HSF CS GROUP =====
print("\n" + "=" * 65)
print("6. HSF CS ANOMALY — detailed breakdown")
print("=" * 65)

hsf = df[df['Cell Type'] == 'HSF']
for trt in ['C', 'CS', 'H', 'P', 'PH']:
    tdf = hsf[hsf['Treatment'] == trt]
    dr_vals = tdf[COL['dR_mem']]
    a_vals = tdf[COL['alpha']]
    print(f"\n{trt} (n={len(tdf)}):")
    print(f"  dR_mem: mean={dr_vals.mean():.0f}  median={dr_vals.median():.0f}  "
          f"min={dr_vals.min():.0f}  max={dr_vals.max():.0f}  std={dr_vals.std():.0f}")
    print(f"  alpha:  mean={a_vals.mean():.4f}  median={a_vals.median():.4f}  "
          f"min={a_vals.min():.4f}  max={a_vals.max():.4f}")
    # Check individual electrodes
    for elec in sorted(tdf['Electrode'].unique()):
        edf = tdf[tdf['Electrode'] == elec]
        print(f"  {elec}: dR_mem={edf[COL['dR_mem']].mean():.0f} Ω, α={edf[COL['alpha']].mean():.4f}")

# ===== 7. U2OS LOW R² INVESTIGATION =====
print("\n" + "=" * 65)
print("7. U2OS LOW R^2 SWEEPS — root cause")
print("=" * 65)

u2os = df[df['Cell Type'] == 'U2OS']
bad_u2os = u2os[u2os[COL['r2']] < 0.999]
print(f"28 sweeps with R² < 0.999")
print(f"By electrode: {dict(bad_u2os.groupby('Electrode').size())}")
print(f"By treatment: {dict(bad_u2os.groupby('Treatment').size())}")
print(f"By time point: {dict(bad_u2os.groupby('Time Point').size())}")

# Check dR_mem distribution for bad sweeps
print(f"\nBad sweeps dR_mem: mean={bad_u2os[COL['dR_mem']].mean():.0f}, "
      f"median={bad_u2os[COL['dR_mem']].median():.0f}, "
      f"min={bad_u2os[COL['dR_mem']].min():.0f}")
print(f"Good U2OS dR_mem: mean={u2os[u2os[COL['r2']]>=0.999][COL['dR_mem']].mean():.0f}")

# Check if alpha is pegged
bad_alpha_high = (bad_u2os[COL['alpha']] >= 0.79).sum()
print(f"Bad sweeps with alpha ≥ 0.79: {bad_alpha_high}/{len(bad_u2os)}")

# Check R_inf for bad sweeps — are they anomalous?
print(f"Bad sweeps R_inf: mean={bad_u2os[COL['R_inf']].mean():.0f}, range=[{bad_u2os[COL['R_inf']].min():.0f}, {bad_u2os[COL['R_inf']].max():.0f}]")
good_u2os = u2os[u2os[COL['r2']] >= 0.999]
print(f"Good U2OS R_inf: mean={good_u2os[COL['R_inf']].mean():.0f}, range=[{good_u2os[COL['R_inf']].min():.0f}, {good_u2os[COL['R_inf']].max():.0f}]")

# ===== 8. PARAMETER DISTRIBUTION SHAPE =====
print("\n" + "=" * 65)
print("8. PARAMETER DISTRIBUTION SHAPE — normality & clustering")
print("=" * 65)

for key, label in [('alpha', 'alpha'), ('dR_mem', 'R_2'), ('alpha_ep', 'alpha_ep')]:
    vals = df[COL[key]]
    q1, q3 = vals.quantile(0.25), vals.quantile(0.75)
    iqr = q3 - q1
    skew = vals.skew()
    print(f"\n{label}: skewness={skew:.2f} ", end="")
    if abs(skew) > 1:
        print("(heavily skewed — consider log-transform for statistics)")
    elif abs(skew) > 0.5:
        print("(moderately skewed)")
    else:
        print("(approximately symmetric)")

    # Check for bimodality by looking for gaps in histogram
    hist, edges = np.histogram(vals, bins=30)
    zeros = (hist == 0).sum()
    if zeros > 5:
        print(f"  {zeros}/30 empty bins — possible multi-modal or gapped distribution")

print("\n" + "=" * 65)
print("SCIENTIFIC AUDIT COMPLETE")
print("=" * 65)
