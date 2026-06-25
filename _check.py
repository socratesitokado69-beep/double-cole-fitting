import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import pandas as pd
import numpy as np

df = pd.read_excel(r'e:\Projects\double-cole-fitting\output\all_params_summary.xlsx')

# Drop duplicate header rows (bug: header row duplicated as data)
df = df[df['Cell Type'] != 'Cell Type'].copy()

# Convert numeric columns
for c in df.columns[4:]:  # skip Cell Type, Electrode, Time Point, Treatment
    df[c] = pd.to_numeric(df[c], errors='coerce')

print(f"Total sweeps: {len(df)}")
print(f"Columns: {list(df.columns)}\n")

# Map new column names to short names
COL = {
    'alpha': 'alpha',
    'alpha_ep': 'alpha_ep',
    'R_2': 'R_2 (Ohm)',
    'R_inf': 'R_inf (Ohm)',
    'R_0ep': 'R_0ep (Ohm)',
    'tau_ep': 'tau_ep (s)',
    'tau': 'tau (s)',
    'r_squared': 'R_squared',
}

# ===================== 1. BASIC DISTRIBUTIONS =====================
print("=" * 60)
print("1. BASIC DISTRIBUTIONS")
print("=" * 60)

checks = {
    'alpha': ('alpha', 0, 1),
    'alpha_ep': ('alpha_ep', 0, 1),
    'R_2': ('R_2', 0, np.inf),
    'R_inf': ('R_inf', 0, np.inf),
    'R_0ep': ('R_0ep', 0, np.inf),
    'tau_ep': ('tau_ep', 0, np.inf),
    'tau': ('tau', 0, np.inf),
    'r_squared': ('r_squared', 0, 1),
}

for name, (key, lo, hi) in checks.items():
    col = COL[key]
    vals = df[col].values
    n_lo = (vals <= lo + 1e-8).sum()
    n_hi = (vals >= hi - 1e-8).sum() if hi != np.inf else 0
    print(f"\n{name}:")
    print(f"  min={vals.min():.6g}  max={vals.max():.6g}  mean={vals.mean():.6g}  median={np.median(vals):.6g}")
    p01, p05, p95, p99 = np.percentile(vals, [1, 5, 95, 99])
    print(f"  p1={p01:.6g}  p5={p05:.6g}  p95={p95:.6g}  p99={p99:.6g}")
    if n_lo > 0:
        print(f"  *** {n_lo} values AT LOWER BOUND ***")
    if n_hi > 0:
        print(f"  *** {n_hi} values AT UPPER BOUND ***")

# ===================== 2. BOUNDARY HITTING (撞墙) =====================
print("\n" + "=" * 60)
print("2. BOUNDARY HITTING (撞墙)")
print("=" * 60)

# alpha lower bound = 0.1
n_at_floor_a = (df[COL['alpha']] <= 0.1001).sum()
n_near_floor_a = ((df[COL['alpha']] > 0.1001) & (df[COL['alpha']] < 0.15)).sum()
print(f"alpha at 0.1 bound: {n_at_floor_a}")
print(f"alpha near 0.1 (0.10-0.15): {n_near_floor_a}")

# alpha_ep lower bound = 0.4
n_at_floor_aep = (df[COL['alpha_ep']] <= 0.4001).sum()
print(f"alpha_ep at 0.4 bound: {n_at_floor_aep}")

# alpha_ep upper bound = 1.0
n_at_ceil_aep = (df[COL['alpha_ep']] >= 0.9999).sum()
print(f"alpha_ep at 1.0 bound: {n_at_ceil_aep}")

# alpha upper bound = 1.0
n_at_ceil_a = (df[COL['alpha']] >= 0.9999).sum()
print(f"alpha at 1.0 bound: {n_at_ceil_a}")

# R_2 lower bound = 0
n_at_floor_dr = (df[COL['R_2']] <= 0.001).sum()
print(f"R_2 at 0 bound: {n_at_floor_dr}")

# R_inf at 0
n_at_floor_rinf = (df[COL['R_inf']] <= 0.001).sum()
print(f"R_inf at 0 bound: {n_at_floor_rinf}")

# tau near max / min
tau_max = df[COL['tau']].max()
n_near_tau_max = (df[COL['tau']] >= tau_max * 0.99).sum()
print(f"tau near max ({tau_max:.4e}): {n_near_tau_max}")

tep_max = df[COL['tau_ep']].max()
n_near_tep_max = (df[COL['tau_ep']] >= tep_max * 0.99).sum()
print(f"tau_ep near max ({tep_max:.4e}): {n_near_tep_max}")

tep_min = df[COL['tau_ep']].min()
n_near_tep_min = (df[COL['tau_ep']] <= tep_min * 1.01).sum()
print(f"tau_ep near min ({tep_min:.4e}): {n_near_tep_min}")

# ===================== 3. BY CELL TYPE =====================
print("\n" + "=" * 60)
print("3. BY CELL TYPE")
print("=" * 60)
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    a = sub[COL['alpha']]
    dr = sub[COL['R_2']]
    r2 = sub[COL['r_squared']]
    print(f"\n{ct} (n={len(sub)}):")
    print(f"  alpha:    mean={a.mean():.4f}  median={a.median():.4f}  min={a.min():.4f}  max={a.max():.4f}")
    print(f"            <0.3={(a<0.3).sum()}  <0.4={(a<0.4).sum()}  <0.5={(a<0.5).sum()}")
    print(f"  dR_mem:   mean={dr.mean():.1f}  median={dr.median():.1f}  min={dr.min():.1f}  max={dr.max():.1f}")
    print(f"  R^2:      min={r2.min():.6f}")
    if ct == 'HSF':
        low_a = sub[sub[COL['alpha']] < 0.3]
        if len(low_a) > 0:
            print(f"  alpha<0.3 samples: {len(low_a)}")

# ===================== 4. BY TREATMENT =====================
print("\n" + "=" * 60)
print("4. BY TREATMENT")
print("=" * 60)
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    print(f"\n{ct}:")
    for trt in sorted(sub['Treatment'].unique()):
        tdf = sub[sub['Treatment'] == trt]
        a = tdf[COL['alpha']]
        dr = tdf[COL['R_2']]
        print(f"  {trt} (n={len(tdf)}): alpha mean={a.mean():.4f} median={a.median():.4f}  dR_mem mean={dr.mean():.1f}")

# ===================== 5. R^2 DETAILS =====================
print("\n" + "=" * 60)
print("5. R^2 DETAILS")
print("=" * 60)
r2 = df[COL['r_squared']]
print(f"min: {r2.min():.8f}")
print(f"<0.999:  {(r2 < 0.999).sum()}")
print(f"<0.9995: {(r2 < 0.9995).sum()}")
print(f"<0.9999: {(r2 < 0.9999).sum()}")

worst = df.nsmallest(5, COL['r_squared'])
print("\n5 worst R^2:")
for _, r in worst.iterrows():
    print(f"  {r['Cell Type']} {r['Electrode']} {r['Time Point']}: R^2={r[COL['r_squared']]:.8f}  dR_mem={r[COL['R_2']]:.1f}  alpha={r[COL['alpha']]:.4f}")

# ===================== 6. KEY CORRELATIONS =====================
print("\n" + "=" * 60)
print("6. KEY CORRELATIONS")
print("=" * 60)
param_cols = [COL[k] for k in ['alpha', 'alpha_ep', 'tau', 'tau_ep', 'R_0ep', 'R_2', 'r_squared']]
labels = ['alpha', 'alpha_ep', 'tau', 'tau_ep', 'R_0ep', 'R_2', 'r_squared']
corr = df[param_cols].corr()
for i, c1 in enumerate(labels):
    for j, c2 in enumerate(labels):
        if j <= i:
            continue
        r = corr.iloc[i, j]
        if abs(r) > 0.5:
            print(f"  {c1} vs {c2}: r={r:.4f}")

# ===================== 7. OUTLIER DETECTION =====================
print("\n" + "=" * 60)
print("7. OUTLIER DETECTION (3*IQR)")
print("=" * 60)
for key in ['R_2', 'R_0ep', 'tau_ep', 'tau', 'alpha', 'alpha_ep']:
    col = COL[key]
    vals = df[col]
    q1, q3 = vals.quantile(0.25), vals.quantile(0.75)
    iqr = q3 - q1
    lo, hi = q1 - 3*iqr, q3 + 3*iqr
    n_lo = (vals < lo).sum()
    n_hi = (vals > hi).sum()
    if n_lo + n_hi > 0:
        print(f"  {key}: {n_lo} low + {n_hi} high outliers (3*IQR)")

# ===================== 8. TIME-COURSE TRENDS =====================
print("\n" + "=" * 60)
print("8. TIME-COURSE TRENDS (dR_mem over time points)")
print("=" * 60)
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    for elec in sub['Electrode'].unique()[:2]:
        edf = sub[sub['Electrode'] == elec].sort_values('Time Point')
        if len(edf) >= 3:
            dr_vals = edf[COL['R_2']].values
            # Check for monotonic trend (e.g. membrane degradation)
            trend = dr_vals[-1] - dr_vals[0]
            pct = 100 * trend / dr_vals[0] if dr_vals[0] > 0 else 0
            if abs(pct) > 50:
                print(f"  *** {ct}/{elec}: dR_mem changes {pct:.0f}% from first to last time point")

# ===================== 9. PHYSICAL PLAUSIBILITY =====================
print("\n" + "=" * 60)
print("9. PHYSICAL PLAUSIBILITY")
print("=" * 60)

# tau_ep should be >> tau (EP at lower freq than membrane)
ratio = df[COL['tau_ep']] / df[COL['tau']]
n_wrong = (ratio < 1).sum()
n_weak = ((ratio >= 1) & (ratio < 10)).sum()
print(f"tau_ep/tau < 1 (EP faster than membrane): {n_wrong}")
print(f"tau_ep/tau in [1, 10) (weak separation): {n_weak}")
print(f"tau_ep/tau ratio: min={ratio.min():.1f}  median={ratio.median():.1f}  max={ratio.max():.1f}")

# alpha low-end check
n_low_a = (df[COL['alpha']] < 0.3).sum()
print(f"alpha < 0.3 (very depressed, questionable): {n_low_a}")

# R_0ep fraction of total low-freq R
print(f"R_0ep / (R_inf + dR_mem + R_0ep) fraction:")
ratio2 = df[COL['R_0ep']] / (df[COL['R_inf']] + df[COL['R_2']] + df[COL['R_0ep']])
print(f"  min={ratio2.min():.4f}  max={ratio2.max():.4f}  mean={ratio2.mean():.4f}")

# Check EP dominance: R_0ep vs dR_mem
ep_dominant = (df[COL['R_0ep']] > df[COL['R_2']]).sum()
print(f"R_0ep > dR_mem (EP dominates membrane signal): {ep_dominant}/{len(df)}")

# Frequency check: where does fc_ep land?
fc_ep = 1.0 / (2.0 * np.pi * df[COL['tau_ep']])
fc_mem = 1.0 / (2.0 * np.pi * df[COL['tau']])
print(f"fc_ep (Hz): min={fc_ep.min():.4e}  median={np.median(fc_ep):.4e}  max={fc_ep.max():.4e}")
print(f"fc_mem (Hz): min={fc_mem.min():.4e}  median={np.median(fc_mem):.4e}  max={fc_mem.max():.4e}")

print("\n" + "=" * 60)
print("DIAGNOSIS COMPLETE")
print("=" * 60)
