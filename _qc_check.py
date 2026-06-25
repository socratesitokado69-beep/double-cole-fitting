"""Comprehensive QC check on fitting results."""
import sys, os, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd

OUTPUT = r'e:\Projects\double-cole-fitting\output'
df = pd.read_excel(os.path.join(OUTPUT, 'all_params_summary.xlsx'), engine='openpyxl')

for c in df.columns:
    if c not in ('Cell Type', 'Electrode', 'Time Point', 'Treatment', 'sample'):
        df[c] = pd.to_numeric(df[c], errors='coerce')

# Ensure RC-derived columns exist (add if missing)
if 'R_0 (Ohm)' not in df.columns:
    df['R_0 (Ohm)'] = df['R_inf (Ohm)'] + df['R_2 (Ohm)']
if 'R_total (Ohm)' not in df.columns:
    df['R_total (Ohm)'] = df['R_inf (Ohm)'] + df['R_0ep (Ohm)'] + df['R_2 (Ohm)']
if 'EP_ratio' not in df.columns:
    df['EP_ratio'] = df['R_0 (Ohm)'] / df['R_total (Ohm)']
if 'fc_mem (kHz)' not in df.columns:
    df['fc_mem (kHz)'] = 1.0 / (2.0 * np.pi * df['tau (s)']) / 1e3
if 'fc_ep (Hz)' not in df.columns:
    df['fc_ep (Hz)'] = 1.0 / (2.0 * np.pi * df['tau_ep (s)'])
if 'C_mem (nF)' not in df.columns:
    df['C_mem (nF)'] = df['tau (s)'] / df['R_2 (Ohm)'] * 1e9
if 'C_ep (uF)' not in df.columns:
    df['C_ep (uF)'] = df['tau_ep (s)'] / df['R_0ep (Ohm)'] * 1e6
# Apply RC quality gates
if 'qc_rc_masked' not in df.columns:
    r2_ok = (df['R_2 (Ohm)'] >= 30) & (df['R_2 (Ohm)'] <= 5000)
    df.loc[~r2_ok, ['C_mem (nF)', 'fc_mem (kHz)']] = np.nan
    df['qc_rc_masked'] = ~r2_ok
if 'qc_ep_masked' not in df.columns:
    ep_ok = (df['R_0ep (Ohm)'] > 0) & (df['R_0ep (Ohm)'] <= 5e6)
    df.loc[~ep_ok, ['C_ep (uF)', 'fc_ep (Hz)']] = np.nan
    df['qc_ep_masked'] = ~ep_ok
for qc in ['qc_alpha_stuck', 'qc_low_r2', 'qc_alpha_boundary', 'qc_alpha_ep_ideal']:
    if qc not in df.columns:
        df[qc] = False

print('=' * 70)
print('QC 全面检查报告')
print('=' * 70)
print(f'总 sweep 数: {len(df)}')
print(f'电极数: {df["Electrode"].nunique()}')
print(f'细胞类型: {df["Cell Type"].unique().tolist()}')
print()

# ════════════════════════════════════════════════════════════
# 1. 拟合误差检查
# ════════════════════════════════════════════════════════════
print('─' * 70)
print('一、拟合误差（R²）检查')
print('─' * 70)

r2 = df['R_squared'].dropna()
print(f'R² 均值: {r2.mean():.6f}')
print(f'R² 中位数: {r2.median():.6f}')
print(f'R² 最小值: {r2.min():.6f}')
print()

# 分级统计
tiers = [
    ('优秀', lambda x: x >= 0.9999),
    ('良好', lambda x: (x >= 0.999) & (x < 0.9999)),
    ('可接受', lambda x: (x >= 0.99) & (x < 0.999)),
    ('可疑', lambda x: (x >= 0.95) & (x < 0.99)),
    ('差', lambda x: x < 0.95),
]
for label, cond in tiers:
    n = cond(r2).sum()
    pct = n / len(r2) * 100
    print(f'  R² {label}: {n} ({pct:.1f}%)')

print()
# R² < 0.99 明细
bad_r2 = df[df['R_squared'] < 0.99][['Electrode', 'Time Point', 'Treatment', 'R_squared', 'alpha', 'R_2 (Ohm)']]
if len(bad_r2) > 0:
    print(f'R² < 0.99 的 sweep（共 {len(bad_r2)} 个）:')
    for _, row in bad_r2.iterrows():
        print(f'  {row["Electrode"]} | {row["Time Point"]} | {row["Treatment"]} | R²={row["R_squared"]:.6f} | α={row["alpha"]:.3f} | R_2={row["R_2 (Ohm)"]:.1f}')
else:
    print('无 R² < 0.99 的 sweep')
print()

# ════════════════════════════════════════════════════════════
# 2. 参数边界检查（撞墙检测）
# ════════════════════════════════════════════════════════════
print('─' * 70)
print('二、参数边界检查（撞墙检测）')
print('─' * 70)
print('alpha 边界: [0.1, 1.0] | alpha_ep 边界: [0.4, 1.0]')
print()

# alpha
alpha = df['alpha'].dropna()
at_lower = alpha <= 0.101
at_upper = alpha >= 0.999
print(f'α 撞下界 (≤0.101): {at_lower.sum()} 个')
if at_lower.sum() > 0:
    for _, row in df[at_lower].iterrows():
        print(f'  {row["Electrode"]} | {row["Time Point"]} | α={row["alpha"]:.6f}')

print(f'α 撞上界 (≥0.999): {at_upper.sum()} 个')
if at_upper.sum() > 0:
    for _, row in df[at_upper].iterrows():
        print(f'  {row["Electrode"]} | {row["Time Point"]} | α={row["alpha"]:.6f} | R²={row["R_squared"]:.5f}')

# alpha_ep
aep = df['alpha_ep'].dropna()
aep_lower = aep <= 0.401
aep_upper = aep >= 0.999
print(f'\nα_ep 撞下界 (≤0.401): {aep_lower.sum()} 个')
print(f'α_ep 撞上界 (≥0.999): {aep_upper.sum()} 个')
if aep_upper.sum() > 0:
    for _, row in df[aep_upper].iterrows():
        print(f'  {row["Electrode"]} | {row["Time Point"]} | α_ep={row["alpha_ep"]:.6f}')

print()

# ════════════════════════════════════════════════════════════
# 3. 参数物理合理性检查
# ════════════════════════════════════════════════════════════
print('─' * 70)
print('三、参数物理合理性检查')
print('─' * 70)

# R_2
r2_vals = df['R_2 (Ohm)'].dropna()
print(f'R_2 范围: {r2_vals.min():.1f} ~ {r2_vals.max():.1f} Ω')
print(f'R_2 中位数: {r2_vals.median():.1f} Ω')
print(f'R_2 < 30 Ω: {(r2_vals < 30).sum()} 个 (信号极弱)')
print(f'R_2 > 5000 Ω: {(r2_vals > 5000).sum()} 个 (可能伪迹)')

# R_0ep
r0ep = df['R_0ep (Ohm)'].dropna()
print(f'\nR_0ep 范围: {r0ep.min():.1f} ~ {r0ep.max():.1f} Ω')
print(f'R_0ep 中位数: {r0ep.median():.1f} Ω')
print(f'R_0ep > 5e6 Ω: {(r0ep > 5e6).sum()} 个')

# R_inf
rinf = df['R_inf (Ohm)'].dropna()
print(f'\nR_inf 范围: {rinf.min():.1f} ~ {rinf.max():.1f} Ω')
print(f'R_inf < 0: {(rinf < 0).sum()} 个 (物理上不可能)')

# Negative R values
for col in ['R_inf (Ohm)', 'R_0ep (Ohm)', 'R_2 (Ohm)']:
    neg = df[df[col] < 0]
    if len(neg) > 0:
        print(f'\n⚠️  {col} 为负值 ({len(neg)} 个):')
        for _, row in neg.iterrows():
            print(f'  {row["Electrode"]} | {row["Time Point"]} | {col}={row[col]:.1f}')

# tau magnitudes
tau = df['tau (s)'].dropna()
tau_ep = df['tau_ep (s)'].dropna()
print(f'\nτ (膜) 范围: {tau.min():.2e} ~ {tau.max():.2e} s')
print(f'τ_ep (EP) 范围: {tau_ep.min():.2e} ~ {tau_ep.max():.2e} s')

# C_mem
cmem = df['C_mem (nF)'].dropna()
if len(cmem) > 0:
    print(f'\nC_mem 范围: {cmem.min():.2f} ~ {cmem.max():.2f} nF')
    print(f'C_mem 中位数: {cmem.median():.2f} nF')

# EP_ratio
epr = df['EP_ratio'].dropna()
print(f'\nEP_ratio 范围: {epr.min():.6f} ~ {epr.max():.6f}')
print(f'EP_ratio 中位数: {epr.median():.6f}')
print(f'EP_ratio > 0.5: {(epr > 0.5).sum()} 个')
print(f'EP_ratio > 0.1: {(epr > 0.1).sum()} 个')
print()

# ════════════════════════════════════════════════════════════
# 4. QC 标志汇总
# ════════════════════════════════════════════════════════════
print('─' * 70)
print('四、QC 标志汇总')
print('─' * 70)

qc_cols = ['qc_alpha_stuck', 'qc_low_r2', 'qc_alpha_boundary', 'qc_alpha_ep_ideal', 'qc_rc_masked', 'qc_ep_masked']
for qc in qc_cols:
    if qc in df.columns:
        n_true = df[qc].sum() if df[qc].dtype == bool else (df[qc] == True).sum()
        print(f'  {qc}: {n_true}')

# Sweeps with any QC flag
if all(c in df.columns for c in qc_cols):
    qc_any = pd.Series(False, index=df.index)
    for qc in qc_cols:
        if df[qc].dtype == bool:
            qc_any = qc_any | df[qc]
        else:
            qc_any = qc_any | (df[qc] == True)
    print(f'\n  有至少一个 QC 标志的 sweep: {qc_any.sum()} / {len(df)}')
    # List them
    flagged = df[qc_any]
    if len(flagged) > 0:
        print('  明细:')
        for _, row in flagged.iterrows():
            flags = [qc for qc in qc_cols if (df[qc].dtype == bool and row[qc]) or (df[qc].dtype != bool and row[qc] == True)]
            print(f'    {row["Electrode"]} | {row["Time Point"]} | {row["Treatment"]} | {" + ".join(flags)}')
print()

# ════════════════════════════════════════════════════════════
# 5. 时间序列突变检查（数量级跳变）
# ════════════════════════════════════════════════════════════
print('─' * 70)
print('五、时间序列参数突变检查')
print('─' * 70)

def time_sort_key(tp):
    tp = str(tp)
    if tp == 'sus': return -2
    if tp == 'bef': return -1
    if 'bef' in tp.lower() and '22h' in tp: return 900
    import re
    m = re.match(r'(\d+)', tp)
    if m: return int(m.group(1))
    return 999


def check_jumps(elec_df, param_col, param_name, threshold_factor=10):
    """Detect order-of-magnitude jumps between consecutive time points."""
    ordered = elec_df.copy()
    ordered['_sort'] = ordered['Time Point'].apply(time_sort_key)
    ordered = ordered.sort_values('_sort')
    ordered = ordered[ordered[param_col].notna()]

    jumps = []
    prev_val = None
    prev_tp = None
    for _, row in ordered.iterrows():
        cur_val = row[param_col]
        cur_tp = row['Time Point']
        if prev_val is not None and prev_val > 0 and cur_val > 0:
            ratio = max(cur_val / prev_val, prev_val / cur_val)
            if ratio >= threshold_factor:
                jumps.append({
                    'electrode': row['Electrode'],
                    'tp_from': prev_tp,
                    'tp_to': cur_tp,
                    'val_from': prev_val,
                    'val_to': cur_val,
                    'ratio': ratio,
                    'treatment': row['Treatment'],
                })
        prev_val = cur_val
        prev_tp = cur_tp
    return jumps


# Comprehensive jump check on ALL key parameters
JUMP_PARAMS = [
    ('tau (s)', 'τ (膜弛豫时间)', 10),
    ('tau_ep (s)', 'τ_ep (EP弛豫时间)', 10),
    ('R_2 (Ohm)', 'R_2 (膜电阻)', 10),
    ('R_0ep (Ohm)', 'R_0ep (EP电阻)', 5),
    ('R_inf (Ohm)', 'R_inf (高频电阻)', 3),
    ('C_mem (nF)', 'C_mem (膜电容)', 10),
    ('C_ep (uF)', 'C_ep (EP电容)', 10),
    ('fc_mem (kHz)', 'fc_mem (膜特征频率)', 10),
    ('fc_ep (Hz)', 'fc_ep (EP特征频率)', 10),
    ('alpha', 'α (膜弥散指数)', 2),
    ('alpha_ep', 'α_ep (EP弥散指数)', 2),
    ('EP_ratio', 'EP_ratio (信号占比)', 5),
]

all_jumps = {}
for param_col, param_name, threshold in JUMP_PARAMS:
    jumps = []
    for elec in sorted(df['Electrode'].unique()):
        sub = df[df['Electrode'] == elec]
        jumps.extend(check_jumps(sub, param_col, param_name, threshold))
    all_jumps[param_name] = jumps

total_jump_count = sum(len(j) for j in all_jumps.values())
print(f'所有参数突变总数: {total_jump_count}')
print()

# Report jump-free parameters first
jump_free = [name for name, jumps in all_jumps.items() if len(jumps) == 0]
if jump_free:
    print('✓ 无突变的参数:')
    for name in jump_free:
        print(f'    {name}')

# Then report parameters with jumps
for param_name, jumps in all_jumps.items():
    if jumps:
        print(f'\n⚠️  {param_name}: {len(jumps)} 处 ≥阈值突变')
        # Only show first 10 examples, summarize the rest
        shown = jumps[:15]
        for j in shown:
            print(f'  {j["electrode"]} | {j["tp_from"]}→{j["tp_to"]} | '
                  f'{j["val_from"]:.2e}→{j["val_to"]:.2e} | ×{j["ratio"]:.1f} | {j["treatment"]}')
        if len(jumps) > 15:
            print(f'  ... 还有 {len(jumps) - 15} 处')

print()

# ════════════════════════════════════════════════════════════
# 6. 按细胞类型汇总
# ════════════════════════════════════════════════════════════
print('─' * 70)
print('六、按细胞类型/处理汇总关键参数')
print('─' * 70)

for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    if len(sub) == 0:
        continue
    print(f'\n【{ct}】({len(sub)} sweeps)')
    for trt in ['C', 'CS', 'H', 'P', 'PH']:
        st = sub[sub['Treatment'] == trt]
        if len(st) == 0:
            continue
        r2_m = st['R_squared'].median()
        cm = st['C_mem (nF)'].dropna()
        rm = st['R_2 (Ohm)'].dropna()
        am = st['alpha'].dropna()
        tm = st['tau (s)'].dropna()
        epr_m = st['EP_ratio'].dropna()
        print(f'  {trt:3s} | n={len(st):3d} | R²={r2_m:.5f} | '
              f'C_mem={cm.median():.2f} nF | R_2={rm.median():.1f} Ω | '
              f'α={am.median():.3f} | τ={tm.median():.2e} s | EP_ratio={epr_m.median():.5f}')

print()
print('=' * 70)
print('检查完成')
print('=' * 70)
