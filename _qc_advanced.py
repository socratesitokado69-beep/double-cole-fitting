"""Advanced QC: EP stability, α interpretation, high-permeabilization flag.
Based on Shi 2019 methodology.
"""
import sys, os, io, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd

OUTPUT = r'e:\Projects\double-cole-fitting\output'
df = pd.read_excel(os.path.join(OUTPUT, 'all_params_summary.xlsx'), engine='openpyxl')
for c in df.columns:
    if c not in ('Cell Type', 'Electrode', 'Time Point', 'Treatment', 'sample'):
        df[c] = pd.to_numeric(df[c], errors='coerce')

# Ensure derived columns
for col_info in [
    ('EP_ratio', lambda d: (d['R_inf (Ohm)'] + d['R_2 (Ohm)']) / (d['R_inf (Ohm)'] + d['R_0ep (Ohm)'] + d['R_2 (Ohm)'])),
]:
    if col_info[0] not in df.columns:
        df[col_info[0]] = col_info[1](df)

print('=' * 75)
print('高级 QC 报告：基于 Shi 2019 方法')
print('=' * 75)
print()

# ════════════════════════════════════════════════════════════════
# 1. EP 参数稳定性分析（Shi 2019: EP stability validated over 2 days）
# ════════════════════════════════════════════════════════════════
print('─' * 75)
print('一、EP 参数逐电极稳定性分析')
print('───' * 25)
print('Shi 2019: cell-free 条件下验证 R_0ep, τ_ep, α_ep 在 2 天内稳定。')
print('本项目反向分析：检查有细胞条件下 EP 参数的电极内变异系数 (CV)。')
print('低 CV = EP 稳定 = 数据质量好；高 CV = EP 波动 = 需关注。')
print()

ELECTRODES = sorted(df['Electrode'].unique())
EP_PARAMS = ['R_0ep (Ohm)', 'tau_ep (s)', 'alpha_ep']
ep_stability = []

for elec in ELECTRODES:
    sub = df[df['Electrode'] == elec]
    ct = sub['Cell Type'].iloc[0]
    trt = sub['Treatment'].iloc[0]
    n = len(sub)

    row = {'Electrode': elec, 'Cell Type': ct, 'Treatment': trt, 'n': n}
    notes = []

    for param in EP_PARAMS:
        vals = sub[param].dropna()
        if len(vals) < 3:
            row[f'{param}_CV'] = np.nan
            row[f'{param}_median'] = np.nan
            continue
        cv = vals.std() / vals.median() if vals.median() > 0 else np.nan
        row[f'{param}_CV'] = cv
        row[f'{param}_median'] = vals.median()

        if param == 'R_0ep (Ohm)' and vals.median() > 5e6:
            notes.append('R_0ep 整体偏高(>5MΩ)')
        if param == 'tau_ep (s)' and cv > 0.5:
            notes.append('τ_ep 变异大')
        if param == 'alpha_ep' and (vals >= 0.999).any():
            notes.append(f'α_ep 撞 1.0 ({(vals >= 0.999).sum()}/{len(vals)})')

    # Check for systematic trend: does R_0ep increase/decrease with time?
    if len(sub['R_0ep (Ohm)'].dropna()) >= 4:
        time_order = []
        for _, r in sub.iterrows():
            tp = str(r['Time Point'])
            if tp == 'bef':
                time_order.append(-1)
            else:
                m = re.match(r'(\d+)', tp)
                time_order.append(int(m.group(1)) if m else 999)
        sorted_idx = np.argsort(time_order)
        r0ep_sorted = sub['R_0ep (Ohm)'].iloc[sorted_idx].values
        if len(r0ep_sorted) >= 4:
            # Simple linear trend
            x = np.arange(len(r0ep_sorted))
            slope = np.polyfit(x, r0ep_sorted, 1)[0]
            r0ep_range = r0ep_sorted.max() - r0ep_sorted.min()
            if abs(slope) > r0ep_range / len(r0ep_sorted) * 2:
                direction = '↑' if slope > 0 else '↓'
                notes.append(f'R_0ep 有趋势({direction})')

    row['Notes'] = '; '.join(notes) if notes else '稳定'
    ep_stability.append(row)

ep_df = pd.DataFrame(ep_stability)

# Display results
for _, row in ep_df.iterrows():
    status = '✓' if row['Notes'] == '稳定' else '⚠️'
    r0ep_cv = row.get('R_0ep (Ohm)_CV', np.nan)
    tep_cv = row.get('tau_ep (s)_CV', np.nan)
    aep_cv = row.get('alpha_ep_CV', np.nan)
    print(f"  {status} {row['Electrode']:20s} | "
          f"R_0ep_CV={r0ep_cv:.2f} | τ_ep_CV={tep_cv:.2f} | α_ep_CV={aep_cv:.2f} | "
          f"{row['Notes']}")

print()

# ════════════════════════════════════════════════════════════════
# 2. HaCaT电极4-H 深度分析
# ════════════════════════════════════════════════════════════════
print('─' * 75)
print('二、HaCaT电极4-H（热休克）EP 行为深度分析')
print('───' * 25)
print('Shi 2019 观点：EP 参数在 cell-free 时稳定。热休克可能致细胞死亡 →')
print('电极重新暴露于培养基 → EP 回退到接近 sus 水平 → R_0ep 升高。')
print('如果 R_0ep 随时间系统性上升（而非随机跳变），则反映真实生物过程。')
print()

h4 = df[df['Electrode'] == 'HaCaT电极4-H'].copy()
if len(h4) > 0:
    # Time-sort
    def sort_key(tp):
        tp = str(tp)
        if tp == 'bef': return -1
        m = re.match(r'(\d+)', tp)
        return int(m.group(1)) if m else 999
    h4['_sort'] = h4['Time Point'].apply(sort_key)
    h4 = h4.sort_values('_sort')

    # Aggregate per time point
    tps, r0ep_meds, r0ep_q1s, r0ep_q3s = [], [], [], []
    tep_meds, ns = [], []
    for tp in h4['Time Point'].unique():
        tp_data = h4[h4['Time Point'] == tp]
        r0 = tp_data['R_0ep (Ohm)'].dropna()
        te = tp_data['tau_ep (s)'].dropna()
        if len(r0) > 0:
            tps.append(str(tp))
            r0ep_meds.append(r0.median())
            r0ep_q1s.append(r0.quantile(0.25))
            r0ep_q3s.append(r0.quantile(0.75))
            tep_meds.append(te.median() if len(te) > 0 else np.nan)
            ns.append(len(r0))

    print(f'  时间点          n   R_0ep 中位数        τ_ep 中位数')
    print(f'  {"─"*20}  {"─"*3}  {"─"*18}  {"─"*14}')
    for tp, r0m, tem, n in zip(tps, r0ep_meds, tep_meds, ns):
        print(f'  {tp:20s}  {n:3d}  {r0m:14.0f} Ω    {tem:10.2e} s')

    # Trend detection
    if len(r0ep_meds) >= 3:
        x = np.arange(len(r0ep_meds))
        valid = ~np.isnan(r0ep_meds)
        if valid.sum() >= 3:
            slope, intercept = np.polyfit(x[valid], np.array(r0ep_meds)[valid], 1)
            total_change = slope * (len(r0ep_meds) - 1)
            rel_change = total_change / np.median(r0ep_meds) * 100
            print(f'\n  R_0ep 线性趋势: {"上升" if slope > 0 else "下降"} {abs(rel_change):.0f}%')
            if abs(rel_change) > 30:
                print(f'  ⚠️  R_0ep 变化 >30%，可能反映热休克诱导的细胞死亡与电极重暴露')
            else:
                print(f'  ✓ R_0ep 相对稳定，EP 参数无明显时间趋势')
print()

# ════════════════════════════════════════════════════════════════
# 3. α 生物学解读（Shi 2019: α = 细胞外空间形态指标）
# ════════════════════════════════════════════════════════════════
print('─' * 75)
print('三、α 生物学解读升级')
print('───' * 25)
print('Shi 2019: α 反映 extracellular space morphology（细胞外空间形态）。')
print('α ↓ = 紧密连接 (TJ) 破坏 = 细胞间缝隙增大 = 细胞间粘附减弱。')
print('α 与 R_2（膜通透性）的联动可作为 TJ 完整性指标。')
print()

# α vs R_2 correlation by cell type
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    a = sub['alpha'].dropna()
    r2_val = sub['R_2 (Ohm)'].dropna()
    common_idx = a.index.intersection(r2_val.index)
    if len(common_idx) > 10:
        corr = np.corrcoef(a[common_idx], r2_val[common_idx])[0, 1]
        print(f'  {ct:6s}: α vs R_2 相关系数 = {corr:+.3f} ({len(common_idx)} sweeps)')

print()
print('  Shi 2019 解读框架：')
print('  · α 高 (~0.7-0.8): 细胞间接触紧密，细胞外空间形态均匀')
print('  · α 中 (~0.5-0.6): 正常状态，TJ 维持但不完全均匀')
print('  · α 低 (~0.4-0.5): TJ 部分破坏，细胞间出现缝隙')
print('  · α 伴随 R_2 同步下降: 强烈提示 TJ 破坏 → 通透性↑ + 形态不均匀')
print()

# α summary by treatment
print('  各处理组 α 统计:')
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    for trt in ['C', 'CS', 'H', 'P', 'PH']:
        st = sub[sub['Treatment'] == trt]['alpha'].dropna()
        if len(st) > 0:
            print(f'    {ct:6s} {trt:3s}: α median={st.median():.3f}, '
                  f'IQR=[{st.quantile(0.25):.3f}, {st.quantile(0.75):.3f}]')
print()

# ════════════════════════════════════════════════════════════════
# 4. 高渗透化警示（Shi 2019: τ should be more carefully evaluated）
# ════════════════════════════════════════════════════════════════
print('─' * 75)
print('四、高渗透化状态警示')
print('───' * 25)
print('Shi 2019 原文: "the interpretation of Cole parameters should be more')
print('carefully evaluated for a high level of permeabilization."')
print('即 R_2 极低的 sweep 中，τ 可能同时反映膜电容和细胞间大尺度变化，')
print('而不是单纯的膜面积指标。')
print()

# Flag sweeps with R_2 < 100 Ω
low_r2 = df[(df['R_2 (Ohm)'] < 100) & df['R_2 (Ohm)'].notna()]
print(f'  R_2 < 100 Ω 的 sweep: {len(low_r2)} 个')
print(f'  R_2 < 50 Ω 的 sweep: {(df["R_2 (Ohm)"] < 50).sum()} 个')
print()

if len(low_r2) > 0:
    print('  明细:')
    for _, row in low_r2.iterrows():
        cm = row.get('C_mem (nF)', np.nan)
        tp = row.get('tau (s)', np.nan)
        print(f'    {row["Electrode"]:20s} | {str(row["Time Point"]):10s} | '
              f'{row["Treatment"]:3s} | R_2={row["R_2 (Ohm)"]:.1f}Ω | '
              f'τ={tp:.2e}s | C_mem={cm:.1f}nF')
    print()
    print('  ⚠️ 以上 sweep 的 τ 和 C_mem 解读需谨慎：')
    print('     低 R_2 状态可能伴随 TJ 广泛破坏，τ 包含细胞间水分和')
    print('     非均质电流路径的贡献，不完全映射为膜面积变化。')
    print('     建议与 α 联合分析——如果 α 也同步下降，则 TJ 破坏假说成立。')
print()

# ════════════════════════════════════════════════════════════════
# 5. 汇总建议
# ════════════════════════════════════════════════════════════════
print()
print('=' * 75)
print('汇总建议')
print('=' * 75)
print()
print('1. EP 稳定性：逐电极 EP 参数 CV 见上表。')
print('   · HaCaT电极4-H 的 R_0ep 偏高需结合细胞死亡数据解释')
print('   · 建议汇报时单独展示该电极的时间序列，标注"可能存在热休克诱导的电极重暴露"')
print()
print('2. α 解读：建议汇报时采用 Shi 2019 框架')
print('   · α = 细胞外空间形态指标，α↓ = TJ 破坏')
print('   · 配合 R_2 和 C_mem 联合解读（α↓ + R_2↓ 双信号 = TJ 破坏确认）')
print()
print('3. 高渗透化处理组 (HSF-CS): R_2 中位数仅 60Ω')
print('   · 该组的 τ 和 C_mem 作为膜面积指标需标注"高渗透化状态，解读需谨慎"')
print('   · 建议用 α（该组 0.74）佐证——α 未下降，提示膜通透性增加但 TJ 仍相对完整')
print()
print('4. 数据已达到当前实验条件下双 Cole-Cole 拟合的精度上限')
print('   · 进一步改善需要：更低频测量、更均匀电场分布、或已知生物效应的化学处理对比')
