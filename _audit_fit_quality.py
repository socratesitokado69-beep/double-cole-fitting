import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import pandas as pd
import numpy as np

df = pd.read_excel(r'e:\Projects\double-cole-fitting\output\all_params_summary.xlsx')
df = df[df['Cell Type'] != 'Cell Type'].copy()
for c in df.columns[4:]:
    df[c] = pd.to_numeric(df[c], errors='coerce')

COL = {
    'R_inf': 'R_inf (Ohm)', 'R_0ep': 'R_0ep (Ohm)', 'tau_ep': 'tau_ep (s)',
    'alpha_ep': 'alpha_ep', 'R_2': 'R_2 (Ohm)', 'tau': 'tau (s)',
    'alpha': 'alpha', 'r2': 'R_squared',
}

# ================================================================
# SECTION A: 拟合数学质量 (Mathematical Quality)
# ================================================================
print("=" * 70)
print("A. 拟合数学质量 (MATHEMATICAL QUALITY)")
print("=" * 70)

r2 = df[COL['r2']]
print(f"\n总体 R^2:")
print(f"  min={r2.min():.6f}  p1={np.percentile(r2,1):.6f}  p5={np.percentile(r2,5):.6f}")
print(f"  median={r2.median():.6f}  mean={r2.mean():.6f}")
n_below_999 = (r2 < 0.999).sum()
print(f"  R^2 < 0.999: {n_below_999}/{len(df)} ({n_below_999/len(df)*100:.1f}%)")
n_below_99 = (r2 < 0.99).sum()
print(f"  R^2 < 0.990: {n_below_99}/{len(df)} ({n_below_99/len(df)*100:.1f}%)")

# R^2 by cell type
print("\nR^2 按细胞类型:")
for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    r2_ct = sub[COL['r2']]
    print(f"  {ct}: min={r2_ct.min():.6f}  median={r2_ct.median():.6f}  "
          f"<0.999: {(r2_ct<0.999).sum()}/{len(sub)}")

# ================================================================
# SECTION B: 参数边界碰撞分析 (Boundary Hitting)
# ================================================================
print("\n" + "=" * 70)
print("B. 参数边界碰撞 (BOUNDARY HITTING) — 撞墙 = 拟合失败信号")
print("=" * 70)

# alpha lower bound = 0.1
n_a_lo = (df[COL['alpha']] <= 0.1001).sum()
print(f"\nalpha 在 0.1 下界: {n_a_lo} — ", end="")
print("OK" if n_a_lo == 0 else f"*** {n_a_lo} sweeps 撞下墙 ***")

# alpha upper bound = 1.0
n_a_hi = (df[COL['alpha']] >= 0.9999).sum()
print(f"alpha 在 1.0 上界: {n_a_hi} — ", end="")
print("OK" if n_a_hi == 0 else f"*** {n_a_hi} sweeps 撞上墙 (模型退化为理想电容) ***")

# alpha near p0 (0.8) — un-moved from initial guess
n_a_p0 = ((df[COL['alpha']] >= 0.7995) & (df[COL['alpha']] <= 0.8005)).sum()
print(f"alpha 卡在 p0=0.8 (±0.0005): {n_a_p0} — ", end="")
if n_a_p0 == 0:
    print("OK")
else:
    print(f"*** {n_a_p0} sweeps alpha 未从初始猜测移动 — 参数不可辨识 ***")

# alpha_ep upper bound = 1.0
n_aep_hi = (df[COL['alpha_ep']] >= 0.9999).sum()
print(f"\nalpha_ep 在 1.0 上界: {n_aep_hi} — ", end="")
print("OK (电极可接近理想)" if n_aep_hi <= 20 else f"*** {n_aep_hi} sweeps ***")

# alpha_ep lower bound = 0.4
n_aep_lo = (df[COL['alpha_ep']] <= 0.4001).sum()
print(f"alpha_ep 在 0.4 下界: {n_aep_lo} — ", end="")
print("OK" if n_aep_lo == 0 else f"*** {n_aep_lo} sweeps ***")

# R_2 lower bound = 0
n_r2_lo = (df[COL['R_2']] <= 0.001).sum()
print(f"\nR_2 在 0 下界: {n_r2_lo} — ", end="")
print("OK" if n_r2_lo == 0 else f"*** {n_r2_lo} sweeps ***")

# tau upper bound
tau_vals = df[COL['tau']]
tau_max_bound = 50000.0 / (np.pi * 100)  # approximate: log10(50000/(π*f_max)) with f_max≈5e6
n_tau_hi = (tau_vals >= 0.015).sum()  # approximate bound
print(f"tau >= 0.015s (near upper bound): {n_tau_hi}")
tau_max = tau_vals.max()
print(f"  tau max={tau_max:.4e}s  fc_min={1/(2*np.pi*tau_max)/1e3:.1f} kHz")

# ================================================================
# SECTION C: 参数物理合理性 (Physical Plausibility)
# ================================================================
print("\n" + "=" * 70)
print("C. 物理合理性 (PHYSICAL PLAUSIBILITY)")
print("=" * 70)

# C1. R_inf: 溶液电阻，所有细胞类型应相似，150-400Ω
rinf = df[COL['R_inf']]
print(f"\nC1. R_inf (溶液电阻):")
print(f"    范围 {rinf.min():.0f}-{rinf.max():.0f} Ω, CV={rinf.std()/rinf.mean()*100:.1f}%")
n_rinf_hi = (rinf > 500).sum()
n_rinf_lo = (rinf < 50).sum()
if n_rinf_hi > 0 or n_rinf_lo > 0:
    print(f"    *** {n_rinf_lo} <50Ω, {n_rinf_hi} >500Ω — 异常 ***")
else:
    print(f"    全部在 50-500Ω 内 ✓")

# C2. tau_ep >> tau (EP 在低频，膜在高频)
ratio = df[COL['tau_ep']] / df[COL['tau']]
n_flipped = (ratio < 1).sum()
n_weak = ((ratio >= 1) & (ratio < 10)).sum()
n_moderate = ((ratio >= 10) & (ratio < 100)).sum()
n_good = (ratio >= 100).sum()
print(f"\nC2. tau_ep/tau (EP-膜时间常数分离):")
print(f"    <1 (EP比膜快=物理错误): {n_flipped}")
print(f"    [1,10) (弱分离): {n_weak}")
print(f"    [10,100) (中等): {n_moderate}")
print(f"    >=100 (良好分离): {n_good}")

# C3. fc_mem in kHz-MHz
fc_mem = 1.0 / (2.0 * np.pi * df[COL['tau']])
n_too_slow = (fc_mem < 100).sum()  # <100 Hz
n_slow = ((fc_mem >= 100) & (fc_mem < 1000)).sum()  # 100-1000 Hz
n_khz = ((fc_mem >= 1000) & (fc_mem < 1e6)).sum()  # 1 kHz-1 MHz
n_fast = (fc_mem >= 1e6).sum()  # >1 MHz
print(f"\nC3. fc_mem (膜特征频率, β-色散应在 kHz-MHz):")
print(f"    <100 Hz (太慢, 非膜特征): {n_too_slow}")
print(f"    100-1000 Hz (偏慢): {n_slow}")
print(f"    1 kHz-1 MHz (β-色散范围): {n_khz}")
print(f"    >1 MHz (偏快但可能): {n_fast}")

# C4. alpha 生物组织应 [0.3, 0.95]
a = df[COL['alpha']]
n_too_depressed = (a < 0.3).sum()
n_ideal = (a > 0.95).sum()
print(f"\nC4. alpha (膜 CPE, 生物组织应 0.3-0.95):")
print(f"    <0.3 (过度弥散, 非典型生物膜): {n_too_depressed}")
print(f"    0.3-0.95 (正常): {len(df) - n_too_depressed - n_ideal}")
print(f"    >0.95 (接近理想电容, 非生物膜特征): {n_ideal}")

# C5. R_2 应 >30Ω (有细胞覆盖)
dr = df[COL['R_2']]
n_dead = (dr < 30).sum()
n_low = ((dr >= 30) & (dr < 100)).sum()
n_normal = ((dr >= 100) & (dr < 3000)).sum()
n_high = (dr >= 3000).sum()
print(f"\nC5. R_2 (膜电阻):")
print(f"    <30 Ω (裂解/裸电极): {n_dead}")
print(f"    30-100 Ω (细胞覆盖率低): {n_low}")
print(f"    100-3000 Ω (正常): {n_normal}")
print(f"    >3000 Ω (极高, 异常致密?): {n_high}")

# ================================================================
# SECTION D: 分组物理一致性 (Group-level Consistency)
# ================================================================
print("\n" + "=" * 70)
print("D. 分组物理一致性 (GROUP CONSISTENCY)")
print("=" * 70)

for ct in ['HaCaT', 'HSF', 'U2OS']:
    sub = df[df['Cell Type'] == ct]
    ctrl = sub[sub['Treatment'] == 'C']
    if len(ctrl) == 0:
        continue

    print(f"\n{ct} 对照组 (C):")
    print(f"  R_inf: {ctrl[COL['R_inf']].mean():.0f}±{ctrl[COL['R_inf']].std():.0f} Ω")
    print(f"  R_2:   {ctrl[COL['R_2']].mean():.0f}±{ctrl[COL['R_2']].std():.0f} Ω")
    print(f"  alpha: {ctrl[COL['alpha']].mean():.3f}±{ctrl[COL['alpha']].std():.3f}")
    print(f"  fc_mem: {ctrl[COL['tau']].apply(lambda t: 1/(2*np.pi*t)/1e3).median():.1f} kHz")

    # Check each treatment vs control
    for trt in ['CS', 'H', 'P', 'PH']:
        tdf = sub[sub['Treatment'] == trt]
        if len(tdf) == 0:
            continue

        dr_ctrl = ctrl[COL['R_2']].mean()
        dr_trt = tdf[COL['R_2']].mean()
        dr_pct = (dr_trt - dr_ctrl) / dr_ctrl * 100

        a_ctrl = ctrl[COL['alpha']].mean()
        a_trt = tdf[COL['alpha']].mean()
        a_diff = a_trt - a_ctrl

        issues = []
        # R_2 should not drop >80% unless cells are dead
        if dr_pct < -80:
            issues.append(f"R_2 急剧下降 ({dr_pct:+.0f}%) — 可能大量细胞死亡/脱落")
        elif dr_pct < -40:
            issues.append(f"R_2 大幅下降 ({dr_pct:+.0f}%) — 膜屏障功能受损")
        elif dr_pct > 100:
            issues.append(f"R_2 异常升高 ({dr_pct:+.0f}%) — 需确认生物合理性")

        # alpha shift >0.15 is suspicious
        if abs(a_diff) > 0.15:
            direction = "升高" if a_diff > 0 else "降低"
            issues.append(f"alpha 大幅{direction} ({a_diff:+.3f}) — 膜均一性显著改变")

        if issues:
            print(f"\n  *** {trt} vs C: ***")
            for issue in issues:
                print(f"      {issue}")
            print(f"      R_2: {dr_ctrl:.0f}→{dr_trt:.0f}Ω ({dr_pct:+.0f}%), alpha: {a_ctrl:.3f}→{a_trt:.3f} ({a_diff:+.3f})")

# ================================================================
# SECTION E: HSF CS 深入分析
# ================================================================
print("\n" + "=" * 70)
print("E. HSF CS 组深度分析")
print("=" * 70)

hsf_c = df[(df['Cell Type'] == 'HSF') & (df['Treatment'] == 'C')]
hsf_cs = df[(df['Cell Type'] == 'HSF') & (df['Treatment'] == 'CS')]

print(f"\nControl: n={len(hsf_c)}, R_2={hsf_c[COL['R_2']].mean():.0f}±{hsf_c[COL['R_2']].std():.0f} Ω, alpha={hsf_c[COL['alpha']].mean():.4f}±{hsf_c[COL['alpha']].std():.4f}")
print(f"CS:      n={len(hsf_cs)}, R_2={hsf_cs[COL['R_2']].mean():.0f}±{hsf_cs[COL['R_2']].std():.0f} Ω, alpha={hsf_cs[COL['alpha']].mean():.4f}±{hsf_cs[COL['alpha']].std():.4f}")

# Check time consistency within CS group
hsf_cs_sorted = hsf_cs.sort_values('Time Point')
dr_first = hsf_cs_sorted[COL['R_2']].iloc[:5].mean()
dr_last = hsf_cs_sorted[COL['R_2']].iloc[-5:].mean()
print(f"  R_2 时间演变: 早期={dr_first:.0f}Ω → 晚期={dr_last:.0f}Ω")

# Check R² for CS group
print(f"  R²: min={hsf_cs[COL['r2']].min():.6f}, 全部>0.999: {(hsf_cs[COL['r2']]>=0.999).all()}")

# Check if alpha reflects real change or p0 artifact
n_cs_near_p0 = ((hsf_cs[COL['alpha']] >= 0.7995) & (hsf_cs[COL['alpha']] <= 0.8005)).sum()
print(f"  CS 组 alpha 卡在 p0=0.8: {n_cs_near_p0}/{len(hsf_cs)}")
cs_alpha_std = hsf_cs[COL['alpha']].std()
print(f"  CS 组 alpha 标准差: {cs_alpha_std:.4f} — ", end="")
if cs_alpha_std > 0.02:
    print("alpha 有真实变异, 非 p0 伪影 ✓")
else:
    print("alpha 变异极小, 可能是 p0 伪影 ✗")

# ================================================================
# SECTION F: U2OS 问题电极
# ================================================================
print("\n" + "=" * 70)
print("F. U2OS 问题电极 (1-C & 2-PH)")
print("=" * 70)

for elec in ['U2OS电极1-C', 'U2OS电极2-PH']:
    sub = df[df['Electrode'] == elec]
    if len(sub) == 0:
        continue
    print(f"\n{elec}:")
    print(f"  R²: min={sub[COL['r2']].min():.6f} mean={sub[COL['r2']].mean():.6f}")
    print(f"  R_2: {sub[COL['R_2']].mean():.0f}±{sub[COL['R_2']].std():.0f} Ω (U2OS 正常对照: 872 Ω)")
    print(f"  alpha: {sub[COL['alpha']].mean():.4f}±{sub[COL['alpha']].std():.4f}")
    n_p0 = ((sub[COL['alpha']] >= 0.7995) & (sub[COL['alpha']] <= 0.8005)).sum()
    print(f"  alpha 卡在 p0=0.8: {n_p0}/{len(sub)}")
    print(f"  R_inf: {sub[COL['R_inf']].mean():.0f}±{sub[COL['R_inf']].std():.0f} Ω")
    # Conclusion
    if sub[COL['R_2']].mean() < 200 and n_p0 == len(sub):
        print(f"  => 诊断: 拟合伪影 — R_2 极低致 alpha 不可辨识, 卡在 p0")
    elif sub[COL['R_2']].mean() < 200:
        print(f"  => 诊断: 细胞覆盖率差 — R_2 过低, 建议排除")
    else:
        print(f"  => 诊断: 参见过低 R²")

# ================================================================
# SECTION G: 总体判断
# ================================================================
print("\n" + "=" * 70)
print("G. 总体拟合合格性判断")
print("=" * 70)

# Count passes/fails
n_total = len(df)
n_good = (r2 >= 0.999).sum()
n_acceptable = ((r2 >= 0.99) & (r2 < 0.999)).sum()
n_poor = (r2 < 0.99).sum()

n_boundary = n_a_hi + n_a_lo + n_r2_lo
n_p0_stuck = n_a_p0
n_phys_issues = n_dead + n_flipped + n_too_depressed + n_ideal

print(f"""
  总扫频数: {n_total}

  拟合质量:
    R² ≥ 0.999 (优秀): {n_good} ({n_good/n_total*100:.1f}%)
    R² 0.99-0.999 (可接受): {n_acceptable} ({n_acceptable/n_total*100:.1f}%)
    R² < 0.99 (差): {n_poor} ({n_poor/n_total*100:.1f}%)

  参数问题:
    撞边界: {n_boundary} sweeps
    卡在 p0 未收敛: {n_p0_stuck} sweeps
    物理不合理: {n_phys_issues} sweeps

  最终判断:
""")

if n_poor == 0 and n_boundary <= 5 and n_p0_stuck <= 5:
    print("  ✓ 拟合整体合格 — 可用于论文")
else:
    issues_found = []
    if n_poor > 0:
        issues_found.append(f"{n_poor} sweeps R²<0.99 需单独说明或排除")
    if n_boundary > 5:
        issues_found.append(f"{n_boundary} sweeps 撞边界")
    if n_p0_stuck > 5:
        issues_found.append(f"{n_p0_stuck} sweeps alpha 卡 p0=0.8 (U2OS 1-C & 2-PH)")
    for issue in issues_found:
        print(f"  ⚠ {issue}")

# Specific electrode recommendations
print("\n  建议:")
bad_electrodes = df[(df[COL['alpha']] >= 0.7995) & (df[COL['alpha']] <= 0.8005) & (df[COL['r2']] < 0.999)]
if len(bad_electrodes) > 0:
    for elec in bad_electrodes['Electrode'].unique():
        n = (bad_electrodes['Electrode'] == elec).sum()
        print(f"    - 排除 {elec}: {n} sweeps alpha 卡 p0, R² 低")
