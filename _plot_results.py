import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter
import os

# CJK font support
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

# ============================================================
# Load data
# ============================================================
OUTPUT_DIR = r'e:\Projects\double-cole-fitting\output'
df = pd.read_excel(os.path.join(OUTPUT_DIR, 'all_params_summary.xlsx'))
df = df[df['Cell Type'] != 'Cell Type'].copy()
for c in df.columns[4:]:
    df[c] = pd.to_numeric(df[c], errors='coerce')

COL = {
    'R_inf': 'R_inf (Ohm)', 'R_0ep': 'R_0ep (Ohm)', 'tau_ep': 'tau_ep (s)',
    'alpha_ep': 'alpha_ep', 'R_2': 'R_2 (Ohm)', 'tau': 'tau (s)',
    'alpha': 'alpha', 'r2': 'R_squared',
}

# Double Cole-Cole model
def double_cole_z(freq, R_inf, R_0ep, tau_ep, alpha_ep, R_2, tau, alpha):
    w = 2.0 * np.pi * np.asarray(freq)
    Z_ep = R_0ep / (1.0 + (1j * w * tau_ep) ** alpha_ep)
    Z_mem = R_2 / (1.0 + (1j * w * tau) ** alpha)
    return R_inf + Z_ep + Z_mem

# Frequency grid for smooth curves
F_SMOOTH = np.logspace(2, 7, 300)  # 100 Hz to 10 MHz

# Style
plt.rcParams.update({
    'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
    'legend.fontsize': 7, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
})
COLORS = {'C': '#333333', 'CS': '#e74c3c', 'H': '#3498db', 'P': '#2ecc71', 'PH': '#9b59b6'}
CELL_TYPES = ['HaCaT', 'HSF', 'U2OS']
TREATMENTS = ['C', 'CS', 'H', 'P', 'PH']

os.makedirs(os.path.join(OUTPUT_DIR, 'figures'), exist_ok=True)
FIG_DIR = os.path.join(OUTPUT_DIR, 'figures')


# ============================================================
# FIGURE 1: Nyquist Grid — 3 cell types x 5 treatments
# ============================================================
print("正在绘制 图1: Nyquist网格图...")
fig, axes = plt.subplots(3, 5, figsize=(16, 10))
fig.suptitle('Nyquist图: 双Cole-Cole拟合曲线（按细胞类型与处理分组）', fontsize=13, y=1.01)

for i, ct in enumerate(CELL_TYPES):
    for j, trt in enumerate(TREATMENTS):
        ax = axes[i][j]
        sub = df[(df['Cell Type'] == ct) & (df['Treatment'] == trt)]
        if len(sub) == 0:
            ax.set_title(f'{ct} {trt} (n=0)')
            continue

        # Get median parameters
        median_row = sub.loc[sub[COL['r2']].idxmax()]  # best R^2 sweep
        params = (
            float(median_row[COL['R_inf']]),
            float(median_row[COL['R_0ep']]),
            float(median_row[COL['tau_ep']]),
            float(median_row[COL['alpha_ep']]),
            float(median_row[COL['R_2']]),
            float(median_row[COL['tau']]),
            float(median_row[COL['alpha']]),
        )

        # Reconstruct fitted curve
        Z = double_cole_z(F_SMOOTH, *params)
        ax.plot(Z.real, -Z.imag, '-', color=COLORS[trt], linewidth=1.2, alpha=0.9)

        # Overlay other sweeps at low opacity
        for _, row in sub.sample(min(10, len(sub))).iterrows():
            p = (float(row[COL['R_inf']]), float(row[COL['R_0ep']]),
                 float(row[COL['tau_ep']]), float(row[COL['alpha_ep']]),
                 float(row[COL['R_2']]), float(row[COL['tau']]), float(row[COL['alpha']]))
            Zs = double_cole_z(F_SMOOTH, *p)
            ax.plot(Zs.real, -Zs.imag, '-', color=COLORS[trt], linewidth=0.3, alpha=0.15)

        ax.set_xlabel("Z' (Ω)")
        ax.set_ylabel("-Z'' (Ω)")
        ax.set_title(f'{ct} {trt} (n={len(sub)})')
        ax.set_aspect('equal')
        ax.grid(True, alpha=0.3)

        # Auto-scale to show arcs
        Z_all = double_cole_z(F_SMOOTH, *params)
        x_range = Z_all.real.max() - Z_all.real.min()
        margin = 0.1 * x_range
        ax.set_xlim(Z_all.real.min() - margin, Z_all.real.max() + margin)
        y_max = max((-Z_all.imag).max(), 0.01 * Z_all.real.mean())
        ax.set_ylim(-y_max * 0.02, y_max * 1.15)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '01_nyquist_grid.png'))
plt.close(fig)
print("  -> figures/01_nyquist_grid.png")


# ============================================================
# FIGURE 2: HSF Treatment Nyquist Overlay
# ============================================================
print("正在绘制 图2: HSF处理Nyquist叠加图...")
fig, ax = plt.subplots(figsize=(8, 7))
ax.set_title('HSF: Nyquist曲线 — 全部处理叠加对比', fontsize=12)
ax.set_aspect('equal')

for trt in TREATMENTS:
    sub = df[(df['Cell Type'] == 'HSF') & (df['Treatment'] == trt)]
    if len(sub) == 0:
        continue
    best = sub.loc[sub[COL['r2']].idxmax()]
    params = (float(best[COL['R_inf']]), float(best[COL['R_0ep']]),
              float(best[COL['tau_ep']]), float(best[COL['alpha_ep']]),
              float(best[COL['R_2']]), float(best[COL['tau']]), float(best[COL['alpha']]))
    Z = double_cole_z(F_SMOOTH, *params)
    ax.plot(Z.real, -Z.imag, '-', color=COLORS[trt], linewidth=1.5,
            label=f'{trt}（R^2={best[COL["r2"]]:.4f}）')

    # Add fc annotation
    fc = 1.0 / (2.0 * np.pi * float(best[COL['tau']]))
    w_fc = 2.0 * np.pi * fc
    Z_fc = double_cole_z(np.array([fc]), *params)
    ax.plot(Z_fc.real, -Z_fc.imag, 'o', color=COLORS[trt], markersize=5)

ax.set_xlabel("Z' (Ω)")
ax.set_ylabel("-Z'' (Ω)")
ax.legend(loc='upper left', framealpha=0.8)
ax.grid(True, alpha=0.3)

# Auto-range
all_r = []
for trt in TREATMENTS:
    sub = df[(df['Cell Type'] == 'HSF') & (df['Treatment'] == trt)]
    if len(sub) > 0:
        best = sub.loc[sub[COL['r2']].idxmax()]
        p = (float(best[COL['R_inf']]), float(best[COL['R_0ep']]),
             float(best[COL['tau_ep']]), float(best[COL['alpha_ep']]),
             float(best[COL['R_2']]), float(best[COL['tau']]), float(best[COL['alpha']]))
        Z = double_cole_z(F_SMOOTH, *p)
        all_r.append(Z.real.max())
if all_r:
    x_max = max(all_r)
    ax.set_xlim(0, x_max * 1.05)
    ax.set_ylim(-x_max * 0.02, x_max * 0.55)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '02_hsf_nyquist_overlay.png'))
plt.close(fig)
print("  -> figures/02_hsf_nyquist_overlay.png")


# ============================================================
# FIGURE 3: R_2 & alpha Boxplots by Treatment
# ============================================================
print("正在绘制 图3: 参数箱线图...")
fig, axes = plt.subplots(2, 3, figsize=(14, 8))
fig.suptitle('拟合参数按处理分组', fontsize=13)

for i, ct in enumerate(CELL_TYPES):
    # R_2 boxplot
    ax1 = axes[0][i]
    sub = df[df['Cell Type'] == ct]
    data_r2 = [sub[sub['Treatment'] == trt][COL['R_2']].dropna().values for trt in TREATMENTS]
    labels_r2 = [t for t in TREATMENTS if t in sub['Treatment'].unique()]
    bp1 = ax1.boxplot(data_r2, tick_labels=[f'{l}\n(n={len(d)})' for l, d in zip(labels_r2, data_r2)],
                      patch_artist=True)
    for patch, trt in zip(bp1['boxes'], labels_r2):
        patch.set_facecolor(COLORS.get(trt, '#888888'))
        patch.set_alpha(0.6)
    ax1.set_title(f'{ct} — R_2')
    ax1.set_ylabel('R_2 (Ω)')
    ax1.grid(True, alpha=0.3, axis='y')

    # alpha boxplot
    ax2 = axes[1][i]
    data_a = [sub[sub['Treatment'] == trt][COL['alpha']].dropna().values for trt in TREATMENTS]
    bp2 = ax2.boxplot(data_a, tick_labels=[f'{l}\n(n={len(d)})' for l, d in zip(labels_r2, data_a)],
                      patch_artist=True)
    for patch, trt in zip(bp2['boxes'], labels_r2):
        patch.set_facecolor(COLORS.get(trt, '#888888'))
        patch.set_alpha(0.6)
    ax2.set_title(f'{ct} — α')
    ax2.set_ylabel('α')
    ax2.set_ylim(0.1, 1.05)
    ax2.grid(True, alpha=0.3, axis='y')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '03_parameter_boxplots.png'))
plt.close(fig)
print("  -> figures/03_parameter_boxplots.png")


# ============================================================
# FIGURE 4: R_2 vs alpha Scatter
# ============================================================
print("正在绘制 图4: R_2 vs α散点图...")
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
fig.suptitle('R_2 vs α — 参数空间分布', fontsize=13)

for i, ct in enumerate(CELL_TYPES):
    ax = axes[i]
    sub = df[df['Cell Type'] == ct]
    for trt in TREATMENTS:
        tdf = sub[sub['Treatment'] == trt]
        if len(tdf) == 0:
            continue
        ax.scatter(tdf[COL['R_2']], tdf[COL['alpha']],
                   c=COLORS[trt], label=trt, alpha=0.6, s=15, edgecolors='none')
    ax.set_xlabel('R_2 (Ω)')
    ax.set_ylabel('α')
    ax.set_title(ct)
    ax.legend(fontsize=7, markerscale=2)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, None)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '04_r2_vs_alpha_scatter.png'))
plt.close(fig)
print("  -> figures/04_r2_vs_alpha_scatter.png")


# ============================================================
# FIGURE 5: Bode Plots — Median per cell type, control only
# ============================================================
print("正在绘制 图5: Bode图...")
fig, axes = plt.subplots(2, 3, figsize=(14, 7))
fig.suptitle('Bode图: 拟合 |Z| 与相位（对照组，最佳R^2 sweep）', fontsize=13)

for i, ct in enumerate(CELL_TYPES):
    sub = df[(df['Cell Type'] == ct) & (df['Treatment'] == 'C')]
    if len(sub) == 0:
        continue
    best = sub.loc[sub[COL['r2']].idxmax()]
    params = (float(best[COL['R_inf']]), float(best[COL['R_0ep']]),
              float(best[COL['tau_ep']]), float(best[COL['alpha_ep']]),
              float(best[COL['R_2']]), float(best[COL['tau']]), float(best[COL['alpha']]))
    Z = double_cole_z(F_SMOOTH, *params)
    mag = np.abs(Z)
    phase = np.angle(Z, deg=True)

    # Magnitude
    ax_mag = axes[0][i]
    ax_mag.loglog(F_SMOOTH, mag, '-', color=COLORS['C'], linewidth=1.2)
    ax_mag.set_xlabel('频率 (Hz)')
    ax_mag.set_ylabel('|Z| (Ω)')
    ax_mag.set_title(f'{ct} 对照组')
    ax_mag.grid(True, alpha=0.3, which='both')
    ax_mag.yaxis.set_major_locator(LogLocator())
    ax_mag.yaxis.set_minor_locator(LogLocator(subs='all'))
    ax_mag.yaxis.set_minor_formatter(NullFormatter())

    # Phase
    ax_ph = axes[1][i]
    ax_ph.semilogx(F_SMOOTH, phase, '-', color=COLORS['C'], linewidth=1.2)
    ax_ph.set_xlabel('频率 (Hz)')
    ax_ph.set_ylabel('相位 (°)')
    ax_ph.grid(True, alpha=0.3)
    ax_ph.set_ylim(-80, 5)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '05_bode_control.png'))
plt.close(fig)
print("  -> figures/05_bode_control.png")


# ============================================================
# FIGURE 6: Time-Course of R_2 (HaCaT 电极3-P & 电极4-H)
# ============================================================
print("正在绘制 图6: 时间序列图...")
time_order = ['sus', 'bef', '0h', '3h', '6h', '9h', 'bef1-22h', '0h-23h',
              '1h-24h', '4h-27h', '7h-30h', '10h-33h',
              '22h-45h', '25h-48h', '28h-51h', '31h-54h']

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
targets = [('HaCaT', 'HaCaT电极3-P'), ('HaCaT', 'HaCaT电极4-H')]

for ax, (ct, elec) in zip(axes, targets):
    edf = df[(df['Cell Type'] == ct) & (df['Electrode'] == elec)].copy()
    tp_order = [t for t in time_order if t in edf['Time Point'].values]
    edf['tp_idx'] = edf['Time Point'].apply(lambda x: tp_order.index(x) if x in tp_order else 999)
    edf = edf.sort_values('tp_idx')

    ax.plot(range(len(edf)), edf[COL['R_2']].values, 'o-', color='#e74c3c', markersize=5, linewidth=1.2)
    for j, (_, row) in enumerate(edf.iterrows()):
        ax.annotate(row['Time Point'], (j, row[COL['R_2']]),
                    textcoords="offset points", xytext=(0, 8),
                    fontsize=6, ha='center', rotation=45)

    # Trend line
    from scipy.stats import spearmanr
    x = np.arange(len(edf))
    y = edf[COL['R_2']].values
    rho, p = spearmanr(x, y)
    ax.set_title(f'{elec}\nSpearman ρ={rho:.2f}, p={p:.3f}')
    ax.set_xlabel('时间点序号')
    ax.set_ylabel('R_2 (Ω)')
    ax.grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '06_timecourse.png'))
plt.close(fig)
print("  -> figures/06_timecourse.png")


# ============================================================
# FIGURE 7: HSF CS Anomaly — Parameter Space
# ============================================================
print("正在绘制 图7: HSF CS异常分析...")
hsf = df[df['Cell Type'] == 'HSF']

fig, axes = plt.subplots(2, 2, figsize=(12, 9))

# 7a: R_2 boxplot per treatment
ax = axes[0][0]
data = [hsf[hsf['Treatment']==t][COL['R_2']].dropna().values for t in TREATMENTS]
labels = [f'{t}\nn={len(d)}' for t, d in zip(TREATMENTS, data)]
bp = ax.boxplot(data, tick_labels=labels, patch_artist=True)
for patch, trt in zip(bp['boxes'], TREATMENTS):
    patch.set_facecolor(COLORS[trt])
    patch.set_alpha(0.6)
ax.set_title('HSF R_2 按处理分组')
ax.set_ylabel('R_2 (Ω)')
ax.grid(True, alpha=0.3, axis='y')

# 7b: alpha boxplot per treatment
ax = axes[0][1]
data = [hsf[hsf['Treatment']==t][COL['alpha']].dropna().values for t in TREATMENTS]
bp = ax.boxplot(data, tick_labels=labels, patch_artist=True)
for patch, trt in zip(bp['boxes'], TREATMENTS):
    patch.set_facecolor(COLORS[trt])
    patch.set_alpha(0.6)
ax.set_title('HSF α 按处理分组')
ax.set_ylabel('α')
ax.set_ylim(0.1, 1.05)
ax.grid(True, alpha=0.3, axis='y')
ax.axhline(y=0.8, color='red', linestyle='--', alpha=0.3, label='初始值 (0.8)')
ax.legend(fontsize=7)

# 7c: Nyquist overlay C vs CS
ax = axes[1][0]
ax.set_aspect('equal')
for trt in ['C', 'CS']:
    sub = hsf[hsf['Treatment'] == trt]
    if len(sub) > 0:
        best = sub.loc[sub[COL['r2']].idxmax()]
        p = (float(best[COL['R_inf']]), float(best[COL['R_0ep']]),
             float(best[COL['tau_ep']]), float(best[COL['alpha_ep']]),
             float(best[COL['R_2']]), float(best[COL['tau']]), float(best[COL['alpha']]))
        Z = double_cole_z(F_SMOOTH, *p)
        ax.plot(Z.real, -Z.imag, '-', color=COLORS[trt], linewidth=1.5,
                label=f'{trt}（R^2={best[COL["r2"]]:.4f}）')
ax.set_xlabel("Z' (Ω)")
ax.set_ylabel("-Z'' (Ω)")
ax.set_title('HSF: 对照 vs 冷休克 — Nyquist')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# 7d: R_2 vs alpha for HSF
ax = axes[1][1]
for trt in TREATMENTS:
    tdf = hsf[hsf['Treatment'] == trt]
    ax.scatter(tdf[COL['R_2']], tdf[COL['alpha']],
               c=COLORS[trt], label=trt, alpha=0.7, s=20, edgecolors='none')
ax.set_xlabel('R_2 (Ω)')
ax.set_ylabel('α')
ax.set_title('HSF: R_2 vs α')
ax.legend(fontsize=7, markerscale=2)
ax.grid(True, alpha=0.3)
ax.axhline(y=0.8, color='red', linestyle='--', alpha=0.3)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '07_hsf_cs_anomaly.png'))
plt.close(fig)
print("  -> figures/07_hsf_cs_anomaly.png")


# ============================================================
# FIGURE 8: Summary Dashboard
# ============================================================
print("正在绘制 图8: 汇总仪表板...")
fig = plt.figure(figsize=(14, 10))
fig.suptitle('双Cole-Cole拟合结果汇总', fontsize=14, fontweight='bold')

# 8a: R_2 histogram by cell type
ax1 = fig.add_subplot(2, 3, 1)
for ct, color, alpha_v in zip(CELL_TYPES, ['#3498db', '#e74c3c', '#2ecc71'], [0.5, 0.5, 0.5]):
    vals = df[df['Cell Type'] == ct][COL['R_2']]
    ax1.hist(vals, bins=30, alpha=alpha_v, color=color, label=f'{ct}（n={len(vals)}）')
ax1.set_xlabel('R_2 (Ω)')
ax1.set_ylabel('计数')
ax1.set_title('R_2 分布')
ax1.legend(fontsize=7)

# 8b: alpha histogram by cell type
ax2 = fig.add_subplot(2, 3, 2)
for ct, color, alpha_v in zip(CELL_TYPES, ['#3498db', '#e74c3c', '#2ecc71'], [0.5, 0.5, 0.5]):
    vals = df[df['Cell Type'] == ct][COL['alpha']]
    ax2.hist(vals, bins=30, alpha=alpha_v, color=color, label=f'{ct}')
ax2.axvline(x=0.8, color='red', linestyle='--', alpha=0.3, label='初始值 (0.8)')
ax2.set_xlabel('α')
ax2.set_ylabel('计数')
ax2.set_title('α 分布')
ax2.legend(fontsize=7)

# 8c: R^2 histogram
ax3 = fig.add_subplot(2, 3, 3)
for ct, color, alpha_v in zip(CELL_TYPES, ['#3498db', '#e74c3c', '#2ecc71'], [0.5, 0.5, 0.5]):
    vals = df[df['Cell Type'] == ct][COL['r2']]
    ax3.hist(vals, bins=50, alpha=alpha_v, color=color, label=f'{ct}')
ax3.set_xlabel('R^2')
ax3.set_ylabel('计数')
ax3.set_title('R^2 分布')
ax3.set_xlim(0.97, 1.001)
ax3.legend(fontsize=7)

# 8d: fc_mem histogram
ax4 = fig.add_subplot(2, 3, 4)
for ct, color, alpha_v in zip(CELL_TYPES, ['#3498db', '#e74c3c', '#2ecc71'], [0.5, 0.5, 0.5]):
    sub = df[df['Cell Type'] == ct]
    fc = 1.0 / (2.0 * np.pi * sub[COL['tau']])
    ax4.hist(fc / 1e3, bins=30, alpha=alpha_v, color=color, label=f'{ct}')
ax4.set_xlabel('fc_mem (kHz)')
ax4.set_ylabel('计数')
ax4.set_title('膜特征频率')
ax4.legend(fontsize=7)

# 8e: alpha_ep histogram
ax5 = fig.add_subplot(2, 3, 5)
vals_ep = df[COL['alpha_ep']]
ax5.hist(vals_ep, bins=40, color='#7f8c8d', alpha=0.7)
ax5.set_xlabel('α_ep')
ax5.set_ylabel('计数')
ax5.set_title(f'α_ep（电极极化）分布（均值={vals_ep.mean():.3f}）')

# 8f: tau_ep vs tau
ax6 = fig.add_subplot(2, 3, 6)
for ct, color, alpha_v in zip(CELL_TYPES, ['#3498db', '#e74c3c', '#2ecc71'], [0.3, 0.3, 0.3]):
    sub = df[df['Cell Type'] == ct]
    ax6.scatter(sub[COL['tau_ep']], sub[COL['tau']],
                c=color, label=ct, alpha=alpha_v, s=8, edgecolors='none')
ax6.set_xscale('log')
ax6.set_yscale('log')
ax6.set_xlabel('τ_ep (s)')
ax6.set_ylabel('τ (s)')
ax6.set_title('τ_ep vs τ（EP vs 膜时间常数）')
ax6.legend(fontsize=7, markerscale=2)
ax6.grid(True, alpha=0.3)
ax6.plot([1e-6, 100], [1e-6, 100], 'k--', alpha=0.2, linewidth=0.5)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, '08_summary_dashboard.png'))
plt.close(fig)
print("  -> figures/08_summary_dashboard.png")


print(f"\n所有图片已保存至: {FIG_DIR}")
print(f"文件列表: {sorted(os.listdir(FIG_DIR))}")
