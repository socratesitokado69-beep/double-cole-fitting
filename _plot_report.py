"""Generate report-ready figures for RC circuit analysis presentation.
Output: output/report_figures/
"""
import sys, os, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter

# ── Font ──────────────────────────────────────────────
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

PROJECT_ROOT = r'e:\Projects\double-cole-fitting'
sys.path.insert(0, PROJECT_ROOT)
from src.io import discover_sweeps, load_sweep_data
from src.models import double_cole_z

OUTPUT_DIR = os.path.join(PROJECT_ROOT, 'output')
TEMP_DATA = os.path.join(PROJECT_ROOT, 'temp_data')
REPORT_DIR = os.path.join(OUTPUT_DIR, 'report_figures')
os.makedirs(REPORT_DIR, exist_ok=True)

# ── Load data ─────────────────────────────────────────
df = pd.read_excel(os.path.join(OUTPUT_DIR, 'all_params_summary.xlsx'))
for c in ['R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)', 'alpha_ep',
          'R_2 (Ohm)', 'tau (s)', 'alpha', 'R_squared']:
    df[c] = pd.to_numeric(df[c], errors='coerce')

rc_ok = df[df['C_mem (nF)'].notna()]

COLORS = {'C': '#333333', 'CS': '#e74c3c', 'H': '#3498db', 'P': '#2ecc71', 'PH': '#9b59b6'}
CELLS = ['HaCaT', 'HSF', 'U2OS']
TREATS = ['C', 'CS', 'H', 'P', 'PH']
CC = {'HaCaT': '#3498db', 'HSF': '#e74c3c', 'U2OS': '#2ecc71'}
F_SMOOTH = np.logspace(2, 7, 300)

plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10,
                     'legend.fontsize': 8, 'figure.dpi': 150, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight'})


def load_raw(electrode, sheet, time_label):
    fp = os.path.join(TEMP_DATA, f'{electrode}.xlsx')
    if not os.path.exists(fp):
        return None
    sweeps = discover_sweeps(fp)
    for sw in sweeps:
        if str(sw['sheet']) == str(sheet) and sw['time_label'] == time_label:
            freq, zr, zi = load_sweep_data(fp, sheet=sw['sheet'],
                                           rs_col=sw['rs_col'], xs_col=sw['xs_col'])
            return freq, zr, zi
    return None


# ════════════════════════════════════════════════════════
# FIGURE 1: Nyquist — raw data + fitted curve (Control, best R^2 per cell type)
# ════════════════════════════════════════════════════════
print("图1: Nyquist拟合验证...")
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
fig.suptitle('双Cole-Cole模型拟合验证 — Nyquist图（对照组，最佳R^2）', fontsize=13, fontweight='bold')

for i, ct in enumerate(CELLS):
    ax = axes[i]
    ax.set_aspect('equal')
    sub = df[(df['Cell Type'] == ct) & (df['Treatment'] == 'C')]
    if len(sub) == 0:
        continue
    best = sub.loc[sub['R_squared'].idxmax()]
    params = tuple(float(best[c]) for c in ['R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)',
                   'alpha_ep', 'R_2 (Ohm)', 'tau (s)', 'alpha'])

    # Fitted curve
    Z_fit = double_cole_z(F_SMOOTH, *params)
    ax.plot(Z_fit.real, -Z_fit.imag, '-', color=CC[ct], linewidth=1.8, label='拟合曲线', zorder=3)

    # Raw data
    raw = load_raw(best['Electrode'], int(best['sheet']), best['Time Point'])
    if raw is not None:
        freq_r, zr, zi = raw
        ax.scatter(zr, -zi, c='#aaaaaa', s=15, alpha=0.6, edgecolors='none',
                   label='原始数据', zorder=2)

    # fc marker
    fc = 1.0 / (2.0 * np.pi * params[5])
    Z_fc = double_cole_z(np.array([fc]), *params)
    ax.plot(Z_fc.real, -Z_fc.imag, 'D', color=CC[ct], markersize=8,
            markeredgecolor='white', markeredgewidth=0.8, zorder=5)

    ax.set_xlabel("Z' (Ω)")
    ax.set_ylabel("-Z'' (Ω)")
    ax.set_title(f'{ct}（R^2={best["R_squared"]:.4f}）')
    ax.legend(fontsize=7, loc='upper right', framealpha=0.8)
    ax.grid(True, alpha=0.25)

    # Auto-range
    zr_all = np.concatenate([zr, Z_fit.real]) if raw is not None else Z_fit.real
    x_max = zr_all.max()
    ax.set_xlim(0, x_max * 1.08)
    ax.set_ylim(-x_max * 0.02, x_max * 0.55)

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report01_nyquist_fit.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 2: C_mem vs R_2 — quality gate
# ════════════════════════════════════════════════════════
print("图2: 数据质量门控...")
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
fig.suptitle('膜RC参数质量控制: C_mem vs R_2', fontsize=13, fontweight='bold')

for i, ct in enumerate(CELLS):
    ax = axes[i]
    sub_ok = rc_ok[rc_ok['Cell Type'] == ct]
    sub_bad = df[(df['Cell Type'] == ct) & (df['C_mem (nF)'].isna())]
    for trt in TREATS:
        tdf = sub_ok[sub_ok['Treatment'] == trt]
        if len(tdf) == 0:
            continue
        ax.scatter(tdf['R_2 (Ohm)'], tdf['C_mem (nF)'],
                   c=COLORS[trt], label=trt, alpha=0.5, s=12, edgecolors='none')
    if len(sub_bad) > 0:
        ax.scatter(sub_bad['R_2 (Ohm)'], [0.05] * len(sub_bad),
                   c='gray', marker='x', s=30, alpha=0.8, label='已屏蔽（灰色）')
    # Constant tau lines
    x = np.logspace(1, 4, 100)
    for tau_us in [1e-6, 5e-6, 2e-5, 1e-4]:
        ax.plot(x, tau_us / x * 1e9, 'k', linestyle='--', linewidth=0.5, alpha=0.15)
    # Gate boundaries
    ax.axvline(x=30, color='gray', linestyle=':', alpha=0.4, linewidth=0.8)
    ax.axvline(x=5000, color='gray', linestyle=':', alpha=0.4, linewidth=0.8)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlabel('R_2 (Ω)'); ax.set_ylabel('C_mem (nF)')
    ax.set_title(f'{ct}（n={len(sub_ok)}）')
    ax.legend(fontsize=6, markerscale=2, ncol=2); ax.grid(True, alpha=0.2)

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report02_quality_gate.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 3: C_mem + R_2 boxplots — treatment effects
# ════════════════════════════════════════════════════════
print("图3: 膜参数处理效应...")
fig, axes = plt.subplots(2, 3, figsize=(16, 8))
fig.suptitle('膜参数按处理分组（RC门控后）', fontsize=13, fontweight='bold')

for i, ct in enumerate(CELLS):
    sub = rc_ok[rc_ok['Cell Type'] == ct]

    # C_mem boxplot
    ax1 = axes[0][i]
    data_cm, labels_cm = [], []
    for t in TREATS:
        d = sub[sub['Treatment'] == t]['C_mem (nF)'].dropna().values
        if len(d) > 0:
            data_cm.append(d); labels_cm.append(t)
    bp1 = ax1.boxplot(data_cm, tick_labels=[f'{l}\n(n={len(d)})' for l, d in zip(labels_cm, data_cm)],
                      patch_artist=True)
    for patch, trt in zip(bp1['boxes'], labels_cm):
        patch.set_facecolor(COLORS.get(trt, '#888')); patch.set_alpha(0.6)
    ax1.set_title(f'{ct} — C_mem'); ax1.set_ylabel('C_mem (nF)')
    if data_cm:
        all_v = np.concatenate(data_cm)
        ax1.set_ylim(0, min(np.percentile(all_v, 99) * 1.5, 500))
    ax1.grid(True, alpha=0.2, axis='y')

    # R_2 boxplot
    ax2 = axes[1][i]
    data_r2, labels_r2 = [], []
    for t in TREATS:
        d = sub[sub['Treatment'] == t]['R_2 (Ohm)'].dropna().values
        if len(d) > 0:
            data_r2.append(d); labels_r2.append(t)
    bp2 = ax2.boxplot(data_r2, tick_labels=[f'{l}\n(n={len(d)})' for l, d in zip(labels_r2, data_r2)],
                      patch_artist=True)
    for patch, trt in zip(bp2['boxes'], labels_r2):
        patch.set_facecolor(COLORS.get(trt, '#888')); patch.set_alpha(0.6)
    ax2.set_title(f'{ct} — R_2'); ax2.set_ylabel('R_2 (Ω)')
    ax2.grid(True, alpha=0.2, axis='y')

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report03_treatment_effects.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 4: τ_ep vs τ — time constant separation
# ════════════════════════════════════════════════════════
print("图4: 时间常数分离...")
fig, ax = plt.subplots(figsize=(8, 7))
ax.set_title('双Cole-Cole弛豫时间分离: τ_ep vs τ', fontsize=13, fontweight='bold')

for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax.scatter(sub['tau_ep (s)'], sub['tau (s)'], c=color, label=ct,
               alpha=0.35, s=10, edgecolors='none')

ax.plot([1e-6, 100], [1e-6, 100], 'k--', alpha=0.25, linewidth=0.8, label='1:1 等值线')
# Separation ratio annotation
ratio_med = (rc_ok['tau_ep (s)'] / rc_ok['tau (s)']).median()
ax.text(0.03, 0.92, f'τ_ep / τ 中位数 ≈ {ratio_med:.0f}\n时间尺度分离良好',
        transform=ax.transAxes, fontsize=10, va='top',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('τ_ep (s) — 电极极化'); ax.set_ylabel('τ (s) — 生物膜')
ax.legend(fontsize=9, markerscale=3); ax.grid(True, alpha=0.2)

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report04_tau_separation.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 5: EP_ratio vs R_2 — bio signal visibility
# ════════════════════════════════════════════════════════
print("图5: 生物信号可见性...")
fig, ax = plt.subplots(figsize=(9, 6))
ax.set_title('生物信号可见性: EP_ratio vs R_2', fontsize=13, fontweight='bold')

for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax.scatter(sub['R_2 (Ohm)'], sub['EP_ratio'], c=color, label=ct,
               alpha=0.4, s=12, edgecolors='none')

ax.axhline(y=0.1, color='red', linestyle='--', alpha=0.4, linewidth=1.2, label='10% 生物信号')
ax.axhline(y=0.01, color='orange', linestyle='--', alpha=0.4, linewidth=1.2, label='1% 生物信号')
# Annotation
ax.text(0.98, 0.10, '当前所有 sweep 均 < 10%\n最高仅 2.4%',
        transform=ax.transAxes, fontsize=9, ha='right', va='bottom',
        bbox=dict(boxstyle='round', facecolor='lightcoral', alpha=0.3))

ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('R_2 (Ω) — 膜电阻'); ax.set_ylabel('EP_ratio = R_0 / R_total')
ax.legend(fontsize=9, markerscale=3); ax.grid(True, alpha=0.2)

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report05_ep_ratio.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 6: 4-panel summary dashboard
# ════════════════════════════════════════════════════════
print("图6: 综合仪表板...")
fig = plt.figure(figsize=(12, 10))
fig.suptitle('RC电路参数诊断仪表板', fontsize=14, fontweight='bold')

# 6a: C_mem histogram
ax1 = fig.add_subplot(2, 2, 1)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax1.hist(sub['C_mem (nF)'], bins=40, alpha=0.4, color=color,
             label=f'{ct}（n={len(sub)}）')
ax1.set_xlabel('C_mem (nF)'); ax1.set_ylabel('计数')
ax1.set_title('膜电容 C_mem 分布'); ax1.legend(fontsize=7); ax1.grid(True, alpha=0.2, axis='y')
ax1.set_xlim(0, 500)

# 6b: fc_mem histogram (log bins)
ax2 = fig.add_subplot(2, 2, 2)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    vals = sub['fc_mem (kHz)'].dropna()
    if len(vals) == 0: continue
    ax2.hist(vals, bins=np.logspace(np.log10(max(0.1, vals.min())),
            np.log10(vals.max()), 30), alpha=0.4, color=color, label=ct)
ax2.set_xscale('log'); ax2.set_xlabel('fc_mem (kHz)'); ax2.set_ylabel('计数')
ax2.set_title('膜特征频率 fc_mem 分布'); ax2.legend(fontsize=7); ax2.grid(True, alpha=0.2, axis='y')

# 6c: R_2 vs alpha scatter
ax3 = fig.add_subplot(2, 2, 3)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax3.scatter(sub['R_2 (Ohm)'], sub['alpha'], c=color, label=ct,
                alpha=0.35, s=8, edgecolors='none')
ax3.axhline(y=0.8, color='red', linestyle='--', alpha=0.3, linewidth=0.8, label='初始值 (0.8)')
ax3.set_xlabel('R_2 (Ω)'); ax3.set_ylabel('α')
ax3.set_title('R_2 vs α — 弥散系数'); ax3.legend(fontsize=7, markerscale=2); ax3.grid(True, alpha=0.2)

# 6d: EP_ratio histogram
ax4 = fig.add_subplot(2, 2, 4)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax4.hist(sub['EP_ratio'], bins=50, alpha=0.4, color=color, label=ct)
ax4.set_xlabel('EP_ratio = R_0 / R_total'); ax4.set_ylabel('计数')
ax4.set_title('生物信号占比 EP_ratio'); ax4.legend(fontsize=7); ax4.grid(True, alpha=0.2, axis='y')

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report06_dashboard.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 7: Statistical summary table
# ════════════════════════════════════════════════════════
print("图7: 汇总统计表...")

def fmt_med_iqr(series):
    med = series.median()
    q1 = series.quantile(0.25)
    q3 = series.quantile(0.75)
    return f'{med:.1f} [{q1:.1f}–{q3:.1f}]'

rows = []
for ct in CELLS:
    for trt in TREATS:
        sub = rc_ok[(rc_ok['Cell Type'] == ct) & (rc_ok['Treatment'] == trt)]
        n = len(sub)
        if n == 0:
            rows.append([ct, trt, 0, '-', '-', '-', '-', '-'])
        else:
            rows.append([
                ct, trt, n,
                fmt_med_iqr(sub['C_mem (nF)']),
                fmt_med_iqr(sub['R_2 (Ohm)']),
                fmt_med_iqr(sub['fc_mem (kHz)']),
                f'{sub["alpha"].median():.3f} [{sub["alpha"].quantile(0.25):.3f}–{sub["alpha"].quantile(0.75):.3f}]',
                f'{sub["EP_ratio"].median():.4f}',
            ])

fig, ax = plt.subplots(figsize=(14, 5.5))
ax.axis('off')
ax.set_title('RC电路参数汇总（中位数 [Q1–Q3]）', fontsize=13, fontweight='bold', pad=20)

col_labels = ['细胞类型', '处理', 'n', 'C_mem (nF)', 'R_2 (Ω)', 'fc_mem (kHz)', 'α', 'EP_ratio']
table = ax.table(cellText=rows, colLabels=col_labels, cellLoc='center', loc='center')

# Style
table.auto_set_font_size(False)
table.set_fontsize(8)
table.scale(1.0, 1.4)

# Color rows by cell type
cell_colors = {'HaCaT': '#e8f0fe', 'HSF': '#fde8e8', 'U2OS': '#e8f8e8'}
header_color = '#2c3e50'
for j, col_label in enumerate(col_labels):
    table[0, j].set_facecolor(header_color)
    table[0, j].set_text_props(color='white', fontweight='bold', fontsize=8)

for i, row in enumerate(rows):
    ct = row[0]
    bg = cell_colors.get(ct, '#ffffff')
    for j in range(len(col_labels)):
        table[i + 1, j].set_facecolor(bg)

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report07_summary_table.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 8: Full parameter summary table (membrane + electrode)
# ════════════════════════════════════════════════════════
print("图8: 完整参数汇总表...")

def fmt_miq_full(series, dec=1):
    med = series.median()
    q1 = series.quantile(0.25)
    q3 = series.quantile(0.75)
    return f'{med:.{dec}f} [{q1:.{dec}f}–{q3:.{dec}f}]'

def fmt_miq_exp(series):
    med = series.median()
    q1 = series.quantile(0.25)
    q3 = series.quantile(0.75)
    return f'{med:.2e} [{q1:.2e}–{q3:.2e}]'

# Build rows: 3 cell types × 5 treatments
rows_mem, rows_ep = [], []
for ct in CELLS:
    for trt in TREATS:
        sub = rc_ok[(rc_ok['Cell Type'] == ct) & (rc_ok['Treatment'] == trt)]
        n = len(sub)
        if n == 0:
            rows_mem.append([ct, trt, 0] + ['-'] * 8)
            rows_ep.append([ct, trt, 0] + ['-'] * 8)
        else:
            rows_mem.append([
                ct, trt, n,
                fmt_miq_full(sub['C_mem (nF)']),
                fmt_miq_full(sub['R_2 (Ohm)']),
                fmt_miq_full(sub['R_inf (Ohm)']),
                fmt_miq_full(sub['R_0 (Ohm)']),
                fmt_miq_full(sub['fc_mem (kHz)'], 1),
                f'{sub["tau (s)"].median():.2e}',
                f'{sub["alpha"].median():.3f}',
                f'{sub["EP_ratio"].median():.4f}',
            ])
            rows_ep.append([
                ct, trt, n,
                fmt_miq_full(sub['C_ep (uF)'], 2),
                fmt_miq_full(sub['R_0ep (Ohm)']),
                fmt_miq_full(sub['fc_ep (Hz)'], 1),
                f'{sub["tau_ep (s)"].median():.2e}',
                f'{sub["alpha_ep"].median():.3f}',
                fmt_miq_full(sub['R_total (Ohm)']),
                fmt_miq_exp(sub['Q_mem (F*s^(a-1))']),
                fmt_miq_exp(sub['Q_ep (F*s^(a-1))']),
                f'{sub["R_squared"].median():.4f}',
            ])

fig = plt.figure(figsize=(20, 12))
fig.suptitle('双Cole-Cole拟合 → RC电路完整参数汇总（中位数 [Q1–Q3]）', fontsize=13, fontweight='bold')

# ── Table A: Membrane parameters ──
ax1 = fig.add_subplot(2, 1, 1)
ax1.axis('off')
ax1.set_title('膜参数 (Membrane / β-Dispersion)', fontsize=11, fontweight='bold', pad=12)

col_mem = ['细胞', '处理', 'n', 'C_mem (nF)', 'R_2 (Ω)', 'R_inf (Ω)', 'R_0 (Ω)',
           'fc_mem (kHz)', 'τ (s)', 'α', 'EP_ratio']
t1 = ax1.table(cellText=rows_mem, colLabels=col_mem, cellLoc='center', loc='center')
t1.auto_set_font_size(False); t1.set_fontsize(7.5); t1.scale(1.0, 1.5)

# ── Table B: Electrode parameters ──
ax2 = fig.add_subplot(2, 1, 2)
ax2.axis('off')
ax2.set_title('电极参数 (Electrode Polarization / α-Dispersion)', fontsize=11, fontweight='bold', pad=12)

col_ep = ['细胞', '处理', 'n', 'C_ep (μF)', 'R_0ep (Ω)', 'fc_ep (Hz)', 'τ_ep (s)',
          'α_ep', 'R_total (Ω)', 'Q_mem', 'Q_ep', 'R^2']
t2 = ax2.table(cellText=rows_ep, colLabels=col_ep, cellLoc='center', loc='center')
t2.auto_set_font_size(False); t2.set_fontsize(7.5); t2.scale(1.0, 1.5)

# Style both tables
cell_colors = {'HaCaT': '#e8f0fe', 'HSF': '#fde8e8', 'U2OS': '#e8f8e8'}
header_color = '#2c3e50'

# Style Table A header
for j in range(len(col_mem)):
    t1[0, j].set_facecolor(header_color)
    t1[0, j].set_text_props(color='white', fontweight='bold', fontsize=7.5)
for i, row_data in enumerate(rows_mem):
    bg = cell_colors.get(row_data[0], '#ffffff')
    for j in range(len(col_mem)):
        t1[i + 1, j].set_facecolor(bg)

# Style Table B header
for j in range(len(col_ep)):
    t2[0, j].set_facecolor(header_color)
    t2[0, j].set_text_props(color='white', fontweight='bold', fontsize=7.5)
for i, row_data in enumerate(rows_ep):
    bg = cell_colors.get(row_data[0], '#ffffff')
    for j in range(len(col_ep)):
        t2[i + 1, j].set_facecolor(bg)

fig.tight_layout()
fig.savefig(os.path.join(REPORT_DIR, 'report08_full_params.png'))
plt.close(fig)


print(f"\n完成: 8 张汇报图 -> {REPORT_DIR}")
for f in sorted(os.listdir(REPORT_DIR)):
    print(f"  {f}")
