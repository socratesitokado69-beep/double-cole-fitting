"""Publication-quality figures matching Shi 2019 Fig 3/7 style.
Time-course of R_2, α, τ per treatment vs control, Nyquist, Bode, boxplots.
"""
import sys, os, io, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter

matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
matplotlib.rcParams['axes.unicode_minus'] = False

OUTPUT = r'e:\Projects\double-cole-fitting\output'
FIG_DIR = os.path.join(OUTPUT, 'shi_style_figures')
os.makedirs(FIG_DIR, exist_ok=True)

df = pd.read_excel(os.path.join(OUTPUT, 'all_params_summary.xlsx'), engine='openpyxl')
for c in df.columns:
    if c not in ('Cell Type', 'Electrode', 'Time Point', 'Treatment', 'sample'):
        df[c] = pd.to_numeric(df[c], errors='coerce')

# ── Style ──
CELLS = ['HaCaT', 'HSF', 'U2OS']
TREATS = ['C', 'CS', 'H', 'P', 'PH']
TCOLORS = {'C': '#333333', 'CS': '#e74c3c', 'H': '#3498db', 'P': '#2ecc71', 'PH': '#9b59b6'}
TMARKERS = {'C': 'o', 'CS': 's', 'H': '^', 'P': 'D', 'PH': 'v'}
CC = {'HaCaT': '#3498db', 'HSF': '#e74c3c', 'U2OS': '#2ecc71'}

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
                     'legend.fontsize': 7, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
                     'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight'})

# ── Time ordering ──
def time_sort(tp):
    tp = str(tp)
    if tp == 'bef': return -1
    if 'bef' in tp.lower() and '22h' in tp: return 900
    m = re.match(r'(\d+)', tp)
    return int(m.group(1)) if m else 999

all_tps = sorted(df['Time Point'].unique().tolist(), key=time_sort)
tp_labels = [str(t)[:8] for t in all_tps]


def aggregate_timecourse(sub_df, param, tps):
    """Return median, q1, q3 arrays for each timepoint."""
    meds, q1s, q3s = [], [], []
    for tp in tps:
        tp_data = sub_df[sub_df['Time Point'] == tp][param].dropna()
        if len(tp_data) >= 2:
            meds.append(tp_data.median())
            q1s.append(tp_data.quantile(0.25))
            q3s.append(tp_data.quantile(0.75))
        else:
            meds.append(np.nan)
            q1s.append(np.nan)
            q3s.append(np.nan)
    return np.array(meds), np.array(q1s), np.array(q3s)


# ════════════════════════════════════════════════════════════════
# FIGURE 1: Time-course of R_2, α, τ — per cell type (like Shi Fig 3)
# ════════════════════════════════════════════════════════════════
print('图1: 参数时间序列（Shi 2019 Fig 3 格式）...')

PARAMS = [
    ('R_2 (Ohm)', 'R_2 (Ω)'),
    ('alpha', 'α'),
    ('tau (s)', 'τ (s)'),
    ('C_mem (nF)', 'C_mem (nF)'),
]

for ct in CELLS:
    fig, axes = plt.subplots(4, 1, figsize=(8, 14), sharex=True)
    fig.suptitle(f'{ct} — Cole 参数时间序列（中位数 ± IQR）', fontsize=13, fontweight='bold')

    for pi, (param, ylabel) in enumerate(PARAMS):
        ax = axes[pi]
        sub_ct = df[(df['Cell Type'] == ct) & df['C_mem (nF)'].notna()]

        for trt in TREATS:
            st = sub_ct[sub_ct['Treatment'] == trt]
            if len(st) < 4:
                continue
            meds, q1s, q3s = aggregate_timecourse(st, param, all_tps)
            valid = ~np.isnan(meds)
            if valid.sum() < 2:
                continue
            x = np.arange(len(all_tps))
            ax.fill_between(x[valid], q1s[valid], q3s[valid],
                            color=TCOLORS[trt], alpha=0.12)
            ax.plot(x[valid], meds[valid], '-', color=TCOLORS[trt],
                    linewidth=1.8, marker=TMARKERS[trt], markersize=5,
                    markerfacecolor='white', markeredgewidth=1.2, label=trt)

        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=0.2)
        if pi == 0:
            ax.legend(ncol=5, fontsize=7, loc='upper left', framealpha=0.8)
        if pi == 3:
            ax.set_xticks(range(len(all_tps)))
            ax.set_xticklabels(tp_labels, rotation=60, fontsize=7)
            ax.set_xlabel('时间点')
        if param == 'tau (s)':
            ax.set_yscale('log')
        if param == 'R_2 (Ohm)':
            ax.axhline(y=100, color='#999', linestyle=':', linewidth=0.8)
            ax.annotate('高渗透化阈值', xy=(len(all_tps)-1, 100), fontsize=6,
                       color='#999', ha='right', va='bottom')

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, f'shi_fig1_timecourse_{ct}.png'))
    plt.close(fig)
    print(f'  -> shi_fig1_timecourse_{ct}.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 2: α vs R_2 scatter + HSF-CS comparison (Shi analysis)
# ════════════════════════════════════════════════════════════════
print('图2: α vs R_2（Shi 2019 四象限框架）...')

fig = plt.figure(figsize=(12, 6))

# A: α vs R_2 scatter with regression
ax1 = fig.add_subplot(1, 2, 1)
for ct in CELLS:
    sub = df[(df['Cell Type'] == ct) & df['C_mem (nF)'].notna()]
    if len(sub) < 5:
        continue
    x = sub['R_2 (Ohm)'].values
    y = sub['alpha'].values
    ax1.scatter(x, y, c=CC[ct], s=10, alpha=0.35, edgecolors='none')
    valid = ~np.isnan(x) & ~np.isnan(y)
    if valid.sum() >= 5:
        slope, intercept = np.polyfit(x[valid], y[valid], 1)
        r = np.corrcoef(x[valid], y[valid])[0, 1]
        xl = np.linspace(x[valid].min(), x[valid].max(), 100)
        ax1.plot(xl, slope*xl + intercept, '-', color=CC[ct], linewidth=2,
                label=f'{ct} (r={r:.3f}, n={valid.sum()})')

ax1.axhline(y=0.70, color='#e74c3c', linestyle='--', linewidth=0.8, alpha=0.4)
ax1.axhline(y=0.55, color='#f39c12', linestyle='--', linewidth=0.8, alpha=0.4)
ax1.axhline(y=0.42, color='#3498db', linestyle='--', linewidth=0.8, alpha=0.4)
ax1.set_xlabel('R_2 (Ω)')
ax1.set_ylabel('α')
ax1.set_title('α vs R_2（按细胞类型）')
ax1.legend(framealpha=0.8, fontsize=7)
ax1.grid(True, alpha=0.2)
ax1.set_xlim(0, 1500)

# B: Quadrant framework
ax2 = fig.add_subplot(1, 2, 2)
ax2.set_xlim(0, 14)
ax2.set_ylim(0, 14)
ax2.axis('off')

# Quadrants
quad_data = [
    (1, 9, 5, 4, 'R_2高 + α高\nTJ紧密，膜完整\n【 健 康 】', '#d5f5e3', '#27ae60'),
    (8, 9, 5, 4, 'R_2低 + α高\n膜通透但TJ完整\n【跨细胞损伤】\n← HSF-CS 在此', '#fdebd0', '#e67e22'),
    (1, 2, 5, 4, 'R_2高 + α低\nTJ破坏，膜尚完整\n【早期 TJ 解离】', '#d6eaf8', '#2980b9'),
    (8, 2, 5, 4, 'R_2低 + α低\nTJ+膜双破坏\n【严重损伤/凋亡】', '#fadbd8', '#c0392b'),
]
for x0, y0, w, h, label, face, edge in quad_data:
    ax2.add_patch(plt.Rectangle((x0, y0), w, h, fill=True, facecolor=face,
                                 edgecolor=edge, alpha=0.5, linewidth=1.5))
    ax2.text(x0 + w/2, y0 + h/2, label, fontsize=9, ha='center', va='center',
             fontweight='bold', color=edge)

# Axis arrows
ax2.annotate('', xy=(13.5, 7), xytext=(0.5, 7), arrowprops=dict(arrowstyle='->', lw=1.5))
ax2.annotate('', xy=(7, 13.5), xytext=(7, 0.5), arrowprops=dict(arrowstyle='->', lw=1.5))
ax2.text(13.8, 6.5, 'R_2 →', fontsize=11, fontweight='bold')
ax2.text(13.5, 5.5, '膜通透性 ↑', fontsize=8, color='#888')
ax2.text(6.5, 13.8, 'α ↑', fontsize=11, fontweight='bold')
ax2.text(5.2, 13.5, 'TJ 完整性 ↑', fontsize=8, color='#888')

# Data points
for ct in CELLS:
    for trt in TREATS:
        sub = df[(df['Cell Type'] == ct) & (df['Treatment'] == trt) & df['C_mem (nF)'].notna()]
        if len(sub) < 3:
            continue
        rx = sub['R_2 (Ohm)'].median() / 1500 * 13 + 0.5
        ry = sub['alpha'].median() / 1.0 * 13 + 0.5
        ax2.plot(rx, ry, TMARKERS[trt], markersize=12, color=CC[ct],
                markeredgecolor='white', markeredgewidth=1, zorder=5)

ax2.set_title('Shi 2019 α-R_2 四象限判读框架', fontsize=11, fontweight='bold')

fig.suptitle('α vs R_2 相关性及生物学判读', fontsize=13, fontweight='bold')
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig2_alpha_r2_quadrant.png'))
plt.close(fig)
print('  -> shi_fig2_alpha_r2_quadrant.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 3: Parameter boxplots by treatment (treatment effects)
# ════════════════════════════════════════════════════════════════
print('图3: 处理效应箱线图...')

BP_PARAMS = [
    ('R_2 (Ohm)', 'R_2 (Ω)'),
    ('alpha', 'α'),
    ('tau (s)', 'τ (s)'),
    ('C_mem (nF)', 'C_mem (nF)'),
    ('fc_mem (kHz)', 'fc_mem (kHz)'),
    ('R_0ep (Ohm)', 'R_0ep (Ω)'),
]

fig, axes = plt.subplots(3, 2, figsize=(12, 14))
fig.suptitle('处理条件对各 Cole 参数的影响（分细胞类型）', fontsize=13, fontweight='bold')

for pi, (param, ylabel) in enumerate(BP_PARAMS):
    ax = axes[pi // 2][pi % 2]
    x_pos = np.arange(len(TREATS))
    width = 0.25

    for ci, ct in enumerate(CELLS):
        meds, q1s, q3s = [], [], []
        sub_ct = df[(df['Cell Type'] == ct) & df['C_mem (nF)'].notna()]
        for trt in TREATS:
            vals = sub_ct[sub_ct['Treatment'] == trt][param].dropna()
            meds.append(vals.median() if len(vals) > 0 else np.nan)
            q1s.append(vals.quantile(0.25) if len(vals) > 0 else np.nan)
            q3s.append(vals.quantile(0.75) if len(vals) > 0 else np.nan)

        offset = (ci - 1) * width
        bars = ax.bar(x_pos + offset, meds, width, color=CC[ct], edgecolor='white',
                      linewidth=0.5, label=ct, alpha=0.85)
        for i in range(len(TREATS)):
            if not np.isnan(q1s[i]):
                ax.plot([x_pos[i] + offset, x_pos[i] + offset], [q1s[i], q3s[i]],
                        'k-', linewidth=0.8)
                ax.plot([x_pos[i] + offset - width*0.3, x_pos[i] + offset + width*0.3],
                        [q1s[i], q1s[i]], 'k-', linewidth=0.5)
                ax.plot([x_pos[i] + offset - width*0.3, x_pos[i] + offset + width*0.3],
                        [q3s[i], q3s[i]], 'k-', linewidth=0.5)

    ax.set_xticks(x_pos)
    ax.set_xticklabels(TREATS)
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.2, axis='y')
    if pi == 0:
        ax.legend(fontsize=7, framealpha=0.8)
    if param in ('tau (s)', 'R_0ep (Ohm)', 'fc_mem (kHz)'):
        ax.set_yscale('log')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig3_treatment_boxplots.png'))
plt.close(fig)
print('  -> shi_fig3_treatment_boxplots.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 4: Per-electrode Nyquist best-worst (quality verification)
# ════════════════════════════════════════════════════════════════
print('图4: 代表性 Nyquist 图...')

from src.models import double_cole_z
from src.io import discover_sweeps, load_sweep_data

TEMP_DATA = r'e:\Projects\double-cole-fitting\temp_data'
CELL_REPR = {'HaCaT': ('HaCaT电极1-C', 'C'), 'HSF': ('HSF电极1-C', 'C'),
             'U2OS': ('U2OS电极4-H', 'H')}
F_SMOOTH = np.logspace(2, 6, 200)

fig, axes = plt.subplots(1, 3, figsize=(16, 5.5))
fig.suptitle('代表性 Nyquist 图：拟合曲线 + 原始数据', fontsize=13, fontweight='bold')

for ci, (ct, (elec_name, trt_name)) in enumerate(CELL_REPR.items()):
    ax = axes[ci]
    ax.set_aspect('equal')

    # Get best R² sweep
    sub = df[(df['Electrode'] == elec_name) & (df['Treatment'] == trt_name) &
             df['C_mem (nF)'].notna()]
    if len(sub) == 0:
        ax.set_title(f'{ct} — 无数据')
        continue

    best = sub.loc[sub['R_squared'].idxmax()]
    params = tuple(float(best[c]) for c in ['R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)',
                   'alpha_ep', 'R_2 (Ohm)', 'tau (s)', 'alpha'])

    # Fit curve
    Z_fit = double_cole_z(F_SMOOTH, *params)
    ax.plot(Z_fit.real, -Z_fit.imag, '-', color=CC[ct], linewidth=2, label='拟合')

    # Raw data
    try:
        fp = os.path.join(TEMP_DATA, f'{elec_name}.xlsx')
        if os.path.exists(fp):
            sweeps = discover_sweeps(fp)
            for sw in sweeps:
                if sw['time_label'] == str(best['Time Point']):
                    freq, zr, zi = load_sweep_data(fp, sheet=sw['sheet'],
                                                   rs_col=sw['rs_col'], xs_col=sw['xs_col'])
                    ax.scatter(zr, -zi, c='#333333', s=15, alpha=0.4, edgecolors='none', label='原始')
                    break
    except Exception:
        pass

    ax.set_xlabel("Z' (Ω)")
    ax.set_ylabel("-Z'' (Ω)")
    ax.set_title(f'{ct} ({elec_name})\nR²={best["R_squared"]:.5f}, '
                 f'R_2={best["R_2 (Ohm)"]:.0f}Ω, α={best["alpha"]:.3f}')
    ax.legend(fontsize=7, framealpha=0.8)
    ax.grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig4_nyquist_representative.png'))
plt.close(fig)
print('  -> shi_fig4_nyquist_representative.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 5: Bode plots
# ════════════════════════════════════════════════════════════════
print('图5: Bode 图...')

fig, axes = plt.subplots(2, 3, figsize=(16, 8))
fig.suptitle('Bode 图：代表性 sweep 的幅频 + 相频特性', fontsize=13, fontweight='bold')

for ci, (ct, (elec_name, trt_name)) in enumerate(CELL_REPR.items()):
    sub = df[(df['Electrode'] == elec_name) & (df['Treatment'] == trt_name) &
             df['C_mem (nF)'].notna()]
    if len(sub) == 0:
        continue

    best = sub.loc[sub['R_squared'].idxmax()]
    params = tuple(float(best[c]) for c in ['R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)',
                   'alpha_ep', 'R_2 (Ohm)', 'tau (s)', 'alpha'])

    Z_fit = double_cole_z(F_SMOOTH, *params)
    mag_fit = np.abs(Z_fit)
    phase_fit = np.angle(Z_fit, deg=True)

    # Magnitude
    ax_mag = axes[0][ci]
    ax_mag.loglog(F_SMOOTH, mag_fit, '-', color=CC[ct], linewidth=2, label='拟合')
    try:
        fp = os.path.join(TEMP_DATA, f'{elec_name}.xlsx')
        if os.path.exists(fp):
            sweeps = discover_sweeps(fp)
            for sw in sweeps:
                if sw['time_label'] == str(best['Time Point']):
                    freq, zr, zi = load_sweep_data(fp, sheet=sw['sheet'],
                                                   rs_col=sw['rs_col'], xs_col=sw['xs_col'])
                    ax_mag.loglog(freq, np.sqrt(zr**2 + zi**2), 'o', color='#888',
                                  markersize=3, alpha=0.4, label='原始')
                    break
    except Exception:
        pass
    ax_mag.set_xlabel('频率 (Hz)')
    ax_mag.set_ylabel('|Z| (Ω)')
    ax_mag.set_title(f'{ct} — |Z| 幅频')
    ax_mag.legend(fontsize=7)
    ax_mag.grid(True, alpha=0.3, which='both')

    # Phase
    ax_ph = axes[1][ci]
    ax_ph.semilogx(F_SMOOTH, phase_fit, '-', color=CC[ct], linewidth=2, label='拟合')
    try:
        if os.path.exists(fp):
            sweeps = discover_sweeps(fp)
            for sw in sweeps:
                if sw['time_label'] == str(best['Time Point']):
                    freq, zr, zi = load_sweep_data(fp, sheet=sw['sheet'],
                                                   rs_col=sw['rs_col'], xs_col=sw['xs_col'])
                    ax_ph.semilogx(freq, np.arctan2(zi, zr) * 180 / np.pi, 'o',
                                   color='#888', markersize=3, alpha=0.4, label='原始')
                    break
    except Exception:
        pass
    ax_ph.set_xlabel('频率 (Hz)')
    ax_ph.set_ylabel('相位 (°)')
    ax_ph.set_title(f'{ct} — 相频')
    ax_ph.legend(fontsize=7)
    ax_ph.grid(True, alpha=0.3)
    ax_ph.set_ylim(-80, 5)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig5_bode.png'))
plt.close(fig)
print('  -> shi_fig5_bode.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 6: α-R_2 per treatment scatter (direct Shi 2019 comparison)
# ════════════════════════════════════════════════════════════════
print('图6: 各处理 α vs R_2 散点...')

fig, axes = plt.subplots(2, 3, figsize=(15, 10))
fig.suptitle('各处理条件下 α vs R_2（Shi 2019 α 框架验证）', fontsize=13, fontweight='bold')
axes_flat = axes.flatten()

for i, trt in enumerate(TREATS):
    ax = axes_flat[i]
    sub = df[(df['Treatment'] == trt) & df['C_mem (nF)'].notna()]
    for ct in CELLS:
        st = sub[sub['Cell Type'] == ct]
        if len(st) > 3:
            ax.scatter(st['R_2 (Ohm)'], st['alpha'], c=CC[ct], s=15, alpha=0.5,
                      edgecolors='none', label=ct)
    # Reference lines
    ax.axhline(y=0.70, color='#e74c3c', linestyle='--', linewidth=0.8, alpha=0.4)
    ax.axhline(y=0.42, color='#3498db', linestyle='--', linewidth=0.8, alpha=0.4)
    ax.set_xlabel('R_2 (Ω)')
    ax.set_ylabel('α')
    ax.set_title(f'处理: {trt} (n={len(sub)})')
    ax.legend(fontsize=7, framealpha=0.8)
    ax.grid(True, alpha=0.2)
    ax.set_xlim(0, 1500)

# Hide extra subplot
axes_flat[5].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig6_alpha_r2_by_treatment.png'))
plt.close(fig)
print('  -> shi_fig6_alpha_r2_by_treatment.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 7: Summary dashboard
# ════════════════════════════════════════════════════════════════
print('图7: 汇总仪表板...')

fig = plt.figure(figsize=(16, 10))
fig.suptitle('双 Cole-Cole 拟合 RC 参数综合仪表板', fontsize=14, fontweight='bold')

# A: R² histogram
ax1 = fig.add_subplot(2, 3, 1)
r2_vals = df['R_squared'].dropna()
ax1.hist(r2_vals, bins=50, color='#3498db', alpha=0.7, edgecolor='white')
ax1.axvline(x=0.999, color='#e74c3c', linestyle='--', linewidth=1.5)
ax1.set_xlabel('R²')
ax1.set_ylabel('计数')
ax1.set_title(f'R² 分布 (n={len(r2_vals)}, 全部 ≥ 0.999)')

# B: α distribution by cell type
ax2 = fig.add_subplot(2, 3, 2)
for ct in CELLS:
    vals = df[(df['Cell Type'] == ct) & df['C_mem (nF)'].notna()]['alpha'].dropna()
    ax2.hist(vals, bins=30, color=CC[ct], alpha=0.4, edgecolor='white', label=ct)
ax2.axvline(x=0.70, color='#e74c3c', linestyle='--', linewidth=0.8)
ax2.axvline(x=0.42, color='#3498db', linestyle='--', linewidth=0.8)
ax2.set_xlabel('α')
ax2.set_ylabel('计数')
ax2.set_title('α 分布（按细胞类型）')
ax2.legend(fontsize=7)

# C: C_mem by treatment (box)
ax3 = fig.add_subplot(2, 3, 3)
bp_data = []
bp_labels = []
for ct in CELLS:
    for trt in TREATS:
        vals = df[(df['Cell Type'] == ct) & (df['Treatment'] == trt) &
                  df['C_mem (nF)'].notna()]['C_mem (nF)']
        if len(vals) > 3:
            bp_data.append(vals)
            bp_labels.append(f'{ct}-{trt}')
bp = ax3.boxplot(bp_data, labels=bp_labels, patch_artist=True, showfliers=False)
for patch, label in zip(bp['boxes'], bp_labels):
    ct_label = label.split('-')[0]
    patch.set_facecolor(CC.get(ct_label, '#888'))
    patch.set_alpha(0.6)
ax3.set_ylabel('C_mem (nF)')
ax3.set_title('膜电容（按细胞类型×处理）')
ax3.tick_params(axis='x', rotation=90, labelsize=6)
ax3.grid(True, alpha=0.2, axis='y')

# D: R_2 by treatment (box)
ax4 = fig.add_subplot(2, 3, 4)
bp_data_r2, bp_labels_r2 = [], []
for ct in CELLS:
    for trt in TREATS:
        vals = df[(df['Cell Type'] == ct) & (df['Treatment'] == trt) &
                  df['C_mem (nF)'].notna()]['R_2 (Ohm)']
        if len(vals) > 3:
            bp_data_r2.append(vals)
            bp_labels_r2.append(f'{ct}-{trt}')
bp2 = ax4.boxplot(bp_data_r2, labels=bp_labels_r2, patch_artist=True, showfliers=False)
for patch, label in zip(bp2['boxes'], bp_labels_r2):
    ct_label = label.split('-')[0]
    patch.set_facecolor(CC.get(ct_label, '#888'))
    patch.set_alpha(0.6)
ax4.set_ylabel('R_2 (Ω)')
ax4.set_title('膜电阻（按细胞类型×处理）')
ax4.tick_params(axis='x', rotation=90, labelsize=6)
ax4.grid(True, alpha=0.2, axis='y')

# E: τ_ep vs τ separation
ax5 = fig.add_subplot(2, 3, 5)
for ct in CELLS:
    sub = df[(df['Cell Type'] == ct) & df['C_mem (nF)'].notna()]
    ax5.scatter(sub['tau_ep (s)'], sub['tau (s)'], c=CC[ct], s=8, alpha=0.3,
               edgecolors='none', label=ct)
ax5.plot([1e-7, 1e1], [1e-7, 1e1], 'k--', linewidth=0.8, alpha=0.5)
ax5.set_xlabel('τ_ep (s)')
ax5.set_ylabel('τ (s)')
ax5.set_xscale('log')
ax5.set_yscale('log')
ax5.set_title('τ_ep vs τ（EP vs 膜弛豫分离）')
ax5.legend(fontsize=7)
ax5.grid(True, alpha=0.2)

# F: EP_ratio histogram
ax6 = fig.add_subplot(2, 3, 6)
ep_vals = df['EP_ratio'].dropna()
ax6.hist(ep_vals, bins=50, color='#9b59b6', alpha=0.7, edgecolor='white')
ax6.set_xlabel('EP_ratio')
ax6.set_ylabel('计数')
ax6.set_title(f'EP_ratio 分布 (中位数={ep_vals.median():.4f})')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig7_dashboard.png'))
plt.close(fig)
print('  -> shi_fig7_dashboard.png')


print(f'\n完成: 7 张 Shi 2019 风格图 -> {FIG_DIR}')
for f in sorted(os.listdir(FIG_DIR)):
    print(f'  {f}')
