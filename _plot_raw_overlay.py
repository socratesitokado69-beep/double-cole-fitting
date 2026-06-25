"""Plot fitting results with raw data overlay on Nyquist & Bode."""
import sys, os, io, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter

# CJK font support
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

PROJECT_ROOT = r'e:\Projects\double-cole-fitting'
sys.path.insert(0, PROJECT_ROOT)
from src.io import discover_sweeps, load_sweep_data
from src.models import double_cole_z

OUTPUT_DIR = os.path.join(PROJECT_ROOT, 'output')
TEMP_DATA = os.path.join(PROJECT_ROOT, 'temp_data')
FIG_DIR = os.path.join(OUTPUT_DIR, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

df = pd.read_excel(os.path.join(OUTPUT_DIR, 'all_params_summary.xlsx'))
for c in ['R_inf (Ohm)','R_0ep (Ohm)','tau_ep (s)','alpha_ep','R_2 (Ohm)','tau (s)','alpha','R_squared']:
    df[c] = pd.to_numeric(df[c], errors='coerce')

COL = {
    'R_inf': 'R_inf (Ohm)', 'R_0ep': 'R_0ep (Ohm)', 'tau_ep': 'tau_ep (s)',
    'alpha_ep': 'alpha_ep', 'R_2': 'R_2 (Ohm)', 'tau': 'tau (s)',
    'alpha': 'alpha', 'r2': 'R_squared',
}

F_SMOOTH = np.logspace(2, 7, 300)
COLORS = {'C': '#333333', 'CS': '#e74c3c', 'H': '#3498db', 'P': '#2ecc71', 'PH': '#9b59b6'}
CELL_TYPES = ['HaCaT', 'HSF', 'U2OS']
TREATMENTS = ['C', 'CS', 'H', 'P', 'PH']

plt.rcParams.update({
    'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
    'legend.fontsize': 7, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
})


def load_raw_for_electrode(electrode, sheet, time_label):
    """Load raw freq, z_real, z_imag for a specific sweep."""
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


# ============================================================
# FIGURE A: HSF Nyquist with raw data — 5 treatments
# ============================================================
print("正在绘制 图A: HSF Nyquist（含原始数据）...")
fig, ax = plt.subplots(figsize=(9, 8))
ax.set_title('HSF: Nyquist图 — 各处理最佳R^2 sweep（含原始数据）', fontsize=12)
ax.set_aspect('equal')

all_zr_max = []
for trt in TREATMENTS:
    sub = df[(df['Cell Type'] == 'HSF') & (df['Treatment'] == trt)]
    if len(sub) == 0:
        continue
    best = sub.loc[sub[COL['r2']].idxmax()]
    params = tuple(float(best[c]) for c in [COL['R_inf'], COL['R_0ep'], COL['tau_ep'],
                   COL['alpha_ep'], COL['R_2'], COL['tau'], COL['alpha']])

    # Fitted curve
    Z_fit = double_cole_z(F_SMOOTH, *params)
    ax.plot(Z_fit.real, -Z_fit.imag, '-', color=COLORS[trt], linewidth=1.5,
            label=f'{trt}（R^2={best[COL["r2"]]:.4f}）')

    # Raw data scatter
    raw = load_raw_for_electrode(best['Electrode'], int(best['sheet']), best['Time Point'])
    if raw is not None:
        freq_r, zr, zi = raw
        ax.scatter(zr, -zi, c=COLORS[trt], s=12, alpha=0.5, edgecolors='none', zorder=5)
        all_zr_max.append(np.max(zr))

    # fc marker
    fc = 1.0 / (2.0 * np.pi * params[5])
    Z_fc = double_cole_z(np.array([fc]), *params)
    ax.plot(Z_fc.real, -Z_fc.imag, 'o', color=COLORS[trt], markersize=6, zorder=6)

ax.set_xlabel("Z' (Ω)")
ax.set_ylabel("-Z'' (Ω)")
ax.legend(loc='upper left', framealpha=0.8)
ax.grid(True, alpha=0.3)
if all_zr_max:
    xm = max(all_zr_max)
    ax.set_xlim(0, xm * 1.05)
    ax.set_ylim(-xm * 0.02, xm * 0.55)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'A_hsf_nyquist_raw.png'))
plt.close(fig)
print("  -> figures/A_hsf_nyquist_raw.png")


# ============================================================
# FIGURE B: Bode plots with raw data — best R^2 sweep per cell type (Control)
# ============================================================
print("正在绘制 图B: Bode图（含原始数据）...")
fig, axes = plt.subplots(2, 3, figsize=(15, 7))
fig.suptitle('Bode图: 拟合曲线 + 原始数据（对照组，最佳R^2）', fontsize=13)

for i, ct in enumerate(CELL_TYPES):
    sub = df[(df['Cell Type'] == ct) & (df['Treatment'] == 'C')]
    if len(sub) == 0:
        continue
    best = sub.loc[sub[COL['r2']].idxmax()]
    params = tuple(float(best[c]) for c in [COL['R_inf'], COL['R_0ep'], COL['tau_ep'],
                   COL['alpha_ep'], COL['R_2'], COL['tau'], COL['alpha']])

    # Fitted curve
    Z_fit = double_cole_z(F_SMOOTH, *params)
    mag_fit = np.abs(Z_fit)
    phase_fit = np.angle(Z_fit, deg=True)

    # Raw data
    raw = load_raw_for_electrode(best['Electrode'], int(best['sheet']), best['Time Point'])
    if raw is not None:
        freq_r, zr, zi = raw
        mag_raw = np.sqrt(zr**2 + zi**2)
        phase_raw = np.arctan2(zi, zr) * 180 / np.pi

    # Magnitude
    ax_mag = axes[0][i]
    ax_mag.loglog(F_SMOOTH, mag_fit, '-', color=COLORS['C'], linewidth=1.5, label='拟合')
    if raw is not None:
        ax_mag.loglog(freq_r, mag_raw, 'o', color='#888888', markersize=3, alpha=0.5, label='原始')
    ax_mag.set_xlabel('频率 (Hz)')
    ax_mag.set_ylabel('|Z| (Ω)')
    ax_mag.set_title(f'{ct} 对照组（R^2={best[COL["r2"]]:.4f}）')
    ax_mag.legend(fontsize=7)
    ax_mag.grid(True, alpha=0.3, which='both')
    ax_mag.yaxis.set_major_locator(LogLocator())
    ax_mag.yaxis.set_minor_locator(LogLocator(subs='all'))
    ax_mag.yaxis.set_minor_formatter(NullFormatter())

    # Phase
    ax_ph = axes[1][i]
    ax_ph.semilogx(F_SMOOTH, phase_fit, '-', color=COLORS['C'], linewidth=1.5, label='拟合')
    if raw is not None:
        ax_ph.semilogx(freq_r, phase_raw, 'o', color='#888888', markersize=3, alpha=0.5, label='原始')
    ax_ph.set_xlabel('频率 (Hz)')
    ax_ph.set_ylabel('相位 (°)')
    ax_ph.legend(fontsize=7)
    ax_ph.grid(True, alpha=0.3)
    ax_ph.set_ylim(-80, 5)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'B_bode_raw.png'))
plt.close(fig)
print("  -> figures/B_bode_raw.png")


# ============================================================
# FIGURE C: HSF C vs CS Nyquist — both raw data
# ============================================================
print("正在绘制 图C: HSF 对照 vs 冷休克（含原始数据）...")
hsf = df[df['Cell Type'] == 'HSF']
fig, ax = plt.subplots(figsize=(9, 8))
ax.set_title('HSF: 对照组 vs 冷休克 — 最佳R^2 Sweep（含原始数据）', fontsize=12)
ax.set_aspect('equal')

all_zr_max = []
for trt in ['C', 'CS']:
    sub = hsf[hsf['Treatment'] == trt]
    if len(sub) == 0:
        continue
    best = sub.loc[sub[COL['r2']].idxmax()]
    params = tuple(float(best[c]) for c in [COL['R_inf'], COL['R_0ep'], COL['tau_ep'],
                   COL['alpha_ep'], COL['R_2'], COL['tau'], COL['alpha']])

    Z_fit = double_cole_z(F_SMOOTH, *params)
    ax.plot(Z_fit.real, -Z_fit.imag, '-', color=COLORS[trt], linewidth=1.8,
            label=f'{trt}（R^2={best[COL["r2"]]:.4f}）')

    raw = load_raw_for_electrode(best['Electrode'], int(best['sheet']), best['Time Point'])
    if raw is not None:
        freq_r, zr, zi = raw
        ax.scatter(zr, -zi, c=COLORS[trt], s=15, alpha=0.4, edgecolors='none', zorder=5)
        all_zr_max.append(np.max(zr))

    fc = 1.0 / (2.0 * np.pi * params[5])
    Z_fc = double_cole_z(np.array([fc]), *params)
    ax.plot(Z_fc.real, -Z_fc.imag, 'D', color=COLORS[trt], markersize=7, zorder=6)

ax.set_xlabel("Z' (Ω)")
ax.set_ylabel("-Z'' (Ω)")
ax.legend(loc='upper left', framealpha=0.8)
ax.grid(True, alpha=0.3)
if all_zr_max:
    xm = max(all_zr_max)
    ax.set_xlim(0, xm * 1.05)
    ax.set_ylim(-xm * 0.02, xm * 0.55)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'C_hsf_c_vs_cs_raw.png'))
plt.close(fig)
print("  -> figures/C_hsf_c_vs_cs_raw.png")


# ============================================================
# FIGURE D: Best fit vs Worst fit — raw data overlay
# ============================================================
print("正在绘制 图D: 最佳/最差拟合对比...")

# Find best and worst R^2 sweeps (excluding sus)
non_sus = df[df['Time Point'] != 'sus']
best_row = non_sus.loc[non_sus[COL['r2']].idxmax()]
worst_row = non_sus.loc[non_sus[COL['r2']].idxmin()]

fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle('拟合质量对比: 最佳 vs 最差 R^2（含原始数据）', fontsize=13)

for col_idx, (label, row) in enumerate([('最佳', best_row), ('最差', worst_row)]):
    params = tuple(float(row[c]) for c in [COL['R_inf'], COL['R_0ep'], COL['tau_ep'],
                   COL['alpha_ep'], COL['R_2'], COL['tau'], COL['alpha']])
    r2 = row[COL['r2']]
    electrode = row['Electrode']
    tp = row['Time Point']

    raw = load_raw_for_electrode(electrode, int(row['sheet']), tp)
    if raw is not None:
        freq_r, zr, zi = raw
    else:
        freq_r, zr, zi = None, None, None

    F_local = F_SMOOTH if raw is None else np.logspace(
        np.log10(min(freq_r)), np.log10(max(freq_r)), 300)

    Z_fit = double_cole_z(F_local, *params)

    # Nyquist
    ax_nyq = axes[0][col_idx]
    ax_nyq.plot(Z_fit.real, -Z_fit.imag, '-', color='#e74c3c', linewidth=1.5, label='拟合')
    if raw is not None:
        ax_nyq.scatter(zr, -zi, c='#333333', s=12, alpha=0.5, edgecolors='none', label='原始')
    ax_nyq.set_xlabel("Z' (Ω)")
    ax_nyq.set_ylabel("-Z'' (Ω)")
    ax_nyq.set_title(f'{label}: {electrode}/{tp}（R^2={r2:.4f}）')
    ax_nyq.set_aspect('equal')
    ax_nyq.legend(fontsize=7)
    ax_nyq.grid(True, alpha=0.3)

    # Bode
    ax_bode = axes[1][col_idx]
    mag_fit = np.abs(Z_fit)
    phase_fit = np.angle(Z_fit, deg=True)

    ax_mag = ax_bode
    ax_ph = ax_bode.twinx()
    ax_mag.loglog(F_local, mag_fit, '-', color='#e74c3c', linewidth=1.5, label='|Z| 拟合')
    ax_ph.semilogx(F_local, phase_fit, '--', color='#3498db', linewidth=1.5, label='相位 拟合')
    if raw is not None:
        mag_raw = np.sqrt(zr**2 + zi**2)
        phase_raw = np.arctan2(zi, zr) * 180 / np.pi
        ax_mag.loglog(freq_r, mag_raw, 'o', color='#e74c3c', markersize=3, alpha=0.3, label='|Z| 原始')
        ax_ph.semilogx(freq_r, phase_raw, 'o', color='#3498db', markersize=3, alpha=0.3, label='相位 原始')

    ax_mag.set_xlabel('频率 (Hz)')
    ax_mag.set_ylabel('|Z| (Ω)', color='#e74c3c')
    ax_ph.set_ylabel('相位 (°)', color='#3498db')
    ax_mag.tick_params(axis='y', labelcolor='#e74c3c')
    ax_ph.tick_params(axis='y', labelcolor='#3498db')
    ax_mag.set_title(f'{label}: {electrode}/{tp}')
    ax_mag.grid(True, alpha=0.3, which='both')
    ax_ph.set_ylim(-85, 5)

    lines1, labels1 = ax_mag.get_legend_handles_labels()
    lines2, labels2 = ax_ph.get_legend_handles_labels()
    ax_mag.legend(lines1 + lines2, labels1 + labels2, fontsize=6, loc='lower left')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'D_best_vs_worst_raw.png'))
plt.close(fig)
print("  -> figures/D_best_vs_worst_raw.png")


# ============================================================
# FIGURE E: U2OS Problem Electrodes — raw data overlay
# ============================================================
print("正在绘制 图E: U2OS问题电极（含原始数据）...")
u2os = df[df['Cell Type'] == 'U2OS']
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
fig.suptitle('U2OS 问题电极: 各电极最佳与最差Sweep', fontsize=13)

for ax, elec in zip(axes, ['U2OS电极1-C', 'U2OS电极2-PH']):
    sub = u2os[u2os['Electrode'] == elec]
    if len(sub) == 0:
        continue
    ax.set_aspect('equal')
    all_zr = []

    for label, row_sel in [('最佳R^2', sub.loc[sub[COL['r2']].idxmax()]),
                            ('最差R^2', sub.loc[sub[COL['r2']].idxmin()])]:
        params = tuple(float(row_sel[c]) for c in [COL['R_inf'], COL['R_0ep'], COL['tau_ep'],
                       COL['alpha_ep'], COL['R_2'], COL['tau'], COL['alpha']])
        r2 = row_sel[COL['r2']]
        tp = row_sel['Time Point']
        alpha_val = row_sel[COL['alpha']]

        Z_fit = double_cole_z(F_SMOOTH, *params)
        lw = 2.0 if 'best' in label else 1.0
        ax.plot(Z_fit.real, -Z_fit.imag, '-', linewidth=lw,
                label=f'{label}: R^2={r2:.4f}, α={alpha_val:.3f}')

        raw = load_raw_for_electrode(elec, int(row_sel['sheet']), tp)
        if raw is not None:
            freq_r, zr, zi = raw
            ax.scatter(zr, -zi, s=10, alpha=0.35, edgecolors='none')
            all_zr.append(np.max(zr))

    ax.set_xlabel("Z' (Ω)")
    ax.set_ylabel("-Z'' (Ω)")
    ax.set_title(elec)
    ax.legend(fontsize=7, framealpha=0.8)
    ax.grid(True, alpha=0.3)
    if all_zr:
        xm = max(all_zr)
        ax.set_xlim(0, xm * 1.05)
        ax.set_ylim(-xm * 0.02, xm * 0.55)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'E_u2os_problems_raw.png'))
plt.close(fig)
print("  -> figures/E_u2os_problems_raw.png")


print(f"\n所有含原始数据的图片已保存至: {FIG_DIR}")
print(f"文件列表: {sorted([f for f in os.listdir(FIG_DIR) if f.startswith(('A_','B_','C_','D_','E_'))])}")
