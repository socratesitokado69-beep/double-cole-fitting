"""α vs R_2 correlation plot — Shi 2019 framework."""
import sys, os, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
matplotlib.rcParams['axes.unicode_minus'] = False

OUTPUT = r'e:\Projects\double-cole-fitting\output'
FIG_DIR = os.path.join(OUTPUT, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

df = pd.read_excel(os.path.join(OUTPUT, 'all_params_summary.xlsx'), engine='openpyxl')
for c in ['R_2 (Ohm)', 'alpha', 'R_squared', 'C_mem (nF)']:
    df[c] = pd.to_numeric(df[c], errors='coerce')

# Filter valid data
data = df[df['alpha'].notna() & df['R_2 (Ohm)'].notna() & df['R_squared'].notna()]
# Exclude RC-masked
data = data[data['C_mem (nF)'].notna()]

CELLS = ['HaCaT', 'HSF', 'U2OS']
COLORS = {'HaCaT': '#3498db', 'HSF': '#e74c3c', 'U2OS': '#2ecc71'}
CC_SHAPE = {'C': 'o', 'CS': 's', 'H': '^', 'P': 'D', 'PH': 'v'}

plt.rcParams.update({'font.size': 10, 'axes.titlesize': 12, 'axes.labelsize': 11,
                     'legend.fontsize': 8, 'figure.dpi': 150, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight'})

fig, axes = plt.subplots(2, 2, figsize=(14, 12))

# ── Panel A: α vs R_2 scatter, all data, colored by cell type ──
ax = axes[0][0]
for ct in CELLS:
    sub = data[data['Cell Type'] == ct]
    ax.scatter(sub['R_2 (Ohm)'], sub['alpha'], c=COLORS[ct], s=12, alpha=0.4,
               edgecolors='none', label=ct)

# Add Shi 2019 interpretation zones
ax.axhline(y=0.70, color='#e74c3c', linestyle='--', linewidth=0.8, alpha=0.5)
ax.axhline(y=0.55, color='#f39c12', linestyle='--', linewidth=0.8, alpha=0.5)
ax.axhline(y=0.42, color='#3498db', linestyle='--', linewidth=0.8, alpha=0.5)

ax.text(1300, 0.78, 'TJ 紧密 / 形态均匀', fontsize=7, color='#e74c3c', ha='right', va='bottom')
ax.text(1300, 0.63, '正常范围', fontsize=7, color='#f39c12', ha='right', va='center')
ax.text(1300, 0.48, 'TJ 部分破坏', fontsize=7, color='#3498db', ha='right', va='center')
ax.text(1300, 0.30, 'TJ 明显破坏 / 形态不均', fontsize=7, color='#888888', ha='right', va='bottom')

ax.set_xlabel('R_2 (Ω)')
ax.set_ylabel('α')
ax.set_title('α vs R_2（按细胞类型）')
ax.legend(framealpha=0.8)
ax.grid(True, alpha=0.2)
ax.set_xlim(0, 1500)

# ── Panel B: α vs R_2 with trend lines per cell type ──
ax = axes[0][1]
for ct in CELLS:
    sub = data[data['Cell Type'] == ct]
    if len(sub) < 10:
        continue
    x = sub['R_2 (Ohm)'].values
    y = sub['alpha'].values
    # Scatter
    ax.scatter(x, y, c=COLORS[ct], s=10, alpha=0.3, edgecolors='none')

    # Fit trend line
    valid = ~np.isnan(x) & ~np.isnan(y) & (x > 0)
    if valid.sum() >= 5:
        slope, intercept = np.polyfit(x[valid], y[valid], 1)
        r = np.corrcoef(x[valid], y[valid])[0, 1]
        x_line = np.linspace(x[valid].min(), x[valid].max(), 100)
        ax.plot(x_line, slope * x_line + intercept, '-', color=COLORS[ct],
                linewidth=2, label=f'{ct} (r={r:.3f})')

ax.set_xlabel('R_2 (Ω)')
ax.set_ylabel('α')
ax.set_title('α vs R_2 线性回归（按细胞类型）')
ax.legend(framealpha=0.8)
ax.grid(True, alpha=0.2)

# ── Panel C: α vs R_2, colored by treatment ──
ax = axes[1][0]
TREATS = ['C', 'CS', 'H', 'P', 'PH']
TCOLORS = {'C': '#333333', 'CS': '#e74c3c', 'H': '#3498db', 'P': '#2ecc71', 'PH': '#9b59b6'}
for trt in TREATS:
    sub = data[data['Treatment'] == trt]
    if len(sub) > 0:
        ax.scatter(sub['R_2 (Ohm)'], sub['alpha'], c=TCOLORS[trt], s=12, alpha=0.4,
                   edgecolors='none', label=f'{trt} (n={len(sub)})')

# Annotate HSF-CS cluster
hsf_cs = data[(data['Cell Type'] == 'HSF') & (data['Treatment'] == 'CS')]
if len(hsf_cs) > 0:
    r2_m = hsf_cs['R_2 (Ohm)'].median()
    a_m = hsf_cs['alpha'].median()
    ax.annotate(f'HSF-CS\nR_2={r2_m:.0f}Ω, α={a_m:.2f}',
                xy=(r2_m, a_m), xytext=(r2_m + 300, a_m + 0.08),
                fontsize=8, fontweight='bold', color='#e74c3c',
                arrowprops=dict(arrowstyle='->', color='#e74c3c', lw=1.2),
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8))

ax.set_xlabel('R_2 (Ω)')
ax.set_ylabel('α')
ax.set_title('α vs R_2（按处理条件）')
ax.legend(framealpha=0.8, ncol=2)
ax.grid(True, alpha=0.2)
ax.set_xlim(0, 1500)

# ── Panel D: 生物学机制解释图 ──
ax = axes[1][1]
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')

# Quadrants based on Shi 2019 framework
ax.axhline(y=5, color='#999', linewidth=0.5)
ax.axvline(x=5, color='#999', linewidth=0.5)

# Quadrant labels
props = dict(boxstyle='round,pad=0.5', facecolor='white', alpha=0.85, edgecolor='#ccc')
ax.text(2.5, 8.2, 'R_2高 + α高\nTJ紧密，膜完整\n= 健康状态', fontsize=10, ha='center',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#d5f5e3', edgecolor='#2ecc71'))
ax.text(7.5, 8.2, 'R_2低 + α高\n膜通透但TJ完整\n= 跨细胞损伤\n(HSF-CS, 冷休克)', fontsize=10, ha='center',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#fdebd0', edgecolor='#e67e22'))
ax.text(2.5, 2.0, 'R_2高 + α低\nTJ破坏但膜尚完整\n= 早期TJ解离', fontsize=10, ha='center',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#d6eaf8', edgecolor='#3498db'))
ax.text(7.5, 2.0, 'R_2低 + α低\nTJ+膜双破坏\n= 严重损伤/凋亡', fontsize=10, ha='center',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#fadbd8', edgecolor='#e74c3c'))

# Axis labels
ax.annotate('', xy=(10, 5), xytext=(0, 5), arrowprops=dict(arrowstyle='->', lw=1))
ax.annotate('', xy=(5, 10), xytext=(5, 0), arrowprops=dict(arrowstyle='->', lw=1))
ax.text(10.2, 4.7, 'R_2 →', fontsize=12, ha='left')
ax.text(10.2, 4.0, '(膜通透性 →)', fontsize=9, ha='left', color='#888')
ax.text(4.7, 10.2, 'α ↑', fontsize=12, ha='center')
ax.text(3.5, 10.2, '(TJ完整性 ↑)', fontsize=9, ha='center', color='#888')

ax.set_title('Shi 2019 框架：α-R_2 四象限生物学判读', fontsize=12, fontweight='bold')

# Add data point positions
for ct in CELLS:
    for trt in TREATS:
        sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
        if len(sub) < 3:
            continue
        r2_norm = sub['R_2 (Ohm)'].median() / 1500 * 9 + 0.5
        a_norm = sub['alpha'].median() / 1.0 * 9 + 0.5
        marker = CC_SHAPE.get(trt, 'o')
        ax.plot(r2_norm, a_norm, marker, markersize=10, color=COLORS[ct],
                markeredgecolor='white', markeredgewidth=0.8, zorder=5)

fig.suptitle('α vs R_2 相关性验证 —— Shi 2019 α = 细胞外空间形态指标',
             fontsize=13, fontweight='bold', y=1.01)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'alpha_vs_r2_correlation.png'))
plt.close(fig)
print(f'Saved: {os.path.join(FIG_DIR, "alpha_vs_r2_correlation.png")}')
