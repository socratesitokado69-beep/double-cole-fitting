"""Time-course plots: fitting parameters vs experimental time points."""
import os, io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
matplotlib.rcParams['axes.unicode_minus'] = False

OUTPUT_DIR = r'e:\Projects\double-cole-fitting\output'
FIG_DIR = os.path.join(OUTPUT_DIR, 'timecourse_figures')
os.makedirs(FIG_DIR, exist_ok=True)

df = pd.read_excel(os.path.join(OUTPUT_DIR, 'all_params_summary.xlsx'))
for c in ['R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)', 'alpha_ep',
          'R_2 (Ohm)', 'tau (s)', 'alpha', 'R_squared',
          'C_mem (nF)', 'fc_mem (kHz)', 'C_ep (uF)', 'fc_ep (Hz)', 'EP_ratio']:
    if c in df.columns:
        df[c] = pd.to_numeric(df[c], errors='coerce')

rc_ok = df[df['C_mem (nF)'].notna()]

CELLS = ['HaCaT', 'HSF', 'U2OS']
TREATS = ['C', 'CS', 'H', 'P', 'PH']
CC = {'HaCaT': '#3498db', 'HSF': '#e74c3c', 'U2OS': '#2ecc71'}
COLORS_TREAT = {'C': '#333333', 'CS': '#e74c3c', 'H': '#3498db', 'P': '#2ecc71', 'PH': '#9b59b6'}

plt.rcParams.update({'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 8,
                     'legend.fontsize': 6, 'figure.dpi': 150, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight'})

# ── Build time ordering ───────────────────────────────
def time_sort_key(tp):
    """Map time point string to sortable integer.

    Time order: bef (baseline) -> 0h (H2O2 start) -> 0h-23h, 1h-24h, 3h, ...
    -> 22h-45h (PEF/HA intervention at ~22h) -> post-PEF -> befX-22h (late ref)
    """
    tp = str(tp)
    if tp == 'sus':
        return -2
    if tp == 'bef':
        return -1
    # 'bef-22h', 'bef1-22h', 'bef2-22h' are post-PEF late measurements
    if 'bef' in tp.lower() and '22h' in tp:
        return 900  # After all true time points
    import re
    m = re.match(r'(\d+)', tp)
    if m:
        return int(m.group(1))
    return 999

# Collect unique time points and sort
all_tps = df['Time Point'].unique().tolist()
time_order = sorted(all_tps, key=time_sort_key)
print(f'时间点顺序: {time_order}')

# Map to display labels (shorten for plotting)
def short_label(tp):
    tp = str(tp)
    if tp == 'sus': return 'sus'
    if tp == 'bef': return 'bef'
    return tp


# ════════════════════════════════════════════════════════
# FIGURE 1: Membrane parameters per cell type (4 panels)
# ════════════════════════════════════════════════════════
print('图1: 膜参数时间序列...')
MEM_PARAMS = [
    ('C_mem (nF)', 'C_mem (nF)'),
    ('R_2 (Ohm)', 'R_2 (Ω)'),
    ('fc_mem (kHz)', 'fc_mem (kHz)'),
    ('alpha', 'α'),
]

fig, axes = plt.subplots(4, 3, figsize=(18, 16))
fig.suptitle('膜参数时间序列（中位数 ± IQR，RC门控后）', fontsize=13, fontweight='bold')

for pi, (param, ylabel) in enumerate(MEM_PARAMS):
    for ci, ct in enumerate(CELLS):
        ax = axes[pi][ci]
        for trt in TREATS:
            sub = rc_ok[(rc_ok['Cell Type'] == ct) & (rc_ok['Treatment'] == trt)]
            if len(sub) == 0:
                continue
            # Aggregate per time point
            tps, meds, q1s, q3s, ns = [], [], [], [], []
            for tp in time_order:
                tp_data = sub[sub['Time Point'] == tp][param].dropna()
                if len(tp_data) >= 2:
                    tps.append(tp)
                    meds.append(tp_data.median())
                    q1s.append(tp_data.quantile(0.25))
                    q3s.append(tp_data.quantile(0.75))
                    ns.append(len(tp_data))
            if len(tps) < 2:
                continue
            x = np.arange(len(tps))
            ax.fill_between(x, q1s, q3s, color=COLORS_TREAT[trt], alpha=0.15)
            ax.plot(x, meds, 'o-', color=COLORS_TREAT[trt], linewidth=1.2,
                    markersize=4, label=trt)
            # Annotate first n
            ax.annotate(f'n={ns[0]}', (x[0], meds[0]), fontsize=5,
                        textcoords='offset points', xytext=(-10, 5), color=COLORS_TREAT[trt])

        ax.set_xticks(range(len(time_order)))
        ax.set_xticklabels([short_label(t) for t in time_order], rotation=60, fontsize=6)
        ax.set_ylabel(ylabel)
        if pi == 0:
            ax.set_title(ct)
        if pi == 3:
            ax.set_xlabel('时间点')
        ax.grid(True, alpha=0.2)
        if pi == 0:
            ax.legend(ncol=3, fontsize=5, loc='upper left', framealpha=0.6)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'tc01_membrane_params.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 2: Electrode parameters per cell type (4 panels)
# ════════════════════════════════════════════════════════
print('图2: 电极参数时间序列...')
EP_PARAMS = [
    ('C_ep (uF)', 'C_ep (μF)'),
    ('R_0ep (Ohm)', 'R_0ep (Ω)'),
    ('fc_ep (Hz)', 'fc_ep (Hz)'),
    ('alpha_ep', 'α_ep'),
]

fig, axes = plt.subplots(4, 3, figsize=(18, 16))
fig.suptitle('电极极化参数时间序列（中位数 ± IQR）', fontsize=13, fontweight='bold')

for pi, (param, ylabel) in enumerate(EP_PARAMS):
    for ci, ct in enumerate(CELLS):
        ax = axes[pi][ci]
        for trt in TREATS:
            sub = rc_ok[(rc_ok['Cell Type'] == ct) & (rc_ok['Treatment'] == trt)]
            if len(sub) == 0:
                continue
            tps, meds, q1s, q3s = [], [], [], []
            for tp in time_order:
                tp_data = sub[sub['Time Point'] == tp][param].dropna()
                if len(tp_data) >= 2:
                    tps.append(tp)
                    meds.append(tp_data.median())
                    q1s.append(tp_data.quantile(0.25))
                    q3s.append(tp_data.quantile(0.75))
            if len(tps) < 2:
                continue
            x = np.arange(len(tps))
            ax.fill_between(x, q1s, q3s, color=COLORS_TREAT[trt], alpha=0.15)
            ax.plot(x, meds, 'o-', color=COLORS_TREAT[trt], linewidth=1.2,
                    markersize=4, label=trt)

        ax.set_xticks(range(len(time_order)))
        ax.set_xticklabels([short_label(t) for t in time_order], rotation=60, fontsize=6)
        ax.set_ylabel(ylabel)
        if pi == 0:
            ax.set_title(ct)
        if pi == 3:
            ax.set_xlabel('时间点')
        ax.grid(True, alpha=0.2)
        if pi == 0:
            ax.legend(ncol=3, fontsize=5, loc='upper left', framealpha=0.6)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'tc02_electrode_params.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 3: EP_ratio + R^2 time course (2 panels)
# ════════════════════════════════════════════════════════
print('图3: EP_ratio + R^2时间序列...')
DIAG_PARAMS = [
    ('EP_ratio', 'EP_ratio'),
    ('R_squared', 'R^2'),
]

fig, axes = plt.subplots(2, 3, figsize=(18, 8))
fig.suptitle('综合诊断指标时间序列', fontsize=13, fontweight='bold')

for pi, (param, ylabel) in enumerate(DIAG_PARAMS):
    for ci, ct in enumerate(CELLS):
        ax = axes[pi][ci]
        for trt in TREATS:
            sub = rc_ok[(rc_ok['Cell Type'] == ct) & (rc_ok['Treatment'] == trt)]
            if len(sub) == 0:
                continue
            tps, meds, q1s, q3s = [], [], [], []
            for tp in time_order:
                tp_data = sub[sub['Time Point'] == tp][param].dropna()
                if len(tp_data) >= 2:
                    tps.append(tp)
                    meds.append(tp_data.median())
                    q1s.append(tp_data.quantile(0.25))
                    q3s.append(tp_data.quantile(0.75))
            if len(tps) < 2:
                continue
            x = np.arange(len(tps))
            ax.fill_between(x, q1s, q3s, color=COLORS_TREAT[trt], alpha=0.15)
            ax.plot(x, meds, 'o-', color=COLORS_TREAT[trt], linewidth=1.2,
                    markersize=4, label=trt)

        ax.set_xticks(range(len(time_order)))
        ax.set_xticklabels([short_label(t) for t in time_order], rotation=60, fontsize=6)
        ax.set_ylabel(ylabel)
        if pi == 0:
            ax.set_title(ct)
        if pi == 1:
            ax.set_xlabel('时间点')
        ax.grid(True, alpha=0.2)
        if pi == 0:
            ax.legend(ncol=3, fontsize=5, loc='upper left', framealpha=0.6)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'tc03_diagnostics.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 4: Per-electrode C_mem + R_2 time course (15 subplots)
# ════════════════════════════════════════════════════════
print('图4: 逐电极C_mem时间序列...')

electrodes = sorted(rc_ok['Electrode'].unique())
n_elec = len(electrodes)
cols = 5
rows = (n_elec + cols - 1) // cols

fig, axes = plt.subplots(rows, cols, figsize=(20, rows * 3.2))
fig.suptitle('C_mem 逐电极时间序列（散点=各sweep，连线=中位数）', fontsize=13, fontweight='bold')
axes = axes.flatten() if rows > 1 else [axes]

for ei, elec in enumerate(electrodes):
    ax = axes[ei]
    sub = rc_ok[rc_ok['Electrode'] == elec]
    # Get cell type & treatment from first row
    ct = sub['Cell Type'].iloc[0]
    trt = sub['Treatment'].iloc[0]
    color = COLORS_TREAT.get(trt, '#888888')

    # Plot individual sweeps as scatter
    tps, meds, sweeps_data = [], [], []
    for tp in time_order:
        tp_data = sub[sub['Time Point'] == tp]['C_mem (nF)'].dropna()
        if len(tp_data) > 0:
            for v in tp_data:
                sweeps_data.append((time_order.index(tp) if tp in time_order else 0, v))
            tps.append(tp)
            meds.append(tp_data.median())

    if sweeps_data:
        xs, ys = zip(*sweeps_data)
        ax.scatter(xs, ys, c=color, s=6, alpha=0.35, edgecolors='none')

    # Median line
    if len(tps) >= 2:
        x_m = [time_order.index(t) for t in tps]
        ax.plot(x_m, meds, 'o-', color=color, linewidth=1.8, markersize=5,
                markerfacecolor='white', markeredgewidth=1.2)

    ax.set_xticks(range(len(time_order)))
    ax.set_xticklabels([short_label(t) for t in time_order], rotation=60, fontsize=5)
    ax.set_ylabel('C_mem (nF)', fontsize=7)
    ax.set_title(f'{elec}', fontsize=8, fontweight='bold', color=color)
    ax.grid(True, alpha=0.2)

# Hide unused subplots
for ei in range(n_elec, len(axes)):
    axes[ei].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'tc04_cmem_per_electrode.png'))
plt.close(fig)


# ════════════════════════════════════════════════════════
# FIGURE 5: Per-electrode R_2 time course (15 subplots)
# ════════════════════════════════════════════════════════
print('图5: 逐电极R_2时间序列...')

fig, axes = plt.subplots(rows, cols, figsize=(20, rows * 3.2))
fig.suptitle('R_2 逐电极时间序列（散点=各sweep，连线=中位数）', fontsize=13, fontweight='bold')
axes = axes.flatten() if rows > 1 else [axes]

for ei, elec in enumerate(electrodes):
    ax = axes[ei]
    sub = rc_ok[rc_ok['Electrode'] == elec]
    trt = sub['Treatment'].iloc[0]
    color = COLORS_TREAT.get(trt, '#888888')

    tps, meds, sweeps_data = [], [], []
    for tp in time_order:
        tp_data = sub[sub['Time Point'] == tp]['R_2 (Ohm)'].dropna()
        if len(tp_data) > 0:
            for v in tp_data:
                sweeps_data.append((time_order.index(tp) if tp in time_order else 0, v))
            tps.append(tp)
            meds.append(tp_data.median())

    if sweeps_data:
        xs, ys = zip(*sweeps_data)
        ax.scatter(xs, ys, c=color, s=6, alpha=0.35, edgecolors='none')

    if len(tps) >= 2:
        x_m = [time_order.index(t) for t in tps]
        ax.plot(x_m, meds, 'o-', color=color, linewidth=1.8, markersize=5,
                markerfacecolor='white', markeredgewidth=1.2)

    ax.set_xticks(range(len(time_order)))
    ax.set_xticklabels([short_label(t) for t in time_order], rotation=60, fontsize=5)
    ax.set_ylabel('R_2 (Ω)', fontsize=7)
    ax.set_title(f'{elec}', fontsize=8, fontweight='bold', color=color)
    ax.grid(True, alpha=0.2)

for ei in range(n_elec, len(axes)):
    axes[ei].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'tc05_r2_per_electrode.png'))
plt.close(fig)


print(f'\n完成: 5 张时间序列图 -> {FIG_DIR}')
for f in sorted(os.listdir(FIG_DIR)):
    print(f'  {f}')
