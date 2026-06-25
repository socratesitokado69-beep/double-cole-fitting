"""PEF step-change analysis: 10h-33h (pre-PEF) vs 22h-45h+ (post-PEF).
Uses ECIS model to isolate R_tj (tight junction) step change.
Saves to NEW directory — does NOT overwrite existing results.
"""
import sys, os, io, re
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
FIG_DIR = os.path.join(OUTPUT, 'pef_step_analysis')
os.makedirs(FIG_DIR, exist_ok=True)

# ── Load ECIS data ──
ecis = pd.read_excel(os.path.join(OUTPUT, 'all_params_ecis.xlsx'), engine='openpyxl')
for c in ['R_tj (Ohm)', 'C_mem (nF)', 'R_s (Ohm)', 'R_ep (Ohm)',
          'Q_m (F*s^(a-1))', 'alpha_m', 'Q_ep (F*s^(a-1))', 'alpha_ep']:
    ecis[c] = pd.to_numeric(ecis[c], errors='coerce')

data = ecis[ecis['C_mem (nF)'].notna()]

# ── Time points ──
PRE_PEF = '10h-33h'   # last measurement before PEF at ~22h
POST_PEF_TPS = ['22h-45h', '25h-48h', '28h-51h', '31h-54h']

CELLS = ['HaCaT', 'U2OS']
TREATS = ['C', 'P', 'PH']
TCOLORS = {'C': '#333333', 'P': '#2ecc71', 'PH': '#9b59b6'}
CC = {'HaCaT': '#3498db', 'U2OS': '#2ecc71'}

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 11, 'axes.labelsize': 10,
                     'legend.fontsize': 8, 'figure.dpi': 150, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight'})

print('PEF 步进分析 (pre=10h-33h, post=22h-45h+)')
print('=' * 65)

# ════════════════════════════════════════════════════════════════
# FIGURE 1: R_tj step change bar chart
# ════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
fig.suptitle('PEF 电穿孔步进效应：R_tj（紧密连接电阻）变化\n'
             f'基线 = {PRE_PEF}，PEF后 = 22h-45h+',
             fontsize=12, fontweight='bold')

for ci, ct in enumerate(CELLS):
    ax = axes[ci]
    x_pos = np.arange(len(TREATS))
    width = 0.3
    bars_pre, bars_post = [], []

    for ti, trt in enumerate(TREATS):
        sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
        pre = sub[sub['Time Point'] == PRE_PEF]['R_tj (Ohm)']
        post = sub[sub['Time Point'].isin(POST_PEF_TPS)]['R_tj (Ohm)']

        if len(pre) < 2 or len(post) < 2:
            continue

        pre_m, post_m = pre.median(), post.median()
        pre_iqr = (pre.quantile(0.25), pre.quantile(0.75))
        post_iqr = (post.quantile(0.25), post.quantile(0.75))
        delta = (post_m - pre_m) / pre_m * 100

        b1 = ax.bar(x_pos[ti] - width/2, pre_m, width, color=TCOLORS[trt],
                     alpha=0.4, edgecolor='white', label='PEF前' if ti == 0 else '')
        b2 = ax.bar(x_pos[ti] + width/2, post_m, width, color=TCOLORS[trt],
                     alpha=0.9, edgecolor='white',
                     label='PEF后' if ti == 0 else '')
        ax.plot([x_pos[ti]-width/2, x_pos[ti]-width/2], pre_iqr, 'k-', lw=0.8)
        ax.plot([x_pos[ti]+width/2, x_pos[ti]+width/2], post_iqr, 'k-', lw=0.8)

        color = '#27ae60' if delta < -5 else ('#e74c3c' if delta > 5 else '#666')
        sign = '-' if delta < 0 else '+'
        y_annot = max(pre_m, post_m) * 1.08
        ax.text(x_pos[ti], y_annot, f'{sign}{abs(delta):.0f}%', fontsize=11,
                ha='center', fontweight='bold', color=color)

        if abs(delta) > 10:
            ax.annotate('电穿孔效应' if delta < 0 else '',
                       xy=(x_pos[ti], y_annot * 0.98), fontsize=7,
                       color=color, ha='center')

    ax.set_xticks(x_pos)
    ax.set_xticklabels(TREATS)
    ax.set_ylabel('R_tj (Ω)')
    ax.set_title(f'{ct}')
    ax.legend(fontsize=8, framealpha=0.8)
    ax.grid(True, alpha=0.2, axis='y')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'pef_step_rtj_bar.png'))
plt.close(fig)
print('  -> pef_step_rtj_bar.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 2: Multi-parameter step change matrix
# ════════════════════════════════════════════════════════════════
PARAMS = [
    ('R_tj (Ohm)', 'R_tj (Ω)', 'TJ 电阻\n(↓ = 电穿孔开TJ)'),
    ('C_mem (nF)', 'C_mem (nF)', '膜电容\n(↓ = 膜面积减小)'),
    ('R_ep (Ohm)', 'R_ep (Ω)', 'EP 电阻\n(↑ = 细胞脱落/电极暴露)'),
    ('alpha_m', 'α_m', '膜弥散指数\n(↓ = 形态不均)'),
]

fig, axes = plt.subplots(4, 2, figsize=(12, 14))
fig.suptitle(f'PEF 步进多参数对比 ({PRE_PEF} → 22h-45h+)', fontsize=13, fontweight='bold')

for pi, (param, ylabel, desc) in enumerate(PARAMS):
    for ci, ct in enumerate(CELLS):
        ax = axes[pi][ci]
        x_pos = np.arange(len(TREATS))
        width = 0.3

        for ti, trt in enumerate(TREATS):
            sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
            pre = sub[sub['Time Point'] == PRE_PEF][param]
            post = sub[sub['Time Point'].isin(POST_PEF_TPS)][param]

            if len(pre) < 2 or len(post) < 2:
                continue

            pre_m, post_m = pre.median(), post.median()
            delta = (post_m - pre_m) / pre_m * 100

            ax.bar(x_pos[ti] - width/2, pre_m, width, color=TCOLORS[trt],
                    alpha=0.35, edgecolor='white')
            ax.bar(x_pos[ti] + width/2, post_m, width, color=TCOLORS[trt],
                    alpha=0.9, edgecolor='white')
            ax.plot([x_pos[ti]-width/2, x_pos[ti]-width/2],
                     [pre.quantile(0.25), pre.quantile(0.75)], 'k-', lw=0.5)
            ax.plot([x_pos[ti]+width/2, x_pos[ti]+width/2],
                     [post.quantile(0.25), post.quantile(0.75)], 'k-', lw=0.5)

            color = '#27ae60' if delta < -5 else ('#e74c3c' if delta > 5 else '#666')
            sign = '+' if delta > 0 else ''
            y_annot = max(pre_m, post_m) * 1.10
            ax.text(x_pos[ti], y_annot, f'{sign}{delta:.0f}%', fontsize=8,
                    ha='center', fontweight='bold', color=color)

        ax.set_xticks(x_pos)
        ax.set_xticklabels(TREATS)
        ax.set_ylabel(ylabel)
        if pi == 0:
            ax.set_title(ct)
        if pi == 3:
            ax.set_xlabel('浅色=PEF前 (10h-33h)    深色=PEF后 (22h-45h+)')
        if param in ('R_ep (Ohm)',):
            ax.set_yscale('log')
        ax.grid(True, alpha=0.2, axis='y')
        # Description
        ax.text(0.02, 0.98, desc, transform=ax.transAxes, fontsize=7,
                va='top', color='#555')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'pef_step_multiparam.png'))
plt.close(fig)
print('  -> pef_step_multiparam.png')


# ════════════════════════════════════════════════════════════════
# FIGURE 3: R_tj time-course with PEF marker
# ════════════════════════════════════════════════════════════════
def time_sort(tp):
    tp = str(tp)
    if tp == 'bef': return -2
    if 'bef' in tp.lower() and '22h' in tp: return 900
    m = re.match(r'(\d+)', tp)
    return int(m.group(1)) if m else 999

fig, axes = plt.subplots(2, 3, figsize=(18, 10))
fig.suptitle('R_tj 时间序列 — PEF 步进效应（实心=处理前，空心=PEF后）', fontsize=13, fontweight='bold')

panel_idx = 0
for ci, ct in enumerate(CELLS):
    for ti, trt in enumerate(TREATS):
        ax = axes[ci][ti]
        sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
        if len(sub) < 4:
            continue

        all_tps = sorted(sub['Time Point'].unique(), key=time_sort)
        tps, meds, q1s, q3s = [], [], [], []
        for tp in all_tps:
            tp_data = sub[sub['Time Point'] == tp]['R_tj (Ohm)'].dropna()
            if len(tp_data) >= 2:
                tps.append(tp)
                meds.append(tp_data.median())
                q1s.append(tp_data.quantile(0.25))
                q3s.append(tp_data.quantile(0.75))

        x = np.arange(len(tps))
        for i in range(len(tps)):
            is_post = any(m in str(tps[i]) for m in ['22h', '25h', '28h', '31h'])
            fc = 'white' if is_post else TCOLORS[trt]
            ax.plot(x[i], meds[i], 'o', color=TCOLORS[trt], markersize=8,
                    markerfacecolor=fc, markeredgewidth=1.8)
        ax.plot(x, meds, '-', color=TCOLORS[trt], lw=1.5, alpha=0.6)
        ax.fill_between(x, q1s, q3s, color=TCOLORS[trt], alpha=0.1)

        # PEF line
        pef_at = None
        for i, tp in enumerate(tps):
            if '22h-45h' in str(tp):
                pef_at = i - 0.5
                break
        if pef_at is not None:
            ax.axvline(x=pef_at, color='red', linestyle='--', lw=2, alpha=0.6)
            ax.text(pef_at + 0.1, ax.get_ylim()[1]*0.95, 'PEF', fontsize=9,
                    color='red', fontweight='bold', va='top')

        short_labels = [str(t)[:10] for t in tps]
        ax.set_xticks(x)
        ax.set_xticklabels(short_labels, rotation=60, fontsize=6)
        ax.set_ylabel('R_tj (Ω)')
        ax.set_title(f'{ct} - {trt}')
        ax.grid(True, alpha=0.2)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'pef_step_rtj_timecourse.png'))
plt.close(fig)
print('  -> pef_step_rtj_timecourse.png')


# ════════════════════════════════════════════════════════════════
# Print summary table
# ════════════════════════════════════════════════════════════════
print('\nPEF 步进效应汇总 (10h-33h -> 22h-45h+):')
print('=' * 75)
for ct in CELLS:
    for trt in TREATS:
        sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
        pre = sub[sub['Time Point'] == PRE_PEF]
        post = sub[sub['Time Point'].isin(POST_PEF_TPS)]
        if len(pre) < 2 or len(post) < 2:
            continue
        print(f'\n{ct}-{trt}:')
        for param, label, threshold in [('R_tj (Ohm)', 'R_tj', -10),
                                         ('C_mem (nF)', 'C_mem', -20),
                                         ('R_ep (Ohm)', 'R_ep', 20),
                                         ('alpha_m', 'α_m', -5)]:
            p_m = pre[param].median()
            po_m = post[param].median()
            d = (po_m - p_m) / p_m * 100
            flag = ''
            if (param == 'R_tj (Ohm)' and d < threshold):
                flag = ' ← 电穿孔效应!'
            elif param == 'R_ep (Ohm)' and d > threshold:
                flag = ' ← 细胞脱落?'
            print(f'  {label:8s}: {p_m:.1f} -> {po_m:.1f} ({d:+.1f}%){flag}')

print(f'\n完成 -> {FIG_DIR}')
