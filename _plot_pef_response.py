"""PEF electroporation response analysis.
Quantifies membrane parameter changes across the PEF intervention time window.
Uses R_0 (not R_2) as primary resistance metric to avoid EP-branch ambiguity.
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
FIG_DIR = os.path.join(OUTPUT, 'shi_style_figures')
os.makedirs(FIG_DIR, exist_ok=True)

df = pd.read_excel(os.path.join(OUTPUT, 'all_params_summary.xlsx'), engine='openpyxl')
for c in df.columns:
    if c not in ('Cell Type','Electrode','Time Point','Treatment','sample'):
        df[c] = pd.to_numeric(df[c], errors='coerce')

data = df[df['C_mem (nF)'].notna()]

CELLS = ['HaCaT', 'U2OS']
TREATS = ['C', 'P', 'PH']  # control, pulse only, pulse+heat
TCOLORS = {'C': '#333333', 'P': '#2ecc71', 'PH': '#9b59b6'}
CC = {'HaCaT': '#3498db', 'U2OS': '#2ecc71'}

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
                     'legend.fontsize': 7, 'figure.dpi': 150, 'savefig.dpi': 300,
                     'savefig.bbox': 'tight'})


# ════════════════════════════════════════════════════════════════
# FIGURE: PEF Response — R_0, R_2, C_mem pre vs post
# ════════════════════════════════════════════════════════════════
print('PEF 电穿孔响应分析图...')

# Define pre-PEF and post-PEF time points
# PEF intervention at ~22h
PRE_PEF_TPS = ['bef', '0h', '0h-23h', '1h-24h', '3h', '4h-27h',
               '6h', '7h-10h', '7h-30h', '9h', '10h-33h']
POST_PEF_TPS = ['22h-45h', '25h-48h', '28h-51h', '31h-54h', 'bef2-22h']
# Also have bef1-22h, bef-22h which are post-PEF

def time_sort(tp):
    tp = str(tp)
    if tp == 'bef': return -2
    if 'bef' in tp.lower() and '22h' in tp: return 900
    m = re.match(r'(\d+)', tp)
    return int(m.group(1)) if m else 999


PARAMS = [
    ('R_0 (Ohm)', 'R_0 (Ω)', '除EP外生物侧电阻'),
    ('R_2 (Ohm)', 'R_2 (Ω)', '膜电阻（离子通透阻力）'),
    ('C_mem (nF)', 'C_mem (nF)', '膜等效电容（膜面积指标）'),
    ('alpha', 'α', '弥散指数（细胞外空间形态）'),
]

fig, axes = plt.subplots(len(PARAMS), 2, figsize=(14, 16))
fig.suptitle('PEF 电穿孔响应：处理前后膜参数变化', fontsize=14, fontweight='bold')

for pi, (param, ylabel, description) in enumerate(PARAMS):
    for ci, ct in enumerate(CELLS):
        ax = axes[pi][ci]

        for trt in TREATS:
            sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
            if len(sub) < 4:
                continue

            # Aggregate per timepoint
            all_timepoints = sorted(sub['Time Point'].unique(), key=time_sort)
            tps, meds, q1s, q3s = [], [], [], []
            for tp in all_timepoints:
                tp_data = sub[sub['Time Point'] == tp][param].dropna()
                if len(tp_data) >= 2:
                    tps.append(tp)
                    meds.append(tp_data.median())
                    q1s.append(tp_data.quantile(0.25))
                    q3s.append(tp_data.quantile(0.75))

            if len(tps) < 2:
                continue

            # Color-code: pre-PEF points solid, post-PEF hollow
            x_pos = list(range(len(tps)))
            for i, tp in enumerate(tps):
                is_post = any(m in str(tp) for m in ['22h-45h','25h-48h','28h-51h','31h-54h','bef2-22h'])
                face_color = TCOLORS[trt] if not is_post else 'white'
                ax.plot(x_pos[i], meds[i], 'o', color=TCOLORS[trt],
                        markersize=7, markerfacecolor=face_color,
                        markeredgewidth=1.5, zorder=5)

            # Connect with lines
            ax.plot(x_pos, meds, '-', color=TCOLORS[trt], linewidth=1.2, alpha=0.7, label=trt)

            # Fill pre-PEF vs post-PEF region
            ax.plot(x_pos, q1s, ':', color=TCOLORS[trt], linewidth=0.5, alpha=0.3)
            ax.plot(x_pos, q3s, ':', color=TCOLORS[trt], linewidth=0.5, alpha=0.3)

        # PEF intervention line
        # Find where timepoints transition from pre to post
        sorted_tps = sorted(sub['Time Point'].unique(), key=time_sort)
        pef_idx = None
        for i, tp in enumerate(sorted_tps):
            if any(m in str(tp) for m in ['22h-45h','25h-48h','28h-51h']):
                pef_idx = i
                break
        if pef_idx is not None:
            ax.axvline(x=pef_idx - 0.5, color='red', linestyle='--', linewidth=2, alpha=0.7)
            ax.text(pef_idx - 0.3, ax.get_ylim()[1] * 0.95, 'PEF\n干预',
                    fontsize=8, color='red', fontweight='bold', va='top')

        # X labels
        short_labels = [str(t)[:10] for t in sorted_tps]
        ax.set_xticks(range(len(sorted_tps)))
        ax.set_xticklabels(short_labels, rotation=60, fontsize=6)

        ax.set_ylabel(ylabel)
        if pi == 0:
            ax.set_title(f'{ct}')
            ax.legend(ncol=3, fontsize=7, framealpha=0.8, loc='upper left')
        if pi == len(PARAMS) - 1:
            ax.set_xlabel('时间点（实心=处理前，空心=PEF处理后）')
        ax.grid(True, alpha=0.2)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig8_pef_response.png'))
plt.close(fig)
print('  -> shi_fig8_pef_response.png')


# ════════════════════════════════════════════════════════════════
# FIGURE: R_0 pre-post PEF bar chart
# ════════════════════════════════════════════════════════════════
print('PEF 前后 R_0 柱状对比图...')

fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
fig.suptitle('PEF 干预前后 R_0（生物侧电阻）变化', fontsize=13, fontweight='bold')

for ci, ct in enumerate(CELLS):
    ax = axes[ci]
    x_pos = np.arange(len(TREATS))
    width = 0.35

    for ti, trt in enumerate(TREATS):
        sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
        pre = sub[sub['Time Point'].isin(PRE_PEF_TPS)]['R_0 (Ohm)']
        post = sub[sub['Time Point'].isin(POST_PEF_TPS)]['R_0 (Ohm)']

        if len(pre) < 2 or len(post) < 2:
            continue

        pre_med, post_med = pre.median(), post.median()
        pre_q1, pre_q3 = pre.quantile(0.25), pre.quantile(0.75)
        post_q1, post_q3 = post.quantile(0.25), post.quantile(0.75)

        delta_pct = (post_med - pre_med) / pre_med * 100

        # Bar pair per treatment
        x0 = x_pos[ti] - width/2
        x1 = x_pos[ti] + width/2
        b1 = ax.bar(x0, pre_med, width, color=TCOLORS[trt], alpha=0.5, edgecolor='white')
        b2 = ax.bar(x1, post_med, width, color=TCOLORS[trt], alpha=0.9, edgecolor='white',
                     hatch='//' if delta_pct < -5 else '')

        # Error bars
        ax.plot([x0, x0], [pre_q1, pre_q3], 'k-', linewidth=0.8)
        ax.plot([x1, x1], [post_q1, post_q3], 'k-', linewidth=0.8)

        # Annotation
        color = 'green' if delta_pct < -5 else ('red' if delta_pct > 5 else '#666')
        sign = '' if delta_pct <= 0 else '+'
        ax.text(x1, post_med * 1.05, f'{sign}{delta_pct:.0f}%', fontsize=9,
                ha='center', fontweight='bold', color=color)

    ax.set_xticks(x_pos)
    ax.set_xticklabels([f'{t}\npre n={len(data[(data["Cell Type"]==ct)&(data["Treatment"]==t)&data["Time Point"].isin(PRE_PEF_TPS)])}\npost n={len(data[(data["Cell Type"]==ct)&(data["Treatment"]==t)&data["Time Point"].isin(POST_PEF_TPS)])}' for t in TREATS], fontsize=7)
    ax.set_ylabel('R_0 (Ω)')
    ax.set_title(f'{ct}')
    ax.grid(True, alpha=0.2, axis='y')
    ax.legend([b1, b2], ['PEF处理前', 'PEF处理后'], fontsize=8, framealpha=0.8)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, 'shi_fig9_pef_r0_bar.png'))
plt.close(fig)
print('  -> shi_fig9_pef_r0_bar.png')


# ════════════════════════════════════════════════════════════════
# Print PEF effect summary
# ════════════════════════════════════════════════════════════════
print('\nPEF 效应汇总（pre: 10h-33h, post: 22h-45h）:')
print('=' * 80)
for ct in CELLS:
    for trt in TREATS:
        sub = data[(data['Cell Type'] == ct) & (data['Treatment'] == trt)]
        pre_all = sub[sub['Time Point'].isin(PRE_PEF_TPS)]
        post_all = sub[sub['Time Point'].isin(POST_PEF_TPS)]

        if len(pre_all) < 4 or len(post_all) < 4:
            continue

        for param, label in [('R_0 (Ohm)','R_0'), ('R_2 (Ohm)','R_2'), ('C_mem (nF)','C_mem'), ('alpha','α')]:
            pre_v = pre_all[param].median()
            post_v = post_all[param].median()
            delta = (post_v - pre_v) / pre_v * 100
            flag = ' ⚠️ 穿孔效应' if (label == 'R_2' and delta < -10) or (label == 'C_mem' and abs(delta) > 20) else ''
            print(f'{ct:6s} {trt:3s} {label:6s}: {pre_v:.1f} -> {post_v:.1f} ({delta:+.1f}%){flag}')

print('\n完成')
