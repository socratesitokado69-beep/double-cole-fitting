"""RC circuit parameter diagnostic plots — with quality-gated data."""
import sys, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# CJK font support
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

OUT = r'e:\Projects\double-cole-fitting\output'
FIG = os.path.join(OUT, 'figures')
os.makedirs(FIG, exist_ok=True)

# Try main file, fall back to _NEW
fpath = os.path.join(OUT, 'all_params_summary.xlsx')
if not os.path.exists(fpath):
    fpath = os.path.join(OUT, 'all_params_summary_NEW.xlsx')
df = pd.read_excel(fpath)
for c in df.columns[4:]:
    df[c] = pd.to_numeric(df[c], errors='coerce')

plt.rcParams.update({'font.size':9, 'axes.titlesize':10, 'axes.labelsize':9,
                     'legend.fontsize':7, 'figure.dpi':150, 'savefig.dpi':300,
                     'savefig.bbox':'tight'})
COLORS = {'C':'#333333','CS':'#e74c3c','H':'#3498db','P':'#2ecc71','PH':'#9b59b6'}
CELLS = ['HaCaT','HSF','U2OS']
TREATS = ['C','CS','H','P','PH']
CC = {'HaCaT':'#3498db','HSF':'#e74c3c','U2OS':'#2ecc71'}

# Use only sweeps with valid RC for membrane plots
rc_ok = df[df['C_mem (nF)'].notna()]
ep_ok = df[df['C_ep (uF)'].notna()]

# ============================================================
# FIG 1: C_mem vs R_2 — with quality gate overlay
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
fig.suptitle('膜RC参数: C_mem vs R_2（灰色=已屏蔽）', fontsize=13)
for i, ct in enumerate(CELLS):
    ax = axes[i]
    sub_ok = rc_ok[rc_ok['Cell Type'] == ct]
    sub_bad = df[(df['Cell Type'] == ct) & (df['C_mem (nF)'].isna())]
    for trt in TREATS:
        tdf = sub_ok[sub_ok['Treatment'] == trt]
        if len(tdf) == 0: continue
        ax.scatter(tdf['R_2 (Ohm)'], tdf['C_mem (nF)'],
                   c=COLORS[trt], label=trt, alpha=0.5, s=12, edgecolors='none')
    # Masked sweeps in gray
    if len(sub_bad) > 0:
        ax.scatter(sub_bad['R_2 (Ohm)'], [0.05]*len(sub_bad),
                   c='gray', marker='x', s=30, alpha=0.8, label='已屏蔽')
    # Constant tau lines
    x = np.logspace(1, 4, 100)
    for tau_us, ls in [(1e-6,'--'),(5e-6,'--'),(2e-5,'--'),(1e-4,'--')]:
        ax.plot(x, tau_us/x*1e9, 'k', linestyle=ls, linewidth=0.5, alpha=0.2)
        if tau_us == 5e-6:
            ax.annotate(f'{tau_us*1e6:.0f}μs', (x[-1], tau_us/x[-1]*1e9),
                        fontsize=6, alpha=0.4, va='center')
    # Quality gate boundaries
    ax.axvline(x=30, color='gray', linestyle=':', alpha=0.5, linewidth=0.8)
    ax.axvline(x=5000, color='gray', linestyle=':', alpha=0.5, linewidth=0.8)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlabel('R_2 (Ω)'); ax.set_ylabel('C_mem (nF)')
    ax.set_title(f'{ct} (n={len(sub_ok)})')
    ax.legend(fontsize=6, markerscale=2); ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc01_cmem_vs_r2.png'))
plt.close(fig)

# ============================================================
# FIG 2: EP_ratio histogram — bio signal visibility
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
fig.suptitle('电极极化抑制比: EP_ratio = R_0 / R_total', fontsize=13)
for i, ct in enumerate(CELLS):
    ax = axes[i]
    sub = df[df['Cell Type'] == ct]
    ax.hist(sub['EP_ratio'], bins=50, color=CC[ct], alpha=0.7, edgecolor='white')
    ax.axvline(x=0.1, color='red', linestyle='--', alpha=0.5, label='10% 生物信号')
    ax.axvline(x=0.01, color='orange', linestyle='--', alpha=0.5, label='1% 生物信号')
    ax.set_xlabel('EP_ratio（1=无EP, 0=全EP）'); ax.set_ylabel('计数')
    med = sub['EP_ratio'].median()
    ax.set_title(f'{ct}（中位数={med:.4f}）')
    ax.legend(fontsize=6); ax.grid(True, alpha=0.3, axis='y')
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc02_ep_ratio_hist.png'))
plt.close(fig)

# ============================================================
# FIG 3: fc_mem histogram — gated data only
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(14, 4))
fig.suptitle('膜特征频率 fc_mem（RC门控后）', fontsize=13)
for i, ct in enumerate(CELLS):
    ax = axes[i]
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    vals = sub['fc_mem (kHz)'].dropna()
    if len(vals) == 0: continue
    ax.hist(vals, bins=np.logspace(np.log10(max(0.1, vals.min())),
            np.log10(vals.max()), 30), color=CC[ct], alpha=0.7, edgecolor='white')
    ax.axvline(x=1, color='red', linestyle='--', alpha=0.5, linewidth=1)
    ax.axvline(x=1000, color='red', linestyle='--', alpha=0.5, linewidth=1)
    ax.set_xlabel('fc_mem (kHz)'); ax.set_ylabel('计数')
    ax.set_title(f'{ct}（中位数={vals.median():.1f} kHz, n={len(vals)}）')
    ax.set_xscale('log'); ax.grid(True, alpha=0.3, axis='y')
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc03_fc_mem_hist.png'))
plt.close(fig)

# ============================================================
# FIG 4: tau_ep vs tau — time constant separation
# ============================================================
fig, ax = plt.subplots(figsize=(7, 6))
ax.set_title('时间常数分离: τ_ep vs τ', fontsize=12)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax.scatter(sub['tau_ep (s)'], sub['tau (s)'], c=color, label=ct,
               alpha=0.3, s=8, edgecolors='none')
ax.plot([1e-6, 100], [1e-6, 100], 'k--', alpha=0.3, linewidth=0.5)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('τ_ep (s)'); ax.set_ylabel('τ (s)')
ax.legend(fontsize=8, markerscale=3); ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc04_tau_separation.png'))
plt.close(fig)

# ============================================================
# FIG 5: C_mem boxplot — gated, by treatment
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(14, 5))
fig.suptitle('膜电容 C_mem 按处理分组（RC门控后）', fontsize=13)
for i, ct in enumerate(CELLS):
    ax = axes[i]
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    data, labels = [], []
    for t in TREATS:
        d = sub[sub['Treatment']==t]['C_mem (nF)'].dropna().values
        if len(d) > 0:
            data.append(d); labels.append(t)
    bp = ax.boxplot(data, tick_labels=[f'{l}\n(n={len(d)})' for l,d in zip(labels,data)],
                     patch_artist=True)
    for patch, trt in zip(bp['boxes'], labels):
        patch.set_facecolor(COLORS.get(trt,'#888')); patch.set_alpha(0.6)
    ax.set_title(f'{ct}'); ax.set_ylabel('C_mem (nF)'); ax.grid(True, alpha=0.3, axis='y')
    if len(data) > 0:
        all_vals = np.concatenate(data)
        q99 = np.percentile(all_vals, 99)
        ax.set_ylim(0, min(q99 * 1.5, 500))
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc05_cmem_boxplot.png'))
plt.close(fig)

# ============================================================
# FIG 6: R_0 vs R_total with EP_ratio color
# ============================================================
fig, ax = plt.subplots(figsize=(8, 7))
ax.set_title('电极极化贡献: R_0 vs R_total', fontsize=12)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    scatter = ax.scatter(sub['R_0 (Ohm)'], sub['R_total (Ohm)'],
               c=sub['EP_ratio'], cmap='RdYlGn', label=ct,
               alpha=0.5, s=10, edgecolors='none', vmin=0, vmax=1)
xr = [100, 10000]
ax.plot(xr, xr, 'k--', alpha=0.3, linewidth=0.5, label='R_0 = R_total（无EP）')
cbar = plt.colorbar(scatter, ax=ax, label='EP_ratio', shrink=0.8)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('R_0 (Ω) = R_inf + R_2'); ax.set_ylabel('R_total (Ω) = R_0 + R_0ep')
ax.legend(fontsize=8, markerscale=3); ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc06_ep_contribution.png'))
plt.close(fig)

# ============================================================
# FIG 7: C_mem histogram — gated, by cell type
# ============================================================
fig, ax = plt.subplots(figsize=(8, 4))
ax.set_title('膜电容 C_mem 分布（RC门控后）', fontsize=12)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax.hist(sub['C_mem (nF)'], bins=40, alpha=0.4, color=color,
            label=f'{ct}（n={len(sub)}, 中位数={sub["C_mem (nF)"].median():.1f} nF）')
ax.set_xlabel('C_mem (nF)'); ax.set_ylabel('计数')
ax.legend(fontsize=8); ax.grid(True, alpha=0.3, axis='y')
ax.set_xlim(0, 500)
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc07_cmem_hist.png'))
plt.close(fig)

# ============================================================
# FIG 8: Six-panel RC dashboard (gated data)
# ============================================================
fig = plt.figure(figsize=(14, 11))
fig.suptitle('RC电路参数诊断仪表板（质量门控后）', fontsize=14, fontweight='bold')

# 8a: C_mem vs R_2
ax1 = fig.add_subplot(2, 3, 1)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax1.scatter(sub['R_2 (Ohm)'], sub['C_mem (nF)'], c=color, label=ct,
                alpha=0.3, s=6, edgecolors='none')
x = np.logspace(1, 4, 100)
for tau_us in [1e-6, 5e-6, 2e-5, 1e-4]:
    ax1.plot(x, tau_us/x*1e9, 'k', linestyle='--', linewidth=0.5, alpha=0.2)
ax1.set_xscale('log'); ax1.set_yscale('log')
ax1.set_xlabel('R_2 (Ω)'); ax1.set_ylabel('C_mem (nF)')
ax1.set_title('C_mem vs R_2'); ax1.legend(fontsize=6, markerscale=3); ax1.grid(True, alpha=0.3)

# 8b: fc_mem histogram (log bins)
ax2 = fig.add_subplot(2, 3, 2)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    vals = sub['fc_mem (kHz)'].dropna()
    if len(vals) == 0: continue
    ax2.hist(vals, bins=np.logspace(np.log10(max(0.1, vals.min())),
            np.log10(vals.max()), 30), alpha=0.4, color=color, label=ct)
ax2.axvline(x=1, color='red', linestyle='--', alpha=0.4); ax2.axvline(x=1000, color='red', linestyle='--', alpha=0.4)
ax2.set_xscale('log'); ax2.set_xlabel('fc_mem (kHz)'); ax2.set_ylabel('计数')
ax2.set_title('fc_mem 特征频率'); ax2.legend(fontsize=7); ax2.grid(True, alpha=0.3, axis='y')

# 8c: tau_ep vs tau
ax3 = fig.add_subplot(2, 3, 3)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax3.scatter(sub['tau_ep (s)'], sub['tau (s)'], c=color, label=ct, alpha=0.3, s=6, edgecolors='none')
ax3.plot([1e-6,100],[1e-6,100],'k--',alpha=0.2,linewidth=0.5)
ax3.set_xscale('log'); ax3.set_yscale('log')
ax3.set_xlabel('τ_ep (s)'); ax3.set_ylabel('τ (s)')
ax3.set_title('τ_ep vs τ 时间常数分离'); ax3.grid(True, alpha=0.3)

# 8d: C_mem boxplot
ax4 = fig.add_subplot(2, 3, 4)
data = [rc_ok[rc_ok['Cell Type']==ct]['C_mem (nF)'].dropna().values for ct in CELLS]
bp = ax4.boxplot(data, tick_labels=[f'{ct}\n(n={len(d)})' for ct,d in zip(CELLS,data)],
                  patch_artist=True)
for patch, ct in zip(bp['boxes'], CELLS): patch.set_facecolor(CC[ct]); patch.set_alpha(0.6)
all_vals = np.concatenate([d for d in data if len(d)>0])
ax4.set_ylabel('C_mem (nF)'); ax4.set_title('C_mem 按细胞类型')
ax4.set_ylim(0, min(np.percentile(all_vals, 99)*1.5, 500)); ax4.grid(True, alpha=0.3, axis='y')

# 8e: EP_ratio boxplot
ax5 = fig.add_subplot(2, 3, 5)
data = [df[df['Cell Type']==ct]['EP_ratio'].dropna().values for ct in CELLS]
bp = ax5.boxplot(data, tick_labels=[f'{ct}\n(n={len(d)})' for ct,d in zip(CELLS,data)],
                  patch_artist=True)
for patch, ct in zip(bp['boxes'], CELLS): patch.set_facecolor(CC[ct]); patch.set_alpha(0.6)
ax5.set_ylabel('EP_ratio = R_0 / R_total'); ax5.set_title('生物信号占比 按细胞类型')
ax5.axhline(y=0.01, color='red', linestyle='--', alpha=0.4, label='1%')
ax5.legend(fontsize=6); ax5.grid(True, alpha=0.3, axis='y')

# 8f: R_0 vs R_total (log, colored by EP_ratio)
ax6 = fig.add_subplot(2, 3, 6)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax6.scatter(sub['R_0 (Ohm)'], sub['R_total (Ohm)'], c=color, label=ct,
                alpha=0.3, s=6, edgecolors='none')
ax6.plot([100,10000],[100,10000],'k--',alpha=0.2,linewidth=0.5)
ax6.set_xscale('log'); ax6.set_yscale('log')
ax6.set_xlabel('R_0 (Ω)'); ax6.set_ylabel('R_total (Ω)')
ax6.set_title('R_0 vs R_total'); ax6.grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc08_dashboard.png'))
plt.close(fig)

# ============================================================
# FIG 9: EP_ratio vs R_2 — where is bio signal measurable?
# ============================================================
fig, ax = plt.subplots(figsize=(8, 6))
ax.set_title('生物信号可见性: EP_ratio vs R_2', fontsize=12)
for ct, color in CC.items():
    sub = rc_ok[rc_ok['Cell Type'] == ct]
    ax.scatter(sub['R_2 (Ohm)'], sub['EP_ratio'], c=color, label=ct,
               alpha=0.4, s=10, edgecolors='none')
ax.axhline(y=0.1, color='red', linestyle='--', alpha=0.5, label='10% 生物信号')
ax.axhline(y=0.01, color='orange', linestyle='--', alpha=0.5, label='1% 生物信号')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('R_2 (Ω)'); ax.set_ylabel('EP_ratio = R_0 / R_total')
ax.legend(fontsize=8, markerscale=3); ax.grid(True, alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'rc09_ep_ratio_vs_r2.png'))
plt.close(fig)

print(f"Done: 9 RC diagnostic figures -> {FIG}")
for f in sorted(os.listdir(FIG)):
    if f.startswith('rc'):
        print(f"  {f}")
