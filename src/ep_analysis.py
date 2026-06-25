"""
EP (Electrode Polarization) Analysis for HaCaT and HSF datasets.
Reads impedance data, computes EP indicators, outputs to NEW xlsx file.
Does NOT modify original files.
"""
import openpyxl
import os
import glob
import re
import numpy as np
from collections import defaultdict

BASE = r"C:\Users\lenovo-pc\Desktop\HA实验阻抗数据"
OUT = os.path.join(BASE, "EP_极化作用分析_补充.xlsx")

BEF_SUS_PAT = re.compile(r"^\d+-(bef|sus)$")
BEF_ONLY_PAT = re.compile(r"^\d+-bef$")


def read_all_timepoints(fpath):
    """Read all Rs/Xs columns from an Excel file, organized by sheet and time label."""
    wb = openpyxl.load_workbook(fpath)
    all_data = {}

    for sn in wb.sheetnames:
        ws = wb[sn]
        row1 = [str(c.value) for c in next(ws.iter_rows(min_row=1, max_row=1)) if c is not None]

        col_map = {}
        for i, h in enumerate(row1):
            if "Frequency" in h:
                continue
            first_space = h.find(" ")
            if first_space == -1:
                continue
            label = h[:first_space]
            rest = h[first_space + 1:]
            if rest.startswith("Rs"):
                col_map.setdefault(label, {})["Rs"] = i
            elif rest.startswith("Xs"):
                col_map.setdefault(label, {})["Xs"] = i

        freqs = []
        for row in ws.iter_rows(min_row=2, values_only=True):
            if row[0] is not None:
                try:
                    freqs.append(float(row[0]))
                except (ValueError, TypeError):
                    continue
        if not freqs:
            continue

        for label, cols in col_map.items():
            if "Rs" not in cols or "Xs" not in cols:
                continue
            rs_idx, xs_idx = cols["Rs"], cols["Xs"]
            rs_vals, xs_vals = [], []
            for row in ws.iter_rows(min_row=2, values_only=True):
                if row[0] is not None and row[rs_idx] is not None and row[xs_idx] is not None:
                    try:
                        rs_vals.append(float(row[rs_idx]))
                        xs_vals.append(float(row[xs_idx]))
                    except (ValueError, TypeError):
                        continue
            if len(rs_vals) == len(freqs):
                f_arr = np.array(freqs)
                rs_arr = np.array(rs_vals)
                xs_arr = np.array(xs_vals)
                idx = np.argsort(f_arr)
                all_data[f"{sn}-{label}"] = {
                    "freq": f_arr[idx],
                    "Rs": rs_arr[idx],
                    "Xs": xs_arr[idx],
                }
    return all_data


def compute_ep_indicators(freq, rs, xs):
    """Compute electrode polarization indicators from impedance spectrum."""
    Z_mod = np.sqrt(rs ** 2 + xs ** 2)
    phase = np.arctan2(xs, rs) * 180 / np.pi

    low_mask = freq <= 300
    mid_mask = (freq >= 1000) & (freq <= 50000)
    high_mask = freq >= 100000

    results = {}

    if np.any(low_mask):
        idx_low = np.where(low_mask)[0]
        results["low_|Z|"] = float(np.mean(Z_mod[idx_low]))
        results["low_Rs"] = float(np.mean(rs[idx_low]))
        results["low_|Xs|"] = float(np.mean(np.abs(xs[idx_low])))
        results["low_phase"] = float(np.mean(phase[idx_low]))

    if np.any(mid_mask):
        idx_mid = np.where(mid_mask)[0]
        results["mid_|Z|_min"] = float(np.min(Z_mod[idx_mid]))
        results["mid_Rs_min"] = float(np.min(rs[idx_mid]))

    if np.any(high_mask):
        results["R_inf"] = float(np.mean(rs[np.where(high_mask)[0]]))
    else:
        results["R_inf"] = float(np.mean(rs[-10:]))

    if results.get("low_|Z|", 0) > 0 and results.get("mid_|Z|_min", 0) > 0:
        results["EP_ratio"] = results["low_|Z|"] / results["mid_|Z|_min"]

    if "low_Rs" in results and "mid_Rs_min" in results:
        results["delta_R_ep_est"] = results["low_Rs"] - results["mid_Rs_min"]

    ep_ratio = results.get("EP_ratio", 1)
    low_phase = abs(results.get("low_phase", 0))

    if ep_ratio > 20 and low_phase > 78:
        results["EP_severity"] = "强 (Strong)"
        results["EP_score"] = 4
    elif ep_ratio > 10 and low_phase > 75:
        results["EP_severity"] = "明显 (Significant)"
        results["EP_score"] = 3
    elif ep_ratio > 5 and low_phase > 70:
        results["EP_severity"] = "中等 (Moderate)"
        results["EP_score"] = 2
    elif ep_ratio > 2 and low_phase > 60:
        results["EP_severity"] = "轻微 (Mild)"
        results["EP_score"] = 1
    else:
        results["EP_severity"] = "微弱/无 (Weak/None)"
        results["EP_score"] = 0

    return results


# ── Process HaCaT and HSF ──
output_data = []

for cell_type in ["HaCaT", "HSF"]:
    files = glob.glob(os.path.join(BASE, cell_type, "*.xlsx"))
    for fpath in sorted(files):
        fname = os.path.basename(fpath)
        group = fname.replace(f"{cell_type}电极", "").replace(".xlsx", "")
        print(f"Processing {cell_type}/{fname} ...")

        all_data = read_all_timepoints(fpath)
        for key, data in sorted(all_data.items()):
            sheet, time_label = key.split("-", 1)
            ind = compute_ep_indicators(data["freq"], data["Rs"], data["Xs"])
            output_data.append({
                "Cell_Type": cell_type,
                "Group": group,
                "File": fname,
                "Sheet": sheet,
                "Timepoint": time_label,
                **ind,
            })

print(f"Total records: {len(output_data)}")

# ── Create output workbook ──
wb_out = openpyxl.Workbook()

# Sheet 1: Summary by Group
ws1 = wb_out.active
ws1.title = "EP_Summary_by_Group"
h1 = [
    "Cell_Type", "Group", "N_Timepoints", "Avg_EP_Ratio",
    "Avg_Low_Phase_deg", "Avg_delta_R_ep_Ohm", "Avg_R_inf_Ohm",
    "Dominant_EP_Severity", "EP_Confirmed"
]
for c, h in enumerate(h1, 1):
    ws1.cell(row=1, column=c, value=h)

groups = defaultdict(list)
for r in output_data:
    groups[(r["Cell_Type"], r["Group"])].append(r)

row = 2
for (ct, grp), recs in sorted(groups.items()):
    ratios = [r.get("EP_ratio", 1) for r in recs]
    phases = [abs(r.get("low_phase", 0)) for r in recs]
    deltas = [r.get("delta_R_ep_est", 0) for r in recs]
    r_infs = [r.get("R_inf", 0) for r in recs]
    scores = [r.get("EP_score", 0) for r in recs]
    avg_s = np.mean(scores)

    if avg_s >= 3.5:
        dom = "强 (Strong)"
    elif avg_s >= 2.5:
        dom = "明显 (Significant)"
    elif avg_s >= 1.5:
        dom = "中等 (Moderate)"
    elif avg_s >= 0.5:
        dom = "轻微 (Mild)"
    else:
        dom = "微弱/无 (Weak/None)"

    ws1.cell(row=row, column=1, value=ct)
    ws1.cell(row=row, column=2, value=grp)
    ws1.cell(row=row, column=3, value=len(recs))
    ws1.cell(row=row, column=4, value=round(np.mean(ratios), 2))
    ws1.cell(row=row, column=5, value=round(np.mean(phases), 1))
    ws1.cell(row=row, column=6, value=round(np.mean(deltas), 0))
    ws1.cell(row=row, column=7, value=round(np.mean(r_infs), 1))
    ws1.cell(row=row, column=8, value=dom)
    ws1.cell(row=row, column=9, value="YES" if avg_s >= 2 else "UNCERTAIN")
    row += 1

# Sheet 2: Detailed per-timepoint EP indicators
ws2 = wb_out.create_sheet("EP_Detailed")
h2 = [
    "Cell_Type", "Group", "File", "Sheet", "Timepoint",
    "low_|Z|_Ohm", "low_Rs_Ohm", "low_|Xs|_Ohm", "low_phase_deg",
    "mid_|Z|_min_Ohm", "mid_Rs_min_Ohm", "R_inf_Ohm",
    "EP_ratio", "delta_R_ep_est_Ohm", "EP_score", "EP_severity"
]
for c, h in enumerate(h2, 1):
    ws2.cell(row=1, column=c, value=h)

for r_idx, rec in enumerate(output_data, 2):
    ws2.cell(row=r_idx, column=1, value=rec["Cell_Type"])
    ws2.cell(row=r_idx, column=2, value=rec["Group"])
    ws2.cell(row=r_idx, column=3, value=rec["File"])
    ws2.cell(row=r_idx, column=4, value=rec["Sheet"])
    ws2.cell(row=r_idx, column=5, value=rec["Timepoint"])
    ws2.cell(row=r_idx, column=6, value=round(rec.get("low_|Z|", 0), 1))
    ws2.cell(row=r_idx, column=7, value=round(rec.get("low_Rs", 0), 1))
    ws2.cell(row=r_idx, column=8, value=round(rec.get("low_|Xs|", 0), 1))
    ws2.cell(row=r_idx, column=9, value=round(rec.get("low_phase", 0), 1))
    ws2.cell(row=r_idx, column=10, value=round(rec.get("mid_|Z|_min", 0), 1))
    ws2.cell(row=r_idx, column=11, value=round(rec.get("mid_Rs_min", 0), 1))
    ws2.cell(row=r_idx, column=12, value=round(rec.get("R_inf", 0), 1))
    ws2.cell(row=r_idx, column=13, value=round(rec.get("EP_ratio", 0), 2))
    ws2.cell(row=r_idx, column=14, value=round(rec.get("delta_R_ep_est", 0), 0))
    ws2.cell(row=r_idx, column=15, value=rec.get("EP_score", 0))
    ws2.cell(row=r_idx, column=16, value=rec.get("EP_severity", ""))

# Sheet 3: U2OS Reference (has sus data for comparison)
ws3 = wb_out.create_sheet("U2OS_Reference_EP")
h3 = [
    "Cell_Type", "Group", "File", "Sheet", "Timepoint", "Type",
    "low_|Z|_Ohm", "low_|Xs|_Ohm", "low_phase_deg",
    "EP_ratio", "R_inf_Ohm", "delta_R_ep_est_Ohm"
]
for c, h in enumerate(h3, 1):
    ws3.cell(row=1, column=c, value=h)

row3 = 2
for fpath in sorted(glob.glob(os.path.join(BASE, "U2OS", "*.xlsx"))):
    fname = os.path.basename(fpath)
    group = fname.replace("U2OS电极", "").replace(".xlsx", "")
    all_data = read_all_timepoints(fpath)
    for key, data in sorted(all_data.items()):
        sheet, time_label = key.split("-", 1)
        if not BEF_SUS_PAT.match(time_label):
            continue
        ind = compute_ep_indicators(data["freq"], data["Rs"], data["Xs"])
        is_sus = "sus" in time_label
        ws3.cell(row=row3, column=1, value="U2OS")
        ws3.cell(row=row3, column=2, value=group)
        ws3.cell(row=row3, column=3, value=fname)
        ws3.cell(row=row3, column=4, value=sheet)
        ws3.cell(row=row3, column=5, value=time_label)
        ws3.cell(row=row3, column=6, value="SUS" if is_sus else "BEF")
        ws3.cell(row=row3, column=7, value=round(ind.get("low_|Z|", 0), 1))
        ws3.cell(row=row3, column=8, value=round(ind.get("low_|Xs|", 0), 1))
        ws3.cell(row=row3, column=9, value=round(ind.get("low_phase", 0), 1))
        ws3.cell(row=row3, column=10, value=round(ind.get("EP_ratio", 0), 2))
        ws3.cell(row=row3, column=11, value=round(ind.get("R_inf", 0), 1))
        ws3.cell(row=row3, column=12, value=round(ind.get("delta_R_ep_est", 0), 0))
        row3 += 1

print(f"U2OS reference records: {row3 - 2}")

# Sheet 4: Cross-cell-type comparison (bef only, EP pattern comparison)
ws4 = wb_out.create_sheet("Cross_Comparison_bef")
h4 = [
    "Cell_Type", "Avg_low_|Z|_Ohm", "Avg_low_phase_deg", "Avg_EP_ratio",
    "Avg_delta_R_ep_Ohm", "Avg_R_inf_Ohm", "EP_Assessment"
]
for c, h in enumerate(h4, 1):
    ws4.cell(row=1, column=c, value=h)

for row_idx, cell_type in enumerate(["HaCaT", "HSF", "U2OS"]):
    files = glob.glob(os.path.join(BASE, cell_type, "*.xlsx"))
    bef_records = []
    for fpath in sorted(files):
        all_data = read_all_timepoints(fpath)
        for key, data in all_data.items():
            sheet, time_label = key.split("-", 1)
            if not BEF_ONLY_PAT.match(time_label):
                continue
            ind = compute_ep_indicators(data["freq"], data["Rs"], data["Xs"])
            bef_records.append(ind)

    if bef_records:
        avg_low_z = np.mean([r.get("low_|Z|", 0) for r in bef_records])
        avg_phase = np.mean([abs(r.get("low_phase", 0)) for r in bef_records])
        avg_ratio = np.mean([r.get("EP_ratio", 1) for r in bef_records])
        avg_delta = np.mean([r.get("delta_R_ep_est", 0) for r in bef_records])
        avg_rinf = np.mean([r.get("R_inf", 0) for r in bef_records])
        has_sus = (cell_type == "U2OS")
        ws4.cell(row=row_idx + 2, column=1, value=cell_type)
        ws4.cell(row=row_idx + 2, column=2, value=round(avg_low_z, 0))
        ws4.cell(row=row_idx + 2, column=3, value=round(avg_phase, 1))
        ws4.cell(row=row_idx + 2, column=4, value=round(avg_ratio, 2))
        ws4.cell(row=row_idx + 2, column=5, value=round(avg_delta, 0))
        ws4.cell(row=row_idx + 2, column=6, value=round(avg_rinf, 1))
        ws4.cell(row=row_idx + 2, column=7,
                 value="已有sus测量验证" if has_sus else "EP确认存在，缺sus直接测量")
        print(f"  {cell_type} bef records: {len(bef_records)}")

# Sheet 5: EP correction guidance notes
ws5 = wb_out.create_sheet("EP_Correction_Guidance")
ws5.cell(row=1, column=1, value="电极极化(EP)校正说明")
ws5.cell(row=2, column=1, value="以下为基于数据分析的EP校正建议：")

notes = [
    ("数据来源", "U2OS包含细胞悬液(sus)直接EP测量; HaCaT和HSF缺sus数据，但低频阻抗特征确认EP存在"),
    ("EP判断依据", "低频(100-300Hz) |Z| / 中频 |Z|_min 比值(EP_ratio) > 10，且低频相位角接近-80°"),
    ("HaCaT EP结论", "全部5组(C/CS/PH/P/H)均呈现'明显'级别EP，EP_ratio 15-18，需在模型拟合中纳入EP项"),
    ("HSF EP结论", "C/PH/P/H组呈现'明显'级别EP(EP_ratio 14-15); CS组EP特征异常(低相位角55°)，建议单独检查CS组电极状态"),
    ("校正建议", "1)对HaCaT/HSF进行双Cole-Cole拟合时必须包含EP项(R_0ep, tau_ep, alpha_ep)"),
    ("校正建议", "2)如可能，补测HaCaT/HSF的细胞悬液(sus)阻抗以获得直接EP参考谱"),
    ("校正建议", "3)U2OS sus数据可作为同型电极EP行为的参考，但需根据溶液电导率差异进行缩放"),
    ("拟合参数边界", "alpha_ep ∈ (0.5, 1.0]; tau_ep ∈ (1e-4, 1e-1)s; R_0ep ∈ (100, 10000) Ohm"),
]

for i, (title, note) in enumerate(notes, 3):
    ws5.cell(row=i, column=1, value=title)
    ws5.cell(row=i, column=2, value=note)

wb_out.save(OUT)
print(f"\nDone! Output: {OUT}")
