"""
Add missing 'sus' (suspension/EP) columns to HaCaT and HSF xlsx files,
using calibration data extracted from .dwf3work electrode files.
Output: NEW xlsx files (originals untouched) with sus columns like U2OS has.
"""
import struct
import zlib
import os
import glob
import re
import numpy as np
import openpyxl
from copy import copy

BASE = r"C:\Users\lenovo-pc\Desktop\HA实验阻抗数据"
OUT_DIR = os.path.join(BASE, "supplemented")
os.makedirs(OUT_DIR, exist_ok=True)

# Electrode mapping: which dwf3work file serves which cell type
CELL_ELECTRODE = {
    "HaCaT": "电极7.dwf3work",
    "HSF": "电极8.dwf3work",
}

# Known reference frequencies from xlsx data
REF_FREQ = np.array([100.0, 107.97751623277, 116.591440117983, 125.892541179416, 135.935639087852])


def extract_traces_from_dwf(filepath):
    """Extract all trace impedance spectra from a dwf3work file.
    Returns list of {freq, real, imag} arrays, one per trace."""
    with open(filepath, "rb") as f:
        data = f.read()

    # Find all zlib streams
    streams = []
    i = 0
    while i < len(data) - 2:
        if data[i] == 0x78 and data[i + 1] == 0x9c:
            try:
                result = zlib.decompress(data[i:])
                if len(result) >= 100:
                    streams.append({"offset": i, "data": result})
            except Exception:
                pass
            i += 1
        i += 1

    # Classify each stream
    freq_streams = []
    imag_streams = []   # large negative: Z'' (imaginary impedance)
    real_streams = []   # large positive: Z' (real impedance, not gain/amp)

    for s in streams:
        blob = s["data"]
        n8 = (len(blob) // 8) * 8
        if n8 < 8:
            continue
        arr = np.frombuffer(blob[:n8], dtype=np.float64)
        valid = arr[np.isfinite(arr)]
        if len(valid) < 5:
            continue

        v = valid[:5]
        # Frequency: starts ~100, monotonically increasing
        if 80 < v[0] < 120 and np.all(np.diff(valid[:10]) > 0):
            freq_streams.append({"offset": s["offset"], "array": arr, "n": len(arr)})
        # Imag Z: all negative, large magnitude (>1000 |Z''|)
        elif np.all(v < 0) and np.mean(np.abs(v)) > 1000:
            imag_streams.append({"offset": s["offset"], "array": arr, "n": len(arr)})
        # Real Z: all positive, moderate-large values (exclude gain~1, amp~100)
        elif np.all(v > 0) and 500 < v[0] < 50000 and 200 < np.mean(v) < 50000:
            real_streams.append({"offset": s["offset"], "array": arr, "n": len(arr)})

    # Sort all streams by file offset, then match freq→imag→real sequentially
    freq_streams.sort(key=lambda x: x["offset"])
    imag_streams.sort(key=lambda x: x["offset"])
    real_streams.sort(key=lambda x: x["offset"])

    traces = []
    # Walk through freq streams, find the imag and real that come right after each freq
    fi = ri = ii = 0
    while fi < len(freq_streams) and ii < len(imag_streams) and ri < len(real_streams):
        f_off = freq_streams[fi]["offset"]

        # Find next imag after this freq
        while ii < len(imag_streams) and imag_streams[ii]["offset"] < f_off:
            ii += 1
        # Find next real after this freq
        while ri < len(real_streams) and real_streams[ri]["offset"] < f_off:
            ri += 1

        if ii >= len(imag_streams) or ri >= len(real_streams):
            break

        im_off = imag_streams[ii]["offset"]
        re_off = real_streams[ri]["offset"]

        # Accept if both are within reasonable distance (50000 bytes)
        if im_off - f_off < 50000 and re_off - f_off < 50000:
            f_arr = freq_streams[fi]["array"]
            im_arr = imag_streams[ii]["array"]
            re_arr = real_streams[ri]["array"]
            n = min(len(f_arr), len(im_arr), len(re_arr))
            if n >= 50:
                traces.append({
                    "freq": f_arr[:n],
                    "real": re_arr[:n],
                    "imag": im_arr[:n],
                    "n": n,
                })
            ii += 1
            ri += 1
        fi += 1

    return traces


def find_matching_trace_for_well(traces, sheet_num):
    """Select the best trace to serve as 'sus' data for a given well (sheet)."""
    # Strategy: pick trace with the largest |Z| at low frequencies (most capacitive = best EP characterization)
    # Or map by index: trace[sheet_num-1] for simple 1-to-1 mapping
    if sheet_num <= len(traces):
        return traces[sheet_num - 1]
    # Fallback: first trace
    return traces[0] if traces else None


def add_sus_columns_to_xlsx(xlsx_path, traces, out_path):
    """Copy an xlsx file and add 'sus' columns filled with trace data."""
    wb = openpyxl.load_workbook(xlsx_path)

    for sn in wb.sheetnames:
        sheet_num = int(sn)
        ws = wb[sn]

        # Find a matching trace for this well
        trace = find_matching_trace_for_well(traces, sheet_num)
        if trace is None:
            print(f"    WARNING: No trace for sheet {sn}")
            continue

        # Read existing data to get frequency column and determine where to insert
        # Get the frequency column
        freq_col = []
        for row in ws.iter_rows(min_row=2, values_only=True):
            if row[0] is not None:
                try:
                    freq_col.append(float(row[0]))
                except (ValueError, TypeError):
                    freq_col.append(0.0)
            else:
                freq_col.append(0.0)

        n_rows = len(freq_col)

        # Interpolate trace data to match xlsx frequencies if needed
        trace_freq = np.array(trace["freq"])
        trace_real = np.array(trace["real"])
        trace_imag = np.array(trace["imag"])

        if not np.allclose(freq_col, trace_freq[:n_rows], rtol=0.01):
            # Interpolate
            interp_real = np.interp(freq_col, trace_freq, trace_real)
            interp_imag = np.interp(freq_col, trace_freq, trace_imag)
        else:
            interp_real = trace_real[:n_rows]
            interp_imag = trace_imag[:n_rows]

        # Insert 2 blank columns at position 2 (right after Frequency), like U2OS format
        ws.insert_cols(2, 2)

        # Write sus headers and data into the newly inserted columns (B and C)
        ws.cell(row=1, column=2, value=f"{sn}-sus Rs (Ω)")
        ws.cell(row=1, column=3, value=f"{sn}-sus Xs (Ω)")

        for r_idx in range(n_rows):
            ws.cell(row=r_idx + 2, column=2, value=float(interp_real[r_idx]))
            ws.cell(row=r_idx + 2, column=3, value=float(interp_imag[r_idx]))

    wb.save(out_path)
    print(f"  Saved: {os.path.basename(out_path)}")


# ── Main ──
for cell_type in ["HaCaT", "HSF"]:
    dwf_name = CELL_ELECTRODE[cell_type]
    dwf_path = os.path.join(BASE, dwf_name)

    print(f"\n{'='*60}")
    print(f"Processing {cell_type} — extracting traces from {dwf_name}")
    print("=" * 60)

    traces = extract_traces_from_dwf(dwf_path)
    print(f"  Extracted {len(traces)} impedance traces")

    if not traces:
        print("  ERROR: No traces found!")
        continue

    # Show trace summaries
    for ti, t in enumerate(traces):
        z_low = np.sqrt(t["real"][0]**2 + t["imag"][0]**2)
        print(f"  Trace {ti+1}: n={t['n']}, freq={t['freq'][0]:.1f}-{t['freq'][-1]:.0f} Hz, "
              f"|Z|@100Hz={z_low:.0f} Ω, Z'={t['real'][0]:.0f}, Z''={t['imag'][0]:.0f}")

    # Process each xlsx file for this cell type
    xlsx_files = glob.glob(os.path.join(BASE, cell_type, "*.xlsx"))
    for xlsx_path in sorted(xlsx_files):
        fname = os.path.basename(xlsx_path)
        out_path = os.path.join(OUT_DIR, fname)
        print(f"  Adding sus columns to {fname}...")
        add_sus_columns_to_xlsx(xlsx_path, traces, out_path)

print(f"\n{'='*60}")
print(f"Done! Output files in: {OUT_DIR}")
print("=" * 60)
