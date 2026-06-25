"""
Parse .dwf3work electrode calibration files and extract EP (electrode polarization) data.
The open/short calibration in these files characterizes electrode parasitic impedance = the EP effect.
Output: new xlsx with the missing polarization data for HaCaT and HSF.
"""
import struct
import zlib
import os
import glob
import re
import numpy as np
import openpyxl
from openpyxl.styles import Font, Alignment

BASE = r"C:\Users\lenovo-pc\Desktop\HA实验阻抗数据"
OUT = os.path.join(BASE, "EP_极化作用数据_补充.xlsx")

# Known standard frequencies from xlsx data (first few values)
REF_FREQ = np.array([100.0, 107.97751623277, 116.591440117983, 125.892541179416, 135.935639087852])

def extract_all_zlib(data):
    """Extract all zlib streams from binary data."""
    streams = []
    i = 0
    while i < len(data) - 2:
        if data[i] == 0x78 and data[i + 1] == 0x9c:
            try:
                result = zlib.decompress(data[i:])
                if len(result) >= 100:
                    streams.append({"offset": i, "data": result, "size": len(result)})
            except Exception:
                pass
            i += 1
        i += 1
    return streams


def try_decode_array(blob):
    """Try float64 and float32 decoding, return best match."""
    # Trim to multiple of element size
    n64 = (len(blob) // 8) * 8
    n32 = (len(blob) // 4) * 4

    # Try float64
    if n64 >= 8:
        arr64 = np.frombuffer(blob[:n64], dtype=np.float64)
        valid64 = arr64[np.isfinite(arr64)]
        if len(valid64) > 0:
            if abs(valid64[0] - 100.0) < 1.0:
                return "float64", arr64

    # Try float32
    if n32 >= 4:
        arr32 = np.frombuffer(blob[:n32], dtype=np.float32)
        valid32 = arr32[np.isfinite(arr32)]
        if len(valid32) > 0:
            if abs(valid32[0] - 100.0) < 1.0:
                return "float32", arr32

    # Default: try float64 then float32
    if n64 >= 8:
        return "float64", np.frombuffer(blob[:n64], dtype=np.float64)
    elif n32 >= 4:
        return "float32", np.frombuffer(blob[:n32], dtype=np.float32)
    return "unknown", np.array([])


def classify_stream(arr):
    """Classify what kind of data a numpy array contains."""
    if len(arr) < 5:
        return "unknown"
    v = arr[:5]
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return "unknown"

    avg = np.mean(np.abs(v))
    # Frequency: starts near 100, monotonically increasing
    if 80 < v[0] < 120 and np.all(np.diff(v[:10]) > 0):
        return "frequency"
    # Imaginary impedance: large negative values
    if np.all(v < 0) and 1000 < avg < 200000:
        return "imag_Z"
    # Real impedance: large positive
    if np.all(v > 0) and 500 < v[0] < 50000 and 100 < avg < 50000:
        return "real_Z"
    # Gain: values near 1
    if np.all(np.abs(v - 1.0) < 5):
        return "gain"
    # Amplitude: values around 100-200
    if 50 < avg < 500 and np.all(v > 0):
        return "amplitude"
    return "other"


def find_matching_freq_streams(streams, ref_freq, tolerance=0.01):
    """Find streams whose frequency array matches the reference."""
    matches = []
    for s in streams:
        dtype, arr = try_decode_array(s["data"])
        if dtype == "unknown" or len(arr) < len(ref_freq):
            continue
        if np.allclose(arr[: len(ref_freq)], ref_freq, rtol=tolerance):
            matches.append({**s, "dtype": dtype, "array": arr})
    return matches


def parse_electrode_file(filepath):
    """Parse a dwf3work file and extract calibration data."""
    with open(filepath, "rb") as f:
        data = f.read()

    streams = extract_all_zlib(data)
    print(f"  Found {len(streams)} zlib streams")

    # Classify all streams
    classified = []
    for s in streams:
        dtype, arr = try_decode_array(s["data"])
        if len(arr) > 0:
            cat = classify_stream(arr)
            classified.append({**s, "dtype": dtype, "array": arr, "category": cat})

    # Find calibration frequency arrays matching REF_FREQ
    freq_streams = [c for c in classified if c["category"] == "frequency"]
    cal_freqs = find_matching_freq_streams(freq_streams, REF_FREQ)
    print(f"  Calibration frequency streams: {len(cal_freqs)}")

    # Use the first freq-matched stream as reference; find imag/real at nearby offsets
    imag_streams = [c for c in classified if c["category"] == "imag_Z"]
    real_streams = [c for c in classified if c["category"] == "real_Z"]
    print(f"  Imag Z streams: {len(imag_streams)}, Real Z streams: {len(real_streams)}")

    # Group into open and short by data magnitude
    # Open circuit: very large |Z| (MΩ range), mostly capacitive (large negative imag)
    # Short circuit: small |Z| (Ω range), mostly resistive
    # But for EP in bio-impedance, the key data is the electrode-solution interface

    # For this application, extract ALL imag/real pairs and their corresponding freqs
    return {
        "cal_freqs": cal_freqs,
        "imag_streams": imag_streams,
        "real_streams": real_streams,
        "all_classified": classified,
    }


# ── Parse files ──
electrode_data = {}
for fname in ["电极6.dwf3work", "电极7.dwf3work", "电极8.dwf3work"]:
    fpath = os.path.join(BASE, fname)
    print(f"\n{'='*60}")
    print(f"Parsing {fname} ({os.path.getsize(fpath)} bytes)")
    print("=" * 60)
    electrode_data[fname] = parse_electrode_file(fpath)

# ── Create output xlsx ──
wb = openpyxl.Workbook()

# Sheet 1: EP Calibration Data (Open/Short equivalent)
ws1 = wb.active
ws1.title = "EP_Calibration_Summary"

ws1.cell(row=1, column=1, value="电极极化(EP)校准数据提取说明").font = Font(bold=True)
notes = [
    "以下数据从 .dwf3work 原始仪器文件中提取的电极开路/短路(Open/Short)校准数据。",
    "这些数据表征了微电极本身的寄生阻抗，即电极极化(EP)效应的物理来源。",
    "在生物阻抗谱分析中，这些校准数据可用于补偿电极-溶液界面的非理想电容效应。",
    "",
    "文件映射关系:",
    "  电极6.dwf3work → 包含3组电极校准数据",
    "  电极7.dwf3work → HaCaT 实验对应电极校准",
    "  电极8.dwf3work → HSF 实验对应电极校准",
    "",
    "使用方法:",
    "  1. Open校准: Z_open = R_open + j*X_open (电极开路寄生阻抗)",
    "  2. Short校准: Z_short = R_short + j*X_short (电极短路串联阻抗)",
    "  3. EP修正公式: Z_corrected = (Z_measured - Z_short) / (1 - (Z_measured - Z_short)/Z_open)",
    "  4. 修正后的 Z_corrected 即可排除电极极化影响，用于双Cole-Cole模型拟合",
]
for i, note in enumerate(notes, 2):
    ws1.cell(row=i, column=1, value=note)

# Sheet 2: Extracted Calibration Data
ws2 = wb.create_sheet("Calibration_Data_Raw")

# Write headers
ws2.cell(row=1, column=1, value="Electrode_File")
ws2.cell(row=1, column=2, value="Stream_Type")
ws2.cell(row=1, column=3, value="Offset_in_File")
ws2.cell(row=1, column=4, value="Data_Size_Bytes")
ws2.cell(row=1, column=5, value="Num_Points")
ws2.cell(row=1, column=6, value="First_5_Values")

row = 2
for fname, edata in electrode_data.items():
    electrode_label = fname.replace(".dwf3work", "")
    all_streams = (
        edata["cal_freqs"] +
        edata["imag_streams"] +
        edata["real_streams"]
    )
    for s in all_streams:
        ws2.cell(row=row, column=1, value=electrode_label)
        ws2.cell(row=row, column=2, value=s["category"])
        ws2.cell(row=row, column=3, value=s["offset"])
        ws2.cell(row=row, column=4, value=s["size"])
        ws2.cell(row=row, column=5, value=len(s["array"]))
        preview = ", ".join(f"{v:.2f}" for v in s["array"][:5])
        ws2.cell(row=row, column=6, value=preview)
        row += 1

def _export_for_cell_type(ws, electrode_data, fname, label):
    """Export calibration data for a specific cell type."""
    if fname not in electrode_data:
        ws.cell(row=1, column=1, value=f"No data for {fname}")
        return

    edata = electrode_data[fname]

    ws.cell(row=1, column=1, value=f"{label} 电极极化校准数据").font = Font(bold=True)
    ws.cell(row=2, column=1, value="从原始仪器文件提取的 Open/Short 校准阻抗数据")

    # Headers
    headers = ["Frequency_Hz", "Z_real_Ohm", "Z_imag_Ohm", "|Z|_Ohm", "Phase_deg", "Source"]
    for c, h in enumerate(headers, 1):
        ws.cell(row=4, column=c, value=h)
        ws.cell(row=4, column=c).font = Font(bold=True)

    # Use cal_freqs as frequency basis, pair with imag/real
    cal_freqs = edata["cal_freqs"]
    imag_s = edata["imag_streams"]
    real_s = edata["real_streams"]

    row = 5
    pair_idx = 0

    # For each frequency stream, find the closest imag and real streams
    # (they should be at similar offsets in the file)
    for freq_s in cal_freqs:
        freq_arr = freq_s["array"]
        freq_offset = freq_s["offset"]

        # Find closest imag stream
        best_imag = min(imag_s, key=lambda x: abs(x["offset"] - freq_offset), default=None)
        best_real = min(real_s, key=lambda x: abs(x["offset"] - freq_offset), default=None)

        if best_imag is None or best_real is None:
            continue

        imag_arr = best_imag["array"]
        real_arr = best_real["array"]

        # Ensure matching lengths
        n = min(len(freq_arr), len(imag_arr), len(real_arr))
        if n < 10:
            continue

        # Determine if this is open or short based on magnitude
        z_mag = np.sqrt(real_arr[:10] ** 2 + imag_arr[:10] ** 2)
        avg_mag = np.mean(z_mag)
        source_type = "OPEN_cal" if avg_mag > 5000 else "SHORT_cal"

        # Write header for this pair
        ws.cell(row=row, column=1, value=f"--- {source_type} Pair {pair_idx + 1} ---")
        row += 1

        # Write data (limit to first 152 points to match xlsx format)
        write_n = min(n, 152)
        for i in range(write_n):
            zr = real_arr[i]
            zi = imag_arr[i]
            zm = np.sqrt(zr ** 2 + zi ** 2)
            ph = np.arctan2(zi, zr) * 180 / np.pi

            ws.cell(row=row + i, column=1, value=round(float(freq_arr[i]), 8))
            ws.cell(row=row + i, column=2, value=round(float(zr), 4))
            ws.cell(row=row + i, column=3, value=round(float(zi), 4))
            ws.cell(row=row + i, column=4, value=round(float(zm), 4))
            ws.cell(row=row + i, column=5, value=round(float(ph), 4))
            ws.cell(row=row + i, column=6, value=source_type)

        row += write_n + 1
        pair_idx += 1

    # Also add the raw stream data for all imag/real pairs
    row += 1
    ws.cell(row=row, column=1, value="所有 Imag Z 流 (原始)").font = Font(bold=True)
    row += 1
    for i, s in enumerate(imag_s):
        ws.cell(row=row, column=1, value=f"Imag_{i+1} (@offset {s['offset']})")
        arr = s["array"]
        for j, v in enumerate(arr[:152]):
            ws.cell(row=row + 1 + j, column=1, value=round(float(v), 4))
        row += min(len(arr), 152) + 1

    row += 1
    ws.cell(row=row, column=1, value="所有 Real Z 流 (原始)").font = Font(bold=True)
    row += 1
    for i, s in enumerate(real_s):
        ws.cell(row=row, column=1, value=f"Real_{i+1} (@offset {s['offset']})")
        arr = s["array"]
        for j, v in enumerate(arr[:152]):
            ws.cell(row=row + 1 + j, column=1, value=round(float(v), 4))
        row += min(len(arr), 152) + 1


# Sheet 3: EP Data for HaCaT (from 电极7)
ws3 = wb.create_sheet("HaCaT_EP_Data")
_export_for_cell_type(ws3, electrode_data, "电极7.dwf3work", "HaCaT")

# Sheet 4: EP Data for HSF (from 电极8)
ws4 = wb.create_sheet("HSF_EP_Data")
_export_for_cell_type(ws4, electrode_data, "电极8.dwf3work", "HSF")

# Sheet 5: Reference EP Data (from 电极6)
ws5 = wb.create_sheet("Reference_EP_Data")
_export_for_cell_type(ws5, electrode_data, "电极6.dwf3work", "Reference")

wb.save(OUT)
print(f"\nOutput saved to: {OUT}")
