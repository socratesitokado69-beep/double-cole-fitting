import re
import os
import numpy as np
import pandas as pd


def _find_column(df, patterns):
    for col in df.columns:
        col_lower = col.lower().strip()
        for pat in patterns:
            if re.search(pat, col_lower):
                return col
    return None


def discover_sweeps(filepath):
    """Return list of {sheet, rs_col, xs_col, time_label} for all sweeps in a file."""
    xl = pd.ExcelFile(filepath)
    sweeps = []
    for sheet in xl.sheet_names:
        df = pd.read_excel(filepath, sheet_name=sheet)
        rs_cols = [c for c in df.columns if re.search(r'\brs\b', str(c).lower())]
        xs_cols = [c for c in df.columns if re.search(r'\bxs\b', str(c).lower())]
        for rs_col in rs_cols:
            # Extract time label: e.g. "1-bef Rs (Ω)" → "bef"
            base = rs_col.strip()
            base = re.sub(r'\s*Rs\s*\(.*', '', base, flags=re.IGNORECASE).strip()
            # Strip well prefix: "1-bef" → "bef"
            time_label = re.sub(r'^\d+-', '', base)
            xs_col = re.sub(r'\bRs\b', 'Xs', rs_col, flags=re.IGNORECASE)
            if xs_col not in xs_cols:
                xs_col_candidates = [x for x in xs_cols if time_label in x]
                if xs_col_candidates:
                    xs_col = xs_col_candidates[0]
                else:
                    continue
            sweeps.append({
                'sheet': sheet,
                'rs_col': rs_col,
                'xs_col': xs_col,
                'time_label': time_label,
            })
    return sweeps


def load_sweep_data(filepath, sheet=0, rs_col=None, xs_col=None):
    if rs_col is not None and xs_col is not None:
        df = pd.read_excel(filepath, sheet_name=sheet)
    else:
        df = pd.read_excel(filepath)

    freq_col = _find_column(df, [
        r'freq', r'f\s*\(?\s*hz\s*\)?', r'^f$', r'^frequency$'
    ])
    z_real_col = rs_col or _find_column(df, [
        r"z'", r"zre", r"real", r"z_real", r"z'\s*\(", r"resistance", r"\brs\b"
    ])
    z_imag_col = xs_col or _find_column(df, [
        r"-?\s*z''", r"zim", r"imag", r"z_imag", r"reactance", r"\bxs\b", r"-?\s*z\""
    ])
    z_mag_col = _find_column(df, [
        r'\|z\|', r'z\s*\(', r'impedance', r'magnitude', r'\|z\|'
    ])
    phase_col = _find_column(df, [
        r'phase', r'theta', r'angle', r'phi'
    ])

    if freq_col is None:
        raise ValueError(
            f"Cannot identify frequency column in {filepath}. "
            f"Available columns: {list(df.columns)}"
        )

    freq = df[freq_col].values.astype(float)

    if z_real_col and z_imag_col:
        z_real = df[z_real_col].values.astype(float)
        z_imag = df[z_imag_col].values.astype(float)
        if np.nanmean(z_imag) > 0:
            z_imag = -z_imag
    elif z_mag_col and phase_col:
        z_mag = df[z_mag_col].values.astype(float)
        phase = df[phase_col].values.astype(float)
        if np.nanmax(np.abs(phase)) > 2 * np.pi:
            phase_rad = np.deg2rad(phase)
        else:
            phase_rad = phase
        z_real = z_mag * np.cos(phase_rad)
        z_imag = -z_mag * np.sin(phase_rad)
    else:
        found = []
        if z_real_col:
            found.append(f"Z' = '{z_real_col}'")
        if z_imag_col:
            found.append(f"Z'' = '{z_imag_col}'")
        if z_mag_col:
            found.append(f"|Z| = '{z_mag_col}'")
        if phase_col:
            found.append(f"Phase = '{phase_col}'")
        raise ValueError(
            f"Need either (Z' + Z'') or (|Z| + Phase) columns in {filepath}.\n"
            f"Found: {', '.join(found) if found else 'none'}\n"
            f"Available columns: {list(df.columns)}"
        )

    valid = ~(np.isnan(freq) | np.isnan(z_real) | np.isnan(z_imag))
    freq = freq[valid]
    z_real = z_real[valid]
    z_imag = z_imag[valid]

    sort_idx = np.argsort(freq)
    freq = freq[sort_idx]
    z_real = z_real[sort_idx]
    z_imag = z_imag[sort_idx]

    return freq, z_real, z_imag


def save_results(params, stderr, r_squared, sample_name, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    param_names = ['R_inf', 'R_0ep', 'tau_ep', 'alpha_ep', 'R_2', 'tau', 'alpha']
    derived = {
        'R_0': params[0] + params[4],
        'R_0_plus_R_0ep': params[0] + params[4] + params[1],
    }

    rows = []
    for i, name in enumerate(param_names):
        err = stderr[i] if stderr is not None else np.nan
        rows.append({'Parameter': name, 'Value': params[i], 'StdErr': err})
    for name, val in derived.items():
        rows.append({'Parameter': name, 'Value': val, 'StdErr': np.nan})
    rows.append({'Parameter': 'R_squared', 'Value': r_squared, 'StdErr': np.nan})

    df_out = pd.DataFrame(rows)
    out_path = os.path.join(output_dir, f'{sample_name}_params.xlsx')
    df_out.to_excel(out_path, index=False, engine='openpyxl')
    return out_path
