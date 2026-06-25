import argparse
import os
import sys

import numpy as np

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, PROJECT_ROOT)

from src.io import load_sweep_data, discover_sweeps, save_results
from src.fitting import fit_double_cole, fit_sus_ep


def _process_sweep(freq, z_real, z_imag, sample_name, output_dir, ep_ref, no_plot):
    result = fit_double_cole(freq, z_real, z_imag, ep_ref=ep_ref)
    params = result['params']
    stderr = result['stderr']
    r_sq = result['r_squared']
    z_fit = result['Z_fit']

    save_results(params, stderr, r_sq, sample_name, output_dir)

    return {
        'sample': sample_name,
        'R_inf': params[0], 'R_0ep': params[1], 'tau_ep': params[2],
        'alpha_ep': params[3], 'R_2': params[4], 'tau': params[5],
        'alpha': params[6],
        'r_squared': r_sq,
    }


def _process_file(filepath, output_dir, no_plot):
    sweeps = discover_sweeps(filepath)
    if not sweeps:
        return []

    # Separate sus (EP reference) from biological sweeps
    sus_sweeps = [sw for sw in sweeps if sw['time_label'] == 'sus']
    bio_sweeps = [sw for sw in sweeps if sw['time_label'] != 'sus']

    # Group biological sweeps by sheet
    sheet_groups = {}
    for sw in bio_sweeps:
        sheet_groups.setdefault(sw['sheet'], []).append(sw)

    # Fit sus per sheet to get EP reference
    ep_refs = {}  # sheet -> (R_inf, R_0ep, tau_ep, alpha_ep) or None
    for sw in sus_sweeps:
        freq, z_real, z_imag = load_sweep_data(
            filepath, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col']
        )
        result = fit_sus_ep(freq, z_real, z_imag)
        r2_sus = result['r_squared']
        ep = result['params']
        # tau_ep max bound for sus fit: 5000/(pi * f_min)
        tep_bound = 5000.0 / (np.pi * freq[0])
        at_bound = (ep[2] >= tep_bound * 0.99)
        print(f"  Sheet {sw['sheet']} sus EP: R_inf={ep[0]:.1f}, "
              f"R_0ep={ep[1]:.1f}, tau_ep={ep[2]:.4e}, "
              f"alpha_ep={ep[3]:.4f}, R^2={r2_sus:.6f}"
              + (" [tau_ep AT BOUND]" if at_bound else ""))
        if r2_sus >= 0.95 and not at_bound:
            ep_refs[sw['sheet']] = ep
        else:
            ep_refs[sw['sheet']] = None
            if at_bound:
                print(f"    -> tau_ep at upper bound, using heuristic p0 for sheet {sw['sheet']}")

    if not sus_sweeps:
        print("  WARNING: No 'sus' reference sweep found, using heuristic p0")

    results = []
    for sw in bio_sweeps:
        freq, z_real, z_imag = load_sweep_data(
            filepath, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col']
        )
        ep_ref = ep_refs.get(sw['sheet'])
        sample_name = f"{sw['sheet']}_{sw['time_label']}"
        res = _process_sweep(freq, z_real, z_imag, sample_name, output_dir, ep_ref, no_plot)
        results.append(res)
    return results


def _collect_xlsx_files(input_dir):
    result = []
    for root, dirs, files in os.walk(input_dir):
        for f in files:
            if f.endswith('.xlsx') and not f.startswith('~$'):
                result.append(os.path.join(root, f))
    return sorted(result)


def _parse_cell_and_treatment(file_label):
    """Parse cell type and treatment from filename like 'HSF电极1-C'."""
    import re
    cell_map = {'HaCaT': 'HaCaT', 'HSF': 'HSF', 'U2OS': 'U2OS'}
    for key, val in cell_map.items():
        if file_label.startswith(key):
            m = re.search(r'电极\d+-(.+)$', file_label)
            treatment = m.group(1) if m else ''
            return val, treatment
    return file_label, ''


def main():
    parser = argparse.ArgumentParser(
        description='Double Cole-Cole fitting for BIS impedance data'
    )
    parser.add_argument(
        'input', nargs='?', default=None,
        help='Input .xlsx file or directory (default: auto-scan data/)'
    )
    parser.add_argument(
        '--output-dir', '-o', default='output',
        help='Output directory (default: output/)'
    )
    parser.add_argument(
        '--no-plot', action='store_true',
        help='Skip plot generation'
    )
    args = parser.parse_args()

    data_dir = os.path.join(PROJECT_ROOT, 'data')
    output_dir = os.path.join(PROJECT_ROOT, args.output_dir)

    if args.input is None:
        input_path = data_dir
    elif os.path.isabs(args.input):
        input_path = args.input
    else:
        input_path = os.path.join(PROJECT_ROOT, args.input)

    if os.path.isdir(input_path):
        xlsx_files = _collect_xlsx_files(input_path)
        if not xlsx_files:
            print(f"No .xlsx files found in {input_path}")
            return
        print(f"Found {len(xlsx_files)} file(s)")
    else:
        xlsx_files = [input_path]

    all_results = []
    for fp in xlsx_files:
        if os.path.isdir(input_path):
            rel = os.path.relpath(fp, input_path)
        else:
            rel = os.path.splitext(os.path.basename(fp))[0]
        file_label = os.path.splitext(os.path.basename(fp))[0]
        file_output_dir = os.path.join(output_dir, os.path.dirname(rel), file_label)

        print(f"\n{'='*60}")
        print(f"File: {rel}")
        print(f"{'='*60}")

        cell_type, treatment = _parse_cell_and_treatment(file_label)
        results = _process_file(fp, file_output_dir, args.no_plot)
        for r in results:
            r['file'] = rel
            r['label'] = file_label
            r['Cell Type'] = cell_type
            r['Electrode'] = file_label
            # Extract time point from sample name e.g. "1_bef" -> "bef"
            parts = r['sample'].split('_', 1)
            r['Time Point'] = parts[1] if len(parts) > 1 else r['sample']
            r['Treatment'] = treatment
        all_results.extend(results)

        n_ok = sum(1 for r in results if r['r_squared'] > 0.9)
        print(f"  Done: {len(results)} sweeps, {n_ok} with R^2 > 0.9")

    # Save consolidated summary
    import pandas as pd
    summary_path = os.path.join(output_dir, 'all_params_summary.xlsx')
    if all_results:
        df = pd.DataFrame(all_results)
        # Reorder columns
        col_order = ['Cell Type', 'Electrode', 'Time Point', 'Treatment',
                     'R_inf', 'R_0ep', 'tau_ep', 'alpha_ep',
                     'R_2', 'tau', 'alpha', 'r_squared',
                     'file', 'label', 'sample']
        df = df[[c for c in col_order if c in df.columns]]
        # Rename for clarity
        df = df.rename(columns={
            'R_inf': 'R_inf (Ohm)',
            'R_0ep': 'R_0ep (Ohm)',
            'tau_ep': 'tau_ep (s)',
            'R_2': 'R_2 (Ohm)',
            'tau': 'tau (s)',
            'r_squared': 'R_squared',
        })
        # Add QC flags
        df['qc_alpha_stuck'] = (
            (df['alpha'] >= 0.798) & (df['alpha'] <= 0.802) &
            (df['R_squared'] < 0.999)
        )
        df['qc_low_r2'] = df['R_squared'] < 0.99
        df['qc_boundary'] = (
            (df['alpha'] >= 0.999) | (df['alpha'] <= 0.101) |
            (df['alpha_ep'] >= 0.999) | (df['R_2 (Ohm)'] <= 0.1)
        )
        df['qc_low_r2_mem'] = df['R_2 (Ohm)'] < 30

        n_flagged = df['qc_alpha_stuck'].sum()
        n_low_r2 = df['qc_low_r2'].sum()
        n_boundary = df['qc_boundary'].sum()
        n_low_mem = df['qc_low_r2_mem'].sum()

        col_order = ['Cell Type', 'Electrode', 'Time Point', 'Treatment',
                     'R_inf (Ohm)', 'R_0ep (Ohm)', 'tau_ep (s)', 'alpha_ep',
                     'R_2 (Ohm)', 'tau (s)', 'alpha', 'R_squared',
                     'qc_alpha_stuck', 'qc_low_r2', 'qc_boundary', 'qc_low_r2_mem',
                     'file', 'label', 'sample']
        df = df[[c for c in col_order if c in df.columns]]

        df.to_excel(summary_path, index=False, engine='openpyxl')
        print(f"\n{'='*60}")
        print(f"All done: {len(all_results)} sweeps total")
        print(f"  alpha stuck at p0: {n_flagged}  |  R^2 < 0.99: {n_low_r2}")
        print(f"  boundary hits: {n_boundary}  |  R_2 < 30Ω: {n_low_mem}")
        print(f"Summary saved to: {summary_path}")


if __name__ == '__main__':
    main()
