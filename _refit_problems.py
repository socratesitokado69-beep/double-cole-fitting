"""Re-fit only problem electrodes using adaptive 2-pass strategy."""
import sys, os

PROJECT_ROOT = r'e:\Projects\double-cole-fitting'
sys.path.insert(0, PROJECT_ROOT)

import numpy as np
from src.io import load_sweep_data, discover_sweeps, save_results
from src.fitting import fit_double_cole, fit_sus_ep

TEMP_DATA = os.path.join(PROJECT_ROOT, 'temp_data')
OUTPUT_DIR = os.path.join(PROJECT_ROOT, 'output')

PROBLEM_ELECTRODES = [
    'HSF电极8-CS',
    'U2OS电极1-C',
    'U2OS电极2-PH',
    'U2OS电极3-P',
    'U2OS电极4-H',
    'U2OS电极5-CS',  # missing entirely
]


def process_file(filepath, output_dir):
    sweeps = discover_sweeps(filepath)
    if not sweeps:
        return 0

    sus_sweeps = [sw for sw in sweeps if sw['time_label'] == 'sus']
    bio_sweeps = [sw for sw in sweeps if sw['time_label'] != 'sus']

    # Fit sus for EP reference
    ep_refs = {}
    for sw in sus_sweeps:
        freq, z_real, z_imag = load_sweep_data(
            filepath, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col']
        )
        result = fit_sus_ep(freq, z_real, z_imag)
        r2_sus = result['r_squared']
        ep = result['params']
        tep_bound = 5000.0 / (np.pi * freq[0])
        at_bound = (ep[2] >= tep_bound * 0.99)
        print(f"  Sheet {sw['sheet']} sus EP: R_inf={ep[0]:.1f}, "
              f"R_0ep={ep[1]:.1f}, tau_ep={ep[2]:.4e}, "
              f"alpha_ep={ep[3]:.4f}, R^2={r2_sus:.6f}"
              + (" [tau_ep AT BOUND]" if at_bound else ""))
        sys.stdout.flush()
        if r2_sus >= 0.95 and not at_bound:
            ep_refs[sw['sheet']] = ep
        else:
            ep_refs[sw['sheet']] = None

    if not sus_sweeps:
        print("  WARNING: No 'sus' reference sweep, using heuristic p0")

    count = 0
    for i, sw in enumerate(bio_sweeps):
        freq, z_real, z_imag = load_sweep_data(
            filepath, sheet=sw['sheet'], rs_col=sw['rs_col'], xs_col=sw['xs_col']
        )
        ep_ref = ep_refs.get(sw['sheet'])
        sample_name = f"{sw['sheet']}_{sw['time_label']}"
        result = fit_double_cole(freq, z_real, z_imag, ep_ref=ep_ref)
        params = result['params']
        stderr = result['stderr']
        r_sq = result['r_squared']
        save_results(params, stderr, r_sq, sample_name, output_dir)
        count += 1
        if (i + 1) % 10 == 0:
            print(f"  {i + 1}/{len(bio_sweeps)} sweeps done...")
            sys.stdout.flush()
    return count


total = 0
for elec in PROBLEM_ELECTRODES:
    fp = os.path.join(TEMP_DATA, f'{elec}.xlsx')
    if not os.path.exists(fp):
        print(f"SKIP: {fp} not found")
        continue
    out_dir = os.path.join(OUTPUT_DIR, elec)
    print(f"\n{'='*50}")
    print(f"Re-fitting: {elec}")
    print(f"{'='*50}")
    sys.stdout.flush()
    n = process_file(fp, out_dir)
    print(f"  Done: {n} sweeps")
    sys.stdout.flush()
    total += n

print(f"\nTotal re-fitted: {total} sweeps")
sys.stdout.flush()
