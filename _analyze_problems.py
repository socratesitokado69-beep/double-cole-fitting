import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import pandas as pd

df = pd.read_excel(r'e:\Projects\double-cole-fitting\output\all_params_summary.xlsx')

mask = df['qc_alpha_stuck'] | df['qc_low_r2'] | df['qc_boundary'] | df['qc_low_r2_mem']
problems = df[mask]
print(f'Total unique problem sweeps: {len(problems)}')
print()

print('By electrode:')
for elec in sorted(problems['Electrode'].unique()):
    sub = problems[problems['Electrode'] == elec]
    reasons = []
    if sub['qc_alpha_stuck'].sum(): reasons.append(f'alpha_stuck={sub["qc_alpha_stuck"].sum()}')
    if sub['qc_low_r2'].sum(): reasons.append(f'low_r2={sub["qc_low_r2"].sum()}')
    if sub['qc_boundary'].sum(): reasons.append(f'boundary={sub["qc_boundary"].sum()}')
    if sub['qc_low_r2_mem'].sum(): reasons.append(f'low_R2={sub["qc_low_r2_mem"].sum()}')
    print(f'  {elec}: {len(sub)} sweeps ({", ".join(reasons)})')

# Save problem list for re-fit script
problems[['Electrode','sheet','sample','R_squared','alpha','R_2 (Ohm)',
          'qc_alpha_stuck','qc_low_r2','qc_boundary','qc_low_r2_mem']].to_csv(
    r'e:\Projects\double-cole-fitting\_problems_list.csv', index=False)
print(f'\nSaved _problems_list.csv')
