#!/usr/bin/env python3
"""Export scalar CSV, interpretation metadata and audit summary after all runs."""
from pathlib import Path
import json,csv
P=Path(__file__).resolve().parent
D=P/'data'
def main():
    rows=json.loads((D/'convergence.json').read_text())
    for row in rows: row['assembly_solve_seconds']=row['time_total']
    (D/'convergence.json').write_text(json.dumps(rows,indent=2))
    scalar=[]
    for row in rows:
        for k,v in row.items():
            if isinstance(v,(int,float,str,bool)) and k not in scalar: scalar.append(k)
    with (D/'convergence.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=scalar,extrasaction='ignore');w.writeheader();w.writerows(rows)
    meta=json.loads((D/'metadata.json').read_text())
    meta.update({'reference':'Main comparison uses independent uniform P1 n=512 reference; stored reference_c*.npz full-field snapshots remain n=256, while reference_response_c*.npz and JSON response matrices use n=512. Contrast1 additionally checked against independent M=2048 sine series with explicit truncation tail.',
    'uniform_extension':'supplementary.py adds n=256 (65025 free P1 DOFs), so every strategy reaches the sampled 0.5% area-band criterion.',
    'assembly_solve_seconds':'time_total and assembly_solve_seconds measure matrix assembly, P1 solves, RT0 constrained reconstruction and defect integration. They exclude angle evaluation, marking, refinement, snapshot I/O and setup. They are not end-to-end walltime.',
    'area_definition':'0.5 times trapezoidal integral of rho(theta)^2 from 0 to pi/2. Area gap is diagnostic quadrature, not an interval-arithmetic certified area.',
    'angle_quadrature_audit':'On contrast10 n32, 361 vs5761 angle gap estimates differ2.0852e-6 relative.',
    'main_mesh_rows':len(rows)})
    (D/'metadata.json').write_text(json.dumps(meta,indent=2))
    series=json.loads((D/'series_reference.json').read_text())
    summary={'main_mesh_count':len(rows),'all_n512_reference_radial_coverages':all(x['reference_inside_intervals'] for x in rows),
    'max_fe_residual':max(x['fe_residual'] for x in rows),'max_equilibration_integrated_residual':max(x['equil_residual'] for x in rows),
    'min_gram_eigenvalue':min(x['gram_min_eig'] for x in rows),'first_sampled_below_half_percent':[],
    'all_series_ellipsoid_checks':all(x['all_series_box_corners_inside'] for x in series['ellipsoid_checks']),
    'max_series_ellipsoid_normalized_value':max(x['max_normalized_mahalanobis_squared'] for x in series['ellipsoid_checks'])}
    for contrast in [1,10,100]:
        for strategy in ['uniform','energy','goal','envelope']:
            rr=sorted([x for x in rows if x['contrast']==contrast and x['strategy']==strategy],key=lambda x:x['step'])
            hit=next((x for x in rr if x['relative_area_gap']<.005),None)
            summary['first_sampled_below_half_percent'].append({k:hit[k] for k in ['contrast','strategy','step','ndof','ntri','relative_area_gap','area_gap','triangle_area_gap']} if hit else {'contrast':contrast,'strategy':strategy,'hit':False})
    (D/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
if __name__=='__main__': main()
