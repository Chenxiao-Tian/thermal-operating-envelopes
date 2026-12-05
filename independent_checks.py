#!/usr/bin/env python3
"""Independent sine-series reference and covariance/certificate sanity checks."""
from __future__ import annotations
import json
import numpy as np
from skfem import asm
import fem_envelope as fe
D=fe.DATA

def sine_reference(M):
    n=np.arange(1,M+1,dtype=float)*np.pi
    denom=n[:,None]**2+n[None,:]**2
    coeff=[];norms=[]
    for box in np.vstack([fe.SOURCE_BOXES,fe.SENSOR_BOXES]):
        a,b,c,d=box;area=(b-a)*(d-c)
        ax=(np.cos(n*a)-np.cos(n*b))/n
        ay=(np.cos(n*c)-np.cos(n*d))/n
        coeff.append(2/area*ax[:,None]*ay[None,:])
        norms.append(1/area)
    norms=np.array(norms)
    retained=np.array([np.sum(q*q) for q in coeff])
    residual=np.maximum(norms-retained,0)
    # Every omitted index pair has eigenvalue >= pi^2[(M+1)^2+1].
    cutoff=np.pi**2*((M+1)**2+1)
    J=np.array([[np.sum(coeff[i]*coeff[2+j]/denom) for i in range(2)] for j in range(3)])
    E=np.sqrt(residual[2:,None]*residual[None,:2])/cutoff
    return {'M':M,'J':J.tolist(),'absolute_entry_tail_bound':E.tolist(),
            'remaining_L2_norm_squared':residual.tolist(),'omitted_eigenvalue_lower_bound':float(cutoff),
            'tail_bound_note':'Exact-arithmetic Parseval/Cauchy bound; trigonometric sums evaluated in IEEE double, not outward rounded.'}

def main():
    series=[sine_reference(M) for M in [512,1024,2048]]
    best=series[-1]; J=np.array(best['J']); E=np.array(best['absolute_entry_tail_bound'])
    angle=np.linspace(0,np.pi/2,361);W=np.column_stack([np.cos(angle),np.sin(angle)])
    true_mean=W@J.T; delta_mean=W@E.T
    true_cap_lower=np.min(fe.LIMITS[None]/(true_mean+delta_mean),axis=1)
    true_cap_upper=np.min(fe.LIMITS[None]/(true_mean-delta_mean),axis=1)
    checks=[]
    ellipsoid_checks=[]
    rows=json.loads((D/'convergence.json').read_text())
    for row in rows:
        if row['contrast']!=1: continue
        p=D/f'c1_{row["strategy"]}_s{row["step"]}.npz';s=np.load(p)
        center=W@s['C'].T
        R=.5*np.sqrt(np.einsum('ai,ij,aj->a',W,s['G'],W))[:,None]*np.sqrt(s['Z2'])[None]
        output_ok=bool(np.all(true_mean-delta_mean>=center-R-1e-12)&np.all(true_mean+delta_mean<=center+R+1e-12))
        cap_ok=bool(np.all(true_cap_lower>=s['cap_in']-1e-12)&np.all(true_cap_upper<=s['cap_out']+1e-12))
        for j in range(3):
            corners=np.array([[sx,sy] for sx in [-1,1] for sy in [-1,1]])*E[j][None]+J[j][None]
            delta=corners-s['C'][j][None]
            values=np.einsum('ai,ij,aj->a',delta,np.linalg.inv(s['G']),delta)/(.25*s['Z2'][j])
            ellipsoid_checks.append({'strategy':row['strategy'],'step':row['step'],'sensor':j+1,
                'max_normalized_mahalanobis_squared':float(values.max()),'all_series_box_corners_inside':bool(values.max()<=1)})
        checks.append({'strategy':row['strategy'],'step':row['step'],'ndof':row['ndof'],
                       'all_361x3_series_output_intervals_inside_fem_intervals':output_ok,
                       'all_361_series_capacity_intervals_inside_fem_intervals':cap_ok})
        row['series_reference_all_outputs_covered']=output_ok
        row['series_reference_all_capacities_covered']=cap_ok
        row['relative_center_output_error_series']=float(np.max(np.abs(np.array(row['C'])-J)/np.abs(J)))
        row['relative_raw_output_error_series']=float(np.max(np.abs(np.array(row['J'])-J)/np.abs(J)))
    np.savez_compressed(D/'series_reference_c1.npz',J=J,tail=E,angle=angle,cap_lower=true_cap_lower,cap_upper=true_cap_upper)
    (D/'series_reference.json').write_text(json.dumps({'series':series,'mesh_checks':checks,'ellipsoid_checks':ellipsoid_checks},indent=2))
    (D/'convergence.json').write_text(json.dumps(rows,indent=2))
    r=fe.solve_model(fe.make_mesh(32),10)
    T=np.array([[1.,1.],[1.,-1.]])
    WP=np.linalg.solve(T,W.T).T
    GP=T.T@r['G']@T;CP=r['C']@T
    mean=W@r['C'].T;meanP=WP@CP.T
    v=np.einsum('ai,ij,aj->a',W,r['G'],W)
    vP=np.einsum('ai,ij,aj->a',WP,GP,WP)
    # Compare stable residual integration with complementary energy identity.
    M=asm(fe.rt_mass,r['rt'],k=r['k'][:,None]*np.ones_like(r['p1'].dx)).tocsc()
    gram_identity=r['tau'].T@(M@r['tau'])-r['U'].T@(r['A']@r['U'])
    mass=r['p1'].dx.sum(axis=1)
    B=asm(fe.divergence,r['rt'],fe.Basis(r['mesh'],fe.ElementTriP0(),intorder=2)).tocsc()
    residual=B@r['tau']-r['fs']*mass[:,None]
    audit={'basis_T':T.tolist(),'max_abs_center_difference':float(np.max(np.abs(mean-meanP))),
           'max_abs_primal_variance_difference':float(np.max(np.abs(v-vP))),
           'transformed_coordinate_negative_count':int(np.count_nonzero(WP<0)),
           'gram_complementary_identity_max_abs_error':float(np.max(np.abs(gram_identity-r['all_gram']))),
           'primal_self_dual_compliance_identity_abs_errors':[float(abs(r['C'][i,i]-.5*r['G'][i,i]-r['J'][i,i])) for i in range(2)],
           'divergence_L2_residual_per_rhs':np.sqrt(np.sum(residual**2/mass[:,None],axis=0)).tolist(),
           'max_algebraic_center_correction':float(np.max(np.abs(r['algebraic_correction']))),
           'G_min_eigenvalue':float(np.linalg.eigvalsh(r['G']).min())}
    # Numerical angular integration check; still not a rigorous area quadrature bound.
    ev361=fe.envelope(r,361);ev5761=fe.envelope(r,5761)
    audit['area_gap_361']=ev361['area_gap'];audit['area_gap_5761']=ev5761['area_gap']
    audit['area_gap_relative_angular_difference']=abs(ev361['area_gap']-ev5761['area_gap'])/ev5761['area_gap']
    (D/'algebraic_audit.json').write_text(json.dumps(audit,indent=2))
    print(json.dumps({'best_series':best,'all_series_output_checks':all(x['all_361x3_series_output_intervals_inside_fem_intervals'] for x in checks),
                      'all_series_capacity_checks':all(x['all_361_series_capacity_intervals_inside_fem_intervals'] for x in checks),
                      'all_series_response_boxes_inside_ellipsoids':all(x['all_series_box_corners_inside'] for x in ellipsoid_checks),
                      'largest_normalized_ellipsoid_value':max(x['max_normalized_mahalanobis_squared'] for x in ellipsoid_checks),
                      'audit':audit},indent=2))

if __name__=='__main__': main()
