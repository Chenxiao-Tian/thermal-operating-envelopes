#!/usr/bin/env python3
"""Supplemental checks, finer references, uniform extension and source sweeps."""
from __future__ import annotations
import json,time
from pathlib import Path
import numpy as np
from scipy.sparse import bmat
from scipy.sparse.linalg import splu
from skfem import Basis,ElementTriP1,ElementTriP0,ElementTriRT0,asm
import fem_envelope as fe
D=fe.DATA

def exact_certificate():
    # -Delta u=1; u=0 on x=0,1; du/dn=0 on y=0,1.
    # Exact u=x(1-x)/2; J(u)=integral_Omega u=1/12.
    out=[]
    for n in [8,16,32,64]:
        mesh=fe.make_mesh(n)
        p1=Basis(mesh,ElementTriP1(),intorder=2)
        rt=Basis(mesh,ElementTriRT0(),intorder=2)
        p0=Basis(mesh,ElementTriP0(),intorder=2)
        one=np.ones_like(p1.dx)
        A=asm(fe.stiffness,p1,k=one).tocsc(); F=asm(fe.load,p1,f=one)
        dx=p1.get_dofs(lambda x: np.isclose(x[0],0)|np.isclose(x[0],1)).all()
        free=np.setdiff1d(np.arange(p1.N),dx)
        u=np.zeros(p1.N);u[free]=splu(A[free][:,free]).solve(F[free])
        M=asm(fe.rt_mass,rt,k=one).tocsc();B=asm(fe.divergence,rt,p0).tocsc();H=asm(fe.coupling,p1,rt).tocsc()
        zero_rt=rt.get_dofs(lambda x:np.isclose(x[1],0)|np.isclose(x[1],1)).all()
        rt_free=np.setdiff1d(np.arange(rt.N),zero_rt)
        Mf=M[rt_free][:,rt_free]; Bf=B[:,rt_free]
        K=bmat([[Mf,Bf.T],[Bf,None]],format='csc')
        area=p1.dx.sum(axis=1)
        sol=splu(K).solve(np.concatenate([-(H@u)[rt_free],area]))
        tau=np.zeros(rt.N);tau[rt_free]=sol[:len(rt_free)]
        defect=np.asarray(rt.interpolate(tau))+p1.interpolate(u).grad
        eta2=float(np.sum(np.sum(defect**2,axis=0)*p1.dx))
        Jh=float(F@u);C=Jh+.5*eta2;R=.5*eta2
        equil=B@tau-area
        out.append({'n':n,'ndof':len(free),'J_exact':1/12,'J_h':Jh,'center':C,'radius':R,
                    'lower':C-R,'upper':C+R,'exact_in_interval':bool(C-R<=1/12<=C+R),
                    'effectivity_energy_squared':eta2/(1/12-Jh),
                    'divergence_L2_residual':float(np.sqrt(np.sum(equil**2/area))),
                    'complementary_identity_abs_error':abs(eta2-(tau@(M@tau)-u@(A@u)))})
    (D/'exact_certificate.json').write_text(json.dumps(out,indent=2))
    print('exact_certificate',out,flush=True)

def update_references_and_uniform():
    rows=json.loads((D/'convergence.json').read_text())
    rows=[r for r in rows if not(r['strategy']=='uniform' and r['step']==4)]
    for contrast in [1.,10.,100.]:
        oldJ=np.load(D/f'reference_c{int(contrast)}.npz')['J']
        old={'J':oldJ.tolist(),'area':fe.reference_envelope(oldJ)['area']}
        ref=fe.solve_model(fe.make_mesh(512),contrast,certificate=False)
        env=fe.reference_envelope(ref['J'])
        rp={'n':512,'J':ref['J'].tolist(),'area':env['area'],'n_coarser':256,'J_coarser':old['J'],
            'max_relative_ref_change':float(np.max(np.abs(ref['J']-np.array(old['J']))/np.abs(ref['J']))),
            'area_relative_ref_change':float(abs(env['area']-old['area'])/env['area'])}
        (D/f'reference_c{int(contrast)}.json').write_text(json.dumps(rp,indent=2))
        # Keep n256 geometry snapshot for compact full-field figures, but update response metadata.
        np.savez_compressed(D/f'reference_response_c{int(contrast)}.npz',J=ref['J'],angle=env['angle'],cap=env['cap'],active=env['active'])
        print('finer_reference',contrast,rp,flush=True)
        for row in rows:
            if row['contrast']!=contrast: continue
            snap=np.load(D/f'c{int(contrast)}_{row["strategy"]}_s{row["step"]}.npz')
            row['reference_area']=env['area']
            row['reference_inside_intervals']=bool(np.all(env['cap']>=snap['cap_in']-1e-12)&np.all(env['cap']<=snap['cap_out']+1e-12))
            row['relative_center_output_error']=float(np.max(np.abs(np.array(row['C'])-ref['J'])/np.abs(ref['J'])))
            row['relative_raw_output_error']=float(np.max(np.abs(np.array(row['J'])-ref['J'])/np.abs(ref['J'])))
        # Uniform n256 allows all strategies to reach the same 0.5% sampled area-band criterion.
        res=fe.solve_model(fe.make_mesh(256),contrast)
        row=fe.serial_row(res,'uniform',4,contrast,ref)
        rows.append(row)
        fe.pack_snapshot(res,D/f'c{int(contrast)}_uniform_s4.npz')
        (D/'convergence.json').write_text(json.dumps(rows,indent=2))
        print('uniform_extension',contrast,row['ndof'],row['relative_area_gap'],flush=True)
    (D/'convergence.json').write_text(json.dumps(sorted(rows,key=lambda x:(x['contrast'],x['strategy'],x['step'])),indent=2))

def source_sweeps():
    original=(fe.SOURCE_BOXES.copy(),fe.SENSOR_BOXES.copy(),fe.N_SOURCE,fe.N_SENSOR,fe.LIMITS.copy())
    # Four isolated source footprints, all aligned to 1/16 coordinate lines.
    boxes=np.array([[3/16,5/16,10/16,12/16],[11/16,13/16,9/16,11/16],
                    [3/16,5/16,2/16,4/16],[11/16,13/16,1/16,3/16]])
    fe.SOURCE_BOXES=boxes;fe.SENSOR_BOXES=boxes.copy();fe.N_SOURCE=4;fe.N_SENSOR=4
    limits=np.array([.12,.10,.11,.09]);fe.LIMITS=limits
    rng=np.random.default_rng(20261205)
    W=rng.dirichlet(np.ones(4),size=2048)
    W=np.vstack([np.eye(4),W])
    ref=fe.solve_model(fe.make_mesh(256),10,certificate=False)
    exactcoef=ref['J']; exactmean=W@exactcoef.T
    capref=np.min(limits[None]/exactmean,axis=1)
    rows=[]
    for n in [16,32,64]:
        r=fe.solve_model(fe.make_mesh(n),10)
        mean=W@r['C'].T
        norms=np.sqrt(np.einsum('ai,ij,aj->a',W,r['G'],W))
        trinorm=W@np.sqrt(np.diag(r['G']))
        R=.5*norms[:,None]*np.sqrt(r['Z2'])[None]
        Rtri=.5*trinorm[:,None]*np.sqrt(r['Z2'])[None]
        ci=np.min(limits[None]/(mean+R),axis=1)
        co=np.min(np.where(mean>R,limits[None]/(mean-R),np.inf),axis=1)
        ti=np.min(limits[None]/(mean+Rtri),axis=1)
        to=np.min(np.where(mean>Rtri,limits[None]/(mean-Rtri),np.inf),axis=1)
        ratio=norms/trinorm
        row={'n':n,'ndof':r['ndof'],'ntri':r['ntri'],'sample_count':len(W),'reference_n':256,
             'gram_triangle_radius_ratio_min':float(ratio.min()),'gram_triangle_radius_ratio_median':float(np.median(ratio)),
             'gram_triangle_radius_ratio_max':float(ratio.max()),
             'median_radial_gap_gram':float(np.median((co-ci)/ci)),
             'median_radial_gap_triangle':float(np.median((to-ti)/ti)),
             'median_radial_gap_ratio':float(np.median((co-ci)/(to-ti))),
             'all_sampled_outputs_reference_covered':bool(np.all(exactmean>=mean-R-1e-12)&np.all(exactmean<=mean+R+1e-12)),
             'all_sampled_capacities_reference_covered':bool(np.all(capref>=ci-1e-12)&np.all(capref<=co+1e-12)),
             'J':r['J'].tolist(),'C':r['C'].tolist(),'G':r['G'].tolist(),'Z2':r['Z2'].tolist()}
        rows.append(row)
        np.savez_compressed(D/f'four_source_n{n}.npz',p=r['mesh'].p,t=r['mesh'].t,k=r['k'],U=r['U'],W=W,
                            C=r['C'],G=r['G'],Z2=r['Z2'],cap_in=ci,cap_out=co,cap_tri_in=ti,cap_tri_out=to,cap_reference=capref,ratio=ratio)
        print('four_source',row,flush=True)
    (D/'four_source.json').write_text(json.dumps({'source_boxes':boxes.tolist(),'sensor_boxes':boxes.tolist(),'limits':limits.tolist(),'seed':20261205,'rows':rows},indent=2))
    # Restore two sources; shift second footprint left by 2/16 to test overlap of influence.
    fe.SOURCE_BOXES,fe.SENSOR_BOXES,fe.N_SOURCE,fe.N_SENSOR,fe.LIMITS=(original[0].copy(),original[1].copy(),original[2],original[3],original[4].copy())
    fe.SOURCE_BOXES[1,:2]-=2/16;fe.SENSOR_BOXES[1,:2]-=2/16
    ref=fe.solve_model(fe.make_mesh(256),10,certificate=False)
    rows=[]
    for n in [16,32,64]:
        r=fe.solve_model(fe.make_mesh(n),10)
        row=fe.serial_row(r,'shifted_heater',0,10,ref)
        row['n']=n
        rows.append(row)
        fe.pack_snapshot(r,D/f'shifted_heater_n{n}.npz')
        print('shifted_heater',n,row['relative_area_gap'],row['area_gap']/row['triangle_area_gap'],flush=True)
    (D/'shifted_heater.json').write_text(json.dumps({'source_boxes':fe.SOURCE_BOXES.tolist(),'sensor_boxes':fe.SENSOR_BOXES.tolist(),'rows':rows},indent=2))
    # Restore defaults in this process for clarity.
    fe.SOURCE_BOXES,fe.SENSOR_BOXES,fe.N_SOURCE,fe.N_SENSOR,fe.LIMITS=(original[0].copy(),original[1].copy(),original[2],original[3],original[4].copy())

if __name__=='__main__':
    exact_certificate()
    update_references_and_uniform()
    source_sweeps()
