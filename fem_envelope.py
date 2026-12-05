#!/usr/bin/env python3
"""Reproducible P1/RT0 heat-spreader operating-envelope experiment.

Floating-point implementation of exact-integration hypercircle bounds; this is
not interval-arithmetic verified computing. No external mesh/data dependency.
"""
from __future__ import annotations
import argparse, json, time, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse import bmat
from scipy.sparse.linalg import splu
import skfem
from skfem import MeshTri, Basis, ElementTriP1, ElementTriP0, ElementTriRT0, BilinearForm, LinearForm, asm
from skfem.helpers import dot, grad, div

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)

@BilinearForm
def stiffness(u,v,w): return w.k*dot(grad(u),grad(v))
@BilinearForm
def rt_mass(u,v,w): return dot(u,v)/w.k
@BilinearForm
def divergence(u,v,w): return div(u)*v
@BilinearForm
def coupling(u,v,w): return dot(grad(u),v)
@LinearForm
def load(v,w): return w.f*v

# All geometry is fitted by the initial 16 x 16 Cartesian triangulation.
SOURCE_BOXES=np.array([[3/16,5/16,10/16,12/16],[11/16,13/16,9/16,11/16]])
SENSOR_BOXES=np.array([[3/16,5/16,10/16,12/16],[11/16,13/16,9/16,11/16],[7/16,9/16,11/16,13/16]])
LIMITS=np.array([0.12,0.10,0.035])
N_SOURCE=2
N_SENSOR=3

def in_box(x,box):
    return (x[0]>box[0]-1e-12)&(x[0]<box[1]+1e-12)&(x[1]>box[2]-1e-12)&(x[1]<box[3]+1e-12)

def geometry(mesh,contrast=10.):
    x=mesh.p[:,mesh.t].mean(axis=1)
    path=((x[1]>4/16)&(x[1]<6/16)) | ((x[0]>7/16)&(x[0]<9/16)&(x[1]>4/16)&(x[1]<14/16))
    k=np.where(path,float(contrast),1.)
    fs=[]
    for b in np.vstack([SOURCE_BOXES,SENSOR_BOXES]):
        fs.append(in_box(x,b)/((b[1]-b[0])*(b[3]-b[2])))
    return k,np.array(fs).T

def make_mesh(n=16): return MeshTri.init_tensor(np.linspace(0,1,n+1),np.linspace(0,1,n+1))

def solve_model(mesh,contrast=10.,certificate=True):
    tic=time.perf_counter()
    p1=Basis(mesh,ElementTriP1(),intorder=2)
    k,fs=geometry(mesh,contrast)
    nq=p1.dx.shape[1]
    kval=k[:,None]*np.ones((1,nq))
    A=asm(stiffness,p1,k=kval).tocsc()
    F=np.column_stack([asm(load,p1,f=fs[:,i,None]*np.ones((1,nq))) for i in range(fs.shape[1])])
    bd=p1.get_dofs().all()
    free=np.setdiff1d(np.arange(p1.N),bd)
    fac=splu(A[free][:,free].tocsc())
    U=np.zeros((p1.N,fs.shape[1]))
    U[free]=fac.solve(F[free])
    fe_res=np.max(np.abs((A@U-F)[free]))
    J=F[:,N_SOURCE:].T@U[:,:N_SOURCE]
    result={'mesh':mesh,'k':k,'fs':fs,'U':U,'J':J,'p1':p1,'F':F,'A':A,'free':free,
            'nnode':int(p1.N),'ndof':int(len(free)),'ntri':int(mesh.t.shape[1]), 'fe_residual':float(fe_res)}
    result['time_primal_dual']=time.perf_counter()-tic
    if not certificate:
        result['time_total']=time.perf_counter()-tic
        return result
    tic_rt=time.perf_counter()
    rt=Basis(mesh,ElementTriRT0(),intorder=2)
    p0=Basis(mesh,ElementTriP0(),intorder=2)
    M=asm(rt_mass,rt,k=kval).tocsc()
    B=asm(divergence,rt,p0).tocsc()
    H=asm(coupling,p1,rt).tocsc()
    nt=mesh.t.shape[1]
    K=bmat([[M,B.T],[B,None]],format='csc')
    rhs_div=fs*p1.dx.sum(axis=1)[:,None]
    rhs=np.vstack([-H@U,rhs_div])
    rt_fac=splu(K)
    sol=rt_fac.solve(rhs)
    tau=sol[:rt.N]
    equil=np.max(np.abs(B@tau-rhs_div))
    constit=[]
    for i in range(fs.shape[1]):
        field=np.asarray(rt.interpolate(tau[:,i])) + kval[None]*p1.interpolate(U[:,i]).grad
        constit.append(field)
    # shape: right-hand-side, spatial component, element, quadrature point
    defects=np.array(constit)
    # Every product is a polynomial of degree <= 2 on each fitted triangle.
    all_gram_T=np.einsum('iceq,jceq,eq->eij',defects,defects,p1.dx/kval,optimize=True)
    all_gram=all_gram_T.sum(axis=0)
    G=all_gram[:N_SOURCE,:N_SOURCE]
    if np.linalg.eigvalsh(G).min() < -1e-12*max(1.,np.linalg.norm(G)):
        raise RuntimeError('The computed residual Gram matrix is not positive semidefinite.')
    Hcross=all_gram[N_SOURCE:,:N_SOURCE]
    Z2=np.diag(all_gram)[N_SOURCE:]
    algebraic_correction=U[:,N_SOURCE:].T@(F[:,:N_SOURCE]-A@U[:,:N_SOURCE])
    C=J+algebraic_correction+0.5*Hcross
    result.update({'rt':rt,'tau':tau,'defects':defects,'all_gram_T':all_gram_T,'all_gram':all_gram,
                   'G':G,'Z2':Z2,'C':C,'algebraic_correction':algebraic_correction,'equil_residual':float(equil),
                   'gram_min_eig':float(np.linalg.eigvalsh(G).min()),'time_flux':time.perf_counter()-tic_rt,
                   'time_total':time.perf_counter()-tic})
    return result

def envelope(res,nangle=361,mode='gram',limits=LIMITS):
    angle=np.linspace(0,np.pi/2,nangle)
    W=np.column_stack([np.cos(angle),np.sin(angle)])
    C=res['C'];G=res['G'];Z=np.sqrt(np.maximum(res['Z2'],0))
    mean=W@C.T
    if mode=='gram':
        primal=np.sqrt(np.maximum(np.einsum('ai,ij,aj->a',W,G,W),0))
    elif mode=='triangle':
        primal=W@np.sqrt(np.maximum(np.diag(G),0))
    else: raise ValueError(mode)
    radius=.5*primal[:,None]*Z[None]
    upper=mean+radius
    lower=mean-radius
    cand_in=np.where(upper>0,limits[None]/np.maximum(upper,1e-300),np.inf)
    cap_in=np.min(cand_in,axis=1)
    cand_out=np.where(lower>0,limits[None]/np.maximum(lower,1e-300),np.inf)
    cap_out=np.min(cand_out,axis=1)
    active_in=np.argmin(cand_in,axis=1)
    active_out=np.argmin(cand_out,axis=1)
    area_in=.5*np.trapezoid(cap_in**2,angle)
    area_out=.5*np.trapezoid(cap_out**2,angle)
    return {'angle':angle,'W':W,'mean':mean,'radius':radius,'primal_norm':primal,
            'cap_in':cap_in,'cap_out':cap_out,'active_in':active_in,'active_out':active_out,
            'area_in':float(area_in),'area_out':float(area_out),
            'area_gap':float(area_out-area_in),'relative_area_gap':float((area_out-area_in)/area_in),
            'max_relative_radial_gap':float(np.max((cap_out-cap_in)/cap_in))}

def reference_envelope(J,nangle=361,limits=LIMITS):
    angle=np.linspace(0,np.pi/2,nangle)
    W=np.column_stack([np.cos(angle),np.sin(angle)])
    cap=np.min(limits[None]/(W@J.T),axis=1)
    return {'angle':angle,'cap':cap,'area':float(.5*np.trapezoid(cap**2,angle)),
            'active':np.argmin(limits[None]/(W@J.T),axis=1)}

def indicator(res,strategy='envelope'):
    G_T=res['all_gram_T'][:,:N_SOURCE,:N_SOURCE]
    Z2_T=np.diagonal(res['all_gram_T'],axis1=1,axis2=2)[:,N_SOURCE:]
    if strategy=='energy':
        return np.trace(G_T,axis1=1,axis2=2)
    if strategy=='goal':
        # Balanced all-source, all-sensor product estimator allocation.
        Gii=np.maximum(np.diag(res['G']),1e-300)
        Z2=np.maximum(res['Z2'],1e-300)
        chi=np.zeros(len(G_T))
        for i in range(N_SOURCE):
            for m in range(N_SENSOR):
                # normalize by allowed temperature so goals are commensurate
                chi+=(.5*np.sqrt(Z2[m]/Gii[i])*G_T[:,i,i]+.5*np.sqrt(Gii[i]/Z2[m])*Z2_T[:,m])/LIMITS[m]
        return chi
    if strategy=='envelope':
        env=envelope(res,nangle=65)
        W=env['W']; U=env['primal_norm']; Z=np.sqrt(np.maximum(res['Z2'],0))
        mean=env['mean']; rad=env['radius']
        chi=np.zeros(len(G_T))
        # This is a heuristic differential allocation of radial BAND AREA.
        # It freezes interval centers and active constraints during marking.
        # Endpoint half weights are trapezoidal angular quadrature.
        qw=np.ones(len(W));qw[[0,-1]]=.5
        for a,w in enumerate(W):
            uk=max(U[a],1e-150)
            local_u=np.maximum(np.einsum('i,eij,j->e',w,G_T,w),0)
            for side,m in [('in',env['active_in'][a]),('out',env['active_out'][a])]:
                zk=max(Z[m],1e-150)
                denom=mean[a,m]+(rad[a,m] if side=='in' else -rad[a,m])
                if denom<=0: continue
                # d(0.5 lambda^2)/dR = t^2/(c +/- R)^3.
                sensitivity=LIMITS[m]**2/denom**3
                local_radius=.25*(zk/uk*local_u+uk/zk*Z2_T[:,m])
                chi+=qw[a]*sensitivity*local_radius
        return chi
    raise ValueError(strategy)

def doerfler(values,theta=.5):
    idx=np.argsort(values)[::-1]
    cut=np.searchsorted(np.cumsum(values[idx]),theta*values.sum())+1
    return idx[:max(1,cut)]

def pack_snapshot(res,path):
    env=envelope(res)
    tri=envelope(res,mode='triangle')
    np.savez_compressed(path,p=res['mesh'].p,t=res['mesh'].t,k=res['k'],fs=res['fs'],U=res['U'],J=res['J'],
                        G=res['G'],C=res['C'],Z2=res['Z2'],all_gram_T=res['all_gram_T'],
                        angle=env['angle'],cap_in=env['cap_in'],cap_out=env['cap_out'],
                        cap_tri_in=tri['cap_in'],cap_tri_out=tri['cap_out'],
                        indicator_envelope=indicator(res,'envelope'),indicator_goal=indicator(res,'goal'))

def serial_row(res,strategy,step,contrast,ref=None):
    env=envelope(res); tri=envelope(res,mode='triangle')
    row={key:res[key] for key in ['nnode','ndof','ntri','fe_residual','equil_residual','gram_min_eig','time_primal_dual','time_flux','time_total']}
    row.update({'strategy':strategy,'step':step,'contrast':contrast,'J':res['J'].tolist(),'C':res['C'].tolist(),'G':res['G'].tolist(),'Z2':res['Z2'].tolist()})
    for k in ['area_in','area_out','area_gap','relative_area_gap','max_relative_radial_gap']:
        row[k]=env[k];row['triangle_'+k]=tri[k]
    if ref is not None:
        capref=reference_envelope(ref['J'])['cap']
        row['reference_area']=reference_envelope(ref['J'])['area']
        row['reference_inside_intervals']=bool(np.all(capref>=env['cap_in']-1e-12)&np.all(capref<=env['cap_out']+1e-12))
        row['relative_center_output_error']=float(np.max(np.abs(res['C']-ref['J'])/np.abs(ref['J'])))
        row['relative_raw_output_error']=float(np.max(np.abs(res['J']-ref['J'])/np.abs(ref['J'])))
    return row

def verification():
    report={}
    # Exact affine harmonic solution: inhomogeneous Dirichlet, constant k.
    mesh=make_mesh(8);bas=Basis(mesh,ElementTriP1(),intorder=4)
    A=asm(stiffness,bas,k=np.ones_like(bas.dx)).tocsc()
    bd=bas.get_dofs().all();fr=np.setdiff1d(np.arange(bas.N),bd)
    exact=1+2*mesh.p[0]-3*mesh.p[1]
    u=np.zeros(bas.N);u[bd]=exact[bd]
    u[fr]=splu(A[fr][:,fr]).solve(-(A@u)[fr])
    report['affine_patch_max_nodal_error']=float(np.max(np.abs(u-exact)))
    # Smooth polynomial manufactured solution, quadrature degree >=4.
    # This tests P1 assembly/convergence only (no RT0 certificate claim).
    conv=[]
    for n in [8,16,32,64]:
        mesh=make_mesh(n);bas=Basis(mesh,ElementTriP1(),intorder=6)
        x=bas.global_coordinates()
        rhs=2*(x[0]*(1-x[0])+x[1]*(1-x[1]))
        A=asm(stiffness,bas,k=np.ones_like(bas.dx)).tocsc();F=asm(load,bas,f=rhs)
        bd=bas.get_dofs().all();fr=np.setdiff1d(np.arange(bas.N),bd)
        u=np.zeros(bas.N);u[fr]=splu(A[fr][:,fr]).solve(F[fr])
        uh=bas.interpolate(u)
        ue=x[0]*(1-x[0])*x[1]*(1-x[1])
        ge=np.array([(1-2*x[0])*x[1]*(1-x[1]),x[0]*(1-x[0])*(1-2*x[1])])
        l2=float(np.sqrt(np.sum((uh-ue)**2*bas.dx)))
        h1=float(np.sqrt(np.sum(np.sum((uh.grad-ge)**2,axis=0)*bas.dx)))
        conv.append({'n':n,'ndof':len(fr),'L2':l2,'H1_seminorm':h1})
    report['manufactured_convergence']=conv
    # Superposition against an independent combined RHS solve.
    r=solve_model(make_mesh(16),10)
    p=np.array([.37,.83]);A=r['A'];free=r['free'];F=r['F'][:,:2]@p
    uc=np.zeros(r['nnode']);uc[free]=splu(A[free][:,free]).solve(F[free])
    report['superposition_max_abs_error']=float(np.max(np.abs(uc-r['U'][:,:2]@p)))
    report['unit_source_integrals']=(r['fs'][:,:2]*r['p1'].dx.sum(axis=1)[:,None]).sum(axis=0).tolist()
    report['unit_sensor_integrals']=(r['fs'][:,2:]*r['p1'].dx.sum(axis=1)[:,None]).sum(axis=0).tolist()
    report['sample_J']=r['J'].tolist()
    report['sample_C']=r['C'].tolist()
    report['sample_G']=r['G'].tolist()
    report['sample_Z2']=r['Z2'].tolist()
    report['sample_equil_residual']=r['equil_residual']
    report['sample_fe_residual']=r['fe_residual']
    # Algebraic identity behind hypercircle center: total defect cross = mixed flux energy - FE energy.
    report['reciprocity_error']=float(abs(r['J'][0,1]-r['J'][1,0]))
    (DATA/'verification.json').write_text(json.dumps(report,indent=2))
    return report

def run(quick=False):
    print('verification',json.dumps(verification()),flush=True)
    all_rows=[]
    contrasts=[1.,10.,100.] if not quick else [10.]
    for contrast in contrasts:
        ref_n=256 if not quick else 128
        ref=solve_model(make_mesh(ref_n),contrast,certificate=False)
        ref2=solve_model(make_mesh(ref_n//2),contrast,certificate=False)
        refenv=reference_envelope(ref['J'])
        refreport={'n':ref_n,'J':ref['J'].tolist(),'area':refenv['area'],'n_coarser':ref_n//2,
                   'J_coarser':ref2['J'].tolist(),
                   'max_relative_ref_change':float(np.max(np.abs(ref['J']-ref2['J'])/np.abs(ref['J']))),
                   'area_relative_ref_change':float(abs(refenv['area']-reference_envelope(ref2['J'])['area'])/refenv['area'])}
        (DATA/f'reference_c{int(contrast)}.json').write_text(json.dumps(refreport,indent=2))
        np.savez_compressed(DATA/f'reference_c{int(contrast)}.npz',p=ref['mesh'].p,t=ref['mesh'].t,U=ref['U'][:,:2],k=ref['k'],J=ref['J'],angle=refenv['angle'],cap=refenv['cap'],active=refenv['active'])
        print('reference',contrast,refreport,flush=True)
        for strategy in ['uniform','energy','goal','envelope']:
            mesh=make_mesh(16)
            maxsteps=(4 if strategy=='uniform' else (7 if quick else 10))
            for step in range(maxsteps):
                res=solve_model(mesh,contrast)
                row=serial_row(res,strategy,step,contrast,ref)
                all_rows.append(row)
                tag=f'c{int(contrast)}_{strategy}_s{step}'
                pack_snapshot(res,DATA/f'{tag}.npz')
                (DATA/'convergence.json').write_text(json.dumps(all_rows,indent=2))
                print(tag,'dof',row['ndof'],'tri',row['ntri'],'gap',row['relative_area_gap'],'Gram/triangle',row['area_gap']/row['triangle_area_gap'],'seconds',row['time_total'],flush=True)
                if row['relative_area_gap']<.005 or mesh.t.shape[1]>35000: break
                mesh=mesh.refined() if strategy=='uniform' else mesh.refined(doerfler(indicator(res,strategy),.5))
    metadata={'date':'2026-12-05','python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'scipy':scipy.__version__,'skfem':skfem.__version__,
              'source_boxes':SOURCE_BOXES.tolist(),'sensor_boxes':SENSOR_BOXES.tolist(),'limits':LIMITS.tolist(),
              'geometry':'Unit square. Conductivity contrast in horizontal band 4/16<y<6/16 OR vertical branch 7/16<x<9/16 and 4/16<y<14/16; background 1.',
              'boundary':'Homogeneous Dirichlet on all four sides. Boundary flux DOFs are free in reconstruction.',
              'quadrature':'degree 2 exact for fitted piecewise constant data and RT0 defect products',
              'floating_point_caveat':'Algebraic solves use IEEE double, not outward-rounded interval arithmetic; enclosure is theoretically guaranteed under exact equilibration and integration.',
              'marking':'Doerfler bulk fraction 0.5; conforming skfem adaptive triangle refinement.',
              'angle_quadrature':'65 equally spaced angles for marking, 361 for reported areas; trapezoidal rule.'}
    (DATA/'metadata.json').write_text(json.dumps(metadata,indent=2))
    return all_rows

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--quick',action='store_true');ap.add_argument('--verify-only',action='store_true');args=ap.parse_args()
    if args.verify_only: print(json.dumps(verification(),indent=2))
    else: run(args.quick)
