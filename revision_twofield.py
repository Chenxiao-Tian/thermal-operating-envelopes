#!/usr/bin/env python3
"""Selective shared potential and divergence-free flux correction.

The executed algorithm uses one SPD potential or streamfunction RHS per mode.
On the simply connected square, curl(P1)/constants spans ker(div RT0). A single
independent KKT solve validates the streamfunction equivalence after selection.
No complete fine solution or fine flux snapshots are used for candidate ranking.
"""
from __future__ import annotations
from pathlib import Path
import argparse,json,time,csv
import numpy as np
from scipy.sparse import bmat,diags
from scipy.sparse.linalg import splu
from skfem import Basis,FacetBasis,ElementTriP1,ElementTriP0,ElementTriRT0,asm,BilinearForm,LinearForm
from skfem.helpers import dot,grad
import revision_engineering as eng
import revision_enrichment as enrich

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'data'/'revision_twofield';OUT.mkdir(parents=True,exist_ok=True)

@BilinearForm
def normal_mass(u,v,w):return dot(u,w.n)*dot(v,w.n)
@LinearForm
def target_normal(v,w):return w.target*dot(v,w.n)
@BilinearForm
def normal_curl(u,v,w):
    gu=grad(u)
    cn=gu[1]*w.n[0]-gu[0]*w.n[1]
    return cn*dot(v,w.n)

def prepare_flux(coarse,fine):
    """Fine flux operators and exact local normal-moment transfer; no solve."""
    start=time.perf_counter();mesh=fine['mesh'];order=fine['spec'].intorder
    rt=Basis(mesh,ElementTriRT0(),intorder=order)
    p0=Basis(mesh,ElementTriP0(),intorder=order)
    rtrace=FacetBasis(mesh,ElementTriRT0(),facets=fine['robin_facets'],intorder=order)
    Mbulk=asm(eng.bulk_flux_mass,rt,k=fine['kq']).tocsc()
    Mrobin=asm(eng.robin_flux_mass,rtrace,h=fine['h']).tocsc()
    M=(Mbulk+Mrobin).tocsc();B=asm(eng.divergence,rt,p0).tocsc()
    Hb=asm(eng.gradient_coupling,fine['p1'],rt).tocsc()
    Hr=asm(eng.trace_coupling,fine['trace'],rtrace).tocsc()
    H=(Hb-Hr).tocsc()
    Rb=np.column_stack([asm(eng.boundary_flux_rhs,rtrace,r=r,h=fine['h']) for r in fine['boundary_data']])
    op_seconds=time.perf_counter()-start
    tic=time.perf_counter();facets=np.arange(mesh.facets.shape[1])
    # RT0 normal traces and normal curls of P1 are constant on each edge.
    # One midpoint is therefore exact and avoids redundant point location.
    edge_rule=(np.array([[.5]]),np.array([1.]))
    afrt=FacetBasis(mesh,ElementTriRT0(),facets=facets,quadrature=edge_rule)
    afp1=FacetBasis(mesh,ElementTriP1(),facets=facets,quadrature=edge_rule)
    Nmass=asm(normal_mass,afrt).tocsc();Ndiag=Nmass.diagonal()
    if np.any(Ndiag<=0):raise ArithmeticError('Nonpositive normal trace mass')
    offdiag=Nmass-diags(Ndiag)
    offdiag_max=float(np.max(np.abs(offdiag.data))) if offdiag.nnz else 0.
    coords=afrt.global_coordinates();probes=coarse['rt'].probes(coords.reshape(2,-1))
    v=(probes@coarse['tau']).reshape((*coords.shape,coarse['tau'].shape[1]))
    normal=np.einsum('dfqi,dfq->fqi',v,afrt.normals)
    Tau=np.column_stack([asm(target_normal,afrt,target=normal[:,:,i])/Ndiag for i in range(coarse['tau'].shape[1])])
    transfer_seconds=time.perf_counter()-tic
    tic=time.perf_counter();Curl=diags(1/Ndiag)@asm(normal_curl,afp1,afrt)
    # Drop one scalar streamfunction vertex to remove its constant gauge.
    Z=Curl[:,1:].tocsc();L=(Z.T@M@Z).tocsc()
    curl_seconds=time.perf_counter()-tic
    balance=B@Tau-fine['f']*fine['p1'].dx.sum(axis=1)[:,None]
    BC=B@Z;ZH=Z.T@H[:,fine['free']]
    return dict(rt=rt,rt_trace=rtrace,M=M,B=B,H=H,Rb=Rb,Tau0=Tau,Z=Z,L=L,
         fine_rt_dofs=int(rt.N),fine_stream_dofs=int(L.shape[0]),fine_cells=int(B.shape[0]),
         operator_assembly_seconds=op_seconds,normal_transfer_seconds=transfer_seconds,curl_assembly_seconds=curl_seconds,
         setup_seconds=time.perf_counter()-start,normal_mass_offdiag_max=offdiag_max,
         transferred_flux_balance_max=float(np.max(np.abs(balance))),
         divergence_curl_max=float(np.max(np.abs(BC.data))) if BC.nnz else 0.,
         curl_potential_coupling_max=float(np.max(np.abs(ZH.data))) if ZH.nnz else 0.)

def direct_gram(U,Tau,fine,flux):
    bulk=[];boundary=[]
    for i in range(U.shape[1]):
        bulk.append(np.asarray(flux['rt'].interpolate(Tau[:,i]))+fine['kq'][None]*fine['p1'].interpolate(U[:,i]).grad)
        nt=np.sum(np.asarray(flux['rt_trace'].interpolate(Tau[:,i]))*flux['rt_trace'].normals,axis=0)
        boundary.append(fine['h']*fine['trace'].interpolate(U[:,i])-nt-fine['boundary_data'][i])
    x=np.array(bulk);y=np.array(boundary)
    return np.einsum('icev,jcev,ev->ij',x,x,fine['p1'].dx/fine['kq'],optimize=True)+np.einsum('ifv,jfv,fv->ij',y,y,fine['trace'].dx/fine['h'],optimize=True)

def capacity_candidate(kind,P,S,C,q,W,limits,initial_inner):
    ev=enrich.certificate(S,C,q,W,limits);best=None
    # Potential inner uses difference; flux inner uses sum.
    for side,active,base_sign in [('inner',ev['active_in'],-1.),('outer',ev['active_out'],1.)]:
        sign=base_sign if kind=='potential' else -base_sign
        denom=ev['upper'] if side=='inner' else ev['lower']
        for j,m in enumerate(active):
            e,z=ev['e'][j],ev['eta'][m]
            if e<=1e-15 or z<=1e-15 or denom[j,m]<=0:continue
            a=np.zeros(len(S));a[:q]=W[j]/e;a[q+m]=sign/z
            sensitivity=limits[m]/denom[j,m]**2/initial_inner[j]
            score=.25*e*z*max(0.,float(a@P@a))*sensitivity
            if best is None or score>best[0]:best=(score,a,j,int(m),side)
    if best is None or best[0]<1e-24:return None,dict(reason='No eligible active candidate on training set')
    score,a,j,m,side=best
    return a,dict(direction=int(j),sensor=m,side=side,proxy_score=float(score),kind=kind)

def selective_twofield(coarse,fine,flux,limits,reference,max_updates=26,audit_steps=(0,6,26)):
    """One combined RHS per attempt, fixed alternating potential/flux schedule.

    Returns metrics, reusable arrays and final fields. Only reference metrics
    receive `reference`; candidate selection does not access it.
    """
    start=time.perf_counter();q=fine['q'];free=fine['free'];K=fine['K'][free][:,free].tocsc()
    tic=time.perf_counter();transfer=coarse['p1'].probes(fine['mesh'].p).tocsr();U0=transfer@coarse['U'];U=U0.copy()
    transfer_potential_seconds=time.perf_counter()-tic
    tic=time.perf_counter();fk=splu(K);potential_factor_seconds=time.perf_counter()-tic
    tic=time.perf_counter();fl=splu(flux['L']);stream_factor_seconds=time.perf_counter()-tic
    S=coarse['all_gram'].copy();C=coarse['C'].copy();Tau=flux['Tau0'].copy()
    Wtr=enrich.directions(q,True);Wte=enrich.directions(q,False)
    initial_tr=enrich.certificate(S,C,q,Wtr,limits)['inner'];init=enrich.certificate(S,C,q,Wte,limits)
    initial_te=init['inner'];previous=init
    kp=[];kpk=[];zs=[];zsl=[];pot_coeff=[];flux_coeff=[]
    attempts={'potential':0,'flux':0};accepted={'potential':0,'flux':0};consecutive_stalls=0
    selection_seconds=0.;potential_solve_seconds=0.;flux_solve_seconds=0.;update_seconds=0.;evaluation_seconds=0.;audit_seconds=0.
    rows=[];snapshots=[];events=[];first_flux_candidate=None;max_direct_error=0.;max_direct_center_error=0.;max_balance=0.;max_orthogonality=0.
    phase=0;accepted_total=0
    while True:
        tic=time.perf_counter();ev=enrich.certificate(S,C,q,Wte,limits)
        row=enrich.metrics(ev,initial_te,Wte,reference)
        violation=max(0.,float(np.max(previous['lower']-ev['lower'])),float(np.max(ev['upper']-previous['upper'])))
        if violation>3e-11:raise ArithmeticError(f'Non-nested interval {violation}')
        row.update(step=accepted_total,potential_modes=accepted['potential'],flux_modes=accepted['flux'],
          potential_rhs_attempts=attempts['potential'],flux_rhs_attempts=attempts['flux'],
          max_nesting_violation=violation,gram_min_eigenvalue=float(np.linalg.eigvalsh(S).min()))
        evaluation_seconds+=time.perf_counter()-tic
        if not rows or row['step']!=rows[-1]['step']:
            rows.append(row);snapshots.append((S.copy(),C.copy(),ev['inner'].copy(),ev['outer'].copy()));previous=ev
        if accepted_total in audit_steps:
            tic=time.perf_counter();direct=direct_gram(U,Tau,fine,flux)
            cd=fine['F'][:,q:].T@U[:,:q]+U[:,q:].T@(fine['F'][:,:q]-fine['K']@U[:,:q])+.5*direct[q:,:q]
            max_direct_error=max(max_direct_error,float(np.max(np.abs(S-direct))))
            max_direct_center_error=max(max_direct_center_error,float(np.max(np.abs(C-cd))))
            bal=flux['B']@Tau-fine['f']*fine['p1'].dx.sum(axis=1)[:,None]
            max_balance=max(max_balance,float(np.max(np.abs(bal))))
            audit_seconds+=time.perf_counter()-tic
        if accepted_total>=max_updates or consecutive_stalls>=2:break
        kind='potential' if phase%2==0 else 'flux';phase+=1
        tic=time.perf_counter()
        if kind=='potential':
            R=fine['F'][free]-K@U[free]
            P=R.T@(R/K.diagonal()[:,None])
        else:
            Rflux=flux['M']@Tau+flux['H']@U+flux['Rb']
            X=flux['Z'].T@Rflux
            P=X.T@(X/flux['L'].diagonal()[:,None])
        a,decision=capacity_candidate(kind,.5*(P+P.T),S,C,q,Wtr,limits,initial_tr)
        selection_seconds+=time.perf_counter()-tic
        if a is None:
            consecutive_stalls+=1;events.append(dict(kind=kind,accepted=False,**decision));continue
        attempts[kind]+=1
        tic=time.perf_counter()
        if kind=='potential':
            mode=fk.solve(R@a)
            if kp:
                Q=np.column_stack(kp);KQ=np.column_stack(kpk)
                for _ in range(2):mode-=Q@(KQ.T@mode)
            kmode=K@mode;norm2=float(mode@kmode)
            potential_solve_seconds+=time.perf_counter()-tic
        else:
            if first_flux_candidate is None:first_flux_candidate=(Rflux@a).copy()
            mode=fl.solve(X@a)
            if zs:
                Q=np.column_stack(zs);LQ=np.column_stack(zsl)
                for _ in range(2):mode-=Q@(LQ.T@mode)
            kmode=flux['L']@mode;norm2=float(mode@kmode)
            flux_solve_seconds+=time.perf_counter()-tic
        if norm2<1e-24:
            consecutive_stalls+=1;events.append(dict(kind=kind,accepted=False,reason='Mode residual energy exhausted',norm_squared=norm2));continue
        consecutive_stalls=0
        mode/=np.sqrt(norm2);kmode/=np.sqrt(norm2)
        tic=time.perf_counter()
        if kind=='potential':
            b=R.T@mode;U[free]+=np.outer(mode,b)
            S-=np.outer(b,b);C+=.5*np.outer(b[q:],b[:q])
            kp.append(mode.copy());kpk.append(kmode.copy());pot_coeff.append(b.copy())
            qm=np.column_stack(kp);kqm=np.column_stack(kpk)
        else:
            psi=flux['Z']@mode;g=X.T@mode
            Tau-=np.outer(psi,g);S-=np.outer(g,g);C-=.5*np.outer(g[q:],g[:q])
            zs.append(mode.copy());zsl.append(kmode.copy());flux_coeff.append(g.copy())
            qm=np.column_stack(zs);kqm=np.column_stack(zsl)
        S=.5*(S+S.T);accepted[kind]+=1;accepted_total+=1
        max_orthogonality=max(max_orthogonality,float(np.max(np.abs(qm.T@kqm-np.eye(qm.shape[1])))))
        events.append(dict(kind=kind,accepted=True,step=accepted_total,**{k:v for k,v in decision.items() if k!='kind'}))
        update_seconds+=time.perf_counter()-tic
    # Always evaluate actual final defects, even if finite-training stopping was early.
    tic=time.perf_counter();direct=direct_gram(U,Tau,fine,flux)
    cd=fine['F'][:,q:].T@U[:,:q]+U[:,q:].T@(fine['F'][:,:q]-fine['K']@U[:,:q])+.5*direct[q:,:q]
    max_direct_error=max(max_direct_error,float(np.max(np.abs(S-direct))))
    max_direct_center_error=max(max_direct_center_error,float(np.max(np.abs(C-cd))))
    balance=flux['B']@Tau-fine['f']*fine['p1'].dx.sum(axis=1)[:,None]
    max_balance=max(max_balance,float(np.max(np.abs(balance))))
    # Separate signed-load audit; nested bounds are a theorem, not a sampling claim.
    rng=np.random.default_rng(20261211);Wr=rng.normal(size=(1000,q));signed_violation=0.
    for old,new in zip(snapshots[:-1],snapshots[1:]):
        ea=enrich.certificate(old[0],old[1],q,Wr,limits);eb=enrich.certificate(new[0],new[1],q,Wr,limits)
        signed_violation=max(signed_violation,float(np.max(ea['lower']-eb['lower'])),float(np.max(eb['upper']-ea['upper'])))
    audit_seconds+=time.perf_counter()-tic
    elapsed=time.perf_counter()-start
    rows[-1].update(potential_rhs_attempts=attempts['potential'],flux_rhs_attempts=attempts['flux'])
    report=dict(rows=rows,events=events,accepted_potential_modes=accepted['potential'],accepted_flux_modes=accepted['flux'],
      attempted_potential_rhs=attempts['potential'],attempted_flux_stream_rhs=attempts['flux'],algorithm_mixed_rhs=0,
      potential_transfer_seconds=transfer_potential_seconds,potential_factor_seconds=potential_factor_seconds,stream_factor_seconds=stream_factor_seconds,
      selection_seconds=selection_seconds,potential_solve_seconds=potential_solve_seconds,flux_solve_seconds=flux_solve_seconds,
      update_seconds=update_seconds,evaluation_seconds=evaluation_seconds,audit_seconds=audit_seconds,
      measured_iteration_seconds=elapsed,algorithm_iteration_seconds_excluding_evaluation_and_audit=elapsed-evaluation_seconds-audit_seconds,
      max_direct_gram_error=max_direct_error,max_direct_center_error=max_direct_center_error,
      max_flux_balance_residual=max_balance,max_mode_orthogonality_error=max_orthogonality,
      max_signed_nesting_violation=max(0.,signed_violation),train_directions=len(Wtr),test_directions=len(Wte),
      stopping='Update budget reached' if accepted_total>=max_updates else 'No accepted candidate from either field in consecutive scheduled attempts')
    arrays=dict(S=np.array([s[0] for s in snapshots]),C=np.array([s[1] for s in snapshots]),
      cap_in=np.array([s[2] for s in snapshots]),cap_out=np.array([s[3] for s in snapshots]),W=Wte,Wtrain=Wtr,
      potential_modes=np.column_stack(kp) if kp else np.empty((len(free),0)),
      flux_stream_modes=np.column_stack(zs) if zs else np.empty((flux['L'].shape[0],0)),
      potential_coefficients=np.array(pot_coeff),flux_coefficients=np.array(flux_coeff),
      final_U=U,final_tau=Tau,p=fine['mesh'].p,t=fine['mesh'].t,free=free)
    return report,arrays,dict(U0=U0,first_flux_rhs=first_flux_candidate)

def full_block_baselines(coarse,fine,flux,limits,reference,U0):
    """Comparisons only, executed AFTER greedy selection; no oracle leakage."""
    tic=time.perf_counter();free=fine['free'];q=fine['q'];K=fine['K'][free][:,free].tocsc()
    R=fine['F'][free]-K@U0[free]
    X=flux['Z'].T@(flux['M']@flux['Tau0']+flux['H']@U0+flux['Rb'])
    s=time.perf_counter();fk=splu(K);fl=splu(flux['L']);factor_seconds=time.perf_counter()-s
    s=time.perf_counter();D=fk.solve(R);V=fl.solve(X);block_solve_seconds=time.perf_counter()-s
    Ep=R.T@D;Ep=.5*(Ep+Ep.T);Ef=X.T@V;Ef=.5*(Ef+Ef.T)
    Sp=coarse['all_gram']-Ep;Cp=coarse['C']+.5*Ep[q:,:q]
    Sb=Sp-Ef;Cb=Cp-.5*Ef[q:,:q]
    block_algorithm_seconds=time.perf_counter()-tic
    W=enrich.directions(q,False);initial=enrich.certificate(coarse['all_gram'],coarse['C'],q,W,limits)['inner']
    potential=enrich.metrics(enrich.certificate(Sp,Cp,q,W,limits),initial,W,reference)
    both=enrich.metrics(enrich.certificate(Sb,Cb,q,W,limits),initial,W,reference)
    report=dict(potential_only_floor=potential,all_field_twofield=both,potential_rhs_count=R.shape[1],stream_rhs_count=X.shape[1],
      factor_seconds=factor_seconds,block_solve_seconds=block_solve_seconds,algorithm_seconds=block_algorithm_seconds,
      potential_error_gram_min_eigenvalue=float(np.linalg.eigvalsh(Ep).min()),flux_error_gram_min_eigenvalue=float(np.linalg.eigvalsh(Ef).min()))
    return report,dict(S_potential=Sp,C_potential=Cp,S_both=Sb,C_both=Cb,Ep=Ep,Ef=Ef,D=D,V=V)

def run_case(film=2.,ncoarse=16,nfine=64,contrast=10.,max_updates=26):
    # The projection/normal-transfer identities require genuinely nested,
    # data-fitted meshes. These guards preserve all archived configurations.
    for name,n in [('ncoarse',ncoarse),('nfine',nfine)]:
        if isinstance(n,(bool,np.bool_)) or not isinstance(n,(int,np.integer)) or n<16 or n%16:
            raise ValueError(f'{name} must be an integer multiple of16, at least16.')
    if nfine<ncoarse or nfine%ncoarse:
        raise ValueError('nfine must be an integer multiple of ncoarse to nest the Cartesian triangles.')
    if not np.isfinite(film) or film<=0 or not np.isfinite(contrast) or contrast<=0:
        raise ValueError('film and contrast must be finite and strictly positive.')
    if isinstance(max_updates,(bool,np.bool_)) or not isinstance(max_updates,(int,np.integer)) or max_updates<0:
        raise ValueError('max_updates must be a nonnegative integer.')
    start=time.perf_counter();coarse=eng.solve_engineering(ncoarse,film,contrast);fine=eng.assemble_engineering(nfine,film,contrast)
    flux=prepare_flux(coarse,fine)
    token=str(float(film)).replace('.','p');refpath=eng.OUT/f'reference_bi{token}.json'
    meta=json.loads(refpath.read_text()) if refpath.exists() else None
    cached=np.asarray(meta.get('J',[]),dtype=float) if meta else np.empty((0,0))
    cache_valid=bool(meta and meta.get('contrast')==contrast and meta.get('film')==film and meta.get('n')==256
                     and cached.shape==(fine['m'],fine['q']) and np.all(np.isfinite(cached)))
    ref=cached if cache_valid else eng.solve_engineering(256,film,contrast,certificate=False)['J']
    reference=(ref,eng.LIMITS)
    report,arrays,state=selective_twofield(coarse,fine,flux,eng.LIMITS,reference,max_updates=max_updates)
    # Comparison solves occur after all candidate decisions.
    baselines,ba=full_block_baselines(coarse,fine,flux,eng.LIMITS,reference,state['U0'])
    s=time.perf_counter();fresh=eng.solve_engineering(nfine,film,contrast)
    fresh_validation_seconds=time.perf_counter()-s
    baseline_gram_error=float(np.max(np.abs(ba['S_both']-fresh['full_gram'])))
    baseline_center_error=float(np.max(np.abs(ba['C_both']-fresh['C'])))
    # One separate mixed KKT audit of the SPD streamfunction equivalence.
    s=time.perf_counter();rhs=state['first_flux_rhs']
    if rhs is None:
        kkt_audit=dict(mixed_rhs_count=0,performed=False,reason='No flux candidate in this update budget')
    else:
        mixed=bmat([[flux['M'],flux['B'].T],[flux['B'],None]],format='csc')
        sm=splu(mixed).solve(np.r_[rhs,np.zeros(flux['B'].shape[0])])[:flux['rt'].N]
        ss=flux['Z']@splu(flux['L']).solve(flux['Z'].T@rhs)
        diff=sm-ss
        kkt_audit=dict(mixed_rhs_count=1,performed=True,max_coefficient_difference=float(np.max(np.abs(diff))),
           relative_M_norm_difference=float(np.sqrt(max(0.,diff@(flux['M']@diff)))/np.sqrt(max(1e-300,sm@(flux['M']@sm)))),
           stream_divergence_max=float(np.max(np.abs(flux['B']@ss))),elapsed_seconds=time.perf_counter()-s)
    setup={k:flux[k] for k in ['fine_rt_dofs','fine_stream_dofs','fine_cells','operator_assembly_seconds','normal_transfer_seconds','curl_assembly_seconds','setup_seconds','normal_mass_offdiag_max','transferred_flux_balance_max','divergence_curl_max','curl_potential_coupling_max']}
    result=dict(film=film,contrast=contrast,ncoarse=ncoarse,nfine=nfine,source_count=8,sensor_count=5,
      coarse_offline_seconds=coarse['offline_seconds'],fine_potential_assembly_seconds=fine['assembly_seconds'],
      flux_setup=setup,selective=report,baselines=baselines,kkt_equivalence_audit=kkt_audit,
      block_vs_fresh_gram_error=baseline_gram_error,block_vs_fresh_center_error=baseline_center_error,
      fresh_validation_seconds=fresh_validation_seconds,
      incremental_algorithm_seconds=fine['assembly_seconds']+flux['setup_seconds']+report['algorithm_iteration_seconds_excluding_evaluation_and_audit'],
      case_elapsed_with_comparisons_and_audits_seconds=time.perf_counter()-start)
    contrast_token=format(float(contrast),'g').replace('.','p')
    tag=f'robin_bi{token}_c{contrast_token}_n{ncoarse}_to_{nfine}'
    (OUT/f'{tag}.json').write_text(json.dumps(result,indent=2))
    np.savez_compressed(OUT/f'{tag}.npz',**arrays,**{k:v for k,v in ba.items() if k not in ['D','V']})
    print(tag,'counts',report['accepted_potential_modes'],report['accepted_flux_modes'],'gap',
      [round(r['mean_normalized_capacity_gap'],7) for r in report['rows']],
      'potential_floor',baselines['potential_only_floor']['mean_normalized_capacity_gap'],
      'both_floor',baselines['all_field_twofield']['mean_normalized_capacity_gap'],
      'incremental_s',result['incremental_algorithm_seconds'],flush=True)
    return result

def run(quick=False):
    results=[]
    for film in ([2.] if quick else [2.,.5,8.]):
        results.append(run_case(film));(OUT/'results.json').write_text(json.dumps(results,indent=2))
    metadata=dict(algorithm='Fixed alternating selective potential/flux shared corrections; one residual RHS for each attempted mode.',
       flux_solution='Exact ker(div RT0)=curl(P1)/constants on simply connected square with all boundary flux DOFs free. One streamfunction vertex fixes only the constant gauge. SPD streamfunction solve validated once against mixed KKT.',
       transfer='All-facet normal projection with exact edge-midpoint rule for constant RT0 normal traces; diagonal trace-mass division, no global transfer solve.',
       selection='Active capacity endpoint criterion. Potential inner uses source-minus-dual residual; flux inner uses source-plus-dual. Reverse for outer. Jacobi scaling in potential/curl coordinates is selection only.',
       hidden_solve_policy='No fine optimal fields or all-field corrections are used during selection. Complete block solves and one KKT equivalence solve occur afterward as explicit comparisons/audits.',
       timing='Incremental algorithm includes fine potential assembly, flux/curl assembly, exact RT transfer, both SPD factorizations, selection, attempted solves and updates; excludes evaluation, direct audits, comparisons and file I/O, which are separately reported. Coarse common certificate separately reported.',
       limitations='Ordinary double precision; finite training set selects modes; stopping at candidate exhaustion need not attain every held-out oracle output. Fixed alternation is not claimed optimal. Streamfunction equivalence assumes simply connected2D mesh and unconstrained boundary flux DOFs.')
    (OUT/'metadata.json').write_text(json.dumps(metadata,indent=2))
    export_metrics()
    return results


def export_metrics():
    results=json.loads((OUT/'results.json').read_text())
    summary=[];flat=[]
    for result in results:
        selective=result['selective'];rows=selective['rows'];floor=result['baselines']['potential_only_floor']['mean_normalized_capacity_gap']
        hit=next((r for r in rows if r['mean_normalized_capacity_gap']<floor),None)
        final=rows[-1]['mean_normalized_capacity_gap']
        summary.append(dict(film=result['film'],ncoarse=result['ncoarse'],nfine=result['nfine'],
           initial_gap=rows[0]['mean_normalized_capacity_gap'],potential_only_floor=floor,final_gap=final,
           reduction_relative_to_potential_floor_percent=100*(1-final/floor),
           first_crossing_update=hit['step'] if hit else None,
           first_crossing_potential_modes=hit['potential_modes'] if hit else None,
           first_crossing_flux_modes=hit['flux_modes'] if hit else None,
           all_sampled_reference_outputs_covered=all(r['reference_outputs_covered'] for r in rows),
           all_sampled_reference_capacities_covered=all(r['reference_capacities_covered'] for r in rows),
           all_gaps_monotone=all(b['mean_normalized_capacity_gap']<=a['mean_normalized_capacity_gap']+1e-12 for a,b in zip(rows,rows[1:])),
           max_direct_gram_error=selective['max_direct_gram_error'],
           max_direct_center_error=selective['max_direct_center_error'],
           max_signed_nesting_violation=selective['max_signed_nesting_violation'],
           incremental_algorithm_seconds=result['incremental_algorithm_seconds']))
        flat.extend([dict(film=result['film'],**r) for r in rows])
    with (OUT/'convergence.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(flat[0]));writer.writeheader();writer.writerows(flat)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--quick',action='store_true');args=p.parse_args();run(args.quick)
