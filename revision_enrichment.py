#!/usr/bin/env python3
"""Shared conforming Ritz enrichment with nested output certificates.

No fine solution snapshots are used to choose greedy modes. Each accepted mode
uses one residual right-hand side with a common fine-space factorization.
All-field Ritz and refreshed-flux solves are separate comparison baselines.
The Jacobi inverse is a selection heuristic only, never a certificate.
"""
from __future__ import annotations
from pathlib import Path
import argparse,json,time,os
import numpy as np
from scipy.sparse.linalg import splu
from skfem import Basis,ElementTriP1,asm
import fem_envelope as fe
import revision_engineering as eng

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'data'/'revision_enrichment'
OUT.mkdir(parents=True,exist_ok=True)

def original_assembly(n,contrast=10.):
    start=time.perf_counter();mesh=fe.make_mesh(n);p1=Basis(mesh,ElementTriP1(),intorder=2)
    k,fs=fe.geometry(mesh,contrast);kq=k[:,None]*np.ones_like(p1.dx)
    K=asm(fe.stiffness,p1,k=kq).tocsc()
    F=np.column_stack([asm(fe.load,p1,f=fs[:,i,None]*np.ones_like(p1.dx)) for i in range(fs.shape[1])])
    free=np.setdiff1d(np.arange(p1.N),p1.get_dofs().all())
    return dict(mesh=mesh,p1=p1,K=K,F=F,free=free,q=2,m=3,k=k,assembly_seconds=time.perf_counter()-start)

def certificate(S,C,q,W,limits):
    gp=np.einsum('ai,ij,aj->a',W,S[:q,:q],W)
    z=np.diag(S)[q:]
    scale=max(1.,float(np.linalg.norm(S)))
    if min(float(gp.min()),float(z.min())) < -1e-11*scale:
        raise ArithmeticError('Materially negative defect norm')
    e=np.sqrt(np.maximum(gp,0));eta=np.sqrt(np.maximum(z,0))
    mean=W@C.T;rad=.5*e[:,None]*eta[None]
    upper=mean+rad;lower=mean-rad
    ci_all=np.where(upper>0,limits[None]/np.maximum(upper,1e-300),np.inf)
    co_all=np.where(lower>0,limits[None]/np.maximum(lower,1e-300),np.inf)
    return dict(center=mean,radius=rad,upper=upper,lower=lower,e=e,eta=eta,
                inner=ci_all.min(axis=1),outer=co_all.min(axis=1),
                active_in=ci_all.argmin(axis=1),active_out=co_all.argmin(axis=1))

def directions(q,training=True):
    if q==2:
        angle=np.linspace(0,np.pi/2,65 if training else 1025)
        return np.column_stack([np.cos(angle),np.sin(angle)])
    rng=np.random.default_rng(20261205 if training else 20261206)
    count=128 if training else 2048
    groups=[rng.dirichlet(np.full(q,a),size=count) for a in [.2,1.,5.]]
    return np.vstack([np.eye(q),*groups])

def metrics(env,initial_inner,W,reference=None):
    if not np.all(np.isfinite(env['outer'])): raise ValueError('Current workload has unbounded outer capacities')
    gap=env['outer']-env['inner']
    item=dict(mean_normalized_capacity_gap=float(np.mean(gap/initial_inner)),
              median_relative_capacity_gap=float(np.median(gap/env['inner'])),
              max_relative_capacity_gap=float(np.max(gap/env['inner'])),
              mean_inner_capacity=float(np.mean(env['inner'])),
              mean_outer_capacity=float(np.mean(env['outer'])))
    if W.shape[1]==2:
        theta=np.arctan2(W[:,1],W[:,0])
        ai=.5*np.trapezoid(env['inner']**2,theta);ao=.5*np.trapezoid(env['outer']**2,theta)
        item.update(area_in=float(ai),area_out=float(ao),area_gap=float(ao-ai),relative_area_gap=float((ao-ai)/ai))
    if reference is not None:
        J,limits=reference;v=W@J.T;cap=np.min(limits[None]/v,axis=1)
        item.update(reference_outputs_covered=bool(np.all(v>=env['lower']-1e-12)&np.all(v<=env['upper']+1e-12)),
                    reference_capacities_covered=bool(np.all(cap>=env['inner']-1e-12)&np.all(cap<=env['outer']+1e-12)))
    return item

def choose_mode(strategy,R,Kdiag,S,S0,C,q,W,limits,initial_inner):
    # This inexpensive SPD metric is for ranking only. Guaranteed bounds use S.
    P=R.T@(R/Kdiag[:,None]);P=.5*(P+P.T)
    if strategy=='energy':
        score=np.diag(P)/np.maximum(np.diag(S0),1e-30)
        index=int(np.argmax(score));a=np.eye(len(S))[index]
        return a,dict(field=index,ranking_score=float(score[index]),side='energy')
    ev=certificate(S,C,q,W,limits)
    if strategy=='width':
        # Closest output-based comparator: largest threshold-normalized width.
        relative=2*ev['radius']/limits[None]
        flat=np.argsort(relative.ravel())[::-1]
        for pos in flat:
            j,m=np.unravel_index(pos,relative.shape)
            if ev['e'][j]<=1e-15 or ev['eta'][m]<=1e-15:continue
            candidates=[]
            for sign in [-1.,1.]:
                a=np.zeros(len(S));a[:q]=W[j]/ev['e'][j];a[q+m]=sign/ev['eta'][m]
                candidates.append((float(a@P@a),a,sign))
            value,a,sign=max(candidates,key=lambda x:x[0])
            if value>1e-24:
                return a,dict(direction=int(j),sensor=int(m),side='inner' if sign<0 else 'outer',ranking_score=value)
    elif strategy=='capacity':
        best=None
        for side,active,sign in [('inner',ev['active_in'],-1.),('outer',ev['active_out'],1.)]:
            denom=ev['upper'] if side=='inner' else ev['lower']
            for j,m in enumerate(active):
                e,z=ev['e'][j],ev['eta'][m]
                if e<=1e-15 or z<=1e-15 or denom[j,m]<=0:continue
                a=np.zeros(len(S));a[:q]=W[j]/e;a[q+m]=sign/z
                # Derivative of mean fixed-normalizer radial width, holding the
                # active sensor fixed; exact acceptance is checked afterward.
                sensitivity=limits[m]/denom[j,m]**2/initial_inner[j]
                score=.25*e*z*max(0.,float(a@P@a))*sensitivity
                if best is None or score>best[0]:best=(score,a,j,int(m),side)
        if best is not None and best[0]>1e-24:
            score,a,j,m,side=best
            return a,dict(direction=int(j),sensor=m,side=side,ranking_score=float(score))
    else:raise ValueError(strategy)
    return None,dict(stopped='No remaining resolvable candidate')

def enrich(coarse,fine,limits,reference,strategy,max_modes=13):
    start=time.perf_counter();q=fine['q'];m=fine['m'];free=fine['free']
    K=fine['K'][free][:,free].tocsc();F=fine['F'][free]
    tic=time.perf_counter();transfer=coarse['p1'].probes(fine['mesh'].p).tocsr()
    U0=(transfer@coarse['U'])[free];R0=F-K@U0
    transfer_seconds=time.perf_counter()-tic
    tic=time.perf_counter();factor=splu(K);factor_seconds=time.perf_counter()-tic
    U=U0.copy();S0=coarse['all_gram'].copy();S=S0.copy();C0=coarse['C'].copy();C=C0.copy()
    Wtrain=directions(q,True);Wtest=directions(q,False)
    tr0=certificate(S,C,q,Wtrain,limits);te0=certificate(S,C,q,Wtest,limits)
    init_train=tr0['inner'];init_test=te0['inner']
    Q=[];KQ=[];B=[];rows=[];snapshots=[];old=te0
    correction_seconds=0.;selection_seconds=0.;update_seconds=0.;evaluation_seconds=0.;audit_seconds=0.
    max_orthogonality=0.;max_formula_error=0.;max_center_identity_error=0.;rhs_attempts=0
    for step in range(max_modes+1):
        tic=time.perf_counter();ev=certificate(S,C,q,Wtest,limits)
        row=metrics(ev,init_test,Wtest,reference)
        nest=max(float(np.max(old['lower']-ev['lower'])),float(np.max(ev['upper']-old['upper'])))
        if nest>2e-11:raise ArithmeticError(f'Output interval nesting failed: {nest}')
        row.update(step=step,mode_count=len(Q),single_rhs_solves=rhs_attempts,max_nesting_violation=max(0.,nest),
                   gram_min_eigenvalue=float(np.linalg.eigvalsh(S).min()),
                   selection_seconds=selection_seconds,correction_solve_seconds=correction_seconds,
                   update_seconds=update_seconds)
        evaluation_seconds+=time.perf_counter()-tic
        row['elapsed_strategy_seconds']=time.perf_counter()-start
        rows.append(row);snapshots.append((S.copy(),C.copy(),ev['inner'].copy(),ev['outer'].copy()));old=ev
        if step==max_modes:break
        tic=time.perf_counter();R=F-K@U
        a,decision=choose_mode(strategy,R,K.diagonal(),S,S0,C,q,Wtrain,limits,init_train)
        selection_seconds+=time.perf_counter()-tic
        if a is None:rows[-1]['stop_reason']=decision;break
        tic=time.perf_counter();phi=factor.solve(R@a);rhs_attempts+=1
        # Two-pass reorthogonalization makes the shared Ritz interpretation
        # explicit and robust near the finite-dimensional saturation point.
        if Q:
            Qmat=np.column_stack(Q);KQmat=np.column_stack(KQ)
            for _ in range(2):phi-=Qmat@(KQmat.T@phi)
        Kphi=K@phi;norm2=float(phi@Kphi)
        correction_seconds+=time.perf_counter()-tic
        if norm2<1e-24:
            rows[-1]['stop_reason']='Selected balanced residual is numerically exhausted; other residual directions may remain'
            rows[-1]['single_rhs_solves']=rhs_attempts
            break
        phi/=np.sqrt(norm2);Kphi/=np.sqrt(norm2)
        tic=time.perf_counter();b=R.T@phi
        U+=np.outer(phi,b);S-=np.outer(b,b);S=.5*(S+S.T)
        C+=.5*np.outer(b[q:],b[:q]);Q.append(phi.copy());KQ.append(Kphi.copy());B.append(b.copy())
        row['next_selection']=decision
        update_seconds+=time.perf_counter()-tic
        # Independent assembly identities on the fine P1 space.
        tic=time.perf_counter()
        delta=U-U0
        Sdirect=S0-R0.T@delta-delta.T@R0+delta.T@(K@delta)
        max_formula_error=max(max_formula_error,float(np.max(np.abs(S-Sdirect))))
        Cdirect=F[:,q:].T@U[:,:q]+U[:,q:].T@(F[:,:q]-K@U[:,:q])+.5*S[q:,:q]
        max_center_identity_error=max(max_center_identity_error,float(np.max(np.abs(C-Cdirect))))
        qm=np.column_stack(Q);kqm=np.column_stack(KQ)
        max_orthogonality=max(max_orthogonality,float(np.max(np.abs(qm.T@kqm-np.eye(len(Q))))))
        audit_seconds+=time.perf_counter()-tic
    # Independent signed-load nesting audit; this is numerical evidence for
    # the theorem, not a substitute for its continuum proof.
    tic=time.perf_counter();rng=np.random.default_rng(20261207);Wr=rng.normal(size=(1000,q))
    signed_violation=0.
    for (sa,ca,*_),(sb,cb,*_) in zip(snapshots[:-1],snapshots[1:]):
        ea=certificate(sa,ca,q,Wr,limits);eb=certificate(sb,cb,q,Wr,limits)
        signed_violation=max(signed_violation,float(np.max(ea['lower']-eb['lower'])),float(np.max(eb['upper']-ea['upper'])))
    audit_seconds+=time.perf_counter()-tic
    measured_seconds=time.perf_counter()-start
    rows[-1].update(single_rhs_solves=rhs_attempts,selection_seconds=selection_seconds,
                    correction_solve_seconds=correction_seconds,update_seconds=update_seconds,
                    elapsed_strategy_seconds=measured_seconds)
    diagnostics=dict(strategy=strategy,q=q,m=m,train_directions=len(Wtrain),test_directions=len(Wtest),
          fine_ndof=len(free),transfer_seconds=transfer_seconds,factor_seconds=factor_seconds,
          selection_seconds=selection_seconds,correction_solve_seconds=correction_seconds,
          update_seconds=update_seconds,evaluation_seconds=evaluation_seconds,audit_seconds=audit_seconds,
          measured_strategy_seconds=measured_seconds,rhs_attempts=rhs_attempts,
          algorithm_seconds_excluding_evaluation_and_audits=measured_seconds-evaluation_seconds-audit_seconds,
          max_shared_mode_orthogonality_error=max_orthogonality,max_gram_identity_error=max_formula_error,
          max_corrected_center_identity_error=max_center_identity_error,
          max_signed_load_interval_nesting_violation=max(0.,signed_violation),rows=rows)
    arrays=dict(S=np.array([s[0] for s in snapshots]),C=np.array([s[1] for s in snapshots]),
                cap_in=np.array([s[2] for s in snapshots]),cap_out=np.array([s[3] for s in snapshots]),
                W=Wtest,Wtrain=Wtrain,modes=np.column_stack(Q) if Q else np.empty((len(free),0)),
                mode_coefficients=np.array(B),p=fine['mesh'].p,t=fine['mesh'].t,free=free)
    return diagnostics,arrays

def all_field_ritz(coarse,fine,limits,reference):
    start=time.perf_counter();q=fine['q'];free=fine['free'];K=fine['K'][free][:,free].tocsc()
    transfer=coarse['p1'].probes(fine['mesh'].p).tocsr();U0=(transfer@coarse['U'])[free]
    R=fine['F'][free]-K@U0
    tic=time.perf_counter();fac=splu(K);factor_seconds=time.perf_counter()-tic
    tic=time.perf_counter();delta=fac.solve(R);solve_seconds=time.perf_counter()-tic
    E=R.T@delta;E=.5*(E+E.T)
    S=coarse['all_gram']-E;C=coarse['C']+.5*E[q:,:q]
    algorithm_seconds=time.perf_counter()-start
    W=directions(q,False);initial=certificate(coarse['all_gram'],coarse['C'],q,W,limits)
    ev=certificate(S,C,q,W,limits);out=metrics(ev,initial['inner'],W,reference)
    out.update(rhs_count=R.shape[1],residual_correction_rank=int(np.linalg.matrix_rank(E,tol=1e-10)),
               factor_seconds=factor_seconds,all_rhs_solve_seconds=solve_seconds,measured_seconds=time.perf_counter()-start,
               algorithm_seconds_excluding_evaluation_and_audits=algorithm_seconds,
               gram_min_eigenvalue=float(np.linalg.eigvalsh(S).min()))
    return out,dict(S=S,C=C,E=E,W=W,cap_in=ev['inner'],cap_out=ev['outer'])

def case(kind='robin',film=2.,ncoarse=16,nfine=64,contrast=10.,max_modes=13,threshold_set='uniform'):
    start=time.perf_counter()
    if ncoarse%16 or nfine%ncoarse or nfine<=ncoarse:
        raise ValueError('Use a fitted coarse mesh divisible by16 and a strictly finer nested integer subdivision.')
    if kind=='robin':
        coarse=eng.solve_engineering(ncoarse,film,contrast)
        fine=eng.assemble_engineering(nfine,film,contrast)
        limits=eng.LIMITS.copy();q=8
        if threshold_set=='sensor3_tight':limits*=np.array([1.,1.,.65,1.,1.])
        elif threshold_set=='alternating':limits*=np.array([1.3,.8,1.2,.8,1.3])
        elif threshold_set!='uniform':raise ValueError(threshold_set)
        token=str(film).replace('.','p');refpath=eng.OUT/f'reference_bi{token}.json'
        cached=json.loads(refpath.read_text()) if refpath.exists() else {}
        if cached.get('contrast')==contrast:ref=np.array(cached['J'])
        else:ref=eng.solve_engineering(256,film,contrast,certificate=False)['J']
        coarse_seconds=coarse['offline_seconds']
        tag=f'robin_bi{token}_c{int(contrast)}_n{ncoarse}_to_{nfine}'
        if threshold_set!='uniform':tag+='_'+threshold_set
    else:
        coarse=fe.solve_model(fe.make_mesh(ncoarse),contrast)
        fine=original_assembly(nfine,contrast);limits=fe.LIMITS.copy();q=2
        ref=np.array(json.loads((fe.DATA/f'reference_c{int(contrast)}.json').read_text())['J'])
        coarse_seconds=coarse['time_total'];tag=f'dirichlet_c{int(contrast)}_n{ncoarse}_to_{nfine}'
    reference=(ref,limits);result=dict(tag=tag,kind=kind,film=film if kind=='robin' else None,contrast=contrast,
          ncoarse=ncoarse,nfine=nfine,coarse_offline_seconds=coarse_seconds,fine_assembly_seconds=fine['assembly_seconds'],
          source_count=q,sensor_count=fine['m'],limits=limits.tolist(),threshold_set=threshold_set,strategies={})
    for strategy in ['energy','width','capacity']:
        report,arrays=enrich(coarse,fine,limits,reference,strategy,max_modes)
        result['strategies'][strategy]=report
        np.savez_compressed(OUT/f'{tag}_{strategy}.npz',**arrays)
        print(tag,strategy,'modes',report['rows'][-1]['mode_count'],
              'gap',[round(x['mean_normalized_capacity_gap'],6) for x in report['rows']],flush=True)
    oracle,arrays=all_field_ritz(coarse,fine,limits,reference)
    result['all_field_ritz']=oracle;np.savez_compressed(OUT/f'{tag}_all_field.npz',**arrays)
    # A genuinely nested RT0 refresh removes the fixed-flux error floor.
    fresh=eng.solve_engineering(nfine,film,contrast) if kind=='robin' else fe.solve_model(fe.make_mesh(nfine),contrast)
    Sfresh=fresh['all_gram'];W=directions(q,False)
    initial=certificate(coarse['all_gram'],coarse['C'],q,W,limits)
    ev=certificate(Sfresh,fresh['C'],q,W,limits)
    freshr=metrics(ev,initial['inner'],W,reference)
    freshr['offline_seconds']=fresh['offline_seconds'] if kind=='robin' else fresh['time_total']
    flux_removed=arrays['S']-Sfresh
    freshr['flux_projection_psd_min_eigenvalue']=float(np.linalg.eigvalsh(flux_removed).min())
    freshr['flux_center_update_error']=float(np.max(np.abs(fresh['C']-(arrays['C']-.5*flux_removed[q:,:q]))))
    old=certificate(arrays['S'],arrays['C'],q,W,limits)
    freshr['flux_refresh_nesting_violation']=max(0.,float(np.max(old['lower']-ev['lower'])),float(np.max(ev['upper']-old['upper'])))
    result['fresh_flux_fine']=freshr
    result['case_elapsed_seconds_including_comparisons']=time.perf_counter()-start
    (OUT/f'{tag}.json').write_text(json.dumps(result,indent=2))
    return result

def run(quick=False):
    configurations=[dict(kind='dirichlet',contrast=10.,max_modes=5),dict(kind='robin',film=2.)]
    if not quick:
        configurations += [dict(kind='robin',film=.5),dict(kind='robin',film=8.),
                            dict(kind='robin',film=2.,ncoarse=32,nfine=128),
                            dict(kind='dirichlet',contrast=1.,max_modes=5),
                            dict(kind='dirichlet',contrast=100.,max_modes=5),
                            dict(kind='robin',film=2.,threshold_set='sensor3_tight'),
                            dict(kind='robin',film=2.,threshold_set='alternating')]
    results=[]
    for config in configurations:
        result=case(**config);results.append(result)
        (OUT/'results.json').write_text(json.dumps(results,indent=2))
    metadata=dict(training_seed=20261205,test_seed=20261206,signed_audit_seed=20261207,
         q2_train_angles=65,q2_test_angles=1025,q8_train_per_alpha=128,q8_test_per_alpha=2048,dirichlet_alphas=[.2,1.,5.],
         field_normalization='Energy greedy maximizes Jacobi residual norm squared / initial full-defect norm squared, over ALL primal and dual fields.',
         width_greedy='Largest output interval width divided by its temperature limit; selects plus/minus balanced residual with largest Jacobi norm proxy.',
         capacity_greedy='Ranks active radial endpoints by Jacobi proxy for guaranteed endpoint improvement times t/(endpoint^2*initial_inner_capacity).',
         timing='Each strategy pays interpolation and its own factorization. Measured strategy time includes test metrics and audits; algorithm_seconds_excluding_evaluation_and_audits removes separately measured evaluation and audit costs. Coarse solve and fine assembly are listed separately. All-field oracle and flux refresh are additional comparisons, never used by selection. Attempted RHS solves include rejected exhaustion attempts.',
         algebra='S_new=S_old−bb^T; C_new=C_old+0.5*b_dual*b_primal^T. Original equilibrated fluxes retained throughout Ritz steps.',
         scope='Finite training directions choose modes; nesting theorem holds for ALL real load vectors. q8 random test mixtures use a distinct seed, while pure-source axes are intentionally common. q2 evaluation uses a denser grid containing training angles. Test statistics are finite-sample workload results, not probability guarantees or q-dimensional volumes.',
         precision='Ordinary IEEE double; small roundoff diagnosed, no machine-verified interval claim.',
         threads={key:os.environ.get(key) for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']})
    (OUT/'metadata.json').write_text(json.dumps(metadata,indent=2))
    return results

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--quick',action='store_true');args=ap.parse_args()
    run(args.quick)
