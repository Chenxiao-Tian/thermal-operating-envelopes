#!/usr/bin/env python3
"""Independent physical bulk+Robin quadrature audit of Ritz/flux updates.

Interpolates the OLD RT0 flux at NEW-mesh quadrature points and integrates
actual updated defects. It does not use the algebraic Gram downdate formula
to produce the independent comparison matrix.
"""
from pathlib import Path
import json,time
import numpy as np
from scipy.sparse.linalg import splu
import revision_engineering as eng
import revision_enrichment as enrich
OUT=eng.ROOT/'data'/'revision_enrichment'
OUT.mkdir(parents=True,exist_ok=True)

def interpolate_flux(coarse,fine):
    x=fine['p1'].global_coordinates();y=fine['trace'].global_coordinates()
    bulk=[];boundary=[]
    for i in range(coarse['U'].shape[1]):
        evaluator=coarse['rt'].interpolator(coarse['tau'][:,i])
        bulk.append(evaluator(x.reshape(2,-1)).reshape(x.shape))
        vb=evaluator(y.reshape(2,-1)).reshape(y.shape)
        boundary.append(np.sum(vb*fine['trace'].normals,axis=0))
    return np.array(bulk),np.array(boundary)

def direct_gram(U,fine,tau_volume,tau_normal):
    bulk=[];boundary=[]
    for i in range(U.shape[1]):
        bulk.append(tau_volume[i]+fine['kq'][None]*fine['p1'].interpolate(U[:,i]).grad)
        boundary.append(fine['h']*fine['trace'].interpolate(U[:,i])-tau_normal[i]-fine['boundary_data'][i])
    bv=np.array(bulk);bb=np.array(boundary)
    gv=np.einsum('icev,jcev,ev->ij',bv,bv,fine['p1'].dx/fine['kq'],optimize=True)
    gb=np.einsum('ifv,jfv,fv->ij',bb,bb,fine['trace'].dx/fine['h'],optimize=True)
    return gv+gb,gv,gb

def direct_center(U,S,fine):
    q=fine['q'];K=fine['K'];F=fine['F']
    return F[:,q:].T@U[:,:q]+U[:,q:].T@(F[:,:q]-K@U[:,:q])+.5*S[q:,:q]

def main():
    start=time.perf_counter()
    coarse=eng.solve_engineering(16,2.,10.)
    fine=eng.assemble_engineering(32,2.,10.)
    ref=np.array(json.loads((eng.OUT/'reference_bi2p0.json').read_text())['J'])
    d,a=enrich.enrich(coarse,fine,eng.LIMITS,(ref,eng.LIMITS),'capacity',max_modes=3)
    transfer=coarse['p1'].probes(fine['mesh'].p).tocsr()
    U0=transfer@coarse['U'];U=U0.copy()
    U[fine['free']]+=a['modes']@a['mode_coefficients']
    tv,tn=interpolate_flux(coarse,fine)
    S0direct,V0,B0=direct_gram(U0,fine,tv,tn)
    Sdirect,V,B=direct_gram(U,fine,tv,tn)
    Cdirect=direct_center(U,Sdirect,fine)
    oracle,oa=enrich.all_field_ritz(coarse,fine,eng.LIMITS,(ref,eng.LIMITS))
    free=fine['free'];Uf=np.zeros_like(U)
    Uf[free]=splu(fine['K'][free][:,free].tocsc()).solve(fine['F'][free])
    Soracle_direct,Voracle,Boracle=direct_gram(Uf,fine,tv,tn)
    Coracle_direct=direct_center(Uf,Soracle_direct,fine)
    fresh=eng.solve_engineering(32,2.,10.)
    tvfresh=np.array([np.asarray(fresh['rt'].interpolate(fresh['tau'][:,i])) for i in range(U.shape[1])])
    tnfresh=np.array([np.sum(np.asarray(fresh['rt_trace'].interpolate(fresh['tau'][:,i]))*fresh['rt_trace'].normals,axis=0) for i in range(U.shape[1])])
    dv=tv-tvfresh;dn=tn-tnfresh
    Eflux_direct=np.einsum('icev,jcev,ev->ij',dv,dv,fine['p1'].dx/fine['kq'],optimize=True)+np.einsum('ifv,jfv,fv->ij',dn,dn,fine['trace'].dx/fine['h'],optimize=True)
    removal=oa['S']-fresh['full_gram']
    q=fine['q']
    expected_center=oa['C']-.5*removal[q:,:q]
    # Both scalar endpoints tested on a separate large signed-load set.
    rng=np.random.default_rng(20261209);W=rng.normal(size=(10000,q))
    before=enrich.certificate(oa['S'],oa['C'],q,W,eng.LIMITS)
    after=enrich.certificate(fresh['full_gram'],fresh['C'],q,W,eng.LIMITS)
    violation=max(0.,float(np.max(before['lower']-after['lower'])),float(np.max(after['upper']-before['upper'])))
    report={'case':'Robin h=2,contrast10,n16→n32,8sources5outputs','accepted_modes':int(a['modes'].shape[1]),
       'coarse_flux_reintegration_gram_max_abs_error':float(np.max(np.abs(S0direct-coarse['full_gram']))),
       'three_mode_direct_bulk_robin_gram_max_abs_error':float(np.max(np.abs(Sdirect-a['S'][-1]))),
       'three_mode_direct_center_max_abs_error':float(np.max(np.abs(Cdirect-a['C'][-1]))),
       'three_mode_direct_gram_min_eigenvalue':float(np.linalg.eigvalsh(Sdirect).min()),
       'three_mode_boundary_gram_trace':float(np.trace(B)),
       'three_mode_bulk_gram_trace':float(np.trace(V)),
       'all_field_direct_gram_max_abs_error':float(np.max(np.abs(Soracle_direct-oa['S']))),
       'all_field_direct_center_max_abs_error':float(np.max(np.abs(Coracle_direct-oa['C']))),
       'fresh_and_independent_potential_max_abs_difference':float(np.max(np.abs(Uf-fresh['U']))),
       'flux_removal_vs_direct_flux_difference_gram_max_abs_error':float(np.max(np.abs(removal-Eflux_direct))),
       'flux_removal_min_eigenvalue':float(np.linalg.eigvalsh(removal).min()),
       'flux_center_update_error':float(np.max(np.abs(fresh['C']-expected_center))),
       'flux_refresh_signed_nesting_violation_10000_loads':violation,
       'elapsed_seconds':time.perf_counter()-start,
       'precision':'All direct quadratures and solves are ordinary double; these tests independently check implementation identities, not directed-rounding certification.'}
    (OUT/'independent_quadrature_audit.json').write_text(json.dumps(report,indent=2))
    np.savez_compressed(OUT/'independent_quadrature_audit.npz',S0direct=S0direct,Sdirect=Sdirect,Sdowndated=a['S'][-1],Cdirect=Cdirect,Cupdated=a['C'][-1],
                        Soracle_direct=Soracle_direct,Sfresh=fresh['full_gram'],Eflux_direct=Eflux_direct,Eflux_subtracted=removal,
                        boundaryGram=B,bulkGram=V)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
