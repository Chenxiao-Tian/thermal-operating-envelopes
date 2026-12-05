#!/usr/bin/env python3
"""Mixed Dirichlet/Robin 8-source, 5-output FEM benchmark.

Independent of the original fully Dirichlet benchmark. The augmented defect
includes the Robin boundary term and uses exact polynomial quadrature.
Public interfaces: assemble_engineering(), solve_engineering(), evaluate_loads().
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import argparse,json,time,sys,platform,csv
import numpy as np
import scipy
from scipy.sparse import bmat
from scipy.sparse.linalg import splu
import skfem
from skfem import MeshTri,Basis,FacetBasis,ElementTriP1,ElementTriP0,ElementTriRT0,asm,BilinearForm,LinearForm
from skfem.helpers import dot,grad,div

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'data'/'revision_engineering'
OUT.mkdir(parents=True,exist_ok=True)
SOURCE_BOXES=np.array([[2,4,11,13],[6,8,12,14],[10,12,11,13],[13,15,8,10],
                       [10,12,5,7],[6,8,3,5],[2,4,5,7],[3,5,1,3]],dtype=float)/16
SENSOR_BOXES=np.array([[4,6,10,12],[8,10,12,14],[12,14,5,7],[7,9,6,8],[3,5,7,9]],dtype=float)/16
LIMITS=np.full(5,.30)

@BilinearForm
def bulk_stiffness(u,v,w): return w.k*dot(grad(u),grad(v))
@BilinearForm
def robin_stiffness(u,v,w): return w.h*u*v
@BilinearForm
def bulk_flux_mass(u,v,w): return dot(u,v)/w.k
@BilinearForm
def robin_flux_mass(u,v,w): return dot(u,w.n)*dot(v,w.n)/w.h
@BilinearForm
def divergence(u,v,w): return div(u)*v
@BilinearForm
def gradient_coupling(u,v,w): return dot(grad(u),v)
@BilinearForm
def trace_coupling(u,v,w): return u*dot(v,w.n)
@LinearForm
def volume_load(v,w): return w.f*v
@LinearForm
def boundary_load(v,w): return w.r*v
@LinearForm
def boundary_flux_rhs(v,w): return w.r*dot(v,w.n)/w.h

@dataclass(frozen=True)
class Specification:
    contrast:float=10.
    film:float=2.
    manufactured:str|None=None
    intorder:int=2

def mesh_at(n): return MeshTri.init_tensor(np.linspace(0,1,n+1),np.linspace(0,1,n+1))
def boxmask(x,b): return (x[0]>b[0]-1e-12)&(x[0]<b[1]+1e-12)&(x[1]>b[2]-1e-12)&(x[1]<b[3]+1e-12)
def _data(mesh,spec):
    x=mesh.p[:,mesh.t].mean(axis=1)
    if spec.manufactured is not None:
        f=np.ones((mesh.t.shape[1],2))
        if spec.manufactured=='affine': f[:,0]=0.
        return np.ones(mesh.t.shape[1]),f,1,1
    path=((x[1]>4/16)&(x[1]<6/16))|((x[0]>7/16)&(x[0]<9/16)&(x[1]>4/16)&(x[1]<14/16))
    k=np.where(path,spec.contrast,1.)
    f=np.column_stack([boxmask(x,b)/((b[1]-b[0])*(b[3]-b[2])) for b in np.vstack([SOURCE_BOXES,SENSOR_BOXES])])
    return k,f,len(SOURCE_BOXES),len(SENSOR_BOXES)

def _assemble(n,spec,mesh=None):
    start=time.perf_counter()
    if spec.film<=0: raise ValueError('Robin film must be strictly positive; zero-film Neumann edges require a different constrained boundary treatment.')
    if mesh is None: mesh=mesh_at(n)
    p1=Basis(mesh,ElementTriP1(),intorder=spec.intorder)
    robin=mesh.facets_satisfying(lambda x:~np.isclose(x[0],0.),boundaries_only=True)
    dnodes=p1.get_dofs(lambda x:np.isclose(x[0],0.)).all()
    free=np.setdiff1d(np.arange(p1.N),dnodes)
    trace=FacetBasis(mesh,ElementTriP1(),facets=robin,intorder=spec.intorder)
    k,f,q,m=_data(mesh,spec)
    kq=k[:,None]*np.ones_like(p1.dx)
    hq=np.full_like(trace.dx,spec.film)
    rb=np.zeros((q+m,*trace.dx.shape))
    if spec.manufactured:
        x=trace.global_coordinates()
        if spec.manufactured=='affine':
            ue=x[0];normal_derivative=trace.normals[0]
        elif spec.manufactured=='quadratic':
            ue=x[0]-.5*x[0]**2
            normal_derivative=(1-x[0])*trace.normals[0]
        else: raise ValueError(spec.manufactured)
        rb[0]=normal_derivative+hq*ue
    Kbulk=asm(bulk_stiffness,p1,k=kq).tocsc()
    Krobin=asm(robin_stiffness,trace,h=hq).tocsc()
    K=(Kbulk+Krobin).tocsc()
    F=np.column_stack([asm(volume_load,p1,f=f[:,i,None]*np.ones_like(p1.dx))+asm(boundary_load,trace,r=rb[i]) for i in range(q+m)])
    return {'mesh':mesh,'p1':p1,'trace':trace,'robin_facets':robin,'free':free,'dirichlet_dofs':dnodes,
            'k':k,'kq':kq,'f':f,'h':hq,'boundary_data':rb,'K':K,'A':K,'K_bulk':Kbulk,'K_robin':Krobin,'F':F,
            'q':q,'m':m,'spec':spec,'ndof':int(len(free)),'nnode':int(p1.N),'ntri':int(mesh.t.shape[1]),
            'assembly_seconds':time.perf_counter()-start}

def assemble_engineering(n=32,film=2.,contrast=10.,mesh=None):
    """Assemble fine-space K and all8 source +5 output RHSs, without solving.

    All source and sensor boxes fit a16-subdivision mesh. Supply a conforming
    fitted mesh or use n divisible by16. Boundary condition: left Dirichlet,
    bottom/top/right Robin with positive dimensionless film coefficient.
    """
    if mesh is None and n%16: raise ValueError('Engineering n must be divisible by16 to fit data.')
    return _assemble(n,Specification(contrast=float(contrast),film=float(film)),mesh=mesh)

def _solve(a,certificate=True):
    start=time.perf_counter(); free=a['free'];K=a['K'];F=a['F'];q=a['q'];m=a['m']
    factor=splu(K[free][:,free].tocsc())
    U=np.zeros((a['nnode'],q+m));U[free]=factor.solve(F[free])
    a['U']=U
    a['J']=F[:,q:].T@U[:,:q]
    a['primal_dual_seconds']=time.perf_counter()-start
    a['fe_residual_max']=float(np.max(np.abs((K@U-F)[free])))
    if not certificate:
        a['offline_seconds']=a['assembly_seconds']+time.perf_counter()-start
        return a
    s=time.perf_counter()
    p1=a['p1'];mesh=a['mesh'];spec=a['spec']
    rt=Basis(mesh,ElementTriRT0(),intorder=spec.intorder)
    p0=Basis(mesh,ElementTriP0(),intorder=spec.intorder)
    rt_trace=FacetBasis(mesh,ElementTriRT0(),facets=a['robin_facets'],intorder=spec.intorder)
    Mbulk=asm(bulk_flux_mass,rt,k=a['kq']).tocsc()
    Mrobin=asm(robin_flux_mass,rt_trace,h=a['h']).tocsc()
    M=(Mbulk+Mrobin).tocsc()
    B=asm(divergence,rt,p0).tocsc()
    Hbulk=asm(gradient_coupling,p1,rt).tocsc()
    Hrobin=asm(trace_coupling,a['trace'],rt_trace).tocsc()
    Rb=np.column_stack([asm(boundary_flux_rhs,rt_trace,r=a['boundary_data'][i],h=a['h']) for i in range(q+m)])
    area=p1.dx.sum(axis=1)
    constraints=a['f']*area[:,None]
    rhs=np.vstack([-Hbulk@U+Hrobin@U-Rb,constraints])
    saddle=bmat([[M,B.T],[B,None]],format='csc')
    a['flux_assembly_seconds']=time.perf_counter()-s
    s=time.perf_counter();ff=splu(saddle);dual=ff.solve(rhs);tau=dual[:rt.N]
    a['flux_factor_solve_seconds']=time.perf_counter()-s
    s=time.perf_counter()
    bulk=[];boundary=[]
    for i in range(q+m):
        bulk.append(np.asarray(rt.interpolate(tau[:,i]))+a['kq'][None]*p1.interpolate(U[:,i]).grad)
        normal_flux=np.sum(np.asarray(rt_trace.interpolate(tau[:,i]))*rt_trace.normals,axis=0)
        boundary.append(a['h']*a['trace'].interpolate(U[:,i])-normal_flux-a['boundary_data'][i])
    bulk=np.asarray(bulk);boundary=np.asarray(boundary)
    gram_cells=np.einsum('icev,jcev,ev->eij',bulk,bulk,p1.dx/a['kq'],optimize=True)
    gram_facets=np.einsum('ifv,jfv,fv->fij',boundary,boundary,a['trace'].dx/a['h'],optimize=True)
    fullgram=gram_cells.sum(axis=0)+gram_facets.sum(axis=0)
    G=fullgram[:q,:q];Z2=np.diag(fullgram)[q:]
    algebraic=U[:,q:].T@(F[:,:q]-K@U[:,:q])
    C=a['J']+algebraic+.5*fullgram[q:,:q]
    mineig=float(np.linalg.eigvalsh(G).min())
    if mineig < -1e-12*max(1,np.linalg.norm(G)): raise RuntimeError('Indefinite source residual Gram.')
    balance=B@tau-constraints
    a.update({'rt':rt,'rt_trace':rt_trace,'M_rt':M,'M_rt_bulk':Mbulk,'M_rt_robin':Mrobin,'B_div':B,
              'H_bulk':Hbulk,'H_robin':Hrobin,'tau':tau,'G':G,'Z2':Z2,'C':C,
              'full_gram':fullgram,'all_gram':fullgram,'volume_gram_by_cell':gram_cells,'boundary_gram_by_facet':gram_facets,
              'algebraic_correction':algebraic,'gram_min_eig':mineig,
              'flux_integrated_residual_max':float(np.max(np.abs(balance))),
              'flux_divergence_L2_residual':np.sqrt(np.sum(balance**2/area[:,None],axis=0)),
              'robin_fraction_source_defect':np.diag(gram_facets.sum(axis=0))[:q]/np.diag(fullgram)[:q],
              'bulk_defects':bulk,'boundary_defects':boundary,
              'gram_seconds':time.perf_counter()-s})
    a['offline_seconds']=a['assembly_seconds']+time.perf_counter()-start
    return a

def solve_engineering(n=32,film=2.,contrast=10.,certificate=True,mesh=None):
    """Solve all basis fields; optionally construct augmented RT0 certificate.

    K/F/U include the Robin boundary bilinear form/data. Arrays full_gram,
    G,C,Z2 retain the augmented bulk+boundary defects. This function returns
    live scipy/skfem objects for Ritz enrichment or further independent audits.
    """
    return _solve(assemble_engineering(n,film,contrast,mesh),certificate=certificate)

def load_directions(seed=20261205):
    rng=np.random.default_rng(seed)
    groups=[];labels=[]
    for alpha in [.2,1.,5.]:
        groups.append(rng.dirichlet(np.full(8,alpha),size=2048));labels.extend([alpha]*2048)
    return np.vstack([np.eye(8),*groups]),np.r_[np.zeros(8),np.array(labels)]

def evaluate_loads(res,W,limits=LIMITS):
    tic=time.perf_counter();center=W@res['C'].T
    norm=np.sqrt(np.maximum(np.einsum('ai,ij,aj->a',W,res['G'],W),0))
    trnorm=np.abs(W)@np.sqrt(np.maximum(np.diag(res['G']),0))
    R=.5*norm[:,None]*np.sqrt(res['Z2'])[None]
    Rt=.5*trnorm[:,None]*np.sqrt(res['Z2'])[None]
    def capacities(rad):
        lo=center-rad;up=center+rad
        inner=np.min(np.where(up>0,limits[None]/np.maximum(up,1e-300),np.inf),axis=1)
        outer=np.min(np.where(lo>0,limits[None]/np.maximum(lo,1e-300),np.inf),axis=1)
        return inner,outer
    ci,co=capacities(R);ti,to=capacities(Rt)
    return {'center':center,'radius':R,'triangle_radius':Rt,'cap_in':ci,'cap_out':co,'cap_tri_in':ti,'cap_tri_out':to,
            'radius_ratio':norm/trnorm,'query_seconds':time.perf_counter()-tic}

def save_solution(res,path,queries=None):
    payload={k:res[k] for k in ['U','J','C','G','Z2','full_gram','k','f','free','tau','robin_facets','robin_fraction_source_defect']}
    payload.update(p=res['mesh'].p,t=res['mesh'].t)
    if queries: payload.update({k:v for k,v in queries.items() if isinstance(v,np.ndarray)})
    np.savez_compressed(path,**payload)

def manufactured_tests():
    report=[]
    for kind in ['affine','quadratic']:
        for n in [8,16,32,64]:
            a=_solve(_assemble(n,Specification(contrast=1.,film=2.,manufactured=kind,intorder=6)))
            exact=.5 if kind=='affine' else 1/3
            radius=.5*np.sqrt(a['G'][0,0]*a['Z2'][0]);center=a['C'][0,0]
            x=a['mesh'].p[0]
            nodal_exact=x if kind=='affine' else x-.5*x*x
            item={'kind':kind,'n':n,'ndof':a['ndof'],'J_exact':exact,'J_h':float(a['J'][0,0]),'center':float(center),'radius':float(radius),
                  'lower':float(center-radius),'upper':float(center+radius),'absolute_center_error':float(abs(center-exact)),
                  'exact_inside_interval':bool(center-radius<=exact<=center+radius),
                  'exact_inside_interval_1e_minus_12_tolerance':bool(center-radius-1e-12<=exact<=center+radius+1e-12),
                  'nodal_error_max':float(np.max(np.abs(a['U'][:,0]-nodal_exact))),
                  'fe_residual_max':a['fe_residual_max'],'flux_integrated_residual_max':a['flux_integrated_residual_max'],
                  'flux_divergence_L2_residual_max':float(np.max(a['flux_divergence_L2_residual'])),
                  'offline_seconds':a['offline_seconds']}
            report.append(item);print('manufactured',item,flush=True)
    (OUT/'manufactured.json').write_text(json.dumps(report,indent=2))
    return report

def run():
    manufactured_tests()
    W,groups=load_directions()
    np.savez_compressed(OUT/'directions.npz',W=W,dirichlet_alpha=groups)
    rows=[]
    for film in [.5,2.,8.]:
        ref128=solve_engineering(128,film,10,certificate=False)
        ref256=solve_engineering(256,film,10,certificate=False)
        means=W@ref256['J'].T
        caps=np.min(LIMITS[None]/means,axis=1)
        reference={'film':film,'contrast':10,'n':256,'coarser_n':128,'J':ref256['J'].tolist(),'J_coarser':ref128['J'].tolist(),
                   'max_relative_response_change':float(np.max(np.abs(ref256['J']-ref128['J'])/np.abs(ref256['J']))),
                   'reference_offline_seconds':ref256['offline_seconds'],
                   'active_sensor_counts':np.bincount(np.argmin(LIMITS[None]/means,axis=1),minlength=5).tolist()}
        token=str(film).replace('.','p')
        (OUT/f'reference_bi{token}.json').write_text(json.dumps(reference,indent=2))
        np.savez_compressed(OUT/f'reference_bi{token}.npz',p=ref256['mesh'].p,t=ref256['mesh'].t,k=ref256['k'],U=ref256['U'],J=ref256['J'],cap=caps)
        print('reference',reference,flush=True)
        for n in [16,32,64,128]:
            r=solve_engineering(n,film,10)
            e=evaluate_loads(r,W)
            relative=(e['cap_out']-e['cap_in'])/e['cap_in'];trrelative=(e['cap_tri_out']-e['cap_tri_in'])/e['cap_tri_in']
            ratio=(e['cap_out']-e['cap_in'])/(e['cap_tri_out']-e['cap_tri_in'])
            row={'n':n,'film':film,'contrast':10,'q':r['q'],'m':r['m'],'ndof':r['ndof'],'ntri':r['ntri'],'direction_count':len(W),
                 'radius_ratio_median':float(np.median(e['radius_ratio'])),'radius_ratio_min':float(np.min(e['radius_ratio'])),'radius_ratio_max':float(np.max(e['radius_ratio'])),
                 'relative_capacity_gap_median':float(np.median(relative)),'relative_capacity_gap_max':float(np.max(relative)),
                 'triangle_relative_capacity_gap_median':float(np.median(trrelative)),'capacity_width_ratio_median':float(np.median(ratio)),
                 'reference_all_outputs_covered':bool(np.all(means>=e['center']-e['radius']-1e-12)&np.all(means<=e['center']+e['radius']+1e-12)),
                 'reference_all_capacities_covered':bool(np.all(caps>=e['cap_in']-1e-12)&np.all(caps<=e['cap_out']+1e-12)),
                 'reference_n':256,'J':r['J'].tolist(),'C':r['C'].tolist(),'G':r['G'].tolist(),'Z2':r['Z2'].tolist(),
                 'gram_min_eig':r['gram_min_eig'],'fe_residual_max':r['fe_residual_max'],'flux_integrated_residual_max':r['flux_integrated_residual_max'],
                 'flux_divergence_L2_residual_max':float(np.max(r['flux_divergence_L2_residual'])),
                 'source_robin_defect_fraction_range':[float(r['robin_fraction_source_defect'].min()),float(r['robin_fraction_source_defect'].max())],
                 'assembly_seconds':r['assembly_seconds'],'primal_dual_seconds':r['primal_dual_seconds'],
                 'flux_assembly_seconds':r['flux_assembly_seconds'],'flux_factor_solve_seconds':r['flux_factor_solve_seconds'],'gram_seconds':r['gram_seconds'],
                 'offline_seconds':r['offline_seconds'],'query_seconds':e['query_seconds'],'complete_offline_and_queries_seconds':r['offline_seconds']+e['query_seconds']}
            rows.append(row);save_solution(r,OUT/f'bi{token}_n{n}.npz',e)
            (OUT/'results.json').write_text(json.dumps(rows,indent=2))
            print('engineering',film,n,{k:row[k] for k in ['ndof','radius_ratio_median','relative_capacity_gap_median','reference_all_outputs_covered','reference_all_capacities_covered','offline_seconds']},flush=True)
    metadata={'boundary':'u=0 on left x=0; k*normal_derivative(u)+h*u=r on bottom/top/right; r=0 in engineering cases.',
              'film_values':[.5,2.,8.],'conductivity':'background1; fitted T-shaped path10. Horizontal4/16<y<6/16 and vertical7/16<x<9/16,4/16<y<14/16.',
              'source_boxes':SOURCE_BOXES.tolist(),'sensor_boxes':SENSOR_BOXES.tolist(),'limits':LIMITS.tolist(),
              'source_sensor_overlap':'All source and sensor interiors are disjoint; no sensor right-hand-side coincides with a source.',
              'direction_count':len(W),'direction_design':'Eight pure-source vertices plus2048 Dirichlet simplex directions for each alpha0.2,1,5; seed20261205. A stress-test design, not an operational probability model.',
              'quadrature':'Degree2 exact for engineering P1/RT0 and fitted constant material/source/Robin data. Degree6 for polynomial nonzero manufactured Robin loading.',
              'certificate':'Physical flux divtau=f; augmented defect bulk=tau+k*graduh, Robin=h*uh-tau.n-r, norm weight k^-1 bulk and h^-1 Robin.',
              'timing':'offline_seconds includes assembly, all P1 solves, augmentedRT0 assembly/factor/solves and Gram integration. query_seconds times the entire fixed directional workload. File I/O, plotting and fine-reference work are excluded from per-case timings and explicit.',
              'floating_point':'Exact-arithmetic mathematical bounds; implementation uses ordinary double, not interval arithmetic.',
              'versions':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'skfem':skfem.__version__},'platform':platform.platform()}
    (OUT/'metadata.json').write_text(json.dumps(metadata,indent=2))
    export_metrics()
    return rows


def export_metrics():
    rows=json.loads((OUT/'results.json').read_text())
    scalar=[k for k,v in rows[0].items() if isinstance(v,(int,float,str,bool))]
    with (OUT/'results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=scalar,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    references=[json.loads((OUT/f'reference_bi{str(bi).replace(".","p")}.json').read_text()) for bi in [.5,2.,8.]]
    summary={'mesh_case_count':len(rows),'direction_count':rows[0]['direction_count'],
             'all_reference_output_checks':all(x['reference_all_outputs_covered'] for x in rows),
             'all_reference_capacity_checks':all(x['reference_all_capacities_covered'] for x in rows),
             'max_fe_residual':max(x['fe_residual_max'] for x in rows),
             'max_flux_integrated_residual':max(x['flux_integrated_residual_max'] for x in rows),
             'max_flux_divergence_L2_residual':max(x['flux_divergence_L2_residual_max'] for x in rows),
             'reference_monotonic_under_increasing_film':bool(all(np.all(np.array(references[i]['J'])>np.array(references[i+1]['J'])) for i in range(2))),
             'all_sensors_active_in_each_reference_case':all(all(n>0 for n in x['active_sensor_counts']) for x in references),
             'primary_n128':next(x for x in rows if x['film']==2. and x['n']==128)}
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--verify-only',action='store_true');args=parser.parse_args()
    if args.verify_only: manufactured_tests()
    else: run()
