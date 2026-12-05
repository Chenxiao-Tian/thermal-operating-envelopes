#!/usr/bin/env python3
"""Publication figures and exact tables from the executed revision experiments."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import NullLocator

ROOT=Path(__file__).resolve().parent;FIG=ROOT/'figures';DATA=ROOT/'data'
FIG.mkdir(parents=True,exist_ok=True)
ENR=DATA/'revision_enrichment';ROB=DATA/'revision_engineering'
rows=json.loads((ENR/'results.json').read_text());cases={r['tag']:r for r in rows}
meta=json.loads((ROB/'metadata.json').read_text());rrows=json.loads((ROB/'results.json').read_text())
NAVY='#17324D';TEAL='#087F8C';ORANGE='#D18324';RED='#B65349';GREY='#6D7885';PURPLE='#5869B1'
COL={'energy':ORANGE,'width':PURPLE,'capacity':TEAL};LAB={'energy':'Energy','width':'Output width','capacity':'Capacity'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,
 'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#8A949E','axes.labelcolor':NAVY,'text.color':NAVY,'xtick.color':GREY,'ytick.color':GREY,
 'grid.color':'#DDE3E8','grid.linewidth':.6,'lines.linewidth':1.7,'figure.dpi':140,'savefig.dpi':300,
 'pdf.fonttype':42,'ps.fonttype':42,'mathtext.fontset':'dejavusans'})

def save(fig,name):
    for ext in ['pdf','svg','png']:fig.savefig(FIG/f'{name}.{ext}',bbox_inches='tight',pad_inches=.07)
    plt.close(fig)
def panel(ax,text):ax.set_title(text,loc='left',fontweight='bold',pad=9)
def domain(ax):
    ax.set(xlim=(0,1),ylim=(0,1),xlabel=r'$x/L$',ylabel=r'$y/L$',aspect='equal')
    ax.set_xticks([0,.5,1]);ax.set_yticks([0,.5,1])

# Geometry and an actually computed equal-power temperature field.
fig,axs=plt.subplots(1,2,figsize=(7.15,3.25),layout='constrained')
ax=axs[0];ax.add_patch(Rectangle((0,0),1,1,fc='#EFF2F5',ec=ORANGE,lw=2))
ax.plot([0,0],[0,1],color=NAVY,lw=3)
ax.add_patch(Rectangle((0,4/16),1,2/16,fc='#8CC8C5',ec='none'))
ax.add_patch(Rectangle((7/16,4/16),2/16,10/16,fc='#8CC8C5',ec='none'))
for i,b in enumerate(meta['source_boxes']):
    ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fc='#D47A68',ec=RED,lw=.8))
    ax.text((b[0]+b[1])/2,(b[2]+b[3])/2,str(i+1),ha='center',va='center',fontsize=7.5,color='white',fontweight='bold')
for m,b in enumerate(meta['sensor_boxes']):
    ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fc='none',ec=NAVY,lw=1.3,ls='--'))
    ax.text((b[0]+b[1])/2,(b[2]+b[3])/2,f'$S_{m+1}$',ha='center',va='center',fontsize=7.5)
domain(ax);panel(ax,'(a) Eight sources and five sensors')
ax.text(.5,.955,'Robin cooling',ha='center',fontsize=8,color=ORANGE)
ax.text(.035,.45,r'$u=0$',rotation=90,va='center',fontsize=8,color=NAVY)
ax.text(.62,.28,r'$k=10$',ha='center',fontsize=8)
ax.text(.5,.015,'Filled: heaters   Dashed: mean-temperature sensors',ha='center',fontsize=6.6,color=GREY)
d=np.load(ROB/'bi2p0_n64.npz');tri=mtri.Triangulation(*d['p'],d['t'].T)
ax=axs[1];im=ax.tripcolor(tri,d['U'][:,:8]@np.full(8,1/8),shading='gouraud',cmap='inferno',vmin=0,rasterized=True)
domain(ax);panel(ax,'(b) Equal-power loading')
cb=fig.colorbar(im,ax=ax,shrink=.8,pad=.025);cb.set_label('Temperature rise $u$')
save(fig,'Figure_11_Robin_Model')

# Two-source picture of nested inner regions, and actual shared-mode histories.
tag='dirichlet_c10_n16_to_64';c=cases[tag];d=np.load(ENR/f'{tag}_capacity.npz');W=d['W']
fig,axs=plt.subplots(1,2,figsize=(7.15,3.15),layout='constrained')
ax=axs[0]
cols=[GREY,'#88BEBB',TEAL,NAVY]
for k,col in enumerate(cols[:len(d['cap_in'])]):
    xy=d['cap_in'][k,:,None]*W
    ax.plot(xy[:,0],xy[:,1],color=col,label=f'{k} shared modes',lw=1.7)
ax.set(xlabel=r'$p_1$',ylabel=r'$p_2$',xlim=(0,.47),ylim=(0,.44));ax.grid(alpha=.5)
panel(ax,'(a) Nested inner boundaries');ax.legend(frameon=False,loc='upper right',fontsize=7.5)
ax=axs[1]
for key,v in c['strategies'].items():
    rr=v['rows'];ax.plot([x['mode_count'] for x in rr],[x['mean_normalized_capacity_gap'] for x in rr],marker='o',ms=3,color=COL[key],label=LAB[key])
ax.axhline(c['all_field_ritz']['mean_normalized_capacity_gap'],color=GREY,ls='--',lw=1.1,label='All-field Ritz, fixed flux')
ax.axhline(c['fresh_flux_fine']['mean_normalized_capacity_gap'],color=NAVY,ls=':',lw=1.3,label='Fine fields and fluxes')
ax.set(xlabel='Accepted shared modes',ylabel='Normalized capacity gap $B$',xticks=[0,1,2,3]);ax.grid(alpha=.5)
panel(ax,'(b) Conforming correction');ax.legend(frameon=False,fontsize=7,loc='upper right')
save(fig,'Figure_12_Shared_Ritz_Enrichment')

# Three cooling strengths: complete budget curves, including adverse comparisons.
fig,axs=plt.subplots(1,3,figsize=(7.2,2.85),layout='constrained')
for ax,bi in zip(axs,['0p5','2p0','8p0']):
    c=cases[f'robin_bi{bi}_c10_n16_to_64']
    for key,v in c['strategies'].items():
        rr=v['rows'];ax.plot([x['mode_count'] for x in rr],[x['mean_normalized_capacity_gap'] for x in rr],color=COL[key],label=LAB[key],marker='o',ms=2.3)
    ax.axhline(c['all_field_ritz']['mean_normalized_capacity_gap'],color=GREY,ls='--',lw=1.1)
    ax.axhline(c['fresh_flux_fine']['mean_normalized_capacity_gap'],color=NAVY,ls=':',lw=1.2)
    ax.set(xlabel='Accepted shared modes',xticks=[0,4,8,13]);ax.grid(alpha=.5)
    panel(ax,r'$\mathrm{Bi}='+bi.replace('p','.')+'$')
axs[0].set_ylabel('Normalized capacity gap $B$');axs[2].legend(frameon=False,fontsize=7)
save(fig,'Figure_13_Robin_Enrichment_Comparison')

# Compare capacity selection with the close output-width comparator, equal modes.
tags=['robin_bi0p5_c10_n16_to_64','robin_bi2p0_c10_n16_to_64','robin_bi8p0_c10_n16_to_64',
      'robin_bi2p0_c10_n32_to_128','robin_bi2p0_c10_n16_to_64_sensor3_tight','robin_bi2p0_c10_n16_to_64_alternating']
labels=['Bi = 0.5','Bi = 2','Bi = 8','Finer search pair','Tighter sensor 3','Alternating limits']
ratio=np.array([[cases[t]['strategies']['capacity']['rows'][k]['mean_normalized_capacity_gap']/cases[t]['strategies']['width']['rows'][k]['mean_normalized_capacity_gap'] for k in [1,4,8]] for t in tags])
fig,ax=plt.subplots(figsize=(6.2,3.45),layout='constrained')
im=ax.imshow(ratio,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=.86,vcenter=1,vmax=1.14),aspect='auto')
for i in range(6):
    for j in range(3):ax.text(j,i,f'{ratio[i,j]:.3f}',ha='center',va='center',fontsize=10,color=NAVY)
ax.set_xticks(range(3),['1 mode','4 modes','8 modes']);ax.set_yticks(range(6),labels)
panel(ax,'Capacity / output-width normalized gap')
fig.colorbar(im,ax=ax,shrink=.9,pad=.025,label='Below 1 favors capacity selection')
save(fig,'Figure_14_Constraint_Sensitivity')

# Selective two-field updates: actual alternating solves overcome the fixed-flux floor.
two=json.loads((DATA/'revision_twofield'/'results.json').read_text())
fig,axs=plt.subplots(1,3,figsize=(7.2,2.95),layout='constrained')
for ax,bi in zip(axs,[.5,2.,8.]):
    c=next(x for x in two if x['film']==bi);rr=c['selective']['rows']
    x=np.array([z['step'] for z in rr]);y=np.array([z['mean_normalized_capacity_gap'] for z in rr])
    ax.plot(x,y,color=TEAL,lw=1.8,label='Alternating shared updates')
    ax.scatter(x[1::2],y[1::2],s=15,color=ORANGE,zorder=4,label='Potential update')
    ax.scatter(x[2::2],y[2::2],s=15,color=TEAL,marker='s',zorder=4,label='Flux update')
    ax.axhline(c['baselines']['potential_only_floor']['mean_normalized_capacity_gap'],color=GREY,ls='--',lw=1.2,label='Potential-only floor')
    ax.axhline(c['baselines']['all_field_twofield']['mean_normalized_capacity_gap'],color=NAVY,ls=':',lw=1.2,label='Full two-field result')
    ax.set(xlabel='Total accepted shared updates',xticks=[0,6,13,20,26]);ax.grid(alpha=.4)
    panel(ax,r'$\mathrm{Bi}='+str(bi)+'$')
axs[0].set_ylabel('Normalized capacity gap $B$');axs[2].legend(frameon=False,fontsize=6.4,loc='upper right')
save(fig,'Figure_15_Two_Field_Updates')

# Residual geometry before/after both kinds of actual correction.
c=next(x for x in two if x['film']==2.)
d=np.load(DATA/'revision_twofield'/'robin_bi2p0_c10_n16_to_64.npz')
o=np.load(ENR/'robin_bi2p0_c10_n16_to_64_all_field.npz')
matrices=[d['S'][0,:8,:8],o['S'][:8,:8],d['S'][-1,:8,:8]]
fig,axs=plt.subplots(1,3,figsize=(7.2,2.7),layout='constrained')
vmax=max(float(np.abs(x).max()) for x in matrices)
for ax,g,title in zip(axs,matrices,['(a) Initial certificate','(b) Potential-only floor','(c) Both fields corrected']):
    im=ax.imshow(g,cmap='RdBu_r',vmin=-vmax,vmax=vmax)
    ax.set(xticks=[0,3,7],xticklabels=['1','4','8'],yticks=[0,3,7],yticklabels=['1','4','8'],xlabel='Source index',ylabel='Source index')
    panel(ax,title)
fig.colorbar(im,ax=axs,shrink=.72,pad=.025,label='Source-defect Gram entry')
save(fig,'Figure_17_Defect_Gram_Updates')

# A deterministic eight-source mixture path for an engineering interpretation.
frac=np.linspace(0,1,401);Wpath=np.full((len(frac),8),.05)
Wpath[:,0]=.7*frac;Wpath[:,3]=.7*(1-frac)
limits=np.full(5,.30);ref=np.array(json.loads((ROB/'reference_bi2p0.json').read_text())['J'])
means=Wpath@ref.T;capref=np.min(limits[None]/means,axis=1);active=np.argmin(limits[None]/means,axis=1)+1
def pathcaps(S,C):
    mm=Wpath@C.T;rad=.5*np.sqrt(np.einsum('ai,ij,aj->a',Wpath,S[:8,:8],Wpath))[:,None]*np.sqrt(np.diag(S)[8:])[None]
    return np.min(limits[None]/(mm+rad),axis=1),np.min(limits[None]/(mm-rad),axis=1)
initial=pathcaps(d['S'][0],d['C'][0]);fixed=pathcaps(o['S'],o['C']);final=pathcaps(d['S'][-1],d['C'][-1])
fig,axs=plt.subplots(1,2,figsize=(7.15,3.0),layout='constrained')
ax=axs[0]
for (lo,hi),col,lab,alpha in [(initial,GREY,'Initial interval',.18),(fixed,ORANGE,'Potential-only interval',.3),(final,TEAL,'Two-field interval',.6)]:
    ax.fill_between(frac,lo,hi,color=col,alpha=alpha,label=lab)
    ax.plot(frac,lo,color=col,lw=.8);ax.plot(frac,hi,color=col,lw=.8)
ax.plot(frac,capref,color=NAVY,ls='--',lw=1.1,label='Fine FE reference')
ax.set(xlabel=r'Fraction $a$ in $w_1=0.7a$',ylabel='Total dimensionless power capacity');ax.grid(alpha=.35)
panel(ax,'(a) Power-allocation path');ax.legend(frameon=False,fontsize=7)
ax=axs[1]
ax.step(frac,active,where='mid',color=NAVY,lw=1.8)
ax.set(xlabel=r'Fraction $a$ in $w_1=0.7a$',ylabel='Reference limiting sensor',yticks=[1,2,3,4,5],ylim=(.7,5.3));ax.grid(alpha=.4)
panel(ax,'(b) Limiting sensor')
save(fig,'Figure_18_Directional_Capacities')

# Manufactured Robin problems: physical exact output and double precision floor.
tests=json.loads((ROB/'manufactured.json').read_text());quad=[x for x in tests if x['kind']=='quadratic'];aff=[x for x in tests if x['kind']=='affine']
fig,axs=plt.subplots(1,2,figsize=(7.15,2.95),layout='constrained')
ax=axs[0]
ax.loglog([x['n'] for x in quad],[abs(x['J_h']-x['J_exact']) for x in quad],'o-',color=ORANGE,label='Raw FE output error')
ax.loglog([x['n'] for x in quad],[x['absolute_center_error'] for x in quad],'s-',color=PURPLE,label='Corrected-center error')
ax.loglog([x['n'] for x in quad],[x['radius'] for x in quad],'^-',color=TEAL,label='Enclosing half-width')
ax.set(xlabel='Grid subdivisions $n$',ylabel='Absolute output quantity',xticks=[8,16,32,64]);ax.set_xticklabels(['8','16','32','64']);ax.xaxis.set_minor_locator(NullLocator());ax.grid(which='both',alpha=.4)
panel(ax,'(a) Quadratic solution, $J=1/3$');ax.legend(frameon=False,fontsize=7)
ax=axs[1]
ax.semilogy([x['n'] for x in aff],[x['absolute_center_error'] for x in aff],'o-',color=RED,label='Computed center error')
ax.semilogy([x['n'] for x in aff],[x['radius'] for x in aff],'s-',color=TEAL,label='Computed half-width')
ax.set(xlabel='Grid subdivisions $n$',ylabel='Absolute output quantity',xticks=[8,16,32,64]);ax.grid(which='both',alpha=.4)
panel(ax,'(b) Affine precision limit');ax.legend(frameon=False,fontsize=7,loc='center right')
save(fig,'Figure_16_Robin_Verification')

# Generate numerical tables to avoid retyping manuscript results.
table=['\\begin{table}[tbp]\\centering\\small',
 '\\caption{Equal accepted-mode budgets in the eight-source Robin cases. $B$ is the mean capacity width divided by each direction\'s initial inner capacity. All values below are $100B$. Width denotes the output-width comparator.}\\label{tab:shared-budgets}',
 '\\begin{tabular}{lrrrrr}\\toprule Case & Initial & Width, 4 & Capacity, 4 & Width, 8 & Capacity, 8\\\\\\midrule']
for tag,label in zip(tags,labels):
    c=cases[tag];sw=c['strategies']['width']['rows'];sc=c['strategies']['capacity']['rows']
    vals=[sw[0]['mean_normalized_capacity_gap'],sw[4]['mean_normalized_capacity_gap'],sc[4]['mean_normalized_capacity_gap'],sw[8]['mean_normalized_capacity_gap'],sc[8]['mean_normalized_capacity_gap']]
    table.append(label+' & '+' & '.join(f'{100*v:.3f}' for v in vals)+r'\\')
table+=['\\bottomrule\\end{tabular}\\end{table}']
(ROOT/'manuscript'/'Revision_Budget_Table.tex').write_text('\n'.join(table)+'\n')
table=['\\begin{table}[tbp]\\centering\\small',
 '\\caption{The fixed-flux floor and its removal by a nested full flux refresh for the $16\\to64$ Robin experiments. Values are $100B$. The all-field comparison solves all thirteen fine residual right-hand sides; it is not used to select shared modes.}\\label{tab:floor}',
 '\\begin{tabular}{rrrrr}\\toprule Bi & Initial & All-field Ritz & Fine flux refresh & Fixed-flux reduction (\\%)\\\\\\midrule']
for bi in ['0p5','2p0','8p0']:
    c=cases[f'robin_bi{bi}_c10_n16_to_64'];v0=c['strategies']['width']['rows'][0]['mean_normalized_capacity_gap'];vf=c['all_field_ritz']['mean_normalized_capacity_gap'];vr=c['fresh_flux_fine']['mean_normalized_capacity_gap']
    table.append(f"{bi.replace('p','.')} & {100*v0:.3f} & {100*vf:.3f} & {100*vr:.3f} & {100*(1-vf/v0):.2f}"+r'\\')
table+=['\\bottomrule\\end{tabular}\\end{table}']
(ROOT/'manuscript'/'Revision_Floor_Table.tex').write_text('\n'.join(table)+'\n')
summary=dict(enrichment_case_count=len(rows),engineering_case_count=len(rrows),threshold_comparison_ratios=ratio.tolist(),
             max_center_identity_error=max(v['max_corrected_center_identity_error'] for c in rows for v in c['strategies'].values()),
             max_signed_nesting_violation=max(v['max_signed_load_interval_nesting_violation'] for c in rows for v in c['strategies'].values()),
             all_enrichment_reference_checks=all(r.get('reference_outputs_covered',False) and r.get('reference_capacities_covered',False) for c in rows for v in c['strategies'].values() for r in v['rows']),
             all_robin_reference_checks=all(r['reference_all_outputs_covered'] and r['reference_all_capacities_covered'] for r in rrows))
(DATA/'revision_summary.json').write_text(json.dumps(summary,indent=2))
print('Revision figures 11--18 and numerical tables generated.')
