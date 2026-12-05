#!/usr/bin/env python3
"""Publication figures from the saved FEM/RT0 experiment; no synthetic curves."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch
from matplotlib.colors import ListedColormap

ROOT=Path(__file__).resolve().parent
D=ROOT/'data'; OUT=ROOT/'figures'; OUT.mkdir(exist_ok=True)
rows=json.loads((D/'convergence.json').read_text())
meta=json.loads((D/'metadata.json').read_text())
limits=np.array(meta['limits'])
NAVY='#17324D'; TEAL='#087F8C'; ORANGE='#D18324'; RED='#B65349'; GREY='#6D7885'
COL={'uniform':GREY,'energy':ORANGE,'goal':'#5869B1','envelope':TEAL}
LABEL={'uniform':'Uniform','energy':'Energy','goal':'Multi-goal','envelope':'Envelope'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,
 'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8A949E',
 'axes.labelcolor':NAVY,'text.color':NAVY,'xtick.color':GREY,'ytick.color':GREY,
 'grid.color':'#DDE3E8','grid.linewidth':.6,'lines.linewidth':1.6,
 'figure.dpi':140,'savefig.dpi':300,'pdf.fonttype':42,'ps.fonttype':42,
 'mathtext.fontset':'dejavusans'})

def save(fig,name):
    for ext in ['pdf','svg','png']:
        fig.savefig(OUT/f'{name}.{ext}',bbox_inches='tight',pad_inches=.07)
    plt.close(fig)

def load(name): return np.load(D/name)
def panel(ax,label,title): ax.set_title(f'{label}  {title}',loc='left',pad=8,fontweight='bold')
def domain(ax):
    ax.set(xlim=(0,1),ylim=(0,1),xlabel=r'$x/L$',ylabel=r'$y/L$',aspect='equal')
    ax.set_xticks([0,.5,1]);ax.set_yticks([0,.5,1])
def outlines(ax,source_boxes=None,sensor_boxes=None):
    sb=meta['source_boxes'] if source_boxes is None else source_boxes
    for i,b in enumerate(sb):
        ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fill=False,ec=RED,lw=1.3))
    gb=meta['sensor_boxes'] if sensor_boxes is None else sensor_boxes
    for j,b in enumerate(gb):
        if j>=len(sb):ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fill=False,ec=NAVY,lw=1.2,ls='--'))

def refs(c,angle):
    if c==1:
        J=np.array(json.loads((D/'series_reference.json').read_text())['series'][-1]['J'])
    else:J=np.array(json.loads((D/f'reference_c{c}.json').read_text())['J'])
    W=np.column_stack([np.cos(angle),np.sin(angle)])
    return np.min(limits[None]/(W@J.T),axis=1)

# Figure 1: exact fitted engineering geometry.
fig=plt.figure(figsize=(7.05,3.4));gs=fig.add_gridspec(1,2,width_ratios=[1,1.02],wspace=.36)
ax=fig.add_subplot(gs[0]);ax.add_patch(Rectangle((0,0),1,1,fc='#EFF2F5',ec=NAVY,lw=1.8))
ax.add_patch(Rectangle((0,4/16),1,2/16,fc='#8CC8C5',ec='none'))
ax.add_patch(Rectangle((7/16,4/16),2/16,10/16,fc='#8CC8C5',ec='none'))
for i,b in enumerate(meta['source_boxes']):
    ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fc='#D47A68',ec=RED,lw=1.0))
    ax.annotate(f'$H_{i+1}=S_{i+1}$',((b[0]+b[1])/2,b[3]),xytext=(-8,13),textcoords='offset points',fontsize=9)
b=meta['sensor_boxes'][2];ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fc='none',ec=NAVY,lw=1.4,ls='--'))
ax.text(.58,.78,r'$S_3$',fontsize=10)
ax.text(.50,.31,r'$k=c$',ha='center',va='center',fontsize=11)
ax.text(.80,.17,r'$k=1$',ha='center',fontsize=10)
domain(ax);panel(ax,'(a)','Edge-cooled heat spreader')
ax.text(.5,.045,r'$u=0$ on all edges',ha='center',transform=ax.transAxes,fontsize=8,color=GREY)
ax=fig.add_subplot(gs[1]);ax.axis('off');panel(ax,'(b)','Model and decision variables')
text=[('Heat equation',r'$-\nabla\!\cdot(k\nabla u)=p_1f_1+p_2f_2$'),
 ('Unit-total source profiles',r'$f_i=|H_i|^{-1}\,\mathbf{1}_{H_i}$'),
 ('Regional sensor outputs',r'$J_m(u)=|S_m|^{-1}\!\int_{S_m}u\,dx$'),
 ('Temperature-rise limits',r'$t=(0.120,\ 0.100,\ 0.035)$'),
 ('Material contrast',r'$c\in\{1,10,100\}$')]
for j,(lab,eq) in enumerate(text):
    y=.90-.18*j;ax.text(0,y,lab,color=GREY,fontsize=8);ax.text(0,y-.075,eq,fontsize=11)
ax.text(0,-.025,'All coordinates, powers and temperatures are dimensionless.\nSchematic of the numerical model; no hardware measurement.',fontsize=7.5,color=GREY)
save(fig,'Figure_01_Model')

# Figure 2: solved temperature fields. Shared normalization per unit-power field.
d=load('c10_uniform_s3.npz');tr=mtri.Triangulation(*d['p'],d['t'].T)
fig,axs=plt.subplots(1,3,figsize=(7.2,2.65),layout='constrained')
vals=[d['U'][:,0],d['U'][:,1],d['U'][:,:2]@np.array([.25,.20])]
titles=[r'$p=(1,0)$',r'$p=(0,1)$','Combined']
for i,ax in enumerate(axs):
    im=ax.tripcolor(tr,vals[i],shading='gouraud',cmap='inferno',rasterized=True,vmin=0)
    outlines(ax);domain(ax);panel(ax,f'({chr(97+i)})',titles[i]);
    cb=fig.colorbar(im,ax=ax,shrink=.75,pad=.025);cb.set_label(r'$u$')
save(fig,'Figure_02_Temperature_Fields')

# Figure 3: actual residual Gram representation and amplitude-mixture effect.
d=load('c10_uniform_s1.npz');G=d['G'];g0=np.sqrt(G[0,0]);g1=np.sqrt(G[1,1]);corr=G[0,1]/(g0*g1)
fig,axs=plt.subplots(1,2,figsize=(7.1,3.05),layout='constrained')
ax=axs[0];v1=np.array([1.,0.]);v2=np.array([corr*g1/g0,np.sqrt(max(0,1-corr*corr))*g1/g0]);v=v1+v2
for vec,col,lab in [(v1,ORANGE,r'$r_1$'),(v2,'#5869B1',r'$r_2$'),(v,TEAL,r'$r_1+r_2$')]:
    ax.annotate('',xy=vec,xytext=(0,0),arrowprops={'arrowstyle':'->','color':col,'lw':2})
    ax.text(vec[0]+.045,vec[1]+.025,lab,color=col,fontsize=10)
ax.plot([v1[0],v[0]],[v1[1],v[1]],ls='--',color=GREY,lw=.8)
ax.plot([v2[0],v[0]],[v2[1],v[1]],ls='--',color=GREY,lw=.8)
ax.set(xlim=(-.12,1.65),ylim=(-.12,1.40),aspect='equal');ax.axis('off');panel(ax,'(a)','Two-dimensional Gram embedding')
ax.text(-.05,-.08,rf'$G_{{12}}/\sqrt{{G_{{11}}G_{{22}}}}={corr:.3f}$',fontsize=9)
ax=axs[1];a=np.linspace(0,1,301);W=np.column_stack([a,1-a]);gram=np.sqrt(np.einsum('ai,ij,aj->a',W,G,W));triangle=W@np.sqrt(np.diag(G));
ax.plot(a,gram/triangle,color=TEAL,lw=2);ax.axhline(1,color=ORANGE,ls='--',label='Triangle aggregation')
ax.fill_between(a,gram/triangle,1,color=TEAL,alpha=.10);ax.set(xlabel=r'Power fraction $p_1/(p_1+p_2)$',ylabel='Gram / triangle interval radius',ylim=(.66,1.05));ax.grid(True,alpha=.5)
panel(ax,'(b)','Same discrete fields, tighter radius');ax.legend(frameon=False,loc='upper right')
save(fig,'Figure_03_Residual_Interactions')

# Figure 4: operating sets, plotted from continuous radial formula sampled densely.
fig,axs=plt.subplots(1,3,figsize=(7.2,2.85),layout='constrained')
for ax,name,label in zip(axs,['c10_uniform_s0.npz','c10_uniform_s1.npz','c10_envelope_s7.npz'],['225 free DOFs','961 free DOFs','16,245 free DOFs']):
    d=load(name);a=d['angle'];W=np.array([np.cos(a),np.sin(a)]).T
    inn=W*d['cap_in'][:,None];out=W*d['cap_out'][:,None];rr=W*refs(10,a)[:,None]
    ax.fill(np.r_[0,out[:,0],0],np.r_[0,out[:,1],0],fc='#F4DDB6',ec='none')
    ax.fill(np.r_[0,inn[:,0],0],np.r_[0,inn[:,1],0],fc='#A7D8D2',ec='none')
    ax.plot(*out.T,color=ORANGE,lw=1.1);ax.plot(*inn.T,color=TEAL,lw=1.2)
    ax.plot(*rr.T,color=NAVY,lw=1.2,ls='--');ax.set(xlim=(0,.53),ylim=(0,.45),xlabel=r'$p_1$',ylabel=r'$p_2$',aspect='equal')
    ax.set_xticks([0,.2,.4]);ax.set_yticks([0,.2,.4]);panel(ax,f'({chr(97+list(axs).index(ax))})',label)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
fig.legend(handles=[Patch(fc='#A7D8D2',label='Certified inner set'),Patch(fc='#F4DDB6',label='Unresolved band'),Line2D([0],[0],color=NAVY,ls='--',label='Fine-FE reference')],loc='outside lower center',ncol=3,frameon=False)
save(fig,'Figure_04_Operating_Envelopes')

# Figure 5: actual meshes, same approximate scale.
fig,axs=plt.subplots(1,3,figsize=(7.2,2.75),layout='constrained')
for i,(ax,name,lab) in enumerate(zip(axs,['c10_uniform_s0.npz','c10_goal_s3.npz','c10_envelope_s3.npz'],['Initial mesh','Multi-goal refinement','Envelope refinement'])):
    d=load(name);tr=mtri.Triangulation(*d['p'],d['t'].T)
    ax.tripcolor(tr,facecolors=d['k'],cmap=ListedColormap(['#F2F5F7','#BFDFDD']),edgecolors='none',vmin=1,vmax=10)
    ax.triplot(tr,color=NAVY,lw=.22,alpha=.68);outlines(ax);domain(ax);panel(ax,f'({chr(97+i)})',lab)
    ax.text(.97,.025,f'{d["t"].shape[1]:,} triangles',transform=ax.transAxes,ha='right',fontsize=7,bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=1.5))
save(fig,'Figure_05_Adaptive_Meshes')

# Figure 6: complete convergence evidence including the non-winning case c=1.
fig,axs=plt.subplots(1,3,figsize=(7.2,3.05),layout='constrained')
for i,(ax,c) in enumerate(zip(axs,[1,10,100])):
    for s in COL:
        r=sorted([x for x in rows if x['contrast']==c and x['strategy']==s],key=lambda x:x['step'])
        ax.loglog([x['ndof'] for x in r],[100*x['relative_area_gap'] for x in r],'-o',color=COL[s],ms=3,label=LABEL[s],lw=1.35)
    ax.axhline(.5,color=RED,ls=':',lw=1.1);ax.set(xlabel='Free P1 DOFs',ylabel='Unresolved area / inner area (%)',xlim=(180,90000),ylim=(.12,110));ax.grid(True,which='major',alpha=.6);panel(ax,f'({chr(97+i)})',rf'$k_{{\rm path}}/k_0={c}$')
fig.legend(handles=axs[0].get_legend_handles_labels()[0],labels=axs[0].get_legend_handles_labels()[1],ncol=4,loc='outside lower center',frameon=False)
save(fig,'Figure_06_Convergence')

# Figure 7: same-mesh scalar-bound ablation and geometry perturbation.
fig,axs=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained')
ax=axs[0]
for c,color in [(1,GREY),(10,TEAL),(100,'#5869B1')]:
    r=sorted([x for x in rows if x['contrast']==c and x['strategy']=='uniform'],key=lambda x:x['step'])
    ax.semilogx([x['ndof'] for x in r],[100*(1-x['area_gap']/x['triangle_area_gap']) for x in r],'-o',color=color,ms=4,label=f'Contrast {c}')
ax.set(xlabel='Free P1 DOFs',ylabel='Reduction of unresolved area (%)',ylim=(17,25));ax.grid(True,alpha=.5);ax.legend(frameon=False,loc='lower right');panel(ax,'(a)','Same-mesh Gram ablation')
sh=json.loads((D/'shifted_heater.json').read_text())['rows'];base=[x for x in rows if x['contrast']==10 and x['strategy']=='uniform' and x['step']<3]
ax=axs[1];xx=np.arange(3);bw=.34
ax.bar(xx-bw/2,[100*(1-x['area_gap']/x['triangle_area_gap']) for x in base],bw,color=TEAL,label='Original sources')
ax.bar(xx+bw/2,[100*(1-x['area_gap']/x['triangle_area_gap']) for x in sh],bw,color=ORANGE,label='Closer second source')
ax.set(xticks=xx,xticklabels=['225','961','3,969'],xlabel='Free P1 DOFs',ylabel='Reduction of unresolved area (%)',ylim=(0,28));ax.legend(frameon=False,loc='upper right');ax.grid(axis='y',alpha=.4);ax.set_axisbelow(True);panel(ax,'(b)','Source-separation perturbation')
save(fig,'Figure_07_Gram_Ablation')

# Figure 8: four-source study, honest sample distribution.
d=load('four_source_n64.npz');supp=json.loads((D/'four_source.json').read_text());fig,axs=plt.subplots(1,3,figsize=(7.2,2.8),layout='constrained')
ax=axs[0];tr=mtri.Triangulation(*d['p'],d['t'].T);ax.tripcolor(tr,facecolors=d['k'],cmap=ListedColormap(['#EFF2F5','#8CC8C5']),vmin=1,vmax=10,rasterized=True)
for i,b in enumerate(supp['source_boxes']):
    ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fc='#D47A68',ec=RED,lw=.8));ax.text((b[0]+b[1])/2,(b[2]+b[3])/2,str(i+1),ha='center',va='center',color='white',fontsize=8)
domain(ax);panel(ax,'(a)','Four heat sources')
ax=axs[1];ratio=d['ratio'];ax.hist(ratio,bins=np.linspace(.5,1.01,25),color=TEAL,edgecolor='white',lw=.5)
ax.axvline(np.median(ratio),color=RED,ls='--');ax.text(.97,.93,f'Median {np.median(ratio):.3f}',transform=ax.transAxes,ha='right',fontsize=8)
ax.set(xlabel='Gram / triangle interval radius',ylabel='Load directions',xlim=(.48,1.02));panel(ax,'(b)','2,052 load directions')
ax=axs[2];x=d['cap_tri_out']-d['cap_tri_in'];y=d['cap_out']-d['cap_in'];ax.scatter(x,y,s=5,alpha=.3,color=TEAL,rasterized=True)
hi=max(x.max(),y.max())*1.05;ax.plot([0,hi],[0,hi],ls='--',color=GREY,lw=1);ax.set(xlim=(0,hi),ylim=(0,hi),xlabel='Triangle capacity interval width',ylabel='Gram capacity interval width');panel(ax,'(c)','Capacity widths')
save(fig,'Figure_08_Four_Source_Study')

# Figure 9: two independent verification tasks, actual data.
ver=json.loads((D/'verification.json').read_text());ex=json.loads((D/'exact_certificate.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained');ax=axs[0];vc=ver['manufactured_convergence'];h=np.array([1/x['n'] for x in vc])
for key,c,lab in [('L2',TEAL,r'$L^2$ error'),('H1_seminorm',ORANGE,r'$H^1$ seminorm error')]:ax.loglog(h,[x[key] for x in vc],'-o',color=c,ms=4,label=lab)
ax.loglog(h,np.array([x['L2'] for x in vc])[-1]*(h/h[-1])**2,':',color=GREY,label=r'$O(h^2)$')
ax.loglog(h,np.array([x['H1_seminorm'] for x in vc])[-1]*(h/h[-1]),'--',color=GREY,label=r'$O(h)$')
ax.set(xlabel='Mesh spacing h',ylabel='Error');ax.set_xticks(h, ['1/8','1/16','1/32','1/64']);ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());ax.grid(True,which='major',alpha=.6);ax.legend(frameon=False,fontsize=7.5);panel(ax,'(a)','Polynomial manufactured solution')
ax=axs[1];ns=np.array([x['n'] for x in ex]);err=np.array([x['J_h']-x['J_exact'] for x in ex]);rad=np.array([x['radius'] for x in ex]);center=np.array([x['center']-x['J_exact'] for x in ex]);
ax.errorbar(np.arange(len(ns)),center*1e3,yerr=rad*1e3,fmt='o',color=TEAL,capsize=5,label='Centered output interval')
ax.scatter(np.arange(len(ns)),err*1e3,color=ORANGE,marker='x',s=35,label='Raw P1 output error');ax.axhline(0,color=NAVY,lw=.8)
ax.set(xticks=np.arange(len(ns)),xticklabels=[str(n) for n in ns],xlabel='Subdivisions per side',ylabel=r'Output error $\times 10^3$');ax.legend(frameon=False,fontsize=7.5);panel(ax,'(b)',r'Exact mixed-boundary case: $J=1/12$')
save(fig,'Figure_09_Verification')

# Figure 10: transparent target costs including overshoot and auxiliary unknowns caveat in caption.
fig,axs=plt.subplots(1,2,figsize=(7.1,3.05),layout='constrained');x=np.arange(3);width=.18
targets=[]
for s_i,s in enumerate(COL):
    vals=[];gaps=[]
    for c in [1,10,100]:
        rr=sorted([r for r in rows if r['contrast']==c and r['strategy']==s],key=lambda r:r['step']);r=next(z for z in rr if z['relative_area_gap']<=.005)
        vals.append(r['ndof']);gaps.append(100*r['relative_area_gap']);targets.append(dict(contrast=c,strategy=s,ndof=r['ndof'],gap_percent=100*r['relative_area_gap'],step=r['step']))
    axs[0].bar(x+(s_i-1.5)*width,np.array(vals)/1000,width,color=COL[s],label=LABEL[s])
    axs[1].bar(x+(s_i-1.5)*width,gaps,width,color=COL[s])
for ax in axs:ax.set_xticks(x,['1','10','100']);ax.set_xlabel('Conductivity contrast');ax.grid(axis='y',alpha=.4);ax.set_axisbelow(True)
axs[0].set_ylabel('Free P1 DOFs (thousands)');axs[1].set_ylabel('Area-gap ratio at first crossing (%)');axs[1].axhline(.5,color=RED,ls=':',lw=1.2);axs[1].set_ylim(0,.56)
panel(axs[0],'(a)','First target crossing');panel(axs[1],'(b)','Actual attained accuracy')
fig.legend(handles=axs[0].get_legend_handles_labels()[0],labels=axs[0].get_legend_handles_labels()[1],ncol=4,loc='outside lower center',frameon=False)
save(fig,'Figure_10_Target_Work')
(D/'paper_target_table.json').write_text(json.dumps(targets,indent=2))
print('Generated 10 publication figures as PDF, SVG and PNG.')
