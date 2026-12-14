#!/usr/bin/env python3
"""Render Figure 9 directly from frozen identity-check tables, no analysis changes."""
import argparse, json, hashlib, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

p=argparse.ArgumentParser();p.add_argument('--directory',default=str(Path(__file__).resolve().parent));a=p.parse_args()
base=Path(a.directory); results=base/'results'; out=base/'figures';out.mkdir(exist_ok=True)
markers=pd.read_csv(results/'donor_scope_marker_summary.tsv',sep='\t')
counts=pd.read_csv(results/'donor_scope_counts.tsv',sep='\t')
assoc=pd.read_csv(results/'PPARG_P3_donor_sensitivity.tsv',sep='\t')
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
 'font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,
 'legend.fontsize':7,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
 'axes.linewidth':.6,'savefig.dpi':400,'figure.dpi':130})
blue='#0072B2';orange='#D55E00';gray='#7a7a7a'; cmap=plt.get_cmap('Blues').copy();cmap.set_bad('#eeeeee')
scopes=['arterial','capillary','venous','lymphatic','unresolved']
names=['Arterial-like','Capillary-like','Venous-like','Lymphatic-like','Unresolved']
genes=['SEMA3G','GJA4','BMX','VEGFC','SOX13','AQP1','FMO2','APLNR','RAMP3','SELP','TSPAN12','ACKR1']
used={'SEMA3G','GJA4','BMX','SELP','ACKR1'}
mat=markers[markers.scope.isin(scopes)&markers.gene.isin(genes)].groupby(['scope','gene']).detection_fraction.mean().unstack().loc[scopes,genes]*100
mat.to_csv(out/'Figure9A_source_percent_detection.tsv',sep='\t')
ln=['PROX1','PDPN','LYVE1','CCL21','FLT4'];ds=['onfh'+str(i) for i in range(1,7)]
lmat=markers[(markers.scope=='lymphatic')&markers.gene.isin(ln)].pivot(index='donor_id',columns='gene',values='detection_fraction').loc[ds,ln]*100
ldet=markers[(markers.scope=='lymphatic')&markers.gene.isin(ln)].pivot(index='donor_id',columns='gene',values='detected_cells').loc[ds,ln]
lnum=counts[counts.scope=='lymphatic'].set_index('donor_id').cells
lmat.to_csv(out/'Figure9B_source_percent_detection.tsv',sep='\t')
assoc.to_csv(out/'Figure9C_source.tsv',sep='\t',index=False,na_rep='NA')

def tag(ax,s):ax.text(-.055 if s=='A' else -.11,1.15 if s=='A' else 1.06,s,transform=ax.transAxes,fontsize=12,fontweight='bold',ha='left',va='bottom')

def panel_a(ax):
    ax.imshow(mat.to_numpy(),cmap=cmap,vmin=0,vmax=100,aspect='auto')
    n=counts[counts.scope.isin(scopes)].groupby('scope').cells.sum()
    ax.set_yticks(range(5),[f'{name} ({int(n[s])})' for s,name in zip(scopes,names)])
    ax.set_xticks(range(len(genes)),[g+('*' if g in used else '') for g in genes],rotation=40,ha='right')
    for i in range(5):
        for j in range(len(genes)):
            val=mat.iloc[i,j];ax.text(j,i,f'{val:.0f}',ha='center',va='center',fontsize=7,color='white' if val>60 else '#202020')
    ax.set_title('Marker context across held-out identities',loc='left',pad=30)
    for l,r,label in [(0,2,'Arterial'),(3,4,'Additional'),(5,7,'Type R'),(8,10,'Type H'),(11,11,'ACKR1')]:
        ax.plot([(l+.1)/len(genes),(r+.9)/len(genes)],[1.02,1.02],transform=ax.transAxes,color='#666666',lw=.6,clip_on=False)
        ax.text((l+r+1)/(2*len(genes)),1.045,label,transform=ax.transAxes,ha='center',va='bottom',fontsize=7,clip_on=False)
    ax.tick_params(length=0);tag(ax,'A')

def panel_b(ax):
    ax.imshow(lmat.to_numpy(),cmap=cmap,vmin=0,vmax=100,aspect='auto')
    ax.set_xticks(range(5),ln,rotation=40,ha='right')
    ax.set_yticks(range(6),[f'ONFH{i+1} (n={int(lnum[d])})' for i,d in enumerate(ds)])
    for i,d in enumerate(ds):
        for j,g in enumerate(ln):
            v=lmat.iloc[i,j]
            ax.text(j,i,'—' if not np.isfinite(v) else str(int(ldet.iloc[i,j])),ha='center',va='center',fontsize=8,color='white' if v>60 else '#202020')
    ax.set_title('Lymphatic-like marker detection',loc='left',pad=12);ax.tick_params(length=0);tag(ax,'B')

def panel_c(ax):
    ids=['onfh1','onfh3','onfh5','onfh6']
    for i,d in enumerate(ids):
        aa=assoc[(assoc.donor_id==d)&(assoc.scope=='arterial')].iloc[0]
        bb=assoc[(assoc.donor_id==d)&(assoc.scope=='arterial_core2')].iloc[0]
        if bool(bb.evaluable):ax.plot([aa.adjusted_spearman,bb.adjusted_spearman],[i,i],color='#b6b6b6',lw=1,zorder=1)
        ax.scatter(aa.adjusted_spearman,i,c=blue,s=32,marker='o',zorder=3)
        if bool(bb.evaluable):ax.scatter(bb.adjusted_spearman,i,c=orange,s=32,marker='s',zorder=3)
        else:ax.text(.025,i,'Subset: n=15\nnot evaluable',ha='left',va='center',fontsize=7,color=gray)
    ax.axvline(0,color='#777777',lw=.6,ls=':');ax.set_yticks(range(4),[d.upper() for d in ids]);ax.invert_yaxis()
    ax.set_xlim(-.38,.29);ax.set_ylim(3.6,-.65);ax.set_xticks([-.3,-.15,0,.15])
    ax.set_xlabel('Adjusted Spearman correlation (PPARG–P3)')
    ax.set_title('Fixed arterial-marker gate sensitivity',loc='left',pad=12)
    ax.scatter([],[],c=blue,s=25,marker='o',label='Original arterial-like')
    ax.scatter([],[],c=orange,s=25,marker='s',label='Core-marker subset')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.23),frameon=False,ncol=1,handletextpad=.4)
    ax.text(.5,-.56,'Common donors: −0.122 → −0.127\nMedian; 2 negative / 1 positive in both',transform=ax.transAxes,ha='center',va='top',fontsize=7)
    ax.spines[['top','right']].set_visible(False);tag(ax,'C')

fig=plt.figure(figsize=(7.3,6.8),layout='constrained')
gs=fig.add_gridspec(2,2,height_ratios=[1,1.25],width_ratios=[1,1.15],hspace=.16,wspace=.14)
axes=[fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]
panel_a(axes[0]);panel_b(axes[1]);panel_c(axes[2])
cb=fig.colorbar(ScalarMappable(norm=Normalize(0,100),cmap=cmap),ax=axes[:2],location='right',fraction=.025,pad=.025,shrink=.76)
cb.set_label('Detection (%)');cb.set_ticks([0,25,50,75,100]);cb.ax.tick_params(labelsize=7)
fig.get_layout_engine().set(h_pad=.10,w_pad=.07)
for ext in ['pdf','svg','png']:fig.savefig(out/f'Figure9_identity_context_and_gate_sensitivity.{ext}',dpi=400,bbox_inches='tight')
plt.close(fig)
for panel,func,size in [('A',panel_a,(7.3,2.8)),('B',panel_b,(3.6,3.2)),('C',panel_c,(4.1,3.6))]:
    fig,ax=plt.subplots(figsize=size,layout='constrained');func(ax)
    if panel in 'AB':
        cb=fig.colorbar(ScalarMappable(norm=Normalize(0,100),cmap=cmap),ax=ax,fraction=.03,pad=.03);cb.set_label('Detection (%)')
    for ext in ['pdf','png']:fig.savefig(out/f'Figure9{panel}.{ext}',dpi=400,bbox_inches='tight')
    plt.close(fig)
metadata={'figure':'9','dpi':400,'vector_formats':['PDF','SVG'],'panel_outputs':['Figure9A.pdf','Figure9A.png','Figure9B.pdf','Figure9B.png','Figure9C.pdf','Figure9C.png'],
 'source_tables':['donor_scope_marker_summary.tsv','donor_scope_counts.tsv','PPARG_P3_donor_sensitivity.tsv'],
 'panel_A_summary':'equal donor mean detection fraction; donors with zero scope cells omitted; number in identity label is total cells',
 'panel_B_summary':'color detection fraction; number detected cells; gray dash zero cells',
 'panel_C_summary':'frozen v8 P3 and covariates; common donors onfh1,3,5; onfh6 subset fails n>=20 gate',
 'matplotlib':matplotlib.__version__,'pandas':pd.__version__,'numpy':np.__version__}
(out/'figure_metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
print(json.dumps(metadata,indent=2))
