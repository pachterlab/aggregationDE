"""Draw both panels. Run with the two per-term CSVs in data/ or results/."""
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
from pathlib import Path
import sys
root=Path('data') if Path('data/figure5a_reconstructed.csv').exists() else Path('results')
a=pd.read_csv(root/'figure5a_reconstructed.csv')
methods=['Gene','Sidak','Tx','TCC']
names=['Gene','Šidák Tx','Lancaster Tx','Lancaster TCC']
palette=['#778899','#BA7412','#007A78','#6744A3']
ink='#162F43';grey='#465D6D';grid='#DCE5E9';teal='#006D69';rust='#BD4329'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelcolor':ink,
 'text.color':ink,'axes.edgecolor':grid,'xtick.color':grey,'ytick.color':grey,
 'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'axes.spines.right':False,
 'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False})
def txt(x,y,s,fs=9,c=ink,b=False,**kw):
 return f.text(x,y,s,fontsize=fs,color=c,weight='bold' if b else 'normal',va='top',**kw)
def rule(y):
 f.add_artist(Line2D([.057,.947],[y,y],transform=f.transFigure,lw=.8,color=grid))
def top(label,page):
 txt(.057,.967,'YI ET AL.    /    GENOME BIOLOGY    /    2018',8.5,teal,True)
 txt(.946,.967,page,8.5,grey,True,ha='right')
 txt(.055,.938,label,18,ink,True)
def legend(y):
 for j,(col,name,pos) in enumerate(zip(palette,names,[.074,.265,.478,.726])):
  f.add_artist(Line2D([pos],[y-.006],marker='s',markeredgewidth=0,markersize=8,color=col,transform=f.transFigure))
  txt(pos+.019,y,name,9,ink,True)
def bars(ax,items,field,xmax,small=False):
 sub=a[a.group.isin(items)]
 ypos=np.arange(len(items))
 for j,k in enumerate(methods):
  df=sub[sub.method==k].set_index('group').loc[items]
  w=df.published_score if field=='raw' else -np.log10(df.bonf)
  ax.barh(ypos+(j-1.5)*.196,w,height=.176,color=palette[j],zorder=3)
  if not small:
   for r,z,p in zip(ypos,w,df.bonf):
    if p<1:
     label=f'{p:.2g}' if p>=.0001 else f'{p:.2g}'.replace('e-0','e−')
     ax.text((1.375 if 1.0<z<1.37 else z+.075),r+(j-1.5)*.196,label,ha='left',va='center',fontsize=8,color=ink,bbox=dict(facecolor='white',pad=.1,edgecolor='none'))
 ax.axvline(-np.log10(.05),color=rust,lw=1.0,linestyle=(0,(3,2)),zorder=4)
 ax.set_xlim(0,xmax);ax.set_ylim(len(items)-.5,-.5)
 ax.set_yticks([]);ax.xaxis.grid(color=grid,lw=.65);ax.tick_params(pad=5,labelsize=8)
 for i in ypos[1:]:ax.axhline(i-.5,color=grid,lw=.55)
 ax.set_axisbelow(True)
def footer():
 rule(.061)
 txt(.057,.05,'Yi, Pimentel, Bray & Pachter     ·     Gene-level differential analysis at transcript-level resolution',8,grey)
 txt(.945,.05,'doi.org/10.1186/s13059-018-1419-z',8,teal,ha='right',url='https://doi.org/10.1186/s13059-018-1419-z')
def draw_audit():
 global f
 f=plt.figure(figsize=(9.1,11))
 top('Which immune terms remain significant?','FIGURE 5a     /     RECONSTRUCTION')
 txt(.057,.893,'Each row is one of the 17 terms in the published figure. The dashed lines mark 0.05 on each scale.',9,grey)
 legend(.858)
 x=[.458,.722];w=.22
 for u,field,lab,lim in zip(x,['raw','bonf'],['As plotted','Bonferroni'],[10.5,10.5]):
  txt(u,.818,lab,10.5,ink,True);ax=f.add_axes([u,.223,w,.561])
  bars(ax,list(range(1,18)),field,lim,True)
  ax.set_xticks([0,2,4,6,8,10] if lim>7 else [0,2,4,6])
  ax.set_xlabel('−log₁₀(raw p)' if field=='raw' else '−log₁₀(adjusted p)',fontsize=8.5,labelpad=5)
 txt(.058,.818,'Biological process',10.5,ink,True)
 import textwrap
 for i,z in enumerate(a.drop_duplicates('group').sort_values('group').itertuples()):
  y=.784-(i+.5)*.561/17
  label='\n'.join(textwrap.wrap(z.term,44,break_on_hyphens=False))
  f.text(.057,y,label,fontsize=8.0,weight='bold' if z.group in (6,7,11,17) else 'normal',va='center',color=ink,url='https://amigo.geneontology.org/amigo/term/'+z.GO)
  if i>0:f.add_artist(Line2D([.057,.438],[y+.561/34]*2,transform=f.transFigure,color=grid,lw=.55))
 rule(.16)
 txt(.057,.145,'Significant terms',9,ink,True)
 for j,k in enumerate(methods):
  df=a[a.method==k]
  txt(.296+j*.166,.145,names[j],8.6,'#475662' if j==0 else palette[j],True)
  txt(.296+j*.166,.123,f'{df.unadjusted_pass.sum()}  →  {df.adjusted_pass.sum()}',10,ink,True)
 txt(.057,.094,'Raw Fisher tests are reconstructed from the archived bars. Bonferroni adjustment uses all 8,390 terms per method.',8.5,grey)
 footer()
 f.savefig('Figure_5a_comparison.pdf');f.savefig('Figure_5a_comparison.png',dpi=175);plt.close(f)
draw_audit()
if '--only-a' in sys.argv: sys.exit()
def panelb(b,x,l,show_y=False):
 ax=f.add_axes([l,.204,.354,.282])
 for flag in [False,True]:
  v=b[b.immune==flag]
  ax.scatter(v[x],v.perturbation,s=15 if flag else 10,c=rust if flag else '#233E54',alpha=.85 if flag else .14,edgecolors='none',rasterized=True,zorder=3)
 for fun in (ax.axhline,ax.axvline):fun(.05,color='#79838D',ls=(0,(3,3)),lw=.78,zorder=2)
 ticks=[0,.25,.5,.75,1];ax.set(xlim=(-.038,1.038),ylim=(-.038,1.038),xticks=ticks,yticks=ticks)
 ax.grid(lw=.6,color=grid);ax.tick_params(labelsize=8,pad=3)
 if show_y:ax.set_ylabel('Perturbation, adjusted p',fontsize=9,labelpad=7)
 ax.set_xlabel('Enrichment, original scale (raw p)' if x=='legacy_x' else 'Enrichment, adjusted p',fontsize=9,labelpad=6)
 sig=b[x]<.05
 txt(l+.177,.155,f'{sig.sum():,} enriched terms, {(b.immune&sig).sum()} immune',9,teal,True,ha='center')
def corrected(b,version):
 global f
 f=plt.figure(figsize=(9.1,11))
 top('Gene Ontology analysis of dexamethasone treatment','FIGURE 5     /     REANALYSIS')
 txt(.057,.896,'a    Reconstruction of the published bars after Bonferroni correction',12,ink,True)
 txt(.057,.868,'A term is shown if at least one method passes the 0.05 threshold after correction for 8,390 tests.',9,grey)
 legend(.836)
 ax=f.add_axes([.362,.595,.573,.205]);items=[6,7,11,17]
 bars(ax,items,'bonf',7.4)
 ax.set_xticks(np.arange(8))
 ax.set_xlabel('−log₁₀(adjusted p)',fontsize=9,labelpad=5)
 for i,k in enumerate(items):
  v=a[a.group==k].iloc[0];label=v.term.replace('negative regulation of immune system process','negative regulation of\nimmune system process').replace('regulation of immune system process','regulation of\nimmune system process')
  yc=.8-.205*(i+.5)/4
  f.text(.056,yc+.008,label,fontsize=9,weight='bold',va='center',color=ink)
  f.text(.056,yc-.013,v.GO,fontsize=8.4,va='center',color=teal,url='https://amigo.geneontology.org/amigo/term/'+v.GO)
 txt(.057,.551,'Bars use Fisher tests reconstructed from the original figure. Labels give adjusted p-values. The dashed line marks 0.05.',8.5,grey)
 rule(.531)
 txt(.057,.516,'b    New analysis of enrichment and perturbation with Lancaster TCC',12,ink,True)
 panelb(b,'legacy_x',.117,True);panelb(b,'bonf',.579)
 txt(.057,.122,'●',10,rust,True)
 txt(.076,.121,'Terms with “immune” in the first 40 characters of their name (71)',8.5,ink)
 txt(.695,.122,'●',10,ink,True)
 txt(.714,.121,'Other terms (8,319)',8.5,ink)
 sub='kallisto 0.43.1 batch counts' if version=='stock' else 'counts retaining all reads in new classes'
 txt(.057,.097,f'The 24-run reanalysis uses {sub}. Its gene list differs from the original in panel a.',8.2,grey)
 txt(.057,.080,'The additional immune term here is negative regulation of immune system process. Many points coincide at 0 or 1.',8.2,grey)
 footer()
 stem='Figure_5' if version=='stock' else 'Figure_5_sensitivity'
 f.savefig(stem+'.pdf',dpi=350);f.savefig(stem+'.png',dpi=185);plt.close(f)
for version in ('stock','fixed'):
 p=root/(version+'_2018_terms.csv')
 if p.exists():corrected(pd.read_csv(p),version)
