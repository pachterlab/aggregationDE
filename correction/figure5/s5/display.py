"""New Supplementary Figure 5 table with explicit denominators."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter,MultipleLocator
import pandas as pd, numpy as np
base='results/'
d=pd.read_csv(base+'contrast.csv')
names={'Gene':'Gene','Sidak':'Šidák Tx','Tx':'Lancaster Tx','TCC':'Lancaster TCC'}
ink='#152F43';grey='#415D72';faint='#D9E4EA';bg='#F4F8FA';teal='#00746D';purple='#69489A'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':ink,
   'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':ink,'pdf.fonttype':42})
f=plt.figure(figsize=(9,10.4))
def text(x,y,s,size=9,c=ink,b=False,ha='left',**kw):
 f.text(x,y,s,va='center',ha=ha,fontsize=size,color=c,weight='bold' if b else 'normal',**kw)
def line(x1,x2,y,color=faint,lw=.8):
 f.add_artist(Line2D([x1,x2],[y,y],transform=f.transFigure,color=color,lw=lw))
def fmt(x):
 if x>=.1:return f'{x:.3f}'
 if x>=.001:return f'{x:.4f}'
 if x>=.0001:return f'{x:.5f}'
 return f'{x:.2e}'.replace('e-0','e−')
def rows(mode,label):
 return d[(d['mode']==mode)&(d.definition==label)].set_index('method').loc[list(names)]
text(.055,.954,'YI ET AL.     /     GENOME BIOLOGY     /     2018',8.7,teal,True)
text(.945,.954,'SUPPLEMENTARY FIGURE 5     /     REANALYSIS',8.6,grey,True,'right')
text(.053,.909,'Immune terms in the two Gene Ontology lists',19,ink,True)
text(.055,.868,'Each row compares two analyses of the same gene-level results in the mouse dexamethasone experiment.',9.6,grey)
text(.055,.846,'The fractions count terms containing “immune” among the terms significant after Bonferroni correction.',9.6,grey)
text(.055,.795,'a     Results using the original definition of an immune term',12,ink,True)
text(.400,.748,'Classical enrichment',10,purple,True,'center')
text(.774,.748,'Perturbation',10,teal,True,'center')
line(.223,.574,.732,purple,1.2);line(.60,.945,.732,teal,1.2)
text(.061,.711,'Gene-level test',8.8,grey,True)
for j in (0,.372):
 for x,h in zip([.298,.429,.525],['Immune / all','Share','Fisher p']):
  text(x+j,.711,h,8.8,grey,True,'center')
for i,(key,r) in enumerate(rows('stock','immune').iterrows()):
 y=.673-i*.041
 if i%2==0:f.add_artist(Rectangle((.054,y-.0205),.89,.041,transform=f.transFigure,facecolor=bg,edgecolor='none',zorder=-1))
 text(.061,y,names[key],9.2,ink,True)
 for j,pr,c in [(0,'classical',purple),(.372,'perturb',teal)]:
  text(.298+j,y,f"{r[pr+'_immune']} / {r[pr+'_n']:,}",9.6,ink,False,'center')
  text(.429+j,y,f"{100*r[pr+'_fraction']:.2f}%",9.6,c,True,'center')
  text(.525+j,y,fmt(r[pr+'_p']),9.6,ink,False,'center')
line(.054,.945,.528)
text(.055,.502,'Each one-sided Fisher test compares a list with the background of 71 immune terms among 8,390 (0.85%).',9,grey)
text(.055,.482,'The two p-values in a row do not test the difference between the lists. Many GO terms share genes.',9,grey)
text(.055,.432,'b     Sensitivity to counting and the length of the term name',12,ink,True)
for col,(label,title,m) in enumerate([('immune','First 40 characters',71),('immune_full','Complete names',102)]):
 left=.204+.39*col
 text(left+.164,.393,title,10.5,ink,True,'center')
 ax=f.add_axes([left,.211,.332,.162]);ax.set_axisbelow(True)
 ax.axvline(100*m/8390,color=grey,lw=1,ls=(0,(3,2)),zorder=1)
 for method,shift,fill in [('stock',-.108,True),('fixed',.108,False)]:
  for i,(_,r) in enumerate(rows(method,label).iterrows()):
   x1=100*r.classical_fraction;x2=100*r.perturb_fraction
   ax.plot([x1,x2],[i+shift]*2,color='#AABDCB',lw=1.4,zorder=2)
   for x,c in [(x1,purple),(x2,teal)]:
    ax.scatter(x,i+shift,s=34,marker='o',facecolors=c if fill else 'white',edgecolors=c,lw=1.4,zorder=3)
 ax.set(ylim=(3.46,-.46),xlim=(-.04,2.045),yticks=np.arange(4))
 ax.set_yticklabels(list(names.values()) if col==0 else ['']*4,fontsize=9.1,fontweight='bold')
 ax.xaxis.set_major_locator(MultipleLocator(.5));ax.xaxis.set_major_formatter(FuncFormatter(lambda n,pos:f'{n:g}%'))
 ax.tick_params(length=0,pad=6,labelsize=8.8)
 ax.grid(axis='x',color=faint,linewidth=.65);ax.spines[:].set_visible(False)
for x,label,c,fill in [(.065,'Classical enrichment',purple,True),(.28,'Perturbation',teal,True),(.437,'Historical counts',ink,True),(.629,'All read counts',ink,False)]:
 f.add_artist(Line2D([x],[.153],color=c,marker='o',markerfacecolor=c if fill else 'white',markeredgewidth=1.3,ms=5.3,transform=f.transFigure))
 text(x+.013,.153,label,8.3,ink)
f.add_artist(Line2D([.807,.829],[.153,.153],color=grey,ls='--',transform=f.transFigure))
text(.834,.153,'Background',8.3,ink)
text(.055,.115,'The original code searched the first 40 characters. Searching complete names finds 102 immune terms (1.22%).',8.7,grey)
text(.055,.095,'Open circles retain all reads in classes discovered after indexing. Panel a uses the historical batch counts.',8.7,grey)
line(.055,.945,.07)
text(.055,.048,'New analysis of 24 public samples, GSE95363. Original bootstrap draws were unavailable.',8.1,grey)
text(.945,.048,'doi.org/10.1186/s13059-018-1419-z',8.1,teal,False,'right',url='https://doi.org/10.1186/s13059-018-1419-z')
stem='Figure_S5_reanalysis'
f.savefig(stem+'.pdf');plt.close()
