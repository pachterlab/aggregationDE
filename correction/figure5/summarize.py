from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import hypergeom
root=Path('results')
pub=pd.read_csv(root/'figure5a_reconstructed.csv');A=pub[pub.method=='TCC'].set_index('GO')
out=[]
for f in sorted(root.glob('*_*_terms.csv')):
 mode,seed=f.name.split('_')[:2]
 b=pd.read_csv(f).set_index('id')
 g=pd.read_csv(root/f'{mode}_{seed}_genes.csv')
 k=int(b.hits.max())
 z=b.loc[A.index]
 print(mode,seed,'same bar hit counts',sum(z.hits==A.hits),'/ 17','within one',sum(abs(z.hits-A.hits)<=1))
 print('terms',b.index[b.immune&(b.bonf<.05)].tolist())
 for test in ['legacy_x','raw','bonf','perturbation']:
  ok=b[test]<.05
  hits=(b.immune&ok).sum();full=(b.immune_full&ok).sum()
  out.append([mode,int(seed),(g.q<.05).sum(),k,test,ok.sum(),hits,full,hypergeom.sf(hits-1,8390,71,ok.sum()),(ok&(b.perturbation<.05)).sum()])
d=pd.DataFrame(out,columns=['counts','seed','genes','annotated_genes','test','significant','immune','full_name','S5_p','also_perturbed'])
print(d.to_string(index=False));d.to_csv(root/'sensitivity.csv',index=False)
