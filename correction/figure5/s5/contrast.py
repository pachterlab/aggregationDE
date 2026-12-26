"""Compare S5 list fractions and recompute the separate Fisher tests.
The conditional calculation is descriptive under a working random-label null.
"""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact,hypergeom
base='results/'
d=pd.read_csv(base+'comparison.csv')
assert len(d)==16
def compare(row):
 M,I=8390,(71 if row.definition=='immune' else 102)
 b,a=row.classical_n,row.classical_immune
 e,c=row.perturb_n,row.perturb_immune
 for n,k,p in ((b,a,row.classical_p),(e,c,row.perturb_p)):
  np.testing.assert_allclose(fisher_exact([[k,n-k],[I-k,M-n-I+k]],alternative='greater').pvalue,p,rtol=1e-8)
 if row.classical_only==0:
  # Given e perturbed terms, of which c match the name filter, does
  # their classically enriched subset contain fewer matches than expected?
  cp=hypergeom.cdf(a,e,c,b)
  ref=fisher_exact([[c-a,e-b-c+a],[a,b-a]],alternative='greater').pvalue
  np.testing.assert_allclose(cp,ref,rtol=1e-7)
 else:
  cp=np.nan
 return pd.Series(dict(bg=I/M,percent_pt=100*(c/e-a/b),fold_ratio=(c/e)/(a/b) if a else np.inf,
   conditional_p=cp,p_smaller=row.perturb_p<row.classical_p,fraction_larger=c/e>a/b))
z=pd.concat([d,d.apply(compare,axis=1)],axis=1)
z.to_csv(base+'contrast.csv',index=False)
print(z[['mode','method','definition','classical_fraction','perturb_fraction','conditional_p','fraction_larger','p_smaller']].round(5).to_string(index=False))
