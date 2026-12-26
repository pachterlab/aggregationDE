"""Build the sparse quantification inputs from the archived class counts."""
from pathlib import Path
import numpy as np, pandas as pd
b=Path('build')
b.mkdir(exist_ok=True)
a=pd.read_table('results/transcripts.tsv.gz',float_precision='round_trip')
assert len(a)==105129 and a.tx.is_unique and (a.eff>0).all()
a.eff.to_numpy(np.float64).tofile(b/'eff.bin')
a.drop(columns='eff').to_csv(b/'transcripts.tsv',sep='\t',index=False)
x=pd.read_table('../results/tcc_counts.tsv.gz')
assert np.array_equal(x.id,np.arange(1,len(x)+1))
m=x.iloc[:,2:].to_numpy(np.int32)
assert np.array_equal(m.sum(0),pd.read_csv('../results/runs.csv').pseudoaligned)
m.T.copy().tofile(b/'ct.bin')
ec=pd.read_table('../results/transcript_sets.tsv.gz',header=None)
assert np.array_equal(x.id,ec[0])
assert np.array_equal(ec[1][:len(a)].astype(int),np.arange(len(a)))
s=ec[1].str.count(',').values+1
print(len(a),len(x),s.sum(),s.max(),s[m[:,0]>0].sum(),(m[:,0]>0).sum(),flush=True)
z=np.fromstring(','.join(ec[1]),sep=',',dtype=np.int32)
assert len(z)==s.sum() and z.min()==0 and z.max()==len(a)-1
with open(b/'info.bin','wb') as out:
 np.array([len(a),len(s),len(z)],np.int32).tofile(out)
 a.length.to_numpy(np.int32).tofile(out)
 s.astype(np.int32).tofile(out);z.tofile(out)
