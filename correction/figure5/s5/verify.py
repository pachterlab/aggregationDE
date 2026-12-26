import numpy as np, pandas as pd
runs=pd.read_csv('../results/runs.csv')
c=np.loadtxt('build/fast.log')
assert np.array_equal(np.sort(c[:,0]),np.arange(744))
rows=[]
for i in range(24):
 direct=np.fromfile(f'build/direct{i}.bin')
 assert direct.size==105129
 data=np.array([np.fromfile(f'build/m{j*24+i}.bin') for j in range(31)])
 totals=data.sum(axis=1)
 assert np.array_equal(direct,data[0]) and np.all(np.isfinite(data)) and np.all(data>=0)
 assert np.allclose(totals,runs.pseudoaligned[i],rtol=0,atol=1e-3)
 if i<2:assert np.array_equal(np.fromfile(f'build/btest{i}.res'),data[1])
 rows.append([runs.run[i],len(direct),int(runs.pseudoaligned[i]),np.max(abs(direct-data[0])),np.max(abs(totals-runs.pseudoaligned[i])),int(np.min(c[c[:,1]==i,3])),int(np.max(c[c[:,1]==i,3]))])
pd.DataFrame(rows,columns=['run','n_transcripts','pseudoaligned','direct_max_abs_error','max_bootstrap_total_error','min_EM_rounds','max_EM_rounds']).to_csv("results/validation.csv",index=False)
print('Verified all 24 observed vectors against unmodified kallisto EM, plus two exact checks on resamples. All 720 resamples passed the count conservation test.')
