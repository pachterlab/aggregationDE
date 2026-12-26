#!/bin/sh
set -eu
for i in ${*:-0 15}; do
 Rscript --vanilla wald.R 15 "$i" >"build/wald_half$i.log" 2>&1
 Rscript --vanilla s5.R 15 "$i" >"build/table_half$i.log" 2>&1
done
python3 - <<'PY'
import pandas as pd
d=pd.concat([pd.read_csv(f'build/n15_{i}_comparison.csv').assign(draws=j) for i,j in [(0,'1–15'),(15,'16–30')]])
d=d[d.method!='TCC'].copy()
d['percentage_point_change']=100*(d.perturb_fraction-d.classical_fraction)
d.to_csv('results/halves.csv',index=False)
print(d[d.definition=='immune'][['mode','method','draws','classical_n','classical_immune','perturb_n','perturb_immune','percentage_point_change']].to_string(index=False))
PY
