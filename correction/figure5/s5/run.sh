#!/bin/sh
# Run in correction/figure5/s5 after computing the two 2018 TCC fits in the parent folder.
set -eu
for mode in stock fixed; do
    test -s "../results/${mode}_2018_features.rds" || {
        echo "Run Rscript --vanilla analysis.R $mode 2018 in correction/figure5 first." >&2
        exit 1
    }
done
python3 inputs.py
"${CXX:-c++}" -std=c++17 -O3 -pthread fast.cpp -o build/fast
build/fast 0 744 "${THREADS:-4}" >build/fast.log
S5_REFRESH=1 Rscript --vanilla prep.R
Rscript --vanilla wald.R
# stable.R runs s5.R, then checks numerical sensitivity.
Rscript --vanilla stable.R
python3 contrast.py
python3 display.py
sh split.sh
