#!/usr/bin/env bash
# CUDA front and pure CPU tail, from scratch.
set -euo pipefail
umask 077
ulimit -c 0
src=$(cd "$(dirname "$0")" && pwd -P)
test "$#" = 4
test -n "$CUDA_VISIBLE_DEVICES"
# Require a new directory and never replace input files.
work=$(python3 -IB - "$1" "$2" "$3" "$4" <<'PY'
from pathlib import Path
import sys
base=Path(sys.argv[1]).resolve()
targets=[Path(x).resolve(strict=True) for x in sys.argv[2:]]
assert all(t.is_file()for t in targets)
base.mkdir(mode=0o700,exist_ok=False)
stage=base/'round-03/k0'
stage.mkdir(parents=True)
(base/'gpu1').mkdir()
for link,origin in zip([base/'gpu1/all32.bin',stage/'catalog33.txt',stage/'k1.index'],targets):
    link.symlink_to(origin)
print(stage)
PY
)
cd "$work"
export OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$work" CUDA_CACHE_PATH="$work/CUDA_CACHE"
export SWANLAB_MODE=disabled WANDB_MODE=disabled HF_HUB_DISABLE_TELEMETRY=1 DO_NOT_TRACK=1
sha256sum -c <<'END'
d8b89da67fb3218abd38a3aa8902fd88cb9a750c85c4f1aabeeb4ef3a96f0442  ../../gpu1/all32.bin
cbd255fe98d87d3190c15dd8dc28ee09558f9bf6de2553c988d9dc81be48471a  catalog33.txt
579abe40e607aec6b7d8b962589ca8e1fb2392461481537b50bd641abb6e0324  k1.index
END
cp "$src"/*.cpp "$src"/*.cu "$src"/*.h "$src"/rank2.csv "$src"/production.sh "$src"/make_totalfree.py "$src"/mkonly.py .
record_run(){
    label=$1
    shift
    test ! -e "$label.log"
    "$@" >"$label.log" 2>&1
    echo exit=0 >>"$label.log"
}
    g++ -O3 -march=native -std=c++17 -fopenmp rank.cpp -o rank
    record_run rank ./rank
    cmp rank2.csv "$src/rank2.csv"
    record_run prod bash production.sh front 0 3904 4 10 32
python3 -IB make_totalfree.py
python3 -IB mkonly.py
cmp freecheck.h "$src/freecheck.h"
cmp only.cpp "$src/only.cpp"
python3 -IB "$src/allgroups.py" fill "$src"
g++ -O3 -march=native -std=c++17 -fopenmp free.cpp -o allfree
record_run allfree ./allfree
g++ -O3 -march=native -std=c++17 -fopenmp only.cpp -o only
export OMP_NUM_THREADS=3
record_run only ./only freePairs.bin
python3 -IB "$src/allgroups.py" finish "$src"
grep -F 'groups 3904 pairs 2122517397015 pass 473599837840 remain 107314558' prod.log
grep -F ' remain 0 ' only.log
