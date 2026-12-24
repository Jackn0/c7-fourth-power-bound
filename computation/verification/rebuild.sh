#!/usr/bin/env bash
# Rebuild selected finite computations in a *new* private Linux scratch tree.
# No login, upload, download, Git or Lean invocation. Assertions are essential.
set -euo pipefail
umask 077
ulimit -c 0
test "$#" = 2 || { echo 'usage: rebuild.sh inputs|multi|one|zero|zero-check|three|filters /absolute/scratch';exit 2; }
root=$(cd "$(dirname "$0")/.." && pwd -P)
mode=$1; work=$2
[[ "$work" = /* ]] && [[ "$work" != / ]] || exit 2
[[ "$work/" != "$root/"* ]] || exit 2
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SWANLAB_MODE=disabled WANDB_MODE=disabled HF_HUB_DISABLE_TELEMETRY=1 DO_NOT_TRACK=1
run=$(printf '%s/round-03' "$work")
log(){
 local dst="$run/verification/$1.log"
 shift
 test ! -e "$dst"
 local rc=0
 "$@" >"$dst" 2>&1 || rc=$?
 echo "exit=$rc" >>"$dst"
 if ((rc));then tail -20 "$dst";return "$rc";fi
 printf 'completed %s\n' "$dst"
}
if [[ "$mode" = three ]]; then
 mkdir -m 700 "$work"
 cd "$work"
 cp "$root"/main/third.{cpp,sh} .
 bash third.sh
 exit
fi
if [[ "$mode" = inputs ]];then
 mkdir -m 700 "$work"
 mkdir -p "$run"/{main,verification,inputs,k0} "$work"/{gpu1,exact/catalog,round-02/mainhost}
 cp "$root"/inputs/{all32.xz.00,all33.bin.gz,catalog33.txt} "$run/inputs/"
 cp "$root"/main/*.{cpp,h,py,sh} "$run/main/"
 cp "$root"/verification/multi.py "$run/verification/"
 cp "$root"/k0/rank2.csv "$run/k0/"
 cd "$work"
 xz -dc "$run/inputs/all32.xz.00" >exact/catalog/all32.bin
 gzip -dc "$run/inputs/all33.bin.gz" >exact/catalog/all33.bin
 ln -s ../exact/catalog/all32.bin gpu1/all32.bin
 ln -s ../round-03/inputs/catalog33.txt gpu1/33.txt
 sha256sum -c <<'HASH'
d8b89da67fb3218abd38a3aa8902fd88cb9a750c85c4f1aabeeb4ef3a96f0442  exact/catalog/all32.bin
afe048f022f0d4b2bca8b33fdb75ede2740b8fffddebf2b78574c5a1495b3869  exact/catalog/all33.bin
cbd255fe98d87d3190c15dd8dc28ee09558f9bf6de2553c988d9dc81be48471a  gpu1/33.txt
HASH
 cd "$run/main"
 cp ../inputs/catalog33.txt .
 cp ../k0/rank2.csv .
 log Third1 bash third.sh
 grep -F 'complete rows 194 pairs 761608 tests 743669080 PASS' ../verification/Third1.log
 log AtlasReview bash atlasReview.sh
 log MassFirst bash massReview.sh
 log MassWide bash massWide.sh
 python3 -IB massVerify.py |tee ../verification/MassAudit.log
 log Census1 bash recount.sh
 sed -n 's/^task //p' ../verification/Census1.log >tasks.txt
 cmp tasks.txt "$root/main/tasks.txt"
 log Index bash k1index.sh
 log K1Bloom bash k1bloom.sh
 sha256sum -c <<'HASH'
579abe40e607aec6b7d8b962589ca8e1fb2392461481537b50bd641abb6e0324  k1.index
58d941f88b85be7fae51648f55e21f7c6c191e809a71a897337641f0315362a5  k1.bloom
HASH
 ln -s ../../round-03/main/k1.index ../../round-02/mainhost/k1.index
 ln -s ../../round-03/main/k1.bloom ../../round-02/mainhost/k1.bloom
 exit
fi
test -r "$run/main/k1.index"
case "$mode" in
 filters)
   cd "$run/main"
   test ! -f k0.bloom
   log WholeFilter bash k0bloom.sh
   g++ -std=c++20 -fopenmp -O3 -march=native "$root/k1/bare/triples_audit.cpp" -o audit-filters
   log TripleAudit ./audit-filters
   grep '^audited 2492306600 2487532329 ' ../verification/TripleAudit.log
   ;;
 multi)
   cd "$run/main"
   log TwinWhole bash twin.sh 1 Twinned
   tar -czf ../verification/Twinned.tar.gz Twinned*.db
   python3 -IB blendmk.py
   python3 -IB prioritymk.py
   cmp priority.cpp "$root/main/priority.cpp"
   log PriorityAll bash priority.sh 1 Tiered 0 364 13
   tar -czf ../verification/Tiered.tar.gz Tiered*.db
   python3 -IB ../verification/multi.py weighted
   log ThirdAxis bash triad.sh LastOut Tiered 12
   grep '^total ' ../verification/ThirdAxis.log
   tar -czf ../verification/LastOut.tar.gz LastOut*.db
   ;;
 one)
   test ! -e "$run/k1"
   mkdir "$run/k1"
   cp -R "$root"/k1/{bare,nou} "$run/k1/"
   cd "$run/k1"
   export PATH=/usr/local/cuda/bin:$PATH
   export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0} CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_CACHE_DISABLE=1
   export OMP_NUM_THREADS=14 TMPDIR="$PWD"
   unset QUEUE
   ln -s ../../gpu1/33.txt catalog33.txt
   ln -s ../main/k1.index .
   ln -s ../main/k1.bloom .
   (cd bare && bash compile.sh)
   (cd nou/one && bash compile.sh)
   log BareGPU ./bare/driver2 puretest 199 0 0 3048 pure0 1 0 0 1014 pure1 1 0 1014 2031 pure2 1 0 2031 3048
   log BareInput ./nou/one/driver2 nprobe 199 0 0 3048
   (cd bare;g++ -std=c++20 -march=native -O3 -fopenmp full.cpp -o full)
   date >bare.complete
   export OMP_NUM_THREADS=12
   log BareCPU ./bare/full '32 256 2048 8192' puretest pure0 pure1 pure2
   python3 -IB "$root/verification/one.py" "$run/verification/BareGPU.log" "$run/verification/BareCPU.log" "$PWD"
   wc -c pure*_fast.bin
   for stem in pure0 pure1 pure2;do test -f "${stem}_fast.bin" && test ! -s "${stem}_fast.bin" || exit 1;done
   ;;
 zero)
   export PATH=/usr/local/cuda/bin:$PATH
   export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0} CUDA_DEVICE_ORDER=PCI_BUS_ID
   bash "$root/k0/replay.sh" "$work/zero" "$work/gpu1/all32.bin" "$run/main/catalog33.txt" "$run/main/k1.index"
   ;;
 zero-check)
   export PATH=/usr/local/cuda/bin:$PATH
   export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0} CUDA_DEVICE_ORDER=PCI_BUS_ID
   cd "$work/zero/round-03"
   test -f k0/prod.log
   mkdir mainGPU
   cp "$root/mainGPU/"{build.sh,redo.cu,recheck.cpp} mainGPU/
   cd mainGPU
   for name in rank2.csv catalog33.txt k1.index;do ln -s ../k0/"$name" .;done
   CUDA_VISIBLE_DEVICES= bash build.sh
   export OMP_NUM_THREADS=2 OMP_THREAD_LIMIT=2
   log ConfirmGPU ./verify 0 3904
   grep '^verified 0 3904 pairs 2122517397015 keep 473599837840 exact 107314558 ' "$run/verification/ConfirmGPU.log"
   ;;
 *) exit 2;;
esac
