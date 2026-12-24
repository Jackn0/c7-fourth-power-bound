set -eu -o pipefail
umask 077;ulimit -c 0;ulimit -v 38000000
date
export OMP_NUM_THREADS="${THREADS:-12}"
test ! -e banks.bin
test ! -e banks.bin.xz
sha256sum snap.py crossend.cpp rawbank.py triad.cpp priority.cpp "$@"
sed '$d' triad.cpp >starbank.inc
python3 -IB snap.py;python3 -IB rawbank.py
sha256sum bankexport.cpp
g++ -std=c++20 -march=native -fopenmp -O3 bankexport.cpp -o bankexport
time ./bankexport "$@"
sha256sum banks.bin
wc -c banks.bin
xz -3 -T4 banks.bin
sha256sum banks.bin.xz
wc -c banks.bin.xz
date
