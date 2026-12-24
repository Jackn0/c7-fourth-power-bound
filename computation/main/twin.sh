set -euo pipefail
date;sha256sum gauge6.cpp chain6.cpp twin.cpp
ulimit -v 41000000
export OMP_NUM_THREADS=12
g++ -std=c++20 -march=native -O3 -fopenmp twin.cpp -o "twin$2"
! compgen -G "$2*.db" || exit 1
time "./twin$2" "$@"
if [[ "$1" != 0 ]];then wc -c "$2"*.db;sha256sum "$2"*.db;fi
date
