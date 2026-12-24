set -euo pipefail
date;sha256sum gauge6.cpp chain6.cpp priority.cpp
ulimit -v 34000000
export OMP_NUM_THREADS="$5"
g++ -std=c++20 -march=native -O3 -fopenmp priority.cpp -o "priority$2"
! compgen -G "$2*.db" || exit 1
time "./priority$2" "$1" "$2" "$3" "$4"
if [[ "$1" != 0 ]];then wc -c "$2"*.db;sha256sum "$2"*.db;fi
date
