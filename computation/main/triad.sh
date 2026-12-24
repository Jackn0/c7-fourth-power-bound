set -euo pipefail
date
sha256sum gauge6.cpp chain6.cpp priority.cpp triad.cpp "$2"*.db
ulimit -v 33000000
export OMP_NUM_THREADS="$3"
g++ -std=c++20 -march=native -O3 -fopenmp triad.cpp -o "triad$1"
! compgen -G "$1*.db" || exit 1
time "./triad$1" "$1" "$2"*.db
wc -c "$1"*.db
sha256sum "$1"*.db
date
