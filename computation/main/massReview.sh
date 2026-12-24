set -euo pipefail
date;ulimit -v 6200000
sha256sum independentMass.cpp
g++ -O3 -std=c++20 -march=native -fopenmp independentMass.cpp -o countMass
./countMass 1 0
date
