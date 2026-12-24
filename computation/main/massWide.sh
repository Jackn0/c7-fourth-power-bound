set -euo pipefail
date;ulimit -v 6400000
python3 -IB massWide.py
sha256sum independentMass.cpp massWide.py independentWide.cpp
g++ -O3 -std=c++20 -march=native -fopenmp independentWide.cpp -o massWide
./massWide 1 0
date
