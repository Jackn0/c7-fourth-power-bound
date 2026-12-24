set -euo pipefail
ulimit -v 1600000
date
sha256sum recount.cpp rank2.csv catalog33.txt ../../exact/catalog/all32.bin
g++ -Wall -std=c++20 -O3 -march=native recount.cpp -o rec
time ./rec
date
