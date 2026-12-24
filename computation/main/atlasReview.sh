set -euo pipefail
date;ulimit -v 3100000
sha256sum atlasReview.cpp ../../exact/catalog/all{32,33}.bin catalog33.txt
g++ -std=c++20 -march=native -O3 -fopenmp atlasReview.cpp -o atlasReview
./atlasReview
date
