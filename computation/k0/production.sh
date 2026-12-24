set -euo pipefail
tag="$1";shift
mkdir "$tag"
nvcc -arch=sm_90 -std=c++17 -Xptxas=-v -O3 -c gpu.cu -o "$tag/gpu.o"
g++ -march=native -std=c++17 -O3 -fopenmp proof.cpp "$tag/gpu.o" -L/usr/local/cuda/lib64 -lcudart -o "$tag/proof"
date
sha256sum *.h *.cpp *.cu rank2.csv
time "./$tag/proof" "$tag" "$@"
date
