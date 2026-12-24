set -euo pipefail
export TMPDIR="$PWD" CUDA_CACHE_DISABLE=1
nvcc -O3 -std=c++17 -arch=sm_90 -Xptxas -v -lineinfo -c device2.cu -o device2.o
g++ -O3 -march=native -std=c++20 -fopenmp driver2.cpp device2.o -L/usr/local/cuda/lib64 -lcudart -o driver2
