set -euo pipefail
date
: "${CUDA_VISIBLE_DEVICES:=}"
test -z "$CUDA_VISIBLE_DEVICES"
sha256sum recheck.cpp redo.cu ../k0/{gpu.h,card.h,stage.h,binary.h,cardgen.h,starter.h,k0tri.h,k0base.h,k1index.h,k1basis.h,k1face.h,flatpair3.cpp,rank2.csv}
nvcc -I../k0 -O3 -arch=sm_90 -std=c++17 -Xptxas=-v -lineinfo -c redo.cu -o redo.o
g++ -I../k0 -O3 -march=native -fopenmp -std=c++17 recheck.cpp redo.o -L/usr/local/cuda/lib64 -lcudart -o verify.new
mv verify.new verify
sha256sum verify
date
