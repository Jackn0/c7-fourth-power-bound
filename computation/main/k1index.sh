set -eu -o pipefail
date;sha256sum k1face.h k1basis.h k1index.h k1index.cpp flatpair3.cpp catalog33.txt ../../exact/catalog/all32.bin
g++ -std=c++20 -O3 -march=native k1index.cpp -o k1index
./k1index
sha256sum k1.index
date
