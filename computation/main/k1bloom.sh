set -eu -o pipefail
date;sha256sum dual.h duallib.h duobloom.h duobloom.cpp flatpair3.cpp catalog33.txt
sed -e 's/;if(!h)continue;/;/' -e 's/if(h==1\&\&!high\[2\]\[w\])continue;/if(h==0\&\&!high[2][w])continue;/' -e 's/"duo.bloom"/"k1.bloom"/' duobloom.cpp > k1bloom.cpp
sha256sum k1bloom.cpp
g++ -std=c++20 -O3 -march=native k1bloom.cpp -o k1bloom
./k1bloom
sha256sum k1.bloom
date
