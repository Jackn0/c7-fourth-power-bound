set -eu -o pipefail
date;sha256sum dual.h duallib.h duobloom.h duobloom.cpp flatpair3.cpp catalog33.txt
sed -e 's/;if(!h)continue;/;/' -e 's/if(h==1\&\&!high\[2\]\[w\])continue;//' -e 's/"duo.bloom"/"k0.bloom"/' duobloom.cpp > k0bloom.cpp
sha256sum k0bloom.cpp
g++ -std=c++20 -O3 -march=native k0bloom.cpp -o k0bloom
./k0bloom
sha256sum k0.bloom
date
