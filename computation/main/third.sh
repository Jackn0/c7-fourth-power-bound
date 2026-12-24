set -euo pipefail
date
sha256sum third.cpp
g++ -Wall -Wextra -O3 -std=c++20 -march=native -fsanitize=undefined -fno-sanitize-recover=all third.cpp -o third
time ./third
date
