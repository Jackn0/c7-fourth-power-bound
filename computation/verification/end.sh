#!/usr/bin/env bash
# Run after "rebuild.sh multi". Input file names may be in any order.
set -euo pipefail
umask 077
ulimit -c 0
test "$#" = 1
root=$(cd "$(dirname "$0")/.." && pwd -P)
run="$1/round-03"
[[ "$1" = /* ]] && [[ "$1" != / ]] && [[ "$1/" != "$root/"* ]] || exit 2
cd "$run/main"
test -f ../verification/ThirdAxis.log
test ! -e banks.bin.xz
test ! -e ../verification/RawBanks.log
grep -E '^total cases 57181 tall 4266534 opp 17553839227 .*survive 349 ' ../verification/ThirdAxis.log
bash bankexport.sh LastOut*.db > ../verification/RawBanks.log 2>&1
echo exit=0 >> ../verification/RawBanks.log
python3 -IB "$root/verification/banks.py" banks.bin.xz ../verification/RawBanks.log > ../verification/BankCheck.log
tail -2 ../verification/BankCheck.log
python3 -B "$root/verification/capacity.py" ../verification/RawBanks.log > ../verification/Capacity.log
tail -2 ../verification/Capacity.log
grep -Fx 'tested 26 abstract 26 remaining histogram [(107, 14), (109, 12)]' ../verification/Capacity.log
