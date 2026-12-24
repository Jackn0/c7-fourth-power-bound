"""One full axis. Check every task interval and the GPU-to-CPU counts.
With a third argument, also check the exact multiset of each fresh output.
"""
from pathlib import Path
import hashlib, re, sys

if not __debug__:
    sys.exit("Please run with Python assertions enabled.")
root = Path(__file__).resolve().parents[1]
logs = root/"k1/logs"
assert len(sys.argv) in (1,4)
files = [logs/"bareprod.log",logs/"barefull.log"] if len(sys.argv)==1 else map(Path,sys.argv[1:3])
gpu,cpu = [p.read_text() for p in files]
assert gpu.endswith("exit=0\n") and cpu.endswith("exit=0\n")
ref = [x.split() for x in (logs/"SortedOne.log").read_text().splitlines()]
assert [a[0] for a in ref]==["puretest","pure0","pure1","pure2"]
starts = re.findall(r"^begin (pure\w+) stride (\d+) off 0 lo (\d+) hi (\d+) expected (\d+) ",gpu,re.M)
ends = re.findall(r"^end (\d+) visited (\d+) .* possible (\d+) cpu ",gpu,re.M)
tails = re.findall(r"^out (pure\w+) seen (\d+) passed (\d+) .* pivots (\d+) (\d+) (\d+) stages ",cpu,re.M)
ranges=[(199,0,3048),(1,0,1014),(1,1014,2031),(1,2031,3048)]
total=seen=secondary=0
for start,end,tail,expected,check in zip(starts,ends,tails,ranges,ref,strict=True):
    name,stride,lo,hi,number=start
    assert tuple(map(int,(stride,lo,hi)))==expected
    assert hi==end[0] and number==end[1] and name==check[0]==tail[0]
    assert end[2]==check[1]==tail[1] and tail[2]=='0'
    assert sum(map(int,tail[3:]))==int(end[2])
    if stride=='1':
        total+=int(number);seen+=int(end[2]);secondary+=int(tail[5])
    if len(sys.argv)==4:
        f=Path(sys.argv[3])/f"{name}.bin"
        raw=f.read_bytes()
        assert len(raw)==24*int(end[2])
        seq=sorted(raw[j:j+24] for j in range(0,len(raw),24))
        digest=hashlib.sha256()
        for row in seq:
            digest.update(row)
        assert digest.hexdigest()==check[4]
        assert f.with_name(name+"_fast.bin").stat().st_size==0
    else:
        assert check[3]+"  "+name+".bin\n" in gpu
        assert hashlib.sha256(b"").hexdigest()+"  "+name+"_fast.bin\n" in cpu
assert (total,seen,secondary)==(1427796419,3682991,19)
print("Single full axis: 3048 tasks,",total,"initial pairs,",seen,"survivors,",secondary,"second pivots, 0 unresolved.")
print("Fresh record multisets checked." if len(sys.argv)==4 else "Archived counts only. Excludes the stride-199 control.")
