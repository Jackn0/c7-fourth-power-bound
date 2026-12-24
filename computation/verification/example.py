"""A small, standalone test for the projection-only counterexample."""
import sys,itertools
from pathlib import Path
assert __debug__
here=Path(__file__).resolve().parent
source=here/'Example.txt'
if '--extract' in sys.argv:
    log=(here.parent/'mainGPU/logs/snapA.log').read_text()
    bank=log.split('\nstart ',1)[1].split('\nend ')[0].splitlines()[1:]
    assert len(bank)==16
    source.write_text(''.join(' '.join(k.split()[1:])+'\n'for k in sorted(bank)))
def safe(x,y):return any(2<=abs(i-j)<=5 for i,j in zip(x,y,strict=True))
table={}
for rec in source.read_text().splitlines():
    i,s,*names=rec.split()
    key=int(i),int(s)
    assert key not in table and 0<=key[0]<4 and 0<=key[1]<7
    a=set(tuple(map(int,x))for x in names)
    assert len(names)==len(a) and len(a)in (32,33)
    assert all(len(w)==3 and min(w)>=0 and max(w)<=6 for w in a)
    assert all(safe(x,y)for x,y in itertools.combinations(a,2))
    table[key]=a
assert len(table)==16
for i in range(4):
    v=[len(table.get((i,s),set()))for s in range(7)]
    assert sum(max(n-31,0)for n in v)==5
    print('ABCD'[i],*v)
def face(a,b):
    i,s=a;j,t=b
    k=j-(i<j)
    return {x[:k]+x[k+1:]for x in table[a]if x[k]in (t,(t+1)%7)}
total=0
for a,b in itertools.combinations(table,2):
    if a[0]!=b[0]:
        assert face(a,b)==face(b,a)
        total+=1
points=[x for x in itertools.product(range(7),repeat=4)
        if all(x[i]not in(s,(s+1)%7)or x[:i]+x[i+1:]in q for (i,s),q in table.items())]
conflicts=[(x,y)for x,y in itertools.combinations(points,2)if not safe(x,y)]
assert (total,len(points),len(conflicts))==(96,109,22)
print('matched',total,'admissible positions',len(points),'conflicts',len(conflicts),'first',conflicts[0])
print('PASS. These are 16 abstract charts, not an independent set of 109 words.')
