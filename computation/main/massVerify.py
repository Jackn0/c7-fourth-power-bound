"""Compare independent labelled totals to full catalogue orbit expansion at every layer shape."""
from pathlib import Path
from itertools import product
from collections import Counter
import hashlib
base=Path(__file__).resolve().parents[1]
assert __debug__
def get(tag):
 s=(base/'verification'/(tag+'.log')).read_text()
 assert s.endswith('exit=0\n'),tag
 return s
def norm(a):
 return min(b[j:]+b[:j] for b in [a,a[::-1]] for j in range(7))
s=get('MassFirst');a=get('AtlasReview')
assert hashlib.sha256((base/'main/independentMass.cpp').read_bytes()).hexdigest()+'  independentMass.cpp' in s
assert '2D 1 49 980 10388 63553 229908 486668 576856 346381 81095 980 0 ' in s
# Generate all profiles directly by distributing the total deficit.
def parts(n,k=7):
 if k==1:yield (n,);return
 for j in range(n+1):
  for z in parts(n-j,k-1):yield (j,)+z
for m in (35,34,33,32):
 q=Counter()
 for d in parts(70-2*m):
  z=tuple(5+d[(i+1)%7]+d[(i+3)%7]+d[(i+5)%7]-(35-m) for i in range(7))
  assert all(z[j]+z[(j+1)%7]==10-d[j]for j in range(7))and sum(z)==m
  q[norm(''.join(map(str,z)))]+=1
 mass={}
 r=[x.split() for x in s.splitlines() if x.startswith('count %d '%m)]
 assert len(r)==len(q)
 for j,(_,_,seq,p,layers,each,total,*_) in enumerate(r):
  u=norm(p)
  assert int(seq)==j+1 and u not in mass and u in q and int(layers)==q[u]
  assert int(each)*q[u]==int(total)
  mass[u]=int(total)
 exp={t.split()[2]:int(t.split()[3]) for t in a.splitlines()if t.startswith('profile %d '%m)}
 assert exp=={k:x for k,x in mass.items()if x}
 print(m,'shapes',len(q),'physical profiles',sum(q.values()),'labelled sets',sum(mass.values()),'matched',len(mass))
assert 'matched 33 text catalogue' in a
t=get('MassWide')
for f in ['independentMass.cpp','massWide.py']:
 assert hashlib.sha256((base/'main'/f).read_bytes()).hexdigest()+'  '+f in t
def heads(log):
 rows=[tuple(q.split()[:7])for q in log.splitlines()if q.startswith('count ')]
 assert len(rows)==101 and len(set(rows))==101
 return sorted(rows)
assert heads(t)==heads(s)
for prefix in ['2D ','edges ','first ','end ']:
 assert sorted(q for q in s.splitlines() if q.startswith(prefix))==sorted(q for q in t.splitlines()if q.startswith(prefix))
print('widened replay: 101 counts matched, including orbit factors and labelled masses')
