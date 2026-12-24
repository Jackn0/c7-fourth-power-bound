"""Audit the multiple-33 enumeration from its 33 input (no solver or network)."""
from pathlib import Path
import re,itertools,struct,tarfile,hashlib,sys
from collections import Counter
assert __debug__
ROOT=Path(__file__).resolve().parent.parent;V=ROOT/'verification';M=ROOT/'main'
def sha(b):return hashlib.sha256(b).hexdigest()
def read(label):
 s=(V/(label+'.log')).read_text()
 assert s.endswith('exit=0\n'),label
 for h,n in re.findall(r'^([0-9a-f]{64})  (\w+\.(?:cpp|h))$',s,re.M):
  assert sha((M/n).read_bytes())==h
 return s
def rows(s):
 pattern=r'^twin (\d+) board (\d+) n (\d+) s (\d+) seen (\d+) with (\d+) left (\d+) raw (\d+) visits (\d+) sec '
 out=[tuple(map(int,u))for u in re.findall(pattern,s,re.M)]
 assert [r[0]for r in out]==list(range(364))
 return out
def table(prefix,s):
 names=set();seen=set()
 with tarfile.open(V/(prefix+'.tar.gz'),'r:gz') as f:
  for r in f:
   assert r.isfile() and re.fullmatch(prefix+r'[0-9]+\.db',r.name) and r.name not in names
   names.add(r.name)
   buf=f.extractfile(r).read()
   assert sha(buf)+'  '+r.name+'\n' in s
   for data in struct.iter_unpack('<IIIHBBBBHI',buf):
    h,i,j,op,lc,a,b,ld,p,t=data
    assert h<364 and i<=j<len(stock[h]) and op in syms[h] and lc<128 and ld<128
    assert 5<=a<=2*lc.bit_count() and 5<=b<=2*ld.bit_count()
    assert a>lc.bit_count() or b>ld.bit_count()
    assert data not in seen
    seen.add(data)
  assert names==set(re.findall(r'^[0-9a-f]{64}  ('+prefix+r'\d+\.db)$',s,re.M))
 return seen
def motions(m):
 dig=[divmod(i,7)for i in range(49)if (m>>i)&1]
 for a,b,u,v,w in itertools.product(range(7),range(7),(1,-1),(1,-1),(0,1)):
  yield sum(1<<(7*((a+u*p[w])%7)+(b+v*p[1-w])%7)for p in dig)
base=read('TwinWhole');index=rows(base)
orbit={};syms=[];stock=[[]for _ in index]
for h,m,n,s,*_ in index:
 moved=list(motions(m))
 assert len(moved)==392 and min(moved)==m and 7<=m.bit_count()<=10
 assert s==moved.count(m) and len(set(moved))*s==392
 syms.append({i for i,x in enumerate(moved)if x==m})
 for x in set(moved):
  assert x not in orbit;orbit[x]=h
assert len(orbit)==138670
cells=(ROOT/'inputs/catalog33.txt').read_text().splitlines()
assert len(cells)==1016
for num,line in enumerate(cells):
 p=[tuple(map(int,r))for r in line.split()]
 assert len(p)==33 and all(len(r)==3 and max(r)<7 for r in p)
 assert all(any(2<=abs(a-b)<=5 for a,b in zip(x,y))for x,y in itertools.combinations(p,2))
 for j in range(3):
  a,b=[d for d in range(3)if d!=j]
  for i in range(7):
   w=sum(1<<(7*r[a]+r[b])for r in p if (r[j]-i)%7<2)
   stock[orbit[w]].append((num,j,i))
def audit(s,name):
 hits=table(name,s);by=Counter(r[0]for r in hits)
 assert len({r[:4]for r in hits})==len(hits)
 hist=Counter();seen=non=left=check=0
 for h,m,n,u,c,y,r,w,t in rows(s):
  assert (h,m,n,u)==index[h][:4]
  assert n==len(stock[h]) and n*(n+1)//2*u==c and c>=y>=r==by[h]
  hist[m.bit_count()]+=c;seen+=c;non+=y;left+=r;check+=t
 assert seen==24940119
 print(name,'rows by size',sorted(hist.items()),'total',seen,'after first gate',non,'remaining',left,'visits',check)
 return hits
print('independent 33 census',len(cells),'groups',len(stock),'positions',sum(map(len,stock)),'images',len(orbit))
assert not audit(base,'Twinned')
if 'weighted' in sys.argv:
 assert '--base-only' not in sys.argv
 a=audit(read('PriorityAll'),'Tiered')
 assert all(r[8:]==(0,0) for r in a)
print('PASS. This checks input, coverage accounting and residual addresses, not search decisions.')
