"""Cross-check the extracted 3D charts by raw coordinates, outside the projector."""
import sys, itertools as it,collections
from pathlib import Path
assert __debug__
R=Path(__file__).resolve().parent.parent
def split(path):
    rows=[];inside=False
    for s in path.read_text().splitlines():
        if s.startswith('pending '):
            rec=s;bank=[];cand=[]
        if s.startswith('start '):
            assert not inside;inside=True
        if s.startswith('end '):
            assert inside;inside=False
        if s.startswith('chart '):
            a,b,c,*points=s.split()
            y=frozenset(tuple(map(int,w))for w in points)
            assert len(y)==len(points)and 32<=len(y)<=33
            assert all(len(v)==3 and max(v)<=6 for v in y)
            (bank if inside else cand).append((int(b),int(c),y))
        if s.startswith('out '):
            assert not inside
            ok=int(s.split()[-2])
            if bank:rows.append((rec,s,bank,bank[:3]+cand,ok))
            else:assert not ok
    return rows
def cross(x,axis,t):
    a,s,chart=x;k=axis-(axis>a)
    return {v[:k]+v[k+1:]for v in chart if (v[k]-t)%7<2}
def legal(x,y):return any(2<=abs(i-j)<=5 for i,j in zip(x,y))
def check(Q):
    assert len({x[:2]for x in Q})==len(Q)
    for h in range(4):
       assert sum(len(v)-31 for a,s,v in Q if a==h)>=5
    for a,s,obj in Q:
       assert 0<=a<4 and 0<=s<7 and all(legal(u,v)for u,v in it.combinations(obj,2))
    for x,y in it.combinations(Q,2):
       if x[0]!=y[0]:assert cross(x,*y[:2])==cross(y,*x[:2])
def lines(bank):
    return ['/'.join(''.join(map(str,sorted(len(c)-31 for a,s,c in bank if a==i and s==t)))or '-' for t in range(7))for i in range(4)]
def extensions(bits):
    a,s,chart=bits
    return [{p[:a]+((s+i)%7,)+p[a:] for i in [0,1]}for p in chart]
def inside(pt,b):return (pt[b[0]]-b[1])%7<=1
def member(pt,b):
    a,s,chart=b
    return pt[:a]+pt[a+1:] in chart
def test(Q):
    allowed=[x for x in it.product(range(7),repeat=4) if all(not inside(x,r) or member(x,r) for r in Q)]
    A=set(allowed);options=[a&A for z in Q for a in extensions(z)]
    forced={next(iter(t)) for t in options if len(t)==1}
    bad=sum(not legal(a,b)for a,b in it.combinations(forced,2))
    return len(allowed),min(map(len,options)),len(forced),bad
if __name__=='__main__':
 for name in sys.argv[1:]:
    for rec,s,pool,witness,ok in split(Path(name)):
       print(s,len(pool),' '.join(lines(pool)))
       if ok:
          check(witness);print('checked',len(witness),' '.join(lines(witness)),test(witness))
