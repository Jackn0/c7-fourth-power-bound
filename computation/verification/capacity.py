"""Small last check on every surviving chart bank, by two direct computations.
No external dependencies. Run in mode -B so imports use this directory."""
from charts import split,check,legal,cross,inside,member,lines,it,Path,sys
from ceil import upper
from collections import Counter
assert __debug__
ROOT=Path(__file__).resolve().parents[1]
def serial(p):
    return sum(7**(3-i)*k for i,k in enumerate(p))
limit=(1<<2401)-1
def slotMask(h,s,chart):
    # A bit survives this chart unless it has one of the covered
    # coordinates AND its other coordinates fail membership.
    A=(limit ^ sum(1<<serial((*v[:h],y,*v[h:])) for v in it.product(range(7),repeat=3)
           for y in (s,(s+1)%7)))
    for q in chart:
        for y in (s,(s+1)%7):
            A|=1<<serial((*q[:h],y,*q[h:]))
    assert A.bit_count()==2401-686+2*len(chart)
    return A
def masks(bank):
   a=[[0]*7 for h in range(4)]
   b=[[0]*7 for h in range(4)]
   for h,s,chart in bank:
      w=slotMask(h,s,chart)
      a[h][s]|=w
      if len(chart)==33:b[h][s]|=w
   return [(a[h],b[h])for h in range(4)]
def fused(layers):
    U=limit
    for a,b in layers:
        dp=[limit]+[0]*5
        for once,twice in zip(a,b):
            assert (once&twice)==twice
            dp=[limit]+[(dp[k]|(dp[k-1]&once)|(dp[max(0,k-2)]&twice))for k in range(1,6)]
        U&=dp[5]
    return U
def evaluate(banks,cert=False):
    checked=0;count=Counter();tested=0
    for row,end,bank,witness,ok in banks:
        assert len(bank)>=3 and [x[0]for x in bank[:3]]==[0,1,2]
        assert all(len(c)==33 for a,b,c in bank[:3])
        assert all(q[:2]!=r[:2]for q in bank[:3]for r in bank[3:])
        assert all(all(legal(x,y)for x,y in it.combinations(ch,2)) for a,b,ch in bank)
        if ok:
            check(witness)
            assert set(witness).issubset(set(bank))
            checked+=1
        layers=masks(bank)
        v=fused(layers)
        points=upper(bank)
        assert sum(1<<serial(p)for p in points)==v
        count[len(points)]+=1;tested+=1
        print('address',*end.split()[1:7],'charts',len(bank),'options',len(points),'abstract',ok)
        if cert:yield (end,layers,v)
    print('tested',tested,'abstract',checked,'remaining histogram',sorted(count.items()))
    assert not count or max(count)<=110,count
if __name__=='__main__':
    paths=sys.argv[1:]or [ROOT/'mainGPU/logs/snapA.log',ROOT/'verification/LateSnap.log']
    banks=[z for p in paths for z in split(Path(p))]
    assert banks
    list(evaluate(banks))
    print('Pointwise capacity verified. Only the exported terminal banks were checked here.')
