"""Read 44-byte charts, reconstruct every slice and redo all 349 terminal tests.
Pure Python, no use of a chart index or search binaries. Default inputs are
the archived initial domains, the bank log and the two original transcripts.
An optional pair of arguments (compressed file, log) replays a new export.
"""
from collections import Counter
from pathlib import Path
from itertools import product
from hashlib import sha256
import lzma,sys
assert __debug__
V=Path(__file__).resolve().parent;G=V.parent/'mainGPU/logs'
def serial(u):return (u[0]*7+u[1])*7+u[2]
def digit(t):return t//49,(t//7)%7,t%7
def bits(n):
    while n:
        v=n&-n
        yield v.bit_length()-1
        n^=v
# For a point p in the local three coordinates, pack the 21 contributions
# in non-overlapping blocks of 49 bits. Axis order always ignores the omitted coordinate.
add=[];forbid=[]
for x in product(range(7),repeat=3):
    assert serial(x)==len(add)
    forbid.append(sum(1<<serial(tuple((s+t)%7 for s,t in zip(x,delta)))
                      for delta in product((-1,0,1),repeat=3)))
    acc=0
    for k in range(3):
        i,j=x[:k]+x[k+1:]
        for t in [x[k],(x[k]-1)%7]:acc|=1<<(49*(7*k+t)+7*i+j)
    add.append(acc)
B=(1<<49)-1
def read_chart(row,n):
    slot=row[0];p=int.from_bytes(row[1:],'little')
    assert slot<28 and p.bit_length()<=343 and p.bit_count() in (32,33)
    shape=0
    for j in bits(p):
       assert p&forbid[j]==1<<j
       shape|=add[j]
    labels=[(shape>>(49*k))&B for k in range(21)]
    h=slot//7
    labels[7*h:7*h]=[0]*7
    return slot,p,p.bit_count()-31,labels
def clean(q):
    anchors=q[:3]
    assert [s//7 for s,p,w,F in anchors]==[0,1,2]
    assert all(w==2 for s,p,w,F in anchors)
    assert all(s!=b for s,p,w,F in q[3:] for b,*rest in anchors)
    assert all(s//7==b//7 or F[b]==G[s] for s,p,w,F in q for b,y,u,G in anchors)
    passes=0
    while True:
        passes+=1
        scores=[0]*28
        give=[[{} for j in range(28)]for i in range(28)]
        for s,p,w,F in q:
            scores[s]=max(scores[s],w)
            for j,e in enumerate(F):
                if not e:continue
                d=give[s][j]
                if d.get(e,0)<w:d[e]=w
        if any(sum(scores[h:h+7])<5 for h in (0,7,14,21)):
            return [],passes
        z=[]
        for chart in q:
            s,p,w,F=chart
            for h in (0,7,14,21):
                if h<=s<h+7:continue
                if sum(give[j][s].get(F[j],0)for j in range(h,h+7))<5:break
            else:z.append(chart)
        if len(q)==len(z):return [(s,p) for s,p,w,F in q],passes
        q=z
def expected(text):
    res={};inbank=False;idx=0
    for line in text.splitlines():
        row=line.split()
        if line.startswith('start '):inbank=True;bank=[]
        if line.startswith('end '):inbank=False
        if line.startswith('chart ')and inbank:
            bank.append((7*int(row[1])+int(row[2]),sum(1<<int(x,7)for x in row[3:])))
        if line.startswith('out '):
            assert not inbank
            address=tuple(map(int,row[1:7]))
            assert address not in res
            res[address]=Counter(bank)if idx else Counter()
            idx=0
        if line.startswith('start '):idx=1
    return res
def main():
    if len(sys.argv)==1:
        src,log=V/'banks.bin.xz',V/'RawBanks.log'
        text=(G/'snapA.log').read_text()+(V/'LateSnap.log').read_text()
    else:
        src,log=map(Path,sys.argv[1:])
        text=log.read_text()
    ref=expected(text);assert len(ref)==349
    raw=src.read_bytes();data=lzma.decompress(raw);s=log.read_text()
    assert sha256(raw).hexdigest()+'  banks.bin.xz' in s and sha256(data).hexdigest()+'  banks.bin' in s
    end=count=total=passed=iters=0
    for line in s.splitlines():
        if not line.startswith('bank '):continue
        a=tuple(map(int,line.split()[1:]));addr=a[:6];start,stop=a[6:]
        assert start==end and start<stop<=len(data)and stop%44==0
        q=[read_chart(data[j:j+44],j)for j in range(start,stop,44)]
        assert q[0][0]==0 and q[1][0]==7 and q[2][0]==14+(addr[4]-1)%7
        result,n=clean(q)
        assert Counter(result)==ref.pop(addr)
        print(*addr,'charts',len(q),'sweeps',n,'matched',len(result))
        count+=1;total+=len(q);iters+=n;passed+=bool(result);end=stop
    assert not ref and end==len(data)and total==1269497+3*349 and passed==26
    print('checked',count,'physical charts',total,'sweeps',iters,'eliminated',count-passed,'remaining',passed)
    print('PASS')
if __name__=='__main__':main()
