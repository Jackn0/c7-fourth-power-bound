"""Prepare and reconcile the single-pass, layer-free replay."""
from pathlib import Path
import csv,struct,hashlib,sys
action,src=sys.argv[1:];src=Path(src)
def digest(file):
    h=hashlib.sha256()
    with Path(file).open('rb') as f:
        for z in iter(lambda:f.read(1<<20),b''):h.update(z)
    return h.hexdigest()
rows=[]
for f in sorted((src/'saved').glob('ab*.csv'),key=lambda x:int(x.stem[2:])):
    for x in csv.DictReader(f.open()):
        h,n=int(x['h']),int(x['rows'])
        assert h==len(rows)
        rows.append((h,n))
        if action=='fill':
            p=Path(f'front/h{h}.bin')
            assert p.stat().st_size==16*n and digest(p)==x['sha256']
assert len(rows)==3904 and sum(n for _,n in rows)==107314558
if action=='fill':
    with Path('freeGroups.txt').open('x') as f:
        for h,n in rows:
            # free.cpp also checks its output size against this upper bound.
            print(h,n,n,0,file=f)
    print('raw input hashes checked, groups',len(rows))
elif action=='finish':
    checked=cases=0
    pairs=list(struct.iter_unpack('<4I',Path('freePairs.bin').read_bytes()))
    assert pairs==sorted(set(pairs))
    w=Path('allfree.log').read_text().splitlines()
    assert w[-1]=='exit=0'
    for line in w:
        if not line.startswith('end h '):continue
        a=line.split();h,n,b,m,t=map(int,a[2:11:2])
        assert rows[checked]==(h,n) and b==n and 0<=m<=n
        assert t==cases+m and all(u[0]==h for u in pairs[cases:t])
        cases=t;checked+=1
    assert checked==3904 and cases==len(pairs)
    tail=Path('only.log').read_text().splitlines()
    assert tail[-1]=='exit=0' and not any(x.startswith(('pending ','residue '))for x in tail)
    [q]=[x.split()for x in tail if x.startswith('input freePairs.bin ')]
    assert int(q[3])==int(q[11])+int(q[12])==cases and int(q[13])==int(q[15])==0
    print('groups',checked,'raw pair count',sum(n for _,n in rows),'retained',cases,'unresolved',q[15])
    print('same intermediate list as archive',digest('freePairs.bin')==digest(src/'logs/freePairs.bin'))
else:
    raise ValueError(action)
