"""Translate the exported banks into native integer masks for the final finite check."""
import json,sys,hashlib
from capacity import ROOT,split,masks,upper,serial
V=ROOT/'verification'
def document():
    tables=[];index={}
    def code(v):
        if v not in index:
            index[v]=len(tables);tables.append(hex(v))
        return index[v]
    cases=[]
    for name in [ROOT/'mainGPU/logs/snapA.log',V/'LateSnap.log']:
        for rec,key,bank,_,_ in split(name):
            lanes=[]
            for once,twice in masks(bank):
                lane=[]
                for s,(a,b) in enumerate(zip(once,twice)):
                    assert b&a==b
                    if a:lane.append([s,1,code(a)])
                    if b:lane.append([s,2,code(b)])
                lanes.append(lane)
            cases.append(dict(location=list(map(int,key.split()[1:7])),masks=lanes,allowed=list(map(serial,upper(bank)))))
    assert len(cases)==26
    return (json.dumps(dict(entries=tables,cases=cases),sort_keys=True,indent=1)+'\n').encode()
if __name__=='__main__':
    raw=document()
    if '--write' in sys.argv:(V/'TermData.json').write_bytes(raw)
    assert (V/'TermData.json').read_bytes()==raw
    print('TermData.json',len(raw),hashlib.sha256(raw).hexdigest(),len(json.loads(raw)['entries']),'different point masks')
