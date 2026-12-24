"""Check counts and bytes in the two pure terminal runs."""
from pathlib import Path
import hashlib,re,struct,csv
assert __debug__
R=Path(__file__).resolve().parents[1];K=R/'k0';G=R/'mainGPU/logs'
def sha(data):return hashlib.sha256(data).hexdigest()
def read(p):
 t=(G/p).read_text();assert t.endswith('exit=0\n'),p
 return t
front=read('allfree.log');last=read('only.log')
folders=sorted((K/'saved').glob('ab*.csv'),key=lambda x:int(x.stem[2:]))
assert len(folders)==11
rows=[]
for f in folders:
 for r in csv.DictReader(f.read_text().splitlines()):
    assert int(r['h'])==len(rows)
    rows.append(int(r['rows']))
assert len(rows)==3904 and sum(rows)==107314558
q=(G/'allPairs.bin').read_bytes()
assert q==(K/'logs/freePairs.bin').read_bytes()
pts=list(struct.iter_unpack('<IIII',q));assert len(pts)==37 and pts==sorted(set(pts))
items=[tuple(map(int,m))for m in re.findall(r'^end h (\d+) n (\d+) bound (\d+) held (\d+) cumulative (\d+) elapsed ',front,re.M)]
assert len(items)==3904
i=0
for h,(j,n,upper,m,tot)in enumerate(items):
 assert h==j and n==upper==rows[h]and tot==i+m and m<=n
 assert all(x[0]==h for x in pts[i:tot])
 i=tot
assert i==37 and 'done groups 3904 pairs 107314558 'in front
assert ' admitted 37 ' in front and ' budget 0 pending 37 ' in front
s=[l.partition(' cpu ')[0]for l in last.splitlines()if l.startswith('input ')]
assert s==['input freePairs.bin count 37 candidates 24341896 rounds 38 comparisons 0 terminal 0 37 0 remain 0']
print('11 group count files agree, all 3904 groups checked, pairs',sum(rows))
print('kept',i,'identical ordered 16-byte records',sha(q))
print(*s)
print('PASS. No layer or union tests in the all-groups replay.')
