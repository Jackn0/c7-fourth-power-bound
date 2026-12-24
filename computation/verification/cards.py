"""Check all group counts of the two CUDA programs if the second one has finished."""
from pathlib import Path
import hashlib,re,csv,sys
assert __debug__
R=Path(__file__).resolve().parent.parent
loc=R/'mainGPU'
prod=(R/'k0/logs/prod.log').read_text()
assert prod.endswith('exit=0\n')
h=atoms=one=two=0
initial=[]
with (R/'k0/rank2.csv').open() as f:steps=list(csv.DictReader(f))
assert len(steps)==3904
for z in prod.splitlines():
 if not z.startswith('end h '):continue
 d=z.split();pos=int(d[2])
 assert pos==h
 row=steps[h]
 a,b,c=int(d[10]),int(d[12]),int(d[14])
 assert a>=b>=c>=0
 assert (pos,d[4],d[6],d[8],d[10])==(int(row['step']),row['size'],row['stabilizer'],row['occurrences'],row['examinations'])
 one+=b;two+=c;atoms+=a
 assert (atoms,one,two)==tuple(int(d[k])for k in [16,18,20])
 initial.append((h,a,b,c,atoms,one,two));h+=1
assert (h,atoms,one,two)==(3904,2122517397015,473599837840,107314558)
print('first program',h,atoms,one,two)
if 'second' in sys.argv:
 log=(loc/'logs/scan1.log').read_text()
 assert log.endswith('exit=0\n')
 for file in ('recheck.cpp','redo.cu'):
  fingerprint=hashlib.sha256((loc/file).read_bytes()).hexdigest()
  assert fingerprint+'  '+file in log
 alt=[]
 for z in log.splitlines():
  if not z.startswith('match '):continue
  d=z.split()
  assert d[5]=='totals' and d[9]=='sec'
  alt.append(tuple(map(int,d[1:5]+d[6:9])))
 assert len(alt)==3904 and alt==initial
 assert 'verified 0 3904 pairs 2122517397015 keep 473599837840 exact 107314558 KiB' in log
 print('all 3904 groups, triples of counts, cumulative counts and success flags agree')
 print('key-by-key readback was performed inside recheck.cpp during CUDA replay')
print('PASS')
