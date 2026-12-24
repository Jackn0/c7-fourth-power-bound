"""Strip every size-dependent condition after a triple has reciprocal four-way support."""
from pathlib import Path
s=Path('fourcheck.h').read_text()
pre,rest=s.split('       g.possible++;')
post=rest[rest.index('    bool run(Unit u)'):]
s=pre+'       g.possible++;return true;\n    }\n'+post
s=s.replace('struct Cross:','struct FreeCheck:').replace('    Cross(DB&','    FreeCheck(DB&')
assert 'layer[' not in s and '15-layer' not in s and 'g.possible++' in s
Path('freecheck.h').write_text(s)
s=Path('tail.cpp').read_text()
# The direct support phase never uses layer sizes. In the path phase, check only known labels.
assert s.count('15-pc(x)-pc(y&~U(16383))')==1
s=s.replace('15-pc(x)-pc(y&~U(16383))','0')
s=s.replace('return pc(x.out[0]&y.out[0])+pc(x.out[1]&y.out[1])+pc(x.out[2]&y.out[2])>=n;', 'return true;')
assert '15-pc' not in s
Path('freetail.cpp').write_text(s)
