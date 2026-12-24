"""Serialize the table literals in the authorized CPU workspace."""
from pathlib import Path
import json
data=json.loads(Path('TermData.json').read_text())
names=['def mask%d : ℕ := %s'%(i,v) for i,v in enumerate(data['entries'])]
def turn(col):return '['+', '.join('mask%d'%h for i,k,h in col)+']'
rows=[]
for c in data['cases']:
    pointlist='['+', '.join(str(n)for n in c['allowed'])+']'
    rows.append('-- '+' '.join(map(str,c['location']))+'\n  ⟨'+',\n   '.join([turn(u)for u in c['masks']]+[pointlist])+'⟩')
text='\n'.join(names)+'\n\ndef rows : List Row := [\n  '+',\n  '.join(rows)+']'
Path('Terminal.lean').write_text(Path('terminal.in').read_text().replace('-- INSERT DATA',text))
