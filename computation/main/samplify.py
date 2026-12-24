from pathlib import Path
rows=[]
for line in Path('Example.txt').read_text().splitlines():
    a,s,*pts=line.split()
    rows.append('⟨'+a+', '+s+', ['+', '.join(str(int(u,7))for u in pts)+']⟩')
Path('Sample.lean').write_text(Path('sample.in').read_text().replace('-- TABLE','def entries : List Chart := [\n  '+',\n  '.join(rows)+']'))
