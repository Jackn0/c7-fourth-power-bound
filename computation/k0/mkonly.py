"""Keep just equality of two-dimensional projections on distinct axes."""
from pathlib import Path
s=Path('tail.cpp').read_text()
s=s[:s.index('struct Edge {')]+s[s.index('U quadmask[128];'):]
s=s.replace('Edge edge[7]{};','')
s=s[:s.index('   void init(')]+'''   void init(const Grid&,const Grid&,int) {
      patterns=quadmask[127];for(auto&v:c)v.clear();
   }
'''+s[s.index('   U count()const{'):]
s=s[:s.index('   bool path(')]+s[s.index('   bool reduce('):]
s=s.replace('         if(!d[0].chain(tests)||!d[1].chain(tests))return 3;','')
s=s.replace('   array<U,2> labels{};','').replace('   Flags out{};','')
s=s[:s.index('             if(!x)labels')]+s[s.index('          }\n       }\n       for(int p0=0;'):]
s=s.replace('      pass++;return 4;', '''      pass++;
      #pragma omp critical
      {
         cout<<"residue "<<h<<" "<<i<<" "<<j<<" "<<op;
         for(auto&t:d)for(auto&v:t.c)cout<<" "<<v.size();cout<<endl;
      }
      return 4;''')
for pattern in ('15-pc','layer','chain(','edge[','labels[','path('):
    assert pattern not in s
Path('only.cpp').write_text(s)
