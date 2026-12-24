"""Generate a widened arithmetic replay with reverse splitting and differently indexed memoization."""
from pathlib import Path
s=Path('independentMass.cpp').read_text()
def fix(x,y):
 global s
 assert s.count(x)==1,x
 s=s.replace(x,y)
fix('constexpr int C=1<<19;', 'using Big=unsigned __int128; constexpr int C=1<<18;')
fix('struct Item{U key=0,val=0;};','struct Item{U key=0;Big val=0;};')
fix('U visit(int','Big visit(int')
fix('0x9e3779b97f4a7c15ULL)>>45','0xbf58476d1ce4e5b9ULL)>>46')
fix('bool flip=x.sz>y.sz','bool flip=x.sz>=y.sz')
fix('U ans=0;', 'Big ans=0;')
fix('U(r.weight)*countLast','Big(r.weight)*countLast')
fix('    save={key,ans};return ans;', '    assert(ans<=UINT64_MAX);save={key,ans};return ans;')
fix('U val=0,tries=0;seq++;','Big val=0;U tries=0;seq++;')
fix('     cout<<"count "', '     assert(val<=UINT64_MAX&&mult<=14&&val*mult+sum<=UINT64_MAX);\n     cout<<"count "')
fix('<<mult<<" "<<val<<" "<<val*mult', '<<mult<<" "<<U(val)<<" "<<U(val*mult)')
fix('for(int j=0;j<ss.size();j++){\n          auto [u,v,w]=ss[j];','for(int j=0;j<ss.size();j++){\n          auto [u,v,w]=ss[ss.size()-1-j];')
fix('for(int k=35;k>=32;k--){','for(int k=32;k<=35;k++){')
fix('    int start=dst.size();', '    assert(dst.size()<(1ULL<<28));int start=dst.size();')
fix('for(int i=0;i<4;i++){\n   off[i]', 'for(int i=0;i<4;i++){\n   assert(bins[i].size()<(1ULL<<28));off[i]')
fix('     cout<<"count "<<k', '     cout<<"count "<<k')
Path('independentWide.cpp').write_text(s)
