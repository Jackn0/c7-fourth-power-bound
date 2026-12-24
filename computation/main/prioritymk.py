"""Try optional 33s before paying for the full 32+33 comparison."""
from pathlib import Path
p=Path(__file__).resolve().parent
code=(p/'blend.cpp').read_text()
def sub(a,b):
 global code
 assert code.count(a)==1,a
 code=code.replace(a,b)
sub('bool all=false;', '''bool all=false;
 // While all=true the list of regular candidates is [0,split).
 // Only the retained large candidates need explicit addresses.
 vector<I> tall;
 void resetBig(bool permit){
    if(!e)return;
    for(int d=0;d<7;d++)fill(seen[d].begin(),seen[d].end(),1);
    if(!permit)return;
    for(I t=e->split;t<e->x.size();t++){
       tall.push_back(t);
       for(int d=0;d<7;d++)seen[d][e->x[t][d]]=2;
    }
 }
 bool trim(){
    I m=tall.size(),n=0;
    for(I t:tall){
       int c=0;
       for(int k=0;k<7;k++)c+=allow[k][e->x[t][k]];
       if(c>=5)tall[n++]=t;
    }
    if(m==n)return false;
    tall.resize(n);
    for(int d=0;d<7;d++)fill(seen[d].begin(),seen[d].end(),1);
    for(I t:tall)for(int d=0;d<7;d++)seen[d][e->x[t][d]]=2;
    return true;
 }''')
sub('all?e->x.size()>e->split:', 'all?!tall.empty():')
sub('all?e->x.size():remain.size()', 'all?e->split+tall.size():remain.size()')
sub('for(I t=e->split;t<e->x.size();t++)for(int d=0;d<7;d++)seen[d][e->x[t][d]]=2;', 'assert(e->split>0);')
sub('I t=all?a:remain[a];','I t=all?(a<e->split?a:tall[a-e->split]):remain[a];')
sub('int check(const Due&q,vector<I>&flags,I&tag){', '''bool entitled(){
    for(auto& col:p)for(auto& row:col)if(row.hasbig())return true;
    return false;
 }
 int check(const Due&q,vector<I>&flags,I&tag,int permit){
    ''')
sub('if(v.size())order.push_back', 'v.resetBig((permit>>(7*h+i))&1);if(v.size())order.push_back')
sub('sort(order.begin(),order.end());','''sort(order.begin(),order.end());
    // Only 33 rows are trimmed. Retain all 32 rows in these sweeps.
    for(;;){
       bool changed=false;
       for(auto [len,u]:order){
          int h=u/7,i=u%7;Side&t=p[h][i];
          if(!t.hasbig())continue;
          for(int j=0;j<7;j++)t.mark(j,p[h^1][j],i,flags,tag);
          changed|=t.trim();
       }
       if(!entitled()||score(0)<5||score(1)<5)return 1;
       if(!changed)break;
    }''')
sub('if(score(h)<5)return rounds;', 'if(score(h)<5||!entitled())return rounds;')
sub('vector<vector<H>> fix33;', '''vector<vector<H>> fix33;
U expense(I d){return list33.at(d).size()*fix33.at(d).size();}
bool after(I b,I d){
   I x=mapper.at(b).type;
   return make_pair(expense(x),x)>=make_pair(expense(d),d);
}''')
sub('assert(argc==3);','assert(argc==5);')
sub('string pref=argv[2];\n for(I d=0;d<normals.size();d++){','''string pref=argv[2];
 int lo=atoi(argv[3]),hi=atoi(argv[4]);
 assert(0<=lo&&lo<hi&&hi<=int(normals.size()));
 for(I d=lo;d<I(hi);d++){''')
sub('seen++;Due pair;', 'seen++;Due pair;int permit=0;')
sub('mask[k/7]|=1u<<(k%7);pts[k/7]+=1+(bigcount[id]>0);','''bool ok=bigcount[id]&&after(x,d)&&after(y,d);
               if(ok)permit|=1<<k;
               pts[k/7]+=1+ok;''')
sub('if(pts[0]<5||pts[1]<5)continue;', 'if(!permit||pts[0]<5||pts[1]<5)continue;')
sub('int rc=c.check(pair,flags,tag);','int rc=c.check(pair,flags,tag,permit);')
(p/'priority.cpp').write_text(code)
