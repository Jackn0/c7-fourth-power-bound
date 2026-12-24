"""Make the 32+33 audit from the plain two-axis audit. Keep both sources."""
from pathlib import Path
p=Path(__file__).resolve().parent
t=(p/'twin.cpp').read_text()
q=(p/'chain6.cpp').read_text()
code=t[t.index('#include'):t.index('#define main')]+q[:q.index('int main(')]+t[t.index('struct TwoSrc'):]
def replace(a,b):
 global code
 assert code.count(a)==1,a
 code=code.replace(a,b)
replace('struct Chart {','''// A 32 candidate contributes one above 31. A 33 contributes two.
vector<int> bigcount;
struct Chart {
 I split=0;
 int weight(I k)const{return 1+(k>=split);}''')
replace('data.reserve(price[p]);','entry.split=price[p]-bigcount[wanted[p]];data.reserve(price[p]);')
replace('for(I j=0;j<r.len;j++){','for(I j=0;j<r.len;j++){')
replace('validate(z);','''if(id<7266200*147)validate(z);
            else {int c=0;for(U m:z.plane)c+=pc(m);assert(c==33);}''')
replace('data.push_back(hit);','assert((data.size()>=entry.split)==(id>=7266200*147));data.push_back(hit);')
replace('bool all=false;','''bool all=false;
 bool hasbig()const{return e&&(all?e->x.size()>e->split:(!remain.empty()&&remain.back()>=e->split));}''')
replace('for(int d=0;d<7;d++)seen[d].assign(e->value[d].size(),1);','''for(int d=0;d<7;d++)seen[d].assign(e->value[d].size(),1);
    for(I t=e->split;t<e->x.size();t++)for(int d=0;d<7;d++)seen[d][e->x[t][d]]=2;''')
replace('tag++;assert(tag);','tag+=4;assert(tag);')
replace('flags[back[v[k]]]=tag;','flags[back[v[k]]]=tag+live[k];')
replace('u[k]=(flags[back[b[k]]]==tag);','u[k]=(flags[back[b[k]]]>=tag?flags[back[b[k]]]-tag:0);')
replace('seen[d][y[t][d]]=1;', 'seen[d][y[t][d]]=e->weight(t);')
replace('int mask(int h)const','''int score(int h)const{int v=0;for(int j=0;j<7;j++)v+=(p[h][j].size()!=0)+p[h][j].hasbig();return v;}
 int mask(int h)const''')
replace('assert(pc(mask(0))>=5&&pc(mask(1))>=5);','assert(score(0)>=5&&score(1)>=5);')
replace('if(pc(mask(h))<5)return rounds;', 'if(score(h)<5)return rounds;')
replace('int main(int argc,char**argv){','''// The union of two prescribed strips has at most 20 points. A 33
// answer can always lose one point elsewhere and give a 32 answer to
// the same key. Check that every requested 33 key exists in the 32 table.
void merge33(){
 Atlas tall;tall.a=seeds;
 map<I,vector<I>> additional;
 auto fn=[&](K k,I pos,I x,I y){
   I id=ix.get(k);assert(id&&x<=highest&&y<=highest&&sizes[0].contains(id));
   additional[id].push_back(7266200*147+pos);
 };
 tall.scan(fn,1);
 tab.db.a.insert(tab.db.a.end(),seeds.begin(),seeds.end());
 bigcount.resize(ix.vals.size());U total=0,more=0;
 U add=0;for(auto&[id,v]:additional)add+=v.size()+ix.vals[id].len;
 ix.place.reserve(ix.place.size()+add);
 for(auto&[id,v]:additional){
   auto&r=ix.vals[id];auto b=ix.place.size();
   for(I i=0;i<r.len;i++)ix.place.push_back(ix.place[r.base+i]);
   ix.place.insert(ix.place.end(),v.begin(),v.end());
   assert(sizes[0].at(id)%r.len==0);
   int unit=sizes[0].at(id)/r.len;
   bigcount[id]=unit*v.size();sizes[0][id]+=bigcount[id];
   total+=v.size();more+=bigcount[id];r.len+=v.size();r.base=b;
   assert(ix.place.size()<UINT_MAX);
 }
 assert(total==1016*147);
 cout<<"extra keys "<<additional.size()<<" raw "<<total<<" oriented "<<more<<" moved "<<add<<endl;
}
int main(int argc,char**argv){''')
replace(' fillcache();',' merge33();fillcache();')
replace('I mask[2]{};', 'I mask[2]{},pts[2]{};')
replace('mask[k/7]|=1u<<(k%7);','mask[k/7]|=1u<<(k%7);pts[k/7]+=1+(bigcount[id]>0);')
replace('if(pc(mask[0])<5||pc(mask[1])<5)continue;','if(pts[0]<5||pts[1]<5)continue;')
replace('int rc=c.check(pair,flags,tag);','''if(tag>4000000000u){fill(flags.begin(),flags.end(),0);tag=0;}
             int rc=c.check(pair,flags,tag);''')
replace('uint8_t(c.mask(0)),0,0,uint8_t(c.mask(1))','uint8_t(c.mask(0)),uint8_t(c.score(0)),uint8_t(c.score(1)),uint8_t(c.mask(1))')
(p/'blend.cpp').write_text(code)
