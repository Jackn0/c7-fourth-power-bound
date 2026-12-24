#include "final.h"
#define GAUGE_INCLUDE
#include "gauge6.cpp"
// The cache ignores all low-slot hints. Each actual AB board retains its
// full label, including the two strips. No Bloom filter in this step.
using Code7=array<uint16_t,7>;
// A 32 candidate contributes one above 31. A 33 contributes two.
vector<int> bigcount;
struct Chart {
 I split=0;
 int weight(I k)const{return 1+(k>=split);}
 vector<Code7> x;
 array<vector<I>,7> value;
};
vector<Chart> table6;
vector<I> address,into[8];
vector<I> wanted;
vector<int> price;
vector<int> at;
int slot(I inv,int j){return (inv/8%7+(inv>=56?6-j:j))%7;}
void fillcache(){
 table6.resize(sizes[0].size()+1);
 address.resize(ix.vals.size());
 for(auto [k,v]:sizes[0]){wanted.push_back(k);price.push_back(v);address[k]=wanted.size();}
 for(int s=0;s<8;s++){
   into[s].resize(faces.board.size());
   for(I i=1;i<faces.board.size();i++){I a=faces.get(dy::refl(faces.board[i],s));assert(a);into[s][i]=a;}
 }
 int peak=0;
 U verified=0,packed=0;
 #pragma omp parallel reduction(+:verified,packed) reduction(max:peak)
 {
   vector<uint16_t> lookup(faces.board.size(),65535);
   #pragma omp for schedule(dynamic,1)
   for(I p=0;p<wanted.size();p++){
     auto &entry=table6[p+1];auto &r=ix.vals[wanted[p]];vector<T> data;
     entry.split=price[p]-bigcount[wanted[p]];data.reserve(price[p]);entry.x.resize(price[p]);
     for(I j=0;j<r.len;j++){
       auto id=ix.place[r.base+j];Shape m;m.unpack(tab.db,id);
       for(int op:faces.maps(faces.get(m.x),faces.get(m.y),r.key)){
          Shape s=change(m,op,0);
          assert(s.x==faces.board[r.key>>21]&&s.y==faces.board[r.key&((1<<21)-1)]);
          T hit{};
          for(int d=0;d<7;d++){
            I y=faces.get(s.plane[d]|s.plane[nx(d)]);assert(y);hit[d]=y;
          }
          if(j==0||j%1000==29){
            int inv=(id+op)%112;auto z=change(m,op,inv);if(id<7266200*147)validate(z);
            else {int c=0;for(U m:z.plane)c+=pc(m);assert(c==33);}
            for(int d=0;d<7;d++){
               assert((z.plane[d]|z.plane[nx(d)])==faces.board[into[inv&7][hit[slot(inv,d)]]]);
            }
            verified++;
          }
          assert((data.size()>=entry.split)==(id>=7266200*147));data.push_back(hit);
       }
     }
     assert(int(data.size())==price[p]);
     for(int d=0;d<7;d++){
       auto &v=entry.value[d];
       for(I k=0;k<data.size();k++){
         I y=data[k][d];
         if(lookup[y]==65535){
           assert(v.size()<65535);
           lookup[y]=v.size();v.push_back(y);
         }
         entry.x[k][d]=lookup[y];
       }
       for(I y:v)lookup[y]=65535;
       peak=max(peak,int(v.size()));packed+=v.size();
     }
   }
 }
 cout<<"cache keys "<<wanted.size()<<" packed "<<packed<<" peak "<<peak<<" probes "<<verified<<" cpu "<<seconds()<<endl;
}
using Bits=vector<unsigned char>;
struct Side {
 const Chart*e=nullptr;
 I op=0;
 array<Bits,7> seen,allow;
 vector<I> remain;
 bool all=false;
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
 }
 bool hasbig()const{return e&&(all?!tall.empty():(!remain.empty()&&remain.back()>=e->split));}
 I size() const{return !e?0:(all?e->split+tall.size():remain.size());}
 void form(Pair key){
    if(!key[0])return;
    auto k=address[key[0]];assert(k);
    e=&table6[k];op=key[1];all=true;
    for(int d=0;d<7;d++)seen[d].assign(e->value[d].size(),1);
    assert(e->split>0);
 }
 void mark(int j,const Side&other,int i,vector<I>&flags,I &tag){
    int d=slot(op,j);
    auto &b=e->value[d];auto &u=allow[d];
    u.resize(b.size());
    tag+=4;assert(tag);
    if(other.size()){
       int w=slot(other.op,i);
       auto &v=other.e->value[w];auto &live=other.seen[w];
       auto &back=into[other.op&7];
       for(int k=0;k<int(v.size());k++)if(live[k])flags[back[v[k]]]=tag+live[k];
    }
    auto &back=into[op&7];
    for(int k=0;k<int(b.size());k++)u[k]=(flags[back[b[k]]]>=tag?flags[back[b[k]]]-tag:0);
 }
 bool filter(U&tries){
    if(!size())return false;
    I n=size(),out=0;
    tries+=n;
    if(all)remain.reserve(min(4096u,n));
    auto &y=e->x;
    const unsigned char *v[7];for(int d=0;d<7;d++)v[d]=allow[d].data();
    for(I a=0;a<n;a++){
       I t=all?(a<e->split?a:tall[a-e->split]):remain[a];auto &m=y[t];int c=0;
       for(int d=0;d<7;d++)c+=v[d][m[d]];
       if(c<5)continue;
       if(all)remain.push_back(t);else remain[out]=t;
       out++;
    }
    all=false;remain.resize(out);
    if(out==n)return false;
    for(int d=0;d<7;d++)fill(seen[d].begin(),seen[d].end(),0);
    for(I t:remain)for(int d=0;d<7;d++)seen[d][y[t][d]]=e->weight(t);
    return true;
 }
};
struct Check {
 Side p[2][7];U tries=0;
 int score(int h)const{int v=0;for(int j=0;j<7;j++)v+=(p[h][j].size()!=0)+p[h][j].hasbig();return v;}
 int mask(int h)const{int v=0;for(int j=0;j<7;j++)if(p[h][j].size())v|=1<<j;return v;}
 bool entitled(){
    for(auto& col:p)for(auto& row:col)if(row.hasbig())return true;
    return false;
 }
 int check(const Due&q,vector<I>&flags,I&tag,int permit){
    
    vector<pair<I,int>> order;
    for(int h=0;h<2;h++)for(int i=0;i<7;i++){
       Side&v=p[h][i];v.form(q.what[h][i]);
       v.resetBig((permit>>(7*h+i))&1);if(v.size())order.push_back({v.size(),7*h+i});
    }
    sort(order.begin(),order.end());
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
    }
    assert(score(0)>=5&&score(1)>=5);
    for(int rounds=1;;rounds++){
       bool changed=false;
       for(auto [orig,u]:order){
          int h=u/7,i=u%7;Side&t=p[h][i];
          if(!t.size())continue;
          for(int j=0;j<7;j++)t.mark(j,p[h^1][j],i,flags,tag);
          changed|=t.filter(tries);
          if(score(h)<5||!entitled())return rounds;
       }
       if(!changed)return -rounds;
    }
 }
};
struct TwoSrc {I src;H u;};
vector<vector<TwoSrc>> list33;
vector<vector<H>> fix33;
U expense(I d){return list33.at(d).size()*fix33.at(d).size();}
bool after(I b,I d){
   I x=mapper.at(b).type;
   return make_pair(expense(x),x)>=make_pair(expense(d),d);
}
void compose(){
 seed();tab.db.fill();ix.open_();
 list33.resize(normals.size());fix33.resize(normals.size());U total[11]{},nt=0;
 for(I a=0;a<seeds.size();a++){
    TrioGrid g(seeds[a]);int u=0;
    for(int x=0;x<3;x++)for(int i=0;i<7;i++,u++){
      U b=g.m[x][i]|g.m[x][nx(i)];I d=indices[a][u];
      int op=0;while(op<392&&act(b,op)!=normals[d])op++;assert(op<392);
      list33[d].push_back({21*a+I(u),H(op)});
    }
 }
 for(I d=0;d<normals.size();d++){
   for(int s=0;s<392;s++)if(act(normals[d],s)==normals[d])fix33[d].push_back(s);
   auto n=list33[d].size();assert(n&&fix33[d].size());
   auto u=n*(n+1)/2*fix33[d].size();total[pc(normals[d])]+=u;nt+=n;
 }
 assert(nt==21336);
 for(int i=0;i<=10;i++)if(total[i])cout<<"pairs "<<i<<" "<<total[i]<<endl;
 U n=0,peak=0;I keys=0;
 for(I i=1;i<ix.vals.size();i++){
   auto&v=ix.vals[i];I a=v.key>>21,b=v.key&((1<<21)-1);
   if(a>highest||b>highest)continue;
   U t=v.len*faces.maps(a,b,v.key).size();
   assert(t>0);sizes[0][i]=t;n+=t;peak=max(peak,t);keys++;
 }
 cout<<"keys "<<keys<<" count "<<n<<" peak "<<peak<<" sec "<<seconds()<<endl;
}
Raw projection(int d,int i,int op){
 auto s=list33[d].at(i);
 Grid g=get_grid(seeds[s.src/21],s.src%21,s.u);
 if(op>=0)for(auto&v:g)v=act(v,op);
 assert((g[0]|g[1])==normals[d]);
 Raw a;a.form(g);return a;
}
// The union of two prescribed strips has at most 20 points. A 33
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
int main(int argc,char**argv){
 assert(argc==5);I jump=atoi(argv[1]);compose();if(!jump)return 0;
 merge33();fillcache();
 string pref=argv[2];
 int lo=atoi(argv[3]),hi=atoi(argv[4]);
 assert(0<=lo&&lo<hi&&hi<=int(normals.size()));
 for(I d=lo;d<I(hi);d++){
    int n=list33[d].size();U seen=0,hits=0,hard=0,visits=0,sz=0;
    vector<Raw>a(n),b(n);for(int i=0;i<n;i++)a[i]=projection(d,i,-1);
    for(int op:fix33[d]){
       for(int i=0;i<n;i++)b[i]=projection(d,i,op);
       #pragma omp parallel reduction(+:seen,hits,hard,visits,sz)
       {
         vector<I> flags(faces.board.size());I tag=0;
         ofstream out(pref+to_string(omp_get_thread_num())+".db",ios::binary|ios::app);
         assert(out);
         #pragma omp for schedule(dynamic,4)
         for(I i=0;i<I(n);i++){
           for(I j=i+hash64((U(d)<<40)^(U(op)<<24)^i)%jump;j<I(n);j+=jump){
             seen++;Due pair;int permit=0;I mask[2]{},pts[2]{};
             for(int k=0;k<14;k++){
               I x=a[i].face[k],y=b[j].face[k];assert(x<=highest&&y<=highest);
               I id=ix.get(faces.orbit(x,y));if(!id)continue;
               bool ok=bigcount[id]&&after(x,d)&&after(y,d);
               if(ok)permit|=1<<k;
               pts[k/7]+=1+ok;
               const auto& v=ix.vals[id];auto mv=faces.maps(x,y,v.key);
               assert(!mv.empty());
               pair.what[k/7][k%7]={id,I(mv[0])};
               sz+=v.len*mv.size();
             }
             if(!permit||pts[0]<5||pts[1]<5)continue;
             hits++;Check c;if(tag>4000000000u){fill(flags.begin(),flags.end(),0);tag=0;}
             int rc=c.check(pair,flags,tag,permit);visits+=c.tries;
             if(rc<0){
               hard++;Hit3 hit{d,i,j,H(op),uint8_t(c.mask(0)),uint8_t(c.score(0)),uint8_t(c.score(1)),uint8_t(c.mask(1)),0,0};
               out.write((char*)&hit,sizeof(hit));
             }
           }
         }
         out.close();assert(out);
       }
    }
    if(jump==1)assert(seen==U(n)*(n+1)/2*fix33[d].size());
    cout<<"twin "<<d<<" board "<<normals[d]<<" n "<<n<<" s "<<fix33[d].size()<<" seen "<<seen<<" with "<<hits<<" left "<<hard<<" raw "<<sz<<" visits "<<visits<<" sec "<<seconds()<<endl;
 }
 return 0;
}
