#define GAUGE_INCLUDE
#include "gauge6.cpp"
// The cache ignores all low-slot hints. Each actual AB board retains its
// full label, including the two strips. No Bloom filter in this step.
using Code7=array<uint16_t,7>;
struct Chart {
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
     data.reserve(price[p]);entry.x.resize(price[p]);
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
            int inv=(id+op)%112;auto z=change(m,op,inv);validate(z);
            for(int d=0;d<7;d++){
               assert((z.plane[d]|z.plane[nx(d)])==faces.board[into[inv&7][hit[slot(inv,d)]]]);
            }
            verified++;
          }
          data.push_back(hit);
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
 I size() const{return !e?0:(all?e->x.size():remain.size());}
 void form(Pair key){
    if(!key[0])return;
    auto k=address[key[0]];assert(k);
    e=&table6[k];op=key[1];all=true;
    for(int d=0;d<7;d++)seen[d].assign(e->value[d].size(),1);
 }
 void mark(int j,const Side&other,int i,vector<I>&flags,I &tag){
    int d=slot(op,j);
    auto &b=e->value[d];auto &u=allow[d];
    u.resize(b.size());
    tag++;assert(tag);
    if(other.size()){
       int w=slot(other.op,i);
       auto &v=other.e->value[w];auto &live=other.seen[w];
       auto &back=into[other.op&7];
       for(int k=0;k<int(v.size());k++)if(live[k])flags[back[v[k]]]=tag;
    }
    auto &back=into[op&7];
    for(int k=0;k<int(b.size());k++)u[k]=(flags[back[b[k]]]==tag);
 }
 bool filter(U&tries){
    if(!size())return false;
    I n=size(),out=0;
    tries+=n;
    if(all)remain.reserve(min(4096u,n));
    auto &y=e->x;
    const unsigned char *v[7];for(int d=0;d<7;d++)v[d]=allow[d].data();
    for(I a=0;a<n;a++){
       I t=all?a:remain[a];auto &m=y[t];int c=0;
       for(int d=0;d<7;d++)c+=v[d][m[d]];
       if(c<5)continue;
       if(all)remain.push_back(t);else remain[out]=t;
       out++;
    }
    all=false;remain.resize(out);
    if(out==n)return false;
    for(int d=0;d<7;d++)fill(seen[d].begin(),seen[d].end(),0);
    for(I t:remain)for(int d=0;d<7;d++)seen[d][y[t][d]]=1;
    return true;
 }
};
struct Check {
 Side p[2][7];U tries=0;
 int mask(int h)const{int v=0;for(int j=0;j<7;j++)if(p[h][j].size())v|=1<<j;return v;}
 int check(const Due&q,vector<I>&flags,I&tag){
    vector<pair<I,int>> order;
    for(int h=0;h<2;h++)for(int i=0;i<7;i++){
       Side&v=p[h][i];v.form(q.what[h][i]);
       if(v.size())order.push_back({v.size(),7*h+i});
    }
    sort(order.begin(),order.end());
    assert(pc(mask(0))>=5&&pc(mask(1))>=5);
    for(int rounds=1;;rounds++){
       bool changed=false;
       for(auto [orig,u]:order){
          int h=u/7,i=u%7;Side&t=p[h][i];
          if(!t.size())continue;
          for(int j=0;j<7;j++)t.mark(j,p[h^1][j],i,flags,tag);
          changed|=t.filter(tries);
          if(pc(mask(h))<5)return rounds;
       }
       if(!changed)return -rounds;
    }
 }
};
int main(int argc,char**argv){
 read6(argc,argv);fillcache();U count=0,hard=0,work=0;
 #pragma omp parallel reduction(+:count,hard,work)
 {
   vector<I> flags(faces.board.size());I tag=0;
   #pragma omp for schedule(dynamic,2)
   for(I h=0;h<demands.size();h++){
      auto&q=demands[h];Check solver;
      int k=solver.check(q,flags,tag);work+=solver.tries;count++;hard+=k<0;
      auto&r=q.rec;
      #pragma omp critical
      cout<<"pair "<<r.group<<" "<<r.i<<" "<<r.j<<" "<<r.sym<<" pass "<<k<<" live "<<solver.mask(0)<<" "<<solver.mask(1)<<" visits "<<solver.tries<<endl;
   }
 }
 cout<<"end count "<<count<<" left "<<hard<<" visits "<<work<<" sec "<<seconds()<<endl;
}
