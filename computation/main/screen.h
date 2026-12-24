#pragma once
#include "lowtable.h"
namespace small{
using dy::Sig;
Small tab;Index ix;vector<Sig> ss;
constexpr U outside=dual::one49&~(U(16383)|U(3)*dual::b0);
int idx5[128],sets5[21];I tags[7],subs[128];
void openall(int lo,int hi){
 tab.build(lo,hi);ix.open_();dy::read_();ss.resize(faces.board.size());
 #pragma omp parallel for schedule(dynamic,1024)
 for(I i=1;i<ss.size();i++)ss[i]=dy::sig(faces.board[i]);
 int n=0;
 for(int w=0;w<128;w++)if(pc(w)==5){
   idx5[w]=n;sets5[n]=w;
   for(int i=0;i<7;i++)if(w>>i&1)tags[i]|=1u<<n;
   for(int j=0;j<128;j++)if((w&j)==w)subs[j]|=1u<<n;
   n++;
 }
 assert(n==21);
 cout<<"opened "<<seconds()<<endl;
}
struct Info3{
 L cnt[25]{},work[8]{},book[21]{};
 void add(const Info3&o){
   for(int i=0;i<25;i++)cnt[i]+=o.cnt[i];
   for(int i=0;i<8;i++)work[i]+=o.work[i];
   for(int i=0;i<21;i++)book[i]+=o.book[i];
 }
 void show(int r){
   cout<<"radius "<<r<<" cnt";for(auto u:cnt)cout<<" "<<u;
   cout<<" work";for(auto u:work)cout<<" "<<u;
   cout<<" cost";for(auto u:book)cout<<" "<<u;cout<<" sec "<<seconds()<<endl;
 }
};
struct Hit3{
 I group,i,j;
 H sym;uint8_t slot,op,inv,dm;
 H pad=0;
 I pos;
};
static_assert(sizeof(Hit3)==24);
struct Spec{
 const Base &a,&b;
 const Cell &M;
 int ext[2][7],inside[2][7];
 int cut[2][7]{};
 I id[14]{},limit[14]{};
 Info3 &stats;
 Spec(const Base &A,const Base &B,const Cell&m,Info3&s):a(A),b(B),M(m),stats(s){}
 int mask[2]={127,127};
 int forbid[2][7]{};
 bool init(){
   for(int h=0;h<2;h++)for(int i=0;i<7;i++){
     inside[h][i]=a.layer[h][i]+b.layer[h][i]-M.n[h][i];
     ext[h][i]=a.n[h*7+i]+b.n[h*7+i]-M.v[h][i];
   }
   int caps[2][7]{};
   for(int i=0;i<7;i++)for(int j=0;j<7;j++){
     int t=a.strip[7*i+j],u=b.strip[7*i+j],q=M.q[i][j],v=lim2[t][u];
     caps[0][i]+=v;caps[1][j]+=v;
     int e=v-pc(t)-pc(u)+q;
     if(e+q+ext[0][i]+ext[1][j]<43-M.R){
        forbid[0][i]|=1<<j;forbid[1][j]|=1<<i;
     }
   }
   for(int h=0;h<2;h++)for(int i=0;i<7;i++)
       if(caps[h][i]<64)mask[h]&=~(1<<i);
   return refine();
 }
 bool refine(){
    int old[2];
    do{
       for(int h=0;h<2;h++){
         old[h]=mask[h];
         for(int m=old[h];m;m&=m-1){
            int i=__builtin_ctz(m);
            if(pc(mask[1-h]&~forbid[h][i])<5)mask[h]^=1<<i;
         }
         if(pc(mask[h])<5)return false;
       }
    }while(old[0]!=mask[0]||old[1]!=mask[1]);
    return true;
 }
 bool getids(){
   for(int h=0;h<2;h++)for(int m=mask[h];m;m&=m-1){
       int t=__builtin_ctz(m),u=7*h+t;
       I q=ix.get(faces.orbit(a.face[u],b.face[u]));
       if(q)id[u]=q,limit[u]=ix.vals[q].len;
       else if((mask[h]^=1<<t,pc(mask[h])<5))return false;
   }
   if(!refine())return false;
   for(int i=0;i<14;i++)if(!(mask[i/7]>>(i%7)&1))limit[i]=0;
   return true;
 }
 // Given an actual third projection C_k, test a necessary condition for all D positions.
 int usable(int u,const Shape &s,unsigned possible,Info3 &st)const{
    int h=u/7,k=u%7,w=1-h;
    int cnt[7],req=96-M.R-ext[h][k]-53;
    for(int i=0;i<7;i++){
      cnt[i]=inside[w][i]+pc(s.plane[i]&outside);
      if(cnt[i]>17)return 0;
    }
    for(int i=0;i<7;i++)if((possible>>i)&1){
       int q=h?M.q[i][k]:M.q[k][i];
       if(cnt[i]+cnt[nx(i)]<req-q)possible^=1<<i;
    }
    if(pc(possible)<5)return 0;
    st.work[2]++;
    for(int t=possible;t;t&=t-1){
       int j=__builtin_ctz(t);st.work[3]++;
       auto&sx=ss[a.sigid[h][k][j]];auto&sy=ss[b.sigid[h][k][j]];
       I zp=faces.get(s.plane[j]|s.plane[nx(j)]);assert(zp);
       if(!dy::contains(dy::fuse(sx,sy,ss[zp]))){
          possible^=1<<j;
          if(pc(possible)<5)return 0;
       }
    }
    return possible;
 }
 template<class Fn>
 void walk(Fn output){
   stats.cnt[0]++;
   if(!init())return;
   stats.cnt[1]++;
   if(!getids())return;
   stats.cnt[2]++;
   // Probe genuinely required slots adaptively. Blocked zeros are low, not asserted high.
   int order[14];for(int i=0;i<14;i++)order[i]=i;
   sort(order,order+14,[&](int x,int y){return make_pair(limit[x],x)<make_pair(limit[y],y);});
   bool live=false;
   int nb=0;
   for(int u:order){
      if(!limit[u])continue;
      int axis=u/7,c=u%7;
      if(!(mask[axis]>>(u%7)&1))continue;
      int opp=mask[1-axis]&~forbid[axis][c];
      auto&r=ix.vals[id[u]];int inv=faces.maps(a.face[u],b.face[u],r.key).front();
      stats.cnt[5+nb]++;nb++;
      int combined=0;
      for(I j=0;j<r.len;j++){
        I pos=ix.place[r.base+j];Shape p;p.unpack(tab.db,pos);
        stats.work[0]++;
        for(int op:faces.maps(faces.get(p.x),faces.get(p.y),r.key)){
           auto z=change(p,op,inv);stats.work[1]++;
           assert(z.x==faces.board[a.face[u]]&&z.y==faces.board[b.face[u]]);
           int dm=usable(u,z,opp,stats);
           if(!dm)continue;
           stats.work[4]++;combined|=dm;
           if(combined==opp)break;
        }
        if(combined==opp)break;
      }
      if(!combined)mask[axis]^=1<<c;
      else{
          forbid[axis][c]|=127^combined;
          for(int j=0;j<7;j++)if(!(combined>>j&1))forbid[1-axis][j]|=1<<c;
      }
      if(pc(mask[axis])<5||!refine())return;
      if(!limit[u])abort();
   }
   // Surviving pairs must still realize at least five rows tied to five common columns.
   for(int z=mask[0];z;z=(z-1)&mask[0])if(pc(z)==5){
       int q=mask[1];for(int t=z;t;t&=t-1)q&=~forbid[0][__builtin_ctz(t)];
       if(pc(q)>=5){live=true;break;}
   }
   if(live)output(mask[0],0,0,0,mask[1]);
   stats.cnt[3]+=live;
 }
};
}
