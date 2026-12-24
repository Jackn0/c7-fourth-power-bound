#pragma once
#include "k1index.h"
#include <immintrin.h>
namespace z0{
using namespace dual;
using H=uint16_t;
using S64=array<uint8_t,64>;
struct Info{
    H rank,op;
};
struct Record{
    I pos;H op,unused;
};
struct Group{
   U low;
   vector<H> sym;
   I expected,roots;
   vector<Record> stock;
};
struct Input{
    Atlas db;
    vector<Group> list;
    vector<H> death;
    I passlimit=USHRT_MAX;
    void fill(){
       seed();db.fill();ifstream f("k0peel0.csv");assert(f);string s;getline(f,s);
       vector<Info> moves(faces.board.size(),Info{USHRT_MAX,0});
       while(getline(f,s)){
          replace(s.begin(),s.end(),',',' ');istringstream in(s);
          I i,t,r,sym,n,roots;U m,sum;
          assert(in>>i>>t>>r>>m>>sym>>n>>roots>>sum);assert(i==list.size()&&int(r)==pc(m)&&L(n)*(n+1)/2*sym==sum);
          auto&g=list.emplace_back();g.low=m;g.expected=n;g.roots=roots;
          for(int k=0;k<392;k++){
             U v=act(m,k);I j=faces.get(v);assert(j);
             if(v==m)g.sym.push_back(k);
             if(moves[j].rank==USHRT_MAX){
                int x=0;while(x<392&&act(v,x)!=m)x++;assert(x<392);
                moves[j]={H(i),H(x)};
             }
             assert(moves[j].rank==i);
          }
          assert(g.sym.size()==sym);g.stock.reserve(n);
       }
       assert(list.size()==3890);I tot=0;
       vector<I> distinct(list.size());death.resize(db.a.size());
       for(I z=0;z<db.a.size();z++){
          TrioGrid p(db.a[z]);Info e[21];H j=USHRT_MAX;
          for(int a=0;a<3;a++)for(int b=0;b<7;b++){
             I k=faces.get(p.m[a][b]|p.m[a][nx(b)]);assert(k);Info h=moves[k];
             e[7*a+b]=h;j=min(j,h.rank);
          }
          assert(j<list.size());death[z]=j;distinct[j]++;
          for(int s=0;s<21;s++)if(e[s].rank==j){
             list[j].stock.push_back({21*z+I(s),e[s].op,0});tot++;
          }
       }
       L sum=0;
       for(I j=0;j<list.size();j++){
          auto&l=list[j];L n=l.stock.size();assert(l.roots==distinct[j]&&n==l.expected);
          sum+=n*(n+1)/2*l.sym.size();
       }
       cout<<"schedule groups "<<list.size()<<" vertices "<<tot<<" charts "<<db.a.size()<<" pairs "<<sum<<" sec "<<seconds()<<endl;
       assert(sum==21811445526LL);
    }
    Grid restore(Record p,int sign)const{
       Grid g=get_grid(db.a[p.pos/21],p.pos%21,p.op);
       if(sign>=0)for(auto&v:g)v=act(v,sign);
       return g;
    }
};
struct Raw{
   Grid g;
   array<I,14> face;
   S64 strip{};
   int n[14];
   void form(const Grid&v){
      g=v;Co x;x.form(v);
      for(int i=0;i<14;i++){
         U w=x.mask[i/7][i%7];face[i]=faces.get(w);n[i]=pc(w);assert(face[i]);
      }
      for(int i=0;i<7;i++)for(int j=0;j<7;j++)strip[7*i+j]=x.strip[i][j];
   }
   void calc(S64&z)const{
      for(int i=0;i<14;i++)z[i]=n[i];
      for(int i=0;i<7;i++)for(int j=0;j<7;j++)z[14+7*i+j]=n[i]+n[7+j]-pc(strip[7*i+j]);
      z[63]=0;
   }
};
struct Limits{
   int t[14]{},q[49]{},r;
   S64 low{};
   int order[49];
   Limits(U k){
      r=pc(k);
      for(U z=k;z;){
         int u=pop(z),i=u/7,j=u%7;
         for(int p:{i,md(i-1)}){
            t[p]++;for(int l:{j,md(j-1)})q[p*7+l]++;
         }
         for(int p:{j,md(j-1)})t[7+p]++;
      }
      for(int i=0;i<14;i++)low[i]=(189-2*t[i]+4)/5-16-r+t[i];
      for(int i=0;i<7;i++)for(int j=0;j<7;j++){
          int p=7*i+j;low[14+p]=33-r+t[i]+t[7+j]-2*q[p];order[p]=p;
      }
      sort(order,order+49,[&](int x,int y){return low[14+x]>low[14+y];});
   }
   bool exact(const Raw&x,const Raw&y,const S64&a,const S64&b)const{
      int rows[14]{};
      for(int p:order){
         int c=lim2[x.strip[p]][y.strip[p]];
         if(a[14+p]+b[14+p]+c<low[14+p]+10)return false;
         rows[p/7]+=c;rows[7+p%7]+=c;
      }
      for(int u:rows)if(u<64)return false;
      return true;
   }
};
struct Bank{
   vector<Raw> left,right;
   vector<S64> side,mirror;
   void fill(const Input&inp,const Group&g,int s){
       left.resize(g.stock.size());side.resize(g.stock.size());
       right.resize(g.stock.size());mirror.resize(g.stock.size());
       for(I i=0;i<g.stock.size();i++){
          Grid v=inp.restore(g.stock[i],-1);assert((v[0]|v[1])==g.low);
          left[i].form(v);left[i].calc(side[i]);
          for(auto&w:v)w=act(w,s);
          assert((v[0]|v[1])==g.low);
          right[i].form(v);right[i].calc(mirror[i]);
       }
   }
   template<class F>void check(const Limits&lim,L*stat,F fn){
       I n=left.size();stat[0]+=L(n)*(n+1)/2;
       auto vm=_mm512_loadu_si512(lim.low.data());
       for(I i=0;i<n;i++){
          auto m=_mm512_subs_epu8(vm,_mm512_loadu_si512(side[i].data()));
          for(I j=i;j<n;j++){
             if(_mm512_cmplt_epu8_mask(_mm512_loadu_si512(mirror[j].data()),m))continue;
             stat[1]++;
             if(!lim.exact(left[i],right[j],side[i],mirror[j]))continue;
             stat[2]++;fn(i,j);
          }
       }
   }
};
}
