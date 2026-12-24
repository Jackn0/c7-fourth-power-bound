#pragma once
#include "init.h"
namespace layer {
Index ix;
struct Q{
   I x,y,id,len;
};
struct Row{
   Grid b;Co co;
   Q q[2][7];
   int strip[2][7];
   int active[2]{};
   int populate(const First&a,const Grid&g){
      b=g;co.form(g);assert((b[0]|b[1])==a.key);
      for(int d=0;d<2;d++){
        for(int j=0;j<7;j++){
          U m0=a.x.mask[d][j],m1=co.mask[d][j];
          I x=faces.get(m0),y=faces.get(m1);assert(x&&y);
          int w=pc(m0)+pc(m1)-a.t[d][j];
          strip[d][j]=w;
          I id=ix.get(faces.orbit(x,y));I n=ix.vals[id].len;
          q[d][j]={x,y,id,n};
          if(n)active[d]|=1<<j;
        }
        if(pc(active[d])<5)return 1;
      }
      return 0;
   }
};
struct Stat{
   L n=0,keys=0,ok=0,both[7]{},least[7]{},qcost=0,dist[32]{},pairs=0,allpairs=0,pass[8]{},allq=0;
   void record(Row&t){
      L sorted[2][7]{};
      for(int d=0;d<2;d++){
         pass[pc(t.active[d])]++;
         for(int j=0;j<7;j++){
            I len=t.q[d][j].len;
            sorted[d][j]=len;
            if(len){qcost+=len;dist[32-__builtin_clz(len)]++;allq++;}
            allpairs+=L(len)*t.q[d][nx(j)].len;
         }
         sort(sorted[d],sorted[d]+7);
      }
      for(int j=0;j<7;j++)both[j]+=sorted[0][j]+sorted[1][j],least[j]+=min(sorted[0][j],sorted[1][j]);
      L sums[2]{};for(int i=0;i<3;i++)for(int d=0;d<2;d++)sums[d]+=sorted[d][i];
      pairs+=min(sums[0],sums[1]);
   }
   void add(const Stat&t){
      n+=t.n;keys+=t.keys;ok+=t.ok;qcost+=t.qcost;pairs+=t.pairs;allpairs+=t.allpairs;allq+=t.allq;
      for(int j=0;j<7;j++)both[j]+=t.both[j],least[j]+=t.least[j];
      for(int j=0;j<8;j++)pass[j]+=t.pass[j];
      for(int j=0;j<32;j++)dist[j]+=t.dist[j];
   }
   void show(int i){
      cout<<"stage "<<i<<" n "<<n<<" keys "<<keys<<" ok "<<ok<<" min3 "<<pairs<<" all "<<qcost<<" adjacent "<<allpairs<<" queries "<<allq<<endl;
      cout<<"high ";for(L z:pass)cout<<z<<" ";cout<<endl;
      cout<<"both ";for(L z:both)cout<<z<<" ";cout<<endl;
      cout<<"min ";for(L z:least)cout<<z<<" ";cout<<endl;
      cout<<"log2+1 ";for(L z:dist)cout<<z<<" ";cout<<endl;
   }
};
template<class F>void visit(I t,int stride,int offset,F f){
    auto&k=tasks[t];auto&v=stock[k.entry.type];
    for(I i=offset;i<v.size();i+=stride){
        I pos=v[i];
        TrioGrid g(atlas.a[pos/21]);auto&m=g.m[pos/7%3];int j0=pos%7;
        auto h=mapper[faces.get(m[j0]|m[nx(j0)])];assert(h.type==k.entry.type);
        for(int op:k.ops[h.op]){
           Grid b;for(int d=0;d<7;d++)b[d]=act(m[md(j0+d)],op);
           f(b,pos,op);
        }
    }
}
}
