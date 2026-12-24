#pragma once
#include "termsolve.h"
namespace term {
struct Monitor {
  U sampled=0,passes=0,positives=0,roles=0,trials=0,built=0,postings=0,live=0;
  void add(const Monitor&t){
     sampled+=t.sampled;passes+=t.passes;positives+=t.positives;roles+=t.roles;trials+=t.trials;
     built+=t.built;postings+=t.postings;live+=t.live;
  }
  void show()const{
     cout<<" checked "<<sampled<<" initial "<<passes<<" yes "<<positives<<" slots "<<roles<<" trials "<<trials<<" rebuild "<<built<<" requests "<<postings<<" available "<<live;
  }
};
struct Verify:PairCheck {
    Monitor m;
    Verify(DB&s):PairCheck(s){}
    bool check(Unit u,int threshold){
       h=u.h;auto&g=st.db.list[h];
       Grid p=st.db.restore(g.stock[u.i],-1),v=st.db.restore(g.stock[u.j],u.op);
       assert((p[0]|p[1])==g.low&&(v[0]|v[1])==g.low);
       Lite aa,bb;aa.form(p,st.db,h,2);bb.form(v,st.db,h,2);
       z[0]=bb.z;z[1]=aa.z;low[0]=low[1]=0;
       Query large[14]{};pair<I,int> order[14];int n=0;
       m.sampled++;
       for(int k=0;k<14;k++){
          Query v0{};
          if(!((aa.early|bb.early)>>k&1))v0=st.get(aa.face[k],bb.face[k],h);
          if(v0.count){
             q[k]=v0;
             auto&s=st.span[v0.id];order[n++]={s.end-s.base,k};
             large[k]=st.get(aa.face[k],bb.face[k],threshold);assert(large[k].count>=q[k].count);
          }else{
             low[k/7]|=1<<(k%7);if(pc(low[k/7])>2)return false;
          }
       }
       m.passes++;sort(order,order+n);
       for(int k=0;k<n;k++){
          int t=order[k].second,ax=t/7,oy=1-ax;bool good=false;
          m.roles++;
          auto&target=q[t];
          for(I x=0;x<target.count;x++){
             Rec r(st.all[st.span[target.id].base+x],target.inv);m.trials++;
             if(m.trials%30211==1){
               auto shape=recover<true>(r);m.built++;
               assert(shape.x==faces.board[aa.face[t]]&&shape.y==faces.board[bb.face[t]]);
             }
             if(pc(st.prelow(r,0,h)|z[0])>2||pc(st.prelow(r,1,h)|z[1])>2)continue;
             int miss=low[oy];
             for(I j=0;j<7&&pc(miss)<=2;j++)if(!(miss>>j&1)){
                I c=st.board(r,j);
                bool ok=false;
                if(st.db.moves[c].rank>=h){
                  m.postings++;
                  st.pull(large[j+7*oy],t%7,c,[&](const Rec&s){
                     m.live++;
                     if(m.live%17483==1&&st.db.death[s.pos/147]>=h){
                       auto y=recover<true>(s);m.built++;
                       assert(y.x==faces.board[aa.face[j+7*oy]]&&y.y==faces.board[bb.face[j+7*oy]]);
                       assert((y.plane[t%7]|y.plane[nx(t%7)])==faces.board[c]);
                     }
                     return ok=true;
                  });
                }
                if(!ok)miss|=1<<j;
             }
             if(pc(miss)<=2){good=true;break;}
          }
          if(!good){low[ax]|=1<<(t%7);if(pc(low[ax])>2)return false;}
       }
       m.positives++;return true;
    }
};
inline Monitor testgpu(DB&st,int h,const vector<Unit>&yes,int stride,I threshold){
    auto&group=st.db.list[h];I n=group.stock.size();
    vector<Unit> probe;
    int64_t total=0;
    for(I op:group.sym){
       U begin=0;
       for(I i=0;i<n;i++){
          U rem=(begin+I(h)+op*99)%stride;
          I first=i+(stride-rem)%stride;
          for(I j=first;j<n;j+=stride)probe.push_back({I(h),i,j,op});
          begin+=n-i;
       }
       total+=begin;
    }
    assert(total==int64_t(n)*(n+1)*int64_t(group.sym.size())/2);
    for(I i=0;i<yes.size();i+=max<I>(1,yes.size()/64))probe.push_back(yes[i]);
    vector<Unit> sorted=yes;sort(sorted.begin(),sorted.end());
    Monitor cnt;
    #pragma omp parallel
    {
      Verify v(st);
      #pragma omp for schedule(dynamic,128)
      for(I i=0;i<probe.size();i++){
         bool x=v.check(probe[i],threshold),y=binary_search(sorted.begin(),sorted.end(),probe[i]);
         if(x!=y){
            #pragma omp critical
            cerr<<"ERROR h "<<h<<" i "<<probe[i].i<<" j "<<probe[i].j<<" op "<<probe[i].op<<" cpu "<<x<<" gpu "<<y<<endl;
            abort();
         }
      }
      #pragma omp critical
      cnt.add(v.m);
    }
    assert(cnt.sampled==probe.size());
    return cnt;
}
}
