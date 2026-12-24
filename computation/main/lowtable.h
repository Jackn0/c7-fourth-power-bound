#pragma once
#include "k0tri.h"
#include <omp.h>
namespace small{
using namespace z0;
struct Small {
 Atlas db;
 vector<Group> groups;
 vector<Info> tr;
 void build(int lo,int hi){
  seed();db.fill();tr.resize(faces.board.size(),{USHRT_MAX,0});
  for(I i=1;i<tr.size();i++)if(tr[i].rank==USHRT_MAX){
    U b=faces.board[i];int r=pc(b);
    if(r<lo||r>hi)continue;
    U low=b;for(int s=0;s<392;s++)low=min(low,act(b,s));
    H h=groups.size();auto&g=groups.emplace_back();g.low=low;
    for(int s=0;s<392;s++){
      U x=act(low,s);if(x==low)g.sym.push_back(s);
      auto id=faces.get(x);assert(id);
      if(tr[id].rank==USHRT_MAX){
        H op=0;while(op<392&&act(x,op)!=low)op++;
        assert(op<392);tr[id]={h,op};
      }
      assert(tr[id].rank==h);
    }
    assert(!g.sym.empty()&&392%g.sym.size()==0);
  }
  for(I n=0;n<db.a.size();n++){
    TrioGrid a(db.a[n]);
    for(int axis=0;axis<3;axis++)for(int j=0;j<7;j++){
     U m=a.m[axis][j]|a.m[axis][nx(j)];
     if(pc(m)<lo||pc(m)>hi)continue;
     auto v=tr[faces.get(m)];assert(v.rank<groups.size());
     groups[v.rank].stock.push_back({21*n+I(7*axis+j),v.op,0});
    }
  }
  L ns[11]{},ng[11]{},pairs[11]{},peak[11]{},nn=0;
  for(auto&g:groups){
    int r=pc(g.low);L n=g.stock.size();
    ns[r]+=n;ng[r]++;pairs[r]+=n*(n+1)/2*g.sym.size();peak[r]=max(peak[r],n);nn+=n;
  }
  for(int r=lo;r<=hi;r++)cout<<"gauge r "<<r<<" orbits "<<ng[r]<<" records "<<ns[r]<<" pairs "<<pairs[r]<<" maximum "<<peak[r]<<endl;
  cout<<"done gauge "<<nn<<" total "<<groups.size()<<" sec "<<seconds()<<endl;
 }
 Grid get(const Record& p,int s)const{
    Grid a=get_grid(db.a[p.pos/21],p.pos%21,p.op);
    if(s>=0)for(auto&v:a)v=act(v,s);
    return a;
 }
};
struct Base:Raw{
 I sigid[2][7][7]{}; // perpendicular slots; face id after shifting selected slot to 0
 int layer[2][7]{};
 void init(const Grid &grid){
    form(grid);
    for(int e=0;e<2;e++)for(int i=0;i<7;i++){
      int a=i;for(auto v:grid)for(U w=v;w;){int u=pop(w);if((e?u%7:u/7)==a)layer[e][i]++;}
      for(int j=0;j<7;j++){
         U w=faces.board[face[(1-e)*7+j]];
         for(int t=0;t<i;t++)w=((w&~b0)>>1)|((w&b0)<<6);
         sigid[e][i][j]=faces.get(w);assert(sigid[e][i][j]);
      }
    }
 }
};
struct Cell {
 int R,v[2][7]{},q[7][7]{},n[2][7]{};
 Cell(U m){
   R=pc(m);
   for(;m;){
     int h=pop(m),x=h/7,y=h%7;n[0][x]++;n[1][y]++;
     for(int i:{x,md(x-1)}){
        v[0][i]++;
        for(int j:{y,md(y-1)})q[i][j]++;
     }
     for(int j:{y,md(y-1)})v[1][j]++;
   }
 }
};
}
