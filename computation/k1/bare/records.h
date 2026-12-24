#pragma once
#include "test.h"
#include "packet.h"
namespace layer {
constexpr I NF=(1<<21)-1;
using Record=gpu::Rec;
struct Location{
    I start,len,sym;
};
struct Permutation{I slot[7];};
static_assert(sizeof(Record)==32&&sizeof(Permutation)==28);
vector<Location> loc;
constexpr I nsource=1057123708;
void buildLoc(){
    loc.resize(ix.vals.size());
    L offset=0;
    for(I j=1;j<ix.vals.size();j++){
        auto&v=ix.vals[j];I a=v.key>>21,b=v.key&NF;
        if(a>highest&&b>highest)continue;
        I s=faces.maps(a,b,v.key).size();
        loc[j]={I(offset),v.len*s,s};offset+=s*v.len;
    }
    assert(offset==nsource);
}
struct Bank{
    Record*r;
    I*perm;
    void buildOne(I j){
       auto l=loc[j];if(!l.len)return;
       auto&v=ix.vals[j];
       I m=0;
       for(I i=v.base;i<v.base+v.len;i++){
          I pos=ix.place[i];Shape p;p.unpack(atlas,pos);
          auto ops=faces.maps(faces.get(p.x),faces.get(p.y),v.key);
          assert(ops.size()==l.sym);
          for(I op:ops){
              Shape q=change(p,op,0);
              assert(q.x==faces.board[v.key>>21]&&q.y==faces.board[v.key&NF]);
              Record&h=r[l.start+m++];h.pos=pos;
              for(int d=0;d<7;d++){
                 I k=faces.get(q.plane[d]|q.plane[nx(d)]);assert(k>0&&k<=NF);
                 I t=pc(q.plane[d]&~(U(16383)|U(3)*b0));assert(t<=10&&op<112);
                 h.at[d]=k|(t<<21)|(op<<25);
              }
          }
       }
       assert(m==l.len);
    }
    void sorted(I j,vector<U>&temp){
       auto l=loc[j];if(!l.len)return;
       temp.resize(l.len);
       for(int d=0;d<7;d++){
          for(I k=0;k<l.len;k++)temp[k]=(U(r[l.start+k].at[d]&NF)<<32)|k;
          sort(temp.begin(),temp.end());
          for(I k=0;k<l.len;k++)perm[U(l.start)*7+U(l.len)*d+k]=I(temp[k]);
       }
    }
    void saveBank(){
       ofstream f("bank.bin",ios::binary);assert(f);
       save(loc,f);f.write((char*)r,U(nsource)*sizeof(*r));assert(f);f.close();assert(f);
       ofstream g("perm.bin",ios::binary);assert(g);
       g.write((char*)perm,U(nsource)*7*sizeof(*perm));assert(g);g.close();assert(g);
    }
};
}
