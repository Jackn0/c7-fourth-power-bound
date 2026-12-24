#pragma once
#include "records.h"
#include "packet.h"
namespace layer{
vector<gpu::Face> FaceTable;
vector<gpu::Sig> Signature;
vector<I> topolar;
void tables(){
   FaceTable.resize(faces.board.size());Signature.resize(faces.board.size());topolar.resize(faces.board.size());
   #pragma omp parallel for schedule(static)
   for(I j=1;j<faces.board.size();j++){
      U v=faces.board[j];
      auto&k=FaceTable[j];k.pop=pc(v);
      for(int i=0;i<8;i++){k.map[i]=faces.get(refl(v,i));assert(k.map[i]);}
      U z=v;
      for(int i=0;i<7;i++){k.turn[i]=faces.get(z);assert(k.turn[i]);z=((z&~b0)>>1)|((z&b0)<<6);}
      assert(z==v);
      auto s=sig(v);Signature[j]={s.h,s.x,s.y};
      I m=0;
      for(int i=0;i<14;i++)if(faces.desc[j].ortho[i]!=faces.get(image(v,2*i)))m|=1<<i;
      topolar[j]=m;
   }
}
I canonical(I x,I y,K k){
   for(int s=0;s<2;s++){
      auto&a=faces.desc[x];auto&b=faces.desc[y];
      if(a.small==(k>>21))for(int z=a.valid;z;z&=z-1){
          int d=__builtin_ctz(z);
          if(b.ortho[d]!=(k&NF))continue;
          return 8*d+4*s+((topolar[x]>>d&1)<<1)+(topolar[y]>>d&1);
      }
      swap(x,y);
   }
   abort();
}
struct Batch{
   vector<gpu::Source> s;
   vector<gpu::Pair> p;
   U visited=0,firsts=0,thirds=0;
   void add(I t,const Grid&b,I pos,H op){
      visited++;
      Row row;auto&k=tasks[t];int code=row.populate(k.a,b);
      if(code==1)return;
      firsts++;
      if(code)return;
      I order[2][7],values[2]{};
      for(int h=0;h<2;h++){
          iota(order[h],order[h]+7,0);
          sort(order[h],order[h]+7,[&](int i,int j){return tie(row.q[h][i].len,i)<tie(row.q[h][j].len,j);});
          for(int j=0;j<3;j++)values[h]+=row.q[h][order[h][j]].len;
      }
      I swap=values[1]<values[0];
      I prev_b=0;
      for(I i=t/3*3;i<t;i++){
          assert(tasks[i].entry.slot/7==k.entry.slot/7);
          prev_b|=1<<md(tasks[i].entry.slot-k.entry.slot);
      }
      s.push_back({t,pos,op,B(swap),B(prev_b)});
      gpu::Pair&plan=p.emplace_back();plan.r=k.a.r;
      for(int h=0;h<2;h++)for(int j=0;j<7;j++){
         auto&a=row.q[h^swap][j];auto&q=plan.p[h][j];
         I stride=row.strip[h^swap][j];
         if(!a.len){q={a.x,a.y,0,0,0,stride};continue;}
         auto&l=loc[a.id];assert(a.len*l.sym==l.len);
         q={a.x,a.y,l.start,l.len,canonical(a.x,a.y,ix.vals[a.id].key),stride};
      }
      for(int j=0;j<3;j++){
         I i=plan.rank[j]=order[swap][j];thirds+=plan.p[0][i].len;
      }
      assert(s.size()==p.size());
   }
};
struct PieceBatch{I task,start,stop;};
vector<PieceBatch> split(I stride,I off,I from,I to,I batch=16384){
   assert(off<stride&&from<to&&to<=tasks.size());
   vector<PieceBatch> parts;
   for(I t=from;t<to;t++){
      auto&v=stock[tasks[t].entry.type];auto sym=symmetry[tasks[t].entry.type].size();
      I step=max<I>(1,batch/sym);
      for(U j=off;j<v.size();j+=U(stride)*step)parts.push_back({t,I(j),I(min<U>(v.size(),j+U(stride)*step))});
   }
   return parts;
}
template<class F>void visitPiece(PieceBatch u,I stride,F f){
    auto&k=tasks[u.task];auto&v=stock[k.entry.type];
    for(I i=u.start;i<u.stop;i+=stride){
        I pos=v[i];
        TrioGrid g(atlas.a[pos/21]);auto&m=g.m[pos/7%3];int j0=pos%7;
        auto h=mapper[faces.get(m[j0]|m[nx(j0)])];assert(h.type==k.entry.type);
        assert(k.ops[h.op].size()==symmetry[k.entry.type].size());
        for(int op:k.ops[h.op]){
           Grid b;for(int d=0;d<7;d++)b[d]=act(m[md(j0+d)],op);
           f(b,pos,op);
        }
    }
}
}
