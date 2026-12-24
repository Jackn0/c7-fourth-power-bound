#pragma once
#include "front.h"
namespace layer{
struct Restored{
   array<Grid,4> p{};
   int size,bgood,cgood,dgood;
   Shape shape(I pos,B op,I x,I y)const{
      K k=faces.orbit(x,y);
      Shape orig;orig.unpack(atlas,pos);
      auto q=change(orig,op,faces.maps(x,y,k).front());
      assert(q.x==faces.board[x]&&q.y==faces.board[y]);return q;
   }
   void form(const gpu::Found&t){
      assert(t.task<tasks.size()&&t.c<14&&t.d<7&&t.pos_b<atlas.a.size()*21&&t.op_b<392);
      auto&k=tasks[t.task];auto&a=k.a;
      Grid b=get_grid(atlas.a[t.pos_b/21],t.pos_b%21,t.op_b);
      assert((b[0]|b[1])==a.key);
      Co co;co.form(b);int sw=t.c/7,c=t.c%7,d=t.d;
      bgood=127;
      for(I i=t.task/3*3;i<t.task;i++){
         assert(tasks[i].entry.slot/7==k.entry.slot/7);
         bgood^=1<<md(tasks[i].entry.slot-k.entry.slot);
      }
      cgood=dgood=0;
      for(int z=0;z<7;z++){
          if(t.valid_c>>z&1)cgood|=1<<md(z-c);
          if(t.valid_d>>z&1)dgood|=1<<md(z-d);
      }
      assert(pc(cgood)>=5&&pc(dgood)>=5&&(cgood&dgood&bgood&1));
      assert(t.pos_c<atlas.a.size()*147&&t.pos_d<atlas.a.size()*147&&t.op_c<112&&t.op_d<112);
      auto C=shape(t.pos_c,t.op_c,faces.get(a.x.mask[sw][c]),faces.get(co.mask[sw][c]));
      auto D=shape(t.pos_d,t.op_d,faces.get(a.x.mask[sw^1][d]),faces.get(co.mask[sw^1][d]));
      for(int l=0;l<2;l++){
         auto&g=l?b:a.a;
         for(int h=0;h<7;h++)for(U m=g[h];m;){
            int j=pop(m),x=j/7,y=j%7;if(sw)swap(x,y);
            p[l][h]|=bit(7*md(x-c)+md(y-d));
         }
      }
      for(int l=2;l<4;l++){
         auto&g=l==2?C:D;
         for(int z=0;z<7;z++)for(U m=g.plane[z];m;){
             int j=pop(m);
             p[l][j/7]|=bit(7*(j%7)+md(z-(l==2?d:c)));
         }
      }
      size=33;
      for(int a=2;a<7;a++)size+=pc(p[1][a])+pc(p[2][a]&~U(16383))+pc(p[3][a]&~(U(16383)|3*b0));
      assert(size<=129);
   }
};
}
