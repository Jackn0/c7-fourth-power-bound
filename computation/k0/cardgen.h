#pragma once
#include "starter.h"
#include "card.h"
using G8=array<I,8>;
namespace table {
struct Axis {H rk[2];uint8_t loc[2];};
struct Info3 {Axis dim[3];};
double since=omp_get_wtime();
double elapsed(){return omp_get_wtime()-since;}
int strip(U v){
   int x=(v|v>>7)&127,y=0;for(int k=0;k<7;k++)if(v>>(7*k)&3)y|=1<<k;
   return x|(y<<7);
}
int apply(int loc,int u,int v,int op){
   int x=md(loc/7-u),y=md(loc%7-v);
   if(op&4)swap(x,y);
   if(op&1)x=md(1-x);if(op&2)y=md(1-y);
   return x*7+y;
}
int byD(int loc,int op){return md((op/56?-loc-1:loc)+(op/8)%7);}
int coding(int u,int v,int op){return(u*7+v)*8+(op&7);}
int faceOp(int shift,int flip){
   return flip?coding(0,shift,4):coding(shift,0,0);
}
int ixop(I x,I y,U key,int*buf){
   int n=0;
   for(int sw=0;sw<2;sw++){
      I a=sw?y:x,b=sw?x:y;
      auto&A=faces.desc[a],&B=faces.desc[b];
      if(A.small!=I(key>>21))continue;
      for(int z=A.valid;z;z&=z-1){
        int j=__builtin_ctz(z);
        if(B.ortho[j]!=I(key&CID_MASK))continue;
        bool x0=A.ortho[j]==faces.get(image(faces.board[a],2*j));
        bool y0=B.ortho[j]==faces.get(image(faces.board[b],2*j));
        if(x0&&y0)buf[n++]=j*8+sw*4;
        if(x0&&B.ortho[j]==faces.get(image(faces.board[b],2*j+1)))buf[n++]=j*8+sw*4+1;
        bool x1=A.ortho[j]==faces.get(image(faces.board[a],2*j+1));
        if(x1&&y0)buf[n++]=j*8+sw*4+2;
        if(x1&&B.ortho[j]==faces.get(image(faces.board[b],2*j+1)))buf[n++]=j*8+sw*4+3;
      }
   }
   assert(n);return n;
}
struct Store{
   Ranked db; Index ix;vector<Span> span;
   vector<Offsets> off;
   vector<G8> shift;
   vector<array<I,21>> panels;
   vector<Info3> marks;
   vector<array<I,392>> changeId;
   vector<I> flips;
   U bytes=0;
   void init(int d){
      db.fill(d);ix.open_();assert(ix.vals.size()==NUM_Q);
      cout<<"read index "<<elapsed()<<endl;
      span.resize(NUM_Q);off.resize(NUM_Q);
      vector<int> ids(faces.board.size());int next[16384]{};
      for(int r=10;r>=4;r--)for(I i=1;i<ids.size();i++)if(pc(faces.board[i])==r){
         int t=strip(faces.board[i]);ids[i]=(min<unsigned>(4095,db.moves[i].rank)<<16)|next[t]++;
         assert(next[t]<16384);
      }
      shift.resize(faces.board.size());flips.resize(faces.board.size());
      #pragma omp parallel for schedule(dynamic,4096)
      for(I i=1;i<ids.size();i++){
         U v=faces.board[i];
         for(int k=0;k<8;k++){
            U w=0;for(U t=v;t;)w|=bit(apply(pop(t),0,0,k));
            I f=faces.get(w);assert(f);shift[i][k]=ids[f];
         }
         I z=0;
         for(int k=0;k<28;k++)if(faces.get(image(v,k))==faces.desc[i].ortho[k/2])z|=1u<<k;
         flips[i]=z;
      }
      #pragma omp parallel for schedule(dynamic,2048)
      for(I i=1;i<NUM_Q;i++){
         auto&q=ix.vals[i];
         int x=q.key>>21,y=q.key&CID_MASK;
         int n=faces.maps(x,y,q.key).size();
         auto&sp=span[i];sp.end=q.len*n;sp.unused=n;
         U m=faces.board[x],k=faces.board[y];
         auto&oo=off[i];
         for(int d=0;d<7;d++){
            auto fn=[&](U a){int o=0;for(int p=0;p<7;p++)if(a>>(p*7)&((1<<d)|(1<<nx(d))))o|=1<<p;return o;};
            int key=fn(m)|(fn(k)<<7);assert(next[key]>0);
            oo.m[d]=(next[key]+127)/128;
         }
      }
      L sum=0;
      for(I i=1;i<NUM_Q;i++){
         auto&sp=span[i];sp.base=sum;sum+=sp.end;assert(sum<=YIELD_LIMIT);sp.end=sum;
         auto&oo=off[i];
         for(int j=0;j<7;j++){auto x=oo.m[j];assert(bytes/16<UINT32_MAX);oo.m[j]=bytes/16;bytes+=16*x;}
      }
      assert(sum==YIELD_LIMIT);
      cout<<"span "<<sum<<" support bytes "<<bytes<<" sec "<<elapsed()<<endl;
   }
   void prep(){
      panels.resize(db.db.a.size());marks.resize(db.db.a.size());
      #pragma omp parallel for schedule(dynamic,8192)
      for(I j=0;j<db.db.a.size();j++){
         TrioGrid x(db.db.a[j]);
         for(int k=0;k<3;k++){
            pair<int,int>a[7];
            for(int t=0;t<7;t++){
               U m=x.m[k][t]|x.m[k][nx(t)];
               if(k==1)m=refl(m,4);
               I id=faces.get(m);assert(id);
               panels[j][k*7+t]=id;
               assert(db.moves[id].rank==db.rank[j][k*7+t]);
               a[t]={db.moves[id].rank,t};
            }
            sort(a,a+7);auto&z=marks[j].dim[k];
            for(int t=0;t<2;t++){z.loc[t]=a[t].second;z.rk[t]=min(a[t].first,4095);}
         }
      }
      changeId.resize(faces.board.size());
      int perm[392][49];for(int i=0;i<392;i++)for(int j=0;j<49;j++)perm[i][j]=apply(j,i/56,i/8%7,i%8);
      #pragma omp parallel for schedule(dynamic,256)
      for(I t=1;t<faces.board.size();t++)for(int k=0;k<392;k++){
         U w=0;for(U z=faces.board[t];z;)w|=bit(perm[k][pop(z)]);
         I f=faces.get(w);assert(f);changeId[t][k]=f;
      }
      cout<<"transformation maps "<<elapsed()<<endl;
   }
   void meta(Card&out,I id,int z,int u,int v,int op){
      I packed=db.death[id];auto&kk=marks[id];
      for(int a=0;a<2;a++){
         int dim=(z+1+a)%3,off=a?v:u,w=a^((op>>2)&1);
         auto&t=kk.dim[dim];
         for(int i=0;i<2;i++){
            int idx=2*w+i,loc=md(int(t.loc[i])-off);
            if(op>>w&1)loc=md(-loc);
            packed|=I(loc)<<(12+3*idx);
            I r=t.rk[i];packed|=(r>>11)<<(24+idx);out.p[idx]|=r<<21;
         }
      }
      out.p[7]=packed;
   }
   void produce(Card*cards,I first=1,I end=NUM_Q){
      L cmp=0;
      #pragma omp parallel for schedule(dynamic,512) reduction(+:cmp)
      for(I i=first;i<end;i++){
         auto&v=ix.vals[i];auto&sp=span[i];I cursor=sp.base;
         for(I j=0;j<v.len;j++){
            I raw=ix.place[v.base+j],id=raw/147;
            int z=raw/49%3,u=raw/7%7,w=raw%7;
            auto&g=panels[id];auto&a=changeId[g[(z+1)%3*7+u]];auto&b=changeId[g[(z+2)%3*7+w]];
            I x=a[faceOp(w,0)],y=b[faceOp(u,1)];
            int buf[112],cnt=0;
            for(int sw=0;sw<2;sw++){
              I A=sw?y:x,B=sw?x:y;
              auto&ta=faces.desc[A],&tb=faces.desc[B];
              if(ta.small!=(v.key>>21))continue;
              for(I r=ta.valid;r;r&=r-1){
                 int k=__builtin_ctz(r);
                 if(tb.ortho[k]!=(v.key&CID_MASK))continue;
                 I sx=(flips[A]>>(2*k))&3,sy=(flips[B]>>(2*k))&3;
                 for(I p=sx;p;p&=p-1)for(I q=sy;q;q&=q-1)buf[cnt++]=8*k+4*sw+2*__builtin_ctz(p)+__builtin_ctz(q);
              }
            }
            assert(cnt==int(sp.unused));
            for(int t=0;t<cnt;t++){
               int op=buf[t],mode=coding(u,w,op);
               Card&c=cards[cursor++];assert(cursor<=sp.end);
               for(int d=0;d<7;d++)c.p[byD(d,op)]=changeId[g[z*7+d]][mode];
               meta(c,id,z,u,w,op);
               if((raw%20011)==0){
                 cmp++;
                 Shape q;q.unpack(db.db,raw);
                 auto r=change(q,op,0);
                 assert(r.x==faces.board[v.key>>21]&&r.y==faces.board[v.key&CID_MASK]);
                 for(int d=0;d<7;d++)assert((c.p[d]&CID_MASK)==faces.get(r.plane[d]|r.plane[nx(d)]));
                 TrioGrid qq([&](){Grid out{};for(int j=0;j<7;j++)for(U p=r.plane[j];p;){
                   int k=pop(p);out[k/7]|=bit((k%7)*7+j);
                 }return out;}());
                 for(int b=0;b<2;b++){
                    int ranks[7];for(int m=0;m<7;m++)ranks[m]=min<int>(4095,db.moves[faces.get(qq.m[b][m]|qq.m[b][nx(m)])].rank);
                    for(int p=0;p<2;p++){
                       int l=2*b+p;int rv=(c.p[l]>>21)+(((c.p[7]>>(24+l))&1)<<11);
                       int e=(c.p[7]>>(12+3*l))&7;
                       assert(e<7&&ranks[e]==rv&&rv==*min_element(ranks,ranks+7));ranks[e]=10000;
                    }
                 }
               }
            }
         }
         assert(cursor==sp.end);
         sort(cards+sp.base,cards+sp.end,[](auto&x,auto&y){return (x.p[7]&4095)>(y.p[7]&4095);});
         sp.high=cards[sp.base].p[7]&4095;
      }
      cout<<"cards "<<first<<" to "<<end<<" checked "<<cmp<<" elapsed "<<elapsed()<<endl;
   }
};
}
