#include "packet.h"
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#define ck(x) do{cudaError_t e=(x);if(e!=cudaSuccess){fprintf(stderr,"%s line %d error %s\n",#x,__LINE__,cudaGetErrorString(e));abort();}}while(false)
namespace gpu{
constexpr I nsource=1057123708, nf=1785442, NF=(1<<21)-1;
constexpr U nbit=U(1)<<35, hmask=nbit-1;
constexpr int threads=128;
template<class T>void get(T*&t,U n,const T*s=nullptr){
   ck(cudaMalloc((void**)&t,n*sizeof(T)));
   if(s)ck(cudaMemcpy(t,s,n*sizeof(T),cudaMemcpyHostToDevice));
}
void initialize(Workspace&w,const Rec*r,const I*perm,const U*bloom,const Face*faces,const Sig*sg){
   int num;ck(cudaGetDeviceCount(&num));assert(num==1);
   get(w.records,nsource,r);
   get(w.perms,U(nsource)*7,perm);
   get(w.bloom,nbit/64,bloom);
   get(w.faces,nf,faces);
   get(w.sg,nf,sg);
   get(w.pairs,MaxInput);
   get(w.third,MaxThird);
   get(w.fourth,MaxFourth);
   get(w.stats,1);
   get(w.source,MaxInput);
   get(w.answer,MaxFourth);
}
__device__ __forceinline__ U mix(U a){
   a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;a*=0x94d049bb133111ebULL;
   return a^(a>>31);
}
__device__ __forceinline__ U fuse(Sig a,Sig b,Sig c){
   return mix(a.h+b.h+c.h+(a.x*c.y+a.y*b.y+b.x*c.x)*0x9e3779b97f4a7c15ULL);
}
__device__ __forceinline__ bool present(const U*b,U h){
   return b[(h&hmask)>>6]>>(h&63)&1;
}
__device__ __forceinline__ bool seen(const U*b,U h){
   return present(b,h)&&present(b,mix(h));
}
__device__ __forceinline__ int next7(int i){return i==6?0:i+1;}
__device__ __forceinline__ I place(I op,int j){
   return ((op/8)%7+((op/8>=7)?6-j:j))%7;
}
__device__ __forceinline__ I straight(I op){
   I a=op&7;
   return (a&4)?(4|((a&1)<<1)|((a&2)>>1)):a;
}
__device__ __forceinline__ I face(const Workspace&w,const Rec&rec,I op,I j){
    return w.faces[rec.at[place(op,j)]&NF].map[op&7];
}
__device__ __forceinline__ int pop(I v){return __popc(v);}
__device__ inline I eligibility(const Workspace&w,const Pair&p,int d,int slot,I recid,I forbid){
   auto&s=p.p[d][slot];auto&r=w.records[recid];
   int ok=0,left=2;
   for(int j=0;j<7;j++){
       auto&t=p.p[1-d][j];
       if(t.len&&!(forbid>>j&1)){
          I h=place(s.op,j);
          {
             I a=w.faces[t.x].turn[slot],b=w.faces[t.y].turn[slot],c=w.faces[r.at[h]&NF].map[s.op&7];
             if(seen(w.bloom,fuse(w.sg[a],w.sg[b],w.sg[c]))){ok|=1<<j;continue;}
          }
       }
       if(--left<0)return 0;
   }
   return ok;
}
__global__ void scan(Workspace w,I n){
    I u=(blockIdx.x*threads+threadIdx.x)/32;
    if(u>=n)return;
    int lane=threadIdx.x%32;
    auto&p=w.pairs[u];L visits=0;
    for(int k=0;k<3;k++){
        int c=p.rank[k];
        auto&s=p.p[0][c];
        visits+=s.len;
        for(I a=lane;a<s.len;a+=32){
            I pos=s.base+a;
            I e=eligibility(w,p,0,c,pos,0);
            if(e){
               L count=atomicAdd(&w.stats->thirds,1ull);
               if(count<MaxThird)w.third[count]={u,pos,I(c),e};
            }
        }
    }
    if(lane==0)atomicAdd(&w.stats->tested,visits);
}
__device__ __forceinline__ I limit(const Workspace&w,const Piece&s,I j,I key,I low){
    auto*v=w.perms+U(7)*s.base+U(s.len)*j;
    I h=s.len;
    while(low<h){
        I k=(low+h)/2;
        if((w.records[s.base+v[k]].at[j]&NF)<key)low=k+1;else h=k;
    }
    return low;
}
__device__ __forceinline__ I target(const Workspace&w,const Pair&p,const Third&t,I d){
    I orig=face(w,w.records[t.pos],p.p[0][t.slot].op,d);
    return w.faces[orig].map[straight(p.p[1][d].op)];
}
__global__ void verify(Workspace w,I n){
   I tid=blockIdx.x*threads+threadIdx.x;
   if(tid>=n)return;
   auto&t=w.third[tid];auto&p=w.pairs[t.unit];
   I prev=0;
   for(int k=0;k<3&&p.rank[k]!=t.slot;k++)prev|=1<<p.rank[k];
   I need=__popc(t.eligible)-4;
   // Keep up to three shortest lists.
   U best[3]={~U(0),~U(0),~U(0)};L queries=0;
   for(I active=t.eligible;active;active&=active-1){
       I d=__ffs(active)-1;
       auto&s=p.p[1][d];
       I key=target(w,p,t,d);I j=place(s.op,t.slot);
       I low=limit(w,s,j,key,0),high=limit(w,s,j,key+1,low);
       U v=(U(high-low)<<32)|(U(low)<<3)|d;
       #pragma unroll
       for(int h=0;h<3;h++)if(v<best[h]){U tmp=v;v=best[h];best[h]=tmp;}
       queries++;
   }
   atomicAdd(&w.stats->queries,queries);
   L trials=0;
   for(I k=0;k<need;k++){
      U v=best[k];I den=v>>32,low=I(v)>>3,d=I(v)&7;
      auto&s=p.p[1][d];I j=place(s.op,t.slot);
      auto*perm=w.perms+U(s.base)*7+U(s.len)*j;
      for(I a=0;a<den;a++){
         I pos=s.base+perm[a+low];
         I e=eligibility(w,p,1,d,pos,prev);
         if(e){
            assert(e>>t.slot&1);
            L z=atomicAdd(&w.stats->reverse,1ull);
            if(z<MaxFourth)w.fourth[z]={tid,d,pos,e};
         }
      }
      trials+=den;
   }
   atomicAdd(&w.stats->quad,trials);
}
#include "btest.cuh"
#include "support.cuh"
__global__ void output(Workspace w,I n){
   I tid=blockIdx.x*threads+threadIdx.x;
   if(tid>=n)return;
   auto&v=w.fourth[tid];auto&t=w.third[v.nth];auto&p=w.pairs[t.unit];
   auto&s=w.source[t.unit];
   auto&c=w.records[t.pos];auto&d=w.records[v.pos];
   assert(target(w,p,t,v.slot)==(d.at[place(p.p[1][v.slot].op,t.slot)]&NF));
   if(!more(w,v,t,p,s))return;
   if(!mutual(w,p,t,v))return;
   L z=atomicAdd(&w.stats->possible,1ull);
   w.answer[z]={s.task,s.pos_b,c.pos,d.pos,s.op_b,uint8_t(c.at[0]>>25),uint8_t(d.at[0]>>25),uint8_t(t.slot+7*s.swap),uint8_t(v.slot),uint8_t(v.valid),uint8_t(t.eligible)};
}
void submit(Workspace&w,const Pair*p,const Source*s,I n,Counts&count,Found*ans){
    ck(cudaMemcpy(w.pairs,p,n*sizeof(Pair),cudaMemcpyHostToDevice));
    ck(cudaMemcpy(w.source,s,n*sizeof(Source),cudaMemcpyHostToDevice));
    ck(cudaMemset(w.stats,0,sizeof(Counts)));
    scan<<<(32*n+threads-1)/threads,threads>>>(w,n);
    ck(cudaMemcpy(&count,w.stats,sizeof(Counts),cudaMemcpyDeviceToHost));
    if(!count.thirds||count.thirds>MaxThird)return;
    verify<<<(count.thirds+threads-1)/threads,threads>>>(w,count.thirds);
    ck(cudaMemcpy(&count,w.stats,sizeof(Counts),cudaMemcpyDeviceToHost));
    if(!count.reverse||count.reverse>MaxFourth)return;
    output<<<(count.reverse+threads-1)/threads,threads>>>(w,count.reverse);
    ck(cudaMemcpy(&count,w.stats,sizeof(Counts),cudaMemcpyDeviceToHost));
    ck(cudaMemcpy(ans,w.answer,count.possible*sizeof(Found),cudaMemcpyDeviceToHost));
}
}
