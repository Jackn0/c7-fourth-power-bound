#include "gpu.h"
#include <cuda_runtime.h>
#include <cstdio>
#include <cassert>
#include <cstdlib>
#define CK(cmd) do {cudaError_t z=(cmd); if(z!=cudaSuccess){fprintf(stderr,"CUDA %d %s %s\n",__LINE__,#cmd,cudaGetErrorString(z));abort();}}while(false)
namespace search {
constexpr I ALL=~0U; constexpr int NT=128;
struct alignas(16) Job {I req[14];I i,j;};
template<class T>void allocate(T*&d,U n,const T*src=nullptr){
  CK(cudaMalloc((void**)&d,n*sizeof(T)));
  if(src)CK(cudaMemcpy(d,src,n*sizeof(T),cudaMemcpyHostToDevice));
}
void start(Pack&b,const Card*cards,const Span*span,const Offsets*off,const Map*tr,const Face*face,const Hash*hash,U bytes){
   int n;CK(cudaGetDeviceCount(&n));assert(n==1);
   allocate(b.cards,YIELD_LIMIT,cards);allocate(b.span,NUM_Q,span);allocate(b.off,NUM_Q,off);
   allocate(b.tr,NFACE,tr);allocate(b.face,NFACE,face);allocate(b.hash,HASH_SIZE,hash);
   allocate(b.bits,bytes/4);allocate(b.left,MAXREC);allocate(b.right,MAXREC);
   allocate(b.idx,MAXIDX);allocate(b.slots,MAXMEL);allocate(b.out,MAXJOB);
   allocate(b.cnt,2);allocate(b.cnt2,2);allocate(b.count,4);
   CK(cudaMalloc(&b.work,MAXJOB*sizeof(Job)));CK(cudaMalloc(&b.again,MAXJOB*sizeof(Job)));
}
__global__ void fillbits(Pack b,I h){
   I t=blockIdx.x*NT+threadIdx.x,k=t/32+1;
   if(k>=NUM_Q)return;
   auto&s=b.span[k];
   for(I j=s.base+t%32;j<s.end;j+=32){
      Card a=b.cards[j];if((a.p[7]&4095)<h)return;
      #pragma unroll
      for(int d=0;d<7;d++){
         I id=a.p[d]&CID_MASK;
         I rank=b.tr[id].map[0]&65535;
         atomicOr(&b.bits[U(b.off[k].m[d])*4+(rank>>5)],1u<<(rank&31));
      }
   }
}
void rebuild(const Pack&b,int h,U bytes){
   CK(cudaMemset(b.bits,0,bytes));fillbits<<<(NUM_Q*32+NT-1)/NT,NT>>>(b,h);
   CK(cudaDeviceSynchronize());
}
__device__ __forceinline__ I mapQuery(Pack&b,I x,I y,I h){
   if(!x||!y)return 0;
   auto &a=b.face[x],&c=b.face[y];
   I low=min(a.small,c.small),nxt=ALL,op=0;
   for(int w=0;w<2;w++){
      auto &m=w?c:a,&n=w?a:c;
      if(m.small!=low)continue;
      for(I v=m.valid;v;v&=v-1){
         int k=__ffs(v)-1;
         I y0=n.operation[k],b1=y0&CID_MASK;
         if(b1<nxt){
            nxt=b1;
            op=k*8+w*4+2*(m.operation[k]>>21)+(y0>>21);
         }
      }
   }
   U key=(U(low)<<21)|nxt;
   I pos=(I(key^(key>>18))*0xbca24739U)&(HASH_SIZE-1);
   for(;;){
      Hash s=b.hash[pos];
      if(s.key==key)return s.high>=h?s.id|(op<<24):0;
      if(!s.key)return 0;
      pos=(pos+1)&(HASH_SIZE-1);
   }
}
__global__ void fillrows(Pack b,Group g){
   int k=blockIdx.y;
   auto r=g.p[k];I x=blockIdx.x*NT+threadIdx.x;
   if(x>=r.nx*r.ny)return;
   I q=mapQuery(b,b.idx[r.left+x/r.ny],b.idx[r.right+x%r.ny],g.h);
   b.slots[r.base+x]=q;
}
void load(const Pack&b,const Group&g,const Coded*l,const Coded*r,const I*idx){
   CK(cudaMemcpy(b.left,l,g.n*sizeof(Coded),cudaMemcpyHostToDevice));
   CK(cudaMemcpy(b.right,r,g.n*sizeof(Coded),cudaMemcpyHostToDevice));
   CK(cudaMemcpy(b.idx,idx,g.indices*sizeof(I),cudaMemcpyHostToDevice));
   I peak=0;for(auto u:g.p)if(peak<u.nx*u.ny)peak=u.nx*u.ny;
   fillrows<<<dim3((peak+NT-1)/NT,14),NT>>>(b,g);
   CK(cudaGetLastError());
}
__device__ __forceinline__ I writeIndex(I*count){
   I mask=__activemask();
   int first=__ffs(mask)-1,lane=threadIdx.x&31;
   I pos=0;if(first==lane)pos=atomicAdd(count,__popc(mask));
   return __shfl_sync(mask,pos,first)+__popc(mask&((1u<<lane)-1));
}
__device__ __forceinline__ bool bad(I low){
   return __popc(low&127)>2||__popc(low>>7)>2;
}
__global__ void prime(Pack b,Group g,I first){
   I i=blockIdx.y+first,j=blockIdx.x*NT+threadIdx.x+first;
   if(j>=g.n||j<i)return;
   auto l=b.left[i],r=b.right[j];
   I low=l.low|r.low;
   if(bad(low))return;
   Job z;z.i=i;z.j=j;
   #pragma unroll
   for(int k=0;k<14;k++){
      auto d=g.p[k];
      I q=b.slots[d.base+l.a[k]*d.ny+r.a[k]];
      if(!q)low|=1u<<k;
      z.req[k]=q;
   }
   if(bad(low))return;
   I p=writeIndex(b.cnt);((Job*)b.work)[p]=z;
}
__device__ __forceinline__ I revMask(I v){return (v&1)|((__brev(v)>>24)&126);}
__device__ __forceinline__ I slot(I op,I i){return ((op/8)%7+(op>=56?6-i:i))%7;}
__device__ __forceinline__ I backslot(I op,I i){return ((op>=56?6-i+(op/8)%7:i+7-(op/8)%7))%7;}
__device__ __forceinline__ I relative(I a,I r){
   I p=(a^r)&4;
   return p|((r^(p?((a&1)<<1)|((a&2)>>1):a))&3);
}
__device__ __forceinline__ bool permit(Card&c,I h,I A,I B){
   I m=c.p[7],s[2]={A,B};
   #pragma unroll
   for(int a=0;a<4;a++){
      I r=(c.p[a]>>21)+((m>>(24+a)&1)<<11);
      if(r<h)s[a/2]|=1u<<((m>>(12+3*a))&7);
   }
   return __popc(s[0])<=2&&__popc(s[1])<=2;
}
__global__ void full(Pack b,I rows,I h,int budget,int detail){
   I t=blockIdx.x*NT+threadIdx.x,p=t/32,lane=t%32;
   if(p>=rows)return;
   const Job&j=((Job*)b.work)[p];
   I code=lane<14?j.req[lane]:0;
   I id=code&0xffffff,op=code>>24;
   I low=(~__ballot_sync(ALL,id!=0))&16383;
   Span span=b.span[id];
   I score=id?(span.end-span.base)*16+lane:ALL;
   I z0=b.right[j.j].z,z1=b.left[j.i].z;
   I tried=0,tests=0;
   bool left=true;
   for(int pass=0;pass<14;pass++){
       if(low&(1u<<lane))score=ALL;
       I sel=__reduce_min_sync(ALL,score);
       if(sel==ALL)break;
       I which=sel&15;
       if(which==lane)score=ALL;
       I oper=__shfl_sync(ALL,op,which),base=__shfl_sync(ALL,span.base,which);
       I end=base+(sel>>4);
       I A=(oper&4)?z1:z0,B=(oper&4)?z0:z1;
       if(oper&1)A=revMask(A);if(oper&2)B=revMask(B);
       int oth=which<7?7:0;
       I v=backslot(oper,lane%7)+oth;
       I x=__shfl_sync(ALL,code,v);
       I tr=relative(oper,x>>24),m=slot(x>>24,which%7);
       I allowed=(low>>v&1)^1;
       I ofs=0;
       if(lane<7&&allowed)ofs=b.off[x&0xffffff].m[m];
       tr|=allowed<<3;
       bool ok=false;
       tests++;
       for(I q=base;q<end;q+=32){
          if(tried>=budget)goto failed;
          tried+=32;
          Card c=b.cards[min(end-1,q+lane)];
          bool valid=q+lane<end&&(c.p[7]&4095)>=h;
          if(!__any_sync(ALL,valid))break;
          I cnt=valid&&permit(c,h,A,B)?0:3;
          #pragma unroll
          for(int d=0;d<7;d++){
             I a=__shfl_sync(ALL,tr,d),o=__shfl_sync(ALL,ofs,d);
             if(cnt<=2){
                bool yes=false;
                if(a&8){
                  I s=b.tr[c.p[d]&CID_MASK].map[a&7];
                  if((s>>16)>=h){
                     I index=s&65535;
                     yes=(b.bits[U(o)*4+(index>>5)]>>(index&31))&1;
                  }
                }
                cnt+=!yes;
             }
          }
          if(__any_sync(ALL,cnt<=2)){ok=true;break;}
          if(!__all_sync(ALL,valid))break;
       }
       if(!ok)low|=1u<<which;
       if(bad(low)){left=false;break;}
   }
   failed:
   if(!lane){
      if(left)b.out[atomicAdd(b.cnt+1,1)]={j.i,j.j};
      if(detail){atomicAdd((unsigned long long*)b.count,tests);atomicAdd((unsigned long long*)b.count+1,tried);}
   }
}
void submit(const Pack&b,const Group&g,I first,I last,Settings set,Run&n,Hit*out){
   I N=last-first;assert(N&&N*(U(g.n)-first)<=MAXJOB&&N<=65535);
   CK(cudaMemset(b.cnt,0,sizeof(I)*2));CK(cudaMemset(b.count,0,sizeof(U)*2));
   prime<<<dim3((g.n-first+NT-1)/NT,N),NT>>>(b,g,first);
   I r;CK(cudaMemcpy(&r,b.cnt,4,cudaMemcpyDeviceToHost));assert(r<=MAXJOB);
   n.total=U(g.n*2+1-first-last)*N/2;n.keep=r;n.calls=n.reads=n.hard=0;
   if(!r)return;
   full<<<(r*32+NT-1)/NT,NT>>>(b,r,g.h,set.budget,set.detail);
   I y;CK(cudaMemcpy(&y,b.cnt+1,4,cudaMemcpyDeviceToHost));assert(y<=r);
   n.hard=y;
   if(y)CK(cudaMemcpy(out,b.out,y*sizeof(Hit),cudaMemcpyDeviceToHost));
   if(set.detail){
      U x[2];CK(cudaMemcpy(x,b.count,sizeof(x),cudaMemcpyDeviceToHost));n.calls=x[0];n.reads=x[1];
   }
}
}
