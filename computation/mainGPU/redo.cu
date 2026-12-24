// Second implementation of the K0 device tests. Use only the shared data layout
// and the already audited catalogue generator. The first run's CUDA code is not linked.
#include "gpu.h"
#include <cuda_runtime.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#define SAFE(X) do{cudaError_t status_code=(X);if(status_code!=cudaSuccess){std::fprintf(stderr,"cuda failure on line %d: %s\n",__LINE__,cudaGetErrorString(status_code));std::abort();}}while(0)
namespace search {
using Large=unsigned long long;
constexpr I MASK=0xffffffffu,THREADS=128;
using Bytes=unsigned char;
struct alignas(16) Task { I col[14]; I i,j; };
static_assert(sizeof(Task)==64);
template<class T>void put(T*&ptr,size_t n,const T*data=nullptr){
    SAFE(cudaMalloc((void**)&ptr,n*sizeof(T)));
    if(data)SAFE(cudaMemcpy(ptr,data,n*sizeof(T),cudaMemcpyHostToDevice));
}
// All frame changes below are generated on the host by testing the permutations
// themselves. No packed sign-composition expression is used on the device.
__constant__ Bytes physical[14][7],oriented[14][7],changeXY[8][8],reflected[128];
void geometry(){
   Bytes back[14][7]{},to[14][7]{},pairOp[8][8]{},rev[128]{};
   for(int f=0;f<14;f++){
      auto at=[f](int x){return (f%7+(f<7?x:7-x))%7;};
      for(int i=0;i<7;i++){
         int a=at(i),b=at((i+1)%7),u=0;
         while(!((a==u&&b==(u+1)%7)||(a==(u+1)%7&&b==u))){++u;assert(u<7);}
         to[f][i]=u;back[f][u]=i;
      }
      for(int i=0;i<7;i++)assert(to[f][back[f][i]]==i);
   }
   // D7 map 8 is the reflection x -> 1-x on the two fixed strips.
   for(int k=0;k<128;k++)for(int i=0;i<7;i++)if(k&(1<<i))rev[k]|=1<<to[8][i];
   auto apply=[](int q,int t){
      int x=t/7,y=t%7;
      int a=q&4?y:x,b=q&4?x:y;
      return ((q&1?(8-a)%7:a)*7+(q&2?(8-b)%7:b));
   };
   for(int a=0;a<8;a++)for(int b=0;b<8;b++){
      int n=0;
      for(int s=0;s<8;s++){
         int bad=0;
         for(int t=0;t<49;t++)bad+=apply(s,apply(a,t))!=apply(b,t);
         if(!bad){pairOp[a][b]=s;n++;}
      }
      assert(n==1);
   }
   SAFE(cudaMemcpyToSymbol(physical,back,sizeof(back)));SAFE(cudaMemcpyToSymbol(oriented,to,sizeof(to)));
   SAFE(cudaMemcpyToSymbol(changeXY,pairOp,sizeof(pairOp)));SAFE(cudaMemcpyToSymbol(reflected,rev,sizeof(rev)));
}
void start(Pack &v,const Card*cards,const Span*rows,const Offsets*ofs,const Map*move,
           const Face*fs,const Hash*dict,U bytes){
   int n=0;SAFE(cudaGetDeviceCount(&n));assert(n==1);
   cudaDeviceProp dev{};SAFE(cudaGetDeviceProperties(&dev,0));
   assert(dev.warpSize==32&&dev.major>=9&&bytes%16==0);
   std::printf("device %s warp %d bytes %llu\n",dev.name,dev.warpSize,Large(bytes));
   geometry();
   put(v.cards,YIELD_LIMIT,cards);put(v.span,NUM_Q,rows);put(v.off,NUM_Q,ofs);
   put(v.tr,NFACE,move);put(v.face,NFACE,fs);put(v.hash,HASH_SIZE,dict);
   put(v.left,MAXREC);put(v.right,MAXREC);put(v.idx,MAXIDX);put(v.slots,MAXMEL);
   put(v.bits,bytes/sizeof(I));put(v.out,MAXJOB);put(v.cnt,4);
   SAFE(cudaMalloc(&v.work,MAXJOB*sizeof(Task)));
}
// Store the support for each possible projection as 64-bit sets in units
// of two 64-bit words. Every card is visited even below a previous threshold.
__global__ void indexCards(Pack v,I cut){
   I t=blockIdx.x*blockDim.x+threadIdx.x;
   I k=1+t/32;if(k>=NUM_Q)return;
   Span s=v.span[k];
   for(I j=s.base+(t&31);j<s.end;j+=32){
      const Card r=v.cards[j];
      if((r.p[7]&4095)<cut)continue;
      #pragma unroll
      for(int i=0;i<7;i++){
         I face=r.p[i]&CID_MASK;I local=v.tr[face].map[0]&65535;
         U off=U(v.off[k].m[i])*2+(local>>6);
         atomicOr(reinterpret_cast<Large*>(v.bits)+off,1ull<<(local&63));
      }
   }
}
void rebuild(const Pack&v,int cut,U bytes){
  SAFE(cudaMemset(v.bits,0,bytes));
  indexCards<<<((NUM_Q-1)*32+255)/256,256>>>(v,cut);SAFE(cudaDeviceSynchronize());
}
// Find the minimum second face, breaking equalities by (swap,D,reflections).
// Inverse mapping is implicit in the use of the selected image of the target.
__device__ I join(const Pack&v,I x,I y,I h){
   if(x==0||y==0)return 0;
   I a=v.face[x].small,b=v.face[y].small,first=min(a,b),value=MASK;
   for(int t=1;t>=0;t--){
     const auto &p=v.face[t?y:x],&q=v.face[t?x:y];
     if(p.small!=first)continue;
     I mask=p.valid;
     while(mask){
        I k=31-__clz(mask);mask^=1u<<k;
        I s=q.operation[k];
        I z=(t<<6)|(k<<2)|((p.operation[k]>>21)<<1)|(s>>21);
        value=min(value,((s&CID_MASK)<<8)|z);
     }
   }
   assert(value!=MASK);
   U key=(U(first)<<21)|(value>>8);
   I p=(I(key^(key>>18))*I(0xbca24739))%HASH_SIZE;
   while(v.hash[p].key&&v.hash[p].key!=key)p=(p+1)%HASH_SIZE;
   Hash z=v.hash[p];
   if(!z.key||z.high<h)return 0;
   I op=((value&60)<<1)|((value&64)>>4)|(value&3);
   return (op<<24)|z.id;
}
__global__ void joins(Pack v,Group g){
   Span2 sp=g.p[blockIdx.y];
   I e=blockDim.x*blockIdx.x+threadIdx.x;
   if(e>=sp.nx*sp.ny)return;
   I ix=e%sp.nx,iy=e/sp.nx;
   v.slots[sp.base+ix*sp.ny+iy]=join(v,v.idx[sp.left+ix],v.idx[sp.right+iy],g.h);
}
void load(const Pack&v,const Group&g,const Coded*l,const Coded*r,const I*k){
   SAFE(cudaMemcpy(v.left,l,sizeof(Coded)*g.n,cudaMemcpyHostToDevice));
   SAFE(cudaMemcpy(v.right,r,sizeof(Coded)*g.n,cudaMemcpyHostToDevice));
   SAFE(cudaMemcpy(v.idx,k,sizeof(I)*g.indices,cudaMemcpyHostToDevice));
   I peak=0;for(auto&p:g.p)peak=std::max(peak,p.nx*p.ny);
   joins<<<dim3((peak+255)/256,14),256>>>(v,g);SAFE(cudaGetLastError());
}
// Enumerate the triangular part of a rectangular batch in reverse order.
// No thread exits before the ballot. Count actual covered pairs as well as survivors.
__global__ void choosePairs(Pack v,Group g,I first,I last){
   I i=last-1-blockIdx.y,z=threadIdx.x+blockDim.x*blockIdx.x;
   bool inside=z<g.n-i;
   I j=inside?(g.n-1-z):0;
   bool accept=false;
   Task item;
   I hit=0;
   if(inside){
      item.i=i;item.j=j;
      Coded l=v.left[i],r=v.right[j];
      // A preceding face has compressed index zero, hence no answer.
      #pragma unroll
      for(int s=0;s<14;s++){
         Span2 p=g.p[s];
         I id=v.slots[p.base+I(l.a[s])*p.ny+r.a[s]];
         item.col[s]=id;
         hit|=I(id!=0)<<s;
      }
      accept=__popc(hit&127)>=5 && __popc(hit>>7)>=5;
   }
   int touched=__syncthreads_count(inside);
   if(threadIdx.x==0)atomicAdd(v.cnt+2,touched);
   I yes=__ballot_sync(MASK,accept),lane=threadIdx.x%32;
   I off=0;
   if(!lane&&yes)off=atomicAdd(v.cnt,__popc(yes));
   off=__shfl_sync(MASK,off,0);
   if(accept){
      I pos=off+__popc((yes>>lane) >> 1); // larger lanes precede this one
      static_cast<Task*>(v.work)[pos]=item;
   }
}
__device__ __forceinline__ bool within(const Card&r,I h,I a,I b){
  I z=r.p[7];
  #pragma unroll
  for(int k=0;k<4;k++){
     I value=(r.p[k]>>21)|(((z>>(24+k))&1)<<11);
     if(value<h){
        I bit=1u<<((z>>(12+3*k))&7);
        if(k<2)a|=bit;else b|=bit;
     }
  }
  return __popc(a)<3&&__popc(b)<3;
}
__global__ void extendPairs(Pack v,I count,I rank){
  I t=threadIdx.x+blockDim.x*blockIdx.x,which=t/32,lane=t%32;
  if(which>=count)return;
  const Task&job=static_cast<Task*>(v.work)[which];
  I req=(lane<14)?job.col[lane]:0;
  I valid=__ballot_sync(MASK,req!=0);
  I choices=valid;
  I key=req&0xffffff,op=req>>24;
  Span box=v.span[key];
  I cost=(box.end-box.base)*32+lane;
  I l=v.left[job.i].z,r=v.right[job.j].z;
  while(choices){
    I best=__reduce_min_sync(MASK,(choices&(1u<<lane))?cost:MASK);
    I index=best&31;
    choices&=~(1u<<index);
    I origin=__shfl_sync(MASK,op,index);
    I begin=__shfl_sync(MASK,box.base,index);
    I end=begin+(best>>5);
    I a=origin&4?l:r,b=origin&4?r:l;
    if(origin&1)a=reflected[a];if(origin&2)b=reflected[b];
    // Canonical free slots map back to physical positions on the other side.
    I k=physical[origin>>3][lane%7]+(index>=7?0:7);
    I dest=__shfl_sync(MASK,req,k);
    I xy=changeXY[origin&7][(dest>>24)&7];
    I w=oriented[dest>>27][index%7];
    I enable=(valid>>k)&1;
    I loc=0;
    if(lane<7&&enable)loc=v.off[dest&0xffffff].m[w];
    I config=xy+8*enable;
    bool okay=false;
    for(I p=begin;p<end;p+=32){
       I cc=p+lane;
       Card trial=v.cards[min(cc,end-1)];
       I good=__ballot_sync(MASK,cc<end&&(trial.p[7]&4095)>=rank);
       if(!good)break;
       int enough=(good&(1u<<lane))&&within(trial,rank,a,b)?0:-10;
       #pragma unroll
       for(int d=0;d<7;d++){
         I rule=__shfl_sync(MASK,config,d),root=__shfl_sync(MASK,loc,d);
         if(rule>=8 && enough+7-d>=5 && enough<5){
            I z=v.tr[trial.p[d]&CID_MASK].map[rule-8];
            if((z>>16)>=rank){
               I ix=z&65535;
               U at=U(root)*2+(ix>>6);
               enough+=int((reinterpret_cast<Large*>(v.bits)[at]>>(ix&63))&1);
            }
         }
       }
       if(__any_sync(MASK,enough==5)){okay=true;break;}
       // Input is verified to be sorted by nonincreasing threshold.
       if(good!=MASK)break;
    }
    if(!okay){
       valid&=~(1u<<index);
       if(__popc(valid&127)<5||__popc(valid>>7)<5)return;
    }
  }
  if(!lane){
     I loc=atomicAdd(v.cnt+1,1);
     v.out[loc]={job.i,job.j};
  }
}
void submit(const Pack&v,const Group&g,I first,I last,Settings,Run&n,Hit*out){
   I m=last-first;assert(m&&m<=65535&&m*U(g.n-first)<=MAXJOB);
   SAFE(cudaMemset(v.cnt,0,4*sizeof(I)));
   choosePairs<<<dim3((g.n-first+THREADS-1)/THREADS,m),THREADS>>>(v,g,first,last);
   I stats[3];SAFE(cudaMemcpy(stats,v.cnt,sizeof(stats),cudaMemcpyDeviceToHost));
   n.total=stats[2];n.keep=stats[0];n.hard=0;
   assert(n.total<=MAXJOB&&n.keep<=n.total);
   if(!n.keep)return;
   extendPairs<<<(32*n.keep+THREADS-1)/THREADS,THREADS>>>(v,n.keep,g.h);
   SAFE(cudaMemcpy(stats,v.cnt,sizeof(stats),cudaMemcpyDeviceToHost));
   n.hard=stats[1];assert(n.hard<=n.keep);
   if(n.hard)SAFE(cudaMemcpy(out,v.out,n.hard*sizeof(Hit),cudaMemcpyDeviceToHost));
}
}
