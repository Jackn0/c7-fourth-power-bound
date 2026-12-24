// A,C,D fixed. Along B, at least five positions can be high.
struct Augment{U*grid;U*key;I*id;U*base;};
__constant__ Augment extra;
void setupAugment(const U*grid,const U*key,const I*id,const U*base){
    Augment source;
    get(source.grid,nf,grid);get(source.key,1<<23,key);get(source.id,1<<23,id);get(source.base,3048*7,base);
    ck(cudaMemcpyToSymbol(extra,&source,sizeof(source)));
}
__device__ __forceinline__ I lookup(U v){
    constexpr I mask=(1<<23)-1;I slot=mix(v)&mask;
    while(extra.key[slot]&&extra.key[slot]!=v)slot=(slot+1)&mask;
    I id=extra.id[slot];assert(id>0);return id;
}
__device__ __forceinline__ int sub7(int a,int b){int k=a-b;return k<0?k+7:k;}
__device__ __noinline__ bool more(const Workspace&w,const Fourth&v,const Third&t,const Pair&p,const Source&s){
   // G[i][j] masks at fixed B=j, i in A,C,D, in translated coordinates.
   U G[3][7]{};
   int c=t.slot,d=v.slot;
   for(int j=0;j<7;j++){
      for(U m=extra.base[7*s.task+j];m;m&=m-1){
          I r=__ffsll(m)-1;
          int a=s.swap?r%7:r/7,b=s.swap?r/7:r%7;
          G[0][j]|=U(1)<<(7*sub7(a,c)+sub7(b,d));
      }
   }
   for(int axis=0;axis<2;axis++){
       U masks[7];
       I op=axis?p.p[1][d].op:p.p[0][c].op;
       auto&r=w.records[axis?v.pos:t.pos];
       #pragma unroll
       for(int j=0;j<7;j++)masks[j]=extra.grid[face(w,r,op,j)];
       // Every AB cell belongs to a nonadjacent subset of the seven positions.
       // Consequently at least one of the seven double masks lacks each cell.
       U last=0;
       #pragma unroll
       for(int j=6;j>=0;j--)last=masks[j]&~last;
       U first=last;
       I total=0;
       for(int j=6;j>=0;j--){
          U m=masks[j]&~last;assert((m|last)==masks[j]);last=m;
          int h=sub7(j,axis?c:d);total+=__popcll(m);
          for(;m;m&=m-1){
             int k=__ffsll(m)-1;
             G[axis+1][k%7]|=U(1)<<(7*(k/7)+h);
          }
       }
       assert(last==first&&total==32);
   }
   int total=0,h[7];
   for(int j=0;j<7;j++){
      h[j]=__popcll(G[0][j])+__popcll(G[1][j]&~U(16383))+__popcll(G[2][j]&~(U(16383)|3*0x40810204081ULL));
      if(h[j]>17)return false;
      total+=h[j];
   }
   int left=2;
   for(int j=0;j<7;j++){
       int k=next7(j);
       if(!(s.prev_b>>j&1)){
           I a=lookup(G[0][j]|G[0][k]),b=lookup(G[1][j]|G[1][k]),u=lookup(G[2][j]|G[2][k]);
           if(seen(w.bloom,fuse(w.sg[a],w.sg[b],w.sg[u])))continue;
       }
       assert(j);
       if(--left<0)return false;
   }
   return true;
}
