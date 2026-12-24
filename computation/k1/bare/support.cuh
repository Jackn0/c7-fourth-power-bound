// The six non-chosen C positions and six non-chosen D positions.
// Each must have at least four selected positions. Candidate lists are exact
// matching ranges of the three prescribed boards. Long ranges are relaxed.
struct Match {
    I j,base,count,slot;
    U addr;
};
__device__ __forceinline__ I locate(const Workspace&w,const Match&x,I n){
    return x.base+w.perms[x.addr+n];
}
__device__ __forceinline__ I value(const Workspace&w,const Match&x,I n,I other){
    return face(w,w.records[locate(w,x,n)],x.slot,other);
}
__device__ __noinline__ int makeMatches(const Workspace&w,const Pair&p,Match*x,I side,I mask,I here,I there,I ask){
    int n=0;
    for(I v=mask&~(1<<here);v;v&=v-1){
        I j=__ffs(v)-1;
        auto&s=p.p[side][j];auto&t=p.p[side^1][there];
        I first=face(w,w.records[ask],t.op,j);
        I key=w.faces[first].map[straight(s.op)];
        I k=place(s.op,there);
        I start=limit(w,s,k,key,0),stop=limit(w,s,k,key+1,start);
        if(start<stop){
           U a=U(s.base)*7+U(s.len)*k+start;
           x[n++]={j,s.base,stop-start,s.op,a};
        }
    }
    return n;
}
__device__ __noinline__ bool possible(const Workspace&w,Match*x,int n,Match*y,int m){
    int need=4;
    for(int i=0;i<n;i++){
       auto&r=x[i];bool good=r.count>64;
       for(I u=0;u<r.count&&!good;u++){
          int miss=0;
          for(int j=0;j<m;j++){
             auto&s=y[j];if(s.count>64)continue;
             I cell=value(w,r,u,s.j);
             bool found=false;
             for(I t=0;t<s.count;t++)if(cell==value(w,s,t,r.j)){found=true;break;}
             if(!found&&++miss>m-4)break;
          }
          if(miss<=m-4)good=true;
       }
       if(good&&!--need)return true;
       if(need>n-i-1)return false;
    }
    return false;
}
__device__ __noinline__ bool mutual(const Workspace&w,const Pair&p,const Third&t,const Fourth&v){
    Match x[6],y[6];
    int n=makeMatches(w,p,x,0,v.valid,t.slot,v.slot,v.pos);if(n<4)return false;
    int m=makeMatches(w,p,y,1,t.eligible,v.slot,t.slot,t.pos);if(m<4)return false;
    return possible(w,x,n,y,m)&&possible(w,y,m,x,n);
}
