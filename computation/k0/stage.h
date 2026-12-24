#pragma once
#include "binary.h"
namespace bench {
struct Unit {
    I h,i,j,op;
    int operator<(const Unit&x)const{return tie(h,i,j,op)<tie(x.h,x.i,x.j,x.op);}
};
struct Stage {
    Setup s;
    vector<search::Hit> out;
    Bank v;
    void start(){out.resize(search::MAXJOB);s.start();}
    void begin(I h,int sym){
       v.setup(s.st,h,sym);search::load(s.p,v.rec,v.l.data(),v.r.data(),v.keys.data());
    }
    void run(I first,I last,search::Settings opt,search::Run&n){
       search::submit(s.p,v.rec,first,last,opt,n,out.data());
       assert(n.total==(U(v.rec.n*2+1-first-last)*(last-first))/2);
       assert(n.total>=n.keep&&n.keep>=n.hard);
       sort(out.begin(),out.begin()+n.hard,[](auto&a,auto&b){return tie(a.i,a.j)<tie(b.i,b.j);});
       for(I p=0;p<n.hard;p++){
          auto&z=out[p];assert(z.i>=first&&z.i<last&&z.i<=z.j&&z.j<v.rec.n);
          if(p)assert(z.i!=out[p-1].i||z.j!=out[p-1].j);
       }
    }
};
}
