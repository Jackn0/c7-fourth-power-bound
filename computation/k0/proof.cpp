#include "stage.h"
using namespace bench;
int main(int argc,char**argv) {
   assert(argc>=7);
   string dst=argv[1];
   I start=atoi(argv[2]),end=atoi(argv[3]),rlo=atoi(argv[4]),rhi=atoi(argv[5]),stride=atoi(argv[6]);
   assert(start<end&&end<=3904&&rlo>=4&&rhi<=10&&rlo<=rhi&&stride>0);
   Stage x;x.start();
   U total=0,keep=0,hard=0;
   int prior=-1;int groups=0;
   for(I h=start;h<end;h++){
      auto&g=x.s.st.db.list[h];int r=pc(g.low);
      if(r<rlo||r>rhi)continue;
      I anchor=(h/stride)*stride;
      if(int(anchor)!=prior){
        prior=anchor;search::rebuild(x.s.p,anchor,x.s.st.bytes);
        cout<<"threshold "<<anchor<<" sec "<<table::elapsed()<<endl;
      }
      vector<Unit> block;
      U seen=0,allow=0,final=0;double now=table::elapsed();
      for(int sym:g.sym){
         x.begin(h,sym);
         for(I first=0;first<x.v.rec.n;){
            I next=min({x.v.rec.n,first+search::MAXJOB/(x.v.rec.n-first),first+65535});
            search::Run n{};
            x.run(first,next,{50000000,0,int(anchor)},n);
            seen+=n.total;allow+=n.keep;final+=n.hard;
            for(I i=0;i<n.hard;i++)block.push_back({h,x.out[i].i,x.out[i].j,I(sym)});
            first=next;
         }
      }
      assert(seen==U(g.expected)*(g.expected+1)*g.sym.size()/2&&block.size()==final);
      total+=seen;keep+=allow;hard+=final;groups++;
      string name=dst+"/h"+to_string(h)+".bin";
      ofstream f(name,ios::binary);assert(f);
      if(final)f.write((char*)block.data(),final*sizeof(Unit));f.close();assert(f);
      cout<<"end h "<<h<<" r "<<r<<" sym "<<g.sym.size()<<" n "<<g.expected<<" seen "<<seen<<" keep "<<allow<<" left "<<final<<" total "<<total<<" keep_sum "<<keep<<" left_sum "<<hard<<" cost "<<table::elapsed()-now<<" elapsed "<<table::elapsed()<<endl;
   }
   cout<<"done groups "<<groups<<" pairs "<<total<<" pass "<<keep<<" remain "<<hard<<" sec "<<table::elapsed()<<endl;
}
