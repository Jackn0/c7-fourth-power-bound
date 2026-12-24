#include "final.h"
using namespace small;
using Pair=array<I,2>;
map<I,I> sizes[2];
struct Due {
 Hit3 rec;
 Pair what[2][7]{};
 void form(const Hit3&v){
    rec=v;
    auto&g=tab.groups.at(v.group);
    assert(v.i<=v.j&&v.j<g.stock.size()&&find(g.sym.begin(),g.sym.end(),v.sym)!=g.sym.end());
    Base x,y;x.init(tab.get(g.stock[v.i],-1));y.init(tab.get(g.stock[v.j],v.sym));
    for(int h=0;h<2;h++)for(int i=0;i<7;i++){
      I j=7*h+i,a=x.face[j],b=y.face[j];
      I id=ix.get(faces.orbit(a,b));
      if(!id)continue;
      auto &r=ix.vals[id];
      auto p=faces.maps(a,b,r.key);
      what[h][i]={id,I(p.at(0))};
      sizes[0][id]=r.len*p.size();
      if((h?v.dm:v.slot)&(1<<i))sizes[1][id]=sizes[0][id];
    }
 }
};
vector<Due> demands;
void read6(int argc,char**argv){
 tab.build(6,6);ix.open_();
 for(int i=1;i<argc;i++){
   ifstream f(argv[i],ios::binary);assert(f);
   Hit3 v;while(f.read((char*)&v,sizeof(v)))demands.emplace_back().form(v);
   assert(f.eof()&&f.gcount()==0);
 }
 for(int mode:{0,1}){
   U n=0,raw=0,peak=0;
   for(auto&p:sizes[mode])n+=p.second;
   for(auto&d:demands){
      U here=0;
      for(int h=0;h<2;h++)for(int i=0;i<7;i++){
         if(mode&&!((h?d.rec.dm:d.rec.slot)&(1<<i)))continue;
         if(auto id=d.what[h][i][0])here+=sizes[mode].at(id);
      }
      raw+=here;peak=max(peak,here);
   }
   cout<<"mode "<<mode<<" tasks "<<demands.size()<<" keys "<<sizes[mode].size()<<" clean "<<n<<" expanded "<<raw<<" peak "<<peak<<endl;
 }
 assert(demands.size()==6548);
}
#ifndef GAUGE_INCLUDE
int main(int argc,char**argv){read6(argc,argv);}
#endif
