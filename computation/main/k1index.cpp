#include "k1index.h"
using namespace dual;
int main(){
   seed();Atlas a;a.fill();Index x;x.build(a);
   ofstream f("k1.index",ios::binary);assert(f);save(x.bucket,f);save(x.vals,f);save(x.place,f);f.close();assert(f);
   L n=0,m=0;
   for(I i=1;i<x.vals.size();i+=293){
      n++;auto&r=x.vals[i];assert(x.get(r.key)==i);
      auto pos=x.place[r.base+hash64(i)%r.len];Shape p;p.unpack(a,pos);validate(p);
      for(auto j:faces.maps(faces.get(p.x),faces.get(p.y),r.key)){
          auto q=change(p,j,0);
          assert(q.x==faces.board[r.key>>21]&&q.y==faces.board[r.key&((1<<21)-1)]);
          validate(q);
          auto v=change(q,0,j);assert(v.plane==p.plane);m++;
      }
   }
   cout<<"tested "<<n<<" ops "<<m<<" s "<<seconds()<<endl;
}
