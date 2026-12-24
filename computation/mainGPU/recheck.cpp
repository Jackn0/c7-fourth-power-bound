#include "stage.h"
#include <sys/resource.h>
using namespace bench;
struct Totals {U count=0,keep=0,left=0;};
vector<Totals> original(){
   ifstream f("../k0/prod.log");assert(f);
   vector<Totals> y;string s;
   while(getline(f,s))if(s.compare(0,6,"end h ")==0){
     istringstream a(s);
     string token;int h,r,st,n;Totals t;
     assert(a>>token>>token>>h>>token>>r>>token>>st>>token>>n>>token>>t.count>>token>>t.keep>>token>>t.left);
     assert(t.count==U(n)*(n+1)*st/2 && h==int(y.size())&&r>=4&&r<=10&&t.count>=t.keep&&t.keep>=t.left);
     y.push_back(t);
   }
   return y;
}
int main(int argc,char**argv){
   assert(argc==3);
   int lo=atoi(argv[1]),hi=atoi(argv[2]);auto expected=original();
   assert(0<=lo&&lo<hi&&hi<=int(expected.size())&&hi<=3904);
   Stage x;
   x.start();
   x.s.cards.reset();x.s.hash_.clear();x.s.hash_.shrink_to_fit();
   x.s.st.ix.place.clear();x.s.st.ix.place.shrink_to_fit();
   struct rusage rs{};getrusage(RUSAGE_SELF,&rs);
   cout<<"host highwater KiB "<<rs.ru_maxrss<<" at "<<table::elapsed()<<endl;
   int previous=-1;
   U count=0,pass=0,last=0;
   for(int h=lo;h<hi;h++){
     Totals n;
     auto&group=x.s.st.db.list[h];
     ifstream f("../k0/front/h"+to_string(h)+".bin",ios::binary);assert(f);
     int cut=h-h%32;
     if(cut!=previous){
        previous=cut;search::rebuild(x.s.p,cut,x.s.st.bytes);
     }
     assert(is_sorted(group.sym.begin(),group.sym.end()));
     for(int label:group.sym){
        x.begin(h,label);
        I size=x.v.rec.n;
        for(I begin=0;begin<size;){
           // The memory bound is on the full rectangle, not on a predicted
           // number of hits. These cuts intentionally differ from the producer's.
           I rows=min({I(60000),size-begin,I(14942232)/(size-begin)});
           assert(rows);
           search::Run r{};x.run(begin,begin+rows,{0,0,cut},r);
           n.count+=r.total;n.keep+=r.keep;n.left+=r.hard;
           for(I j=0;j<r.hard;j++){
             Unit old;assert(f.read((char*)&old,sizeof(old)));
             if(old.h!=I(h)||old.op!=I(label)||old.i!=x.out[j].i||old.j!=x.out[j].j){
                cerr<<"first disagreement "<<h<<" "<<label<<" "<<x.out[j].i<<" "<<x.out[j].j
                    <<" vs "<<old.h<<" "<<old.op<<" "<<old.i<<" "<<old.j<<endl;
                return 2;
             }
           }
           begin+=rows;
        }
     }
     assert(f.peek()==-1&&f.eof()&&!f.bad());
     const auto &ref=expected[h];
     assert(ref.count==n.count&&ref.keep==n.keep&&ref.left==n.left);
     count+=n.count;pass+=n.keep;last+=n.left;
     cout<<"match "<<h<<" "<<n.count<<" "<<n.keep<<" "<<n.left<<" totals "<<count<<" "<<pass<<" "<<last<<" sec "<<table::elapsed()<<endl;
   }
   if(lo==0&&hi==3904)assert(count==2122517397015ULL&&pass==473599837840ULL);
   getrusage(RUSAGE_SELF,&rs);
   cout<<"verified "<<lo<<" "<<hi<<" pairs "<<count<<" keep "<<pass<<" exact "<<last<<" KiB "<<rs.ru_maxrss<<" sec "<<table::elapsed()<<endl;
}
