#include "freecheck.h"
using namespace term;
int main(){
    DB db;db.make();Gauge count;
    ifstream idx("freeGroups.txt");assert(idx);
    ofstream all("freePairs.bin",ios::binary);assert(all);
    I h,old=0;U n,p,q;int groups=0;
    while(idx>>h>>n>>p>>q){
       assert(h<3904&&(!groups||h>old));old=h;
       ifstream f("front/h"+to_string(h)+".bin",ios::binary);assert(f);
       vector<Unit> v(n);if(n)assert(f.read((char*)v.data(),16*n));assert(f.peek()==-1);
       vector<Unit> out;
       Gauge t;
       #pragma omp parallel
       {
          FreeCheck solver(db);solver.maxtrial=20000000;
          #pragma omp for schedule(dynamic,4)
          for(I i=0;i<n;i++){
             assert(v[i].h==h);
             if(solver.run(v[i])){
                #pragma omp critical
                out.push_back(v[i]);
             }
          }
          #pragma omp critical
          t.add(solver.g);
       }
       sort(out.begin(),out.end());
       assert(t.pair==n&&out.size()==t.hit+t.hard&&out.size()<=p+q&&t.hit==t.possible);
       if(!out.empty())all.write((char*)out.data(),out.size()*16);
       assert(all);count.add(t);groups++;
       cout<<"end h "<<h<<" n "<<n<<" bound "<<p+q<<" held "<<out.size()<<" cumulative "<<count.hit+count.hard<<" elapsed "<<elapsed()<<endl;
    }
    all.close();assert(all&&idx.eof());
    cout<<"done groups "<<groups;count.print();cout<<" elapsed "<<elapsed()<<endl;
}
