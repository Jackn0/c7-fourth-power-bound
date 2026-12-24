#include "k1basis.h"
#define main oldpeel
#include "k0peel.cpp"
#undef main
int main() {
   seed();Atlas db;db.fill();generate(db);
   for(int d=1;d<=2;d++) {
      vector<array<unsigned char,3>> used(db.a.size());fill(removed.begin(),removed.end(),false);
      for(auto &t:catalog)t.n=t.roots.size();
      int remain=db.a.size();L total=0,recs=0,largest=0,peak=0;Stat stats[11]{};
      ofstream out("rank"+to_string(d)+".csv");
      out<<"step,id,size,board,stabilizer,occurrences,anchors,examinations\n";
      for(int j=0;j<(int)catalog.size();j++) {
         int selected=-1;L best=LLONG_MAX;
         for(int i=0;i<(int)catalog.size();i++)if(catalog[i].n && catalog[i].n*catalog[i].sym<best)best=catalog[i].n*catalog[i].sym,selected=i;
         if(selected==-1)break;
         auto&t=catalog[selected];L n=t.n;I fresh=0;
         for(I code:t.roots)if(!removed[code/21]) {
            int w=code/21,v=code%21/7;
            if(++used[w][v]>d) {
               for(int k=0;k<21;k++) {
                  auto& c=catalog[incident[w][k]];
                  if(c.n && incident[w][k]!=selected)c.n--;
               }
               removed[w]=true;remain--;fresh++;
            }
         }
         t.n=0;
         L pairs=n*(n+1)/2*t.sym;
         int r=pc(t.low);
         auto&z=stats[r];z.groups++;z.shape+=fresh;z.cases+=n;z.total+=pairs;z.peak=max<L>(z.peak,n);z.big=max(z.big,pairs);total+=pairs;recs+=n;largest=max(largest,pairs);peak=max(peak,n);
         out<<j<<","<<selected<<","<<r<<","<<t.low<<","<<t.sym<<","<<n<<","<<fresh<<","<<pairs<<"\n";
      }
      assert(!remain);
      for(int r=4;r<=10;r++){
         auto&t=stats[r];
         cout<<"d "<<d<<" r "<<r<<" masks "<<t.groups<<" deleted "<<t.shape<<" faces "<<t.cases<<" count "<<t.total<<" peak "<<t.peak<<" most "<<t.big<<endl;
      }
      cout<<"d "<<d<<" total "<<total<<" recs "<<recs<<" peak "<<peak<<" max "<<largest<<" cpu "<<seconds()<<endl;
   }
}
