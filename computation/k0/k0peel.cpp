#include "k1basis.h"
using namespace dual;
using H=uint16_t;
struct item{
  U low;
  I sym=0,n=0;
  vector<I> roots;
};
vector<item> catalog;
vector<array<H,21>> incident;
vector<H> type_;
vector<bool> removed;
void generate(const Atlas&a){
   type_.resize(faces.board.size(),USHRT_MAX);I vis=0;
   for(I i=1;i<type_.size();i++)if(type_[i]==USHRT_MAX){
      U v=faces.board[i],low=v;I sym=0;assert(catalog.size()<USHRT_MAX);
      for(int j=0;j<392;j++){
         U x=act(v,j);I k=faces.get(x);assert(k);
         type_[k]=catalog.size();low=min(low,x);sym+=x==v;
      }
      assert(sym>0&&392%sym==0);
      vis+=392/sym;catalog.push_back({low,sym});
   }
   assert(vis+1==faces.board.size());
   cout<<"orbits "<<catalog.size()<<" visited "<<vis<<" sec "<<seconds()<<endl;
   incident.resize(a.a.size());removed.resize(a.a.size());
   vector<int> count(11);
   for(I i=0;i<a.a.size();i++){
      TrioGrid g(a.a[i]);int least=11;
      for(int j=0;j<3;j++)for(int k=0;k<7;k++){
         U p=g.m[j][k]|g.m[j][nx(k)];I q=faces.get(p);assert(q);
         H h=type_[q];incident[i][7*j+k]=h;auto&t=catalog[h];
         t.n++;t.roots.push_back(i*21+7*j+k);
         least=min(least,pc(p));
      }
      count[least]++;
   }
   cout<<"smallest";for(I x:count)cout<<" "<<x;cout<<" time "<<seconds()<<endl;
}
struct Stat{L groups=0,shape=0,cases=0,total=0,peak=0,big=0;};
void peel(string name,int rule){
   Stat stats[11];I m=0;ofstream out(name+".csv");assert(out);
   L total=0;
   out<<"step,id,size,board,stabilizer,occurrences,anchors,examinations\n";
   for(I j=0;j<catalog.size();j++){
      I selected=UINT32_MAX;L best=LLONG_MAX;
      for(I h=0;h<catalog.size();h++)if(catalog[h].n){
         auto&r=catalog[h];L cost=L(r.n)*r.sym;
         if(rule==1)cost+=L(pc(r.low))*1000000000000LL;
         if(rule==2)cost=L(r.n)*r.n*r.sym;
         if(cost<best)selected=h,best=cost;
      }
      if(selected==UINT32_MAX)break;
      auto&t=catalog[selected];I old=t.n,fresh=0;
      for(I i:t.roots)if(!removed[i]){
          removed[i]=true;fresh++;m++;
          for(H h:incident[i]){assert(catalog[h].n);catalog[h].n--;}
      }
      assert(!t.n);int r=pc(t.low);
      L pairs=L(old)*(old+1)/2*t.sym;
      auto&z=stats[r];z.groups++;z.shape+=fresh;z.cases+=old;z.total+=pairs;z.peak=max<L>(z.peak,old);z.big=max(z.big,pairs);total+=pairs;
      out<<j<<","<<selected<<","<<r<<","<<t.low<<","<<t.sym<<","<<old<<","<<fresh<<","<<pairs<<"\n";
   }
   out.close();assert(out);assert(m==7266200);
   for(int r=4;r<=10;r++){
       auto&t=stats[r];
       cout<<"rule "<<rule<<" r "<<r<<" masks "<<t.groups<<" deleted "<<t.shape<<" faces "<<t.cases<<" count "<<t.total<<" peak "<<t.peak<<" most "<<t.big<<endl;
   }
   cout<<"rule "<<rule<<" total "<<total<<" cpu "<<seconds()<<endl;
   for(auto&t:catalog)t.n=t.roots.size();
   fill(removed.begin(),removed.end(),false);
}
int main(){
   seed();Atlas a;a.fill();generate(a);
   for(int j:{0,1,2})peel("k0peel"+to_string(j),j);
}
