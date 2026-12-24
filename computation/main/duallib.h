#pragma once
#include "dual.h"
namespace dual{
template<class T>void load(vector<T>&v,ifstream&f){
   K n;assert(f.read((char*)&n,8));assert(n<600000000);v.resize(n);
   assert(f.read((char*)v.data(),n*sizeof(T)));
}
template<class T>void save(const vector<T>&v,ofstream&f){
   K n=v.size();f.write((char*)&n,8);f.write((char*)v.data(),n*sizeof(T));assert(f);
}
double seconds(){return double(clock())/CLOCKS_PER_SEC;}
struct Catalog:Census{
   Atlas atlas;
   vector<K> keyid;
   vector<I> offsets,place;
   void init_(){
      setup();ifstream f("dual.bank",ios::binary);assert(f);
      load(records,f);load(asks,f);load(replies,f);load(keyid,f);assert(f.peek()==-1);
      for(I i=1;i<keyid.size();i++)code.emplace(keyid[i],i);
      atlas.fill();
   }
   void build(){
      offsets.resize(keyid.size()+1);
      partial_sum(replies.begin(),replies.end(),offsets.begin()+1);
      cout<<"offsets "<<offsets.size()<<" points "<<offsets.back()<<" s "<<seconds()<<endl;
      place.resize(offsets.back());vector<I> next=offsets;
      auto emit=[&](K k,I id,I x,I y){
         auto it=code.find(k);if(it==code.end())return;I i=it->second;
         assert(next[i]<offsets[i+1]);place[next[i]++]=id;
      };
      atlas.scan(emit,1);
      assert(next.back()==place.size());
      for(I i=1;i<keyid.size();i++)assert(next[i]==offsets[i+1]);
      ofstream out("dual.index",ios::binary);assert(out);save(offsets,out);save(place,out);
      out.close();assert(out);
      cout<<"stored "<<place.size()<<" s "<<seconds()<<endl;
   }
   void open_(){
      ifstream f("dual.index",ios::binary);assert(f);load(offsets,f);load(place,f);
      assert(f.peek()==-1&&offsets.back()==place.size()&&offsets.size()==keyid.size()+1);
      for(I i=0;i<keyid.size();i++)assert(offsets[i+1]-offsets[i]==replies[i]);
   }
};
struct Shape{
   // P is a 32 window perpendicular to the two 33 axes. Its coordinates
   // are A,B,Z. plane[d] is a mask on A x B. Strips on A,B give x,y.
   Grid plane{};
   U x=0,y=0;
   Shape()=default;
   void put(int i,int j,int d){
      assert(!(plane[d]&bit(7*i+j)));plane[d]|=bit(7*i+j);
      if(i<2)x|=bit(7*j+d);if(j<2)y|=bit(7*i+d);
   }
   void unpack(const Atlas&db,I index){
      I t=index/147;int z=index/49%3,u=index/7%7,v=index%7;
      const Grid&g=db.a[t];
      for(int i=0;i<7;i++)for(U m=g[i];m;){
          int r=pop(m),a[5]={i,r/7,r%7,i,r/7};
          put(md(a[z+1]-u),md(a[z+2]-v),a[z]);
      }
   }
   int operation(K k)const{
      I a=faces.get(x),b=faces.get(y);
      assert(a&&b&&faces.orbit(a,b)==k);
      return faces.maps(a,b,k).front();
   }
};
void forward(int& i,int&j,int&d,int op){
   if(op&4)swap(i,j);if(op&1)i=md(1-i);if(op&2)j=md(1-j);
   d=md(op/8%7+(op/8>=7?-d:d));
}
void backward(int& i,int&j,int&d,int op){
   d=md((op/8>=7?-1:1)*(d-(op/8%7)));
   if(op&2)j=md(1-j);if(op&1)i=md(1-i);if(op&4)swap(i,j);
}
Shape change(const Shape&s,int f,int inv){
   Shape w;
   for(int d=0;d<7;d++)for(U v=s.plane[d];v;){
      int t=pop(v),x=t/7,y=t%7,z=d;
      forward(x,y,z,f);backward(x,y,z,inv);w.put(x,y,z);
   }
   return w;
}
void validate(const Shape&q){
   int tot=0;
   for(int d=0;d<7;d++)for(U m=q.plane[d];m;){
      int v=pop(m);tot++;for(U t=m|q.plane[nx(d)];t;){
         int u=pop(t);assert(norm(u/7-v/7)>1||norm(u%7-v%7)>1);
      }
   }
   assert(tot==32);
}
}
