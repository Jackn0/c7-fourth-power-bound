#pragma once
#include "k1basis.h"
namespace dual{
struct Link{
    K key;I next,base,len,used;
};
constexpr I NHASH=I(1)<<26;
struct Index{
   vector<I> bucket,place;
   vector<Link> vals;
   I get(K k)const{
      I i=bucket[hash64(k)&(NHASH-1)];
      while(i&&vals[i].key!=k)i=vals[i].next;
      return i;
   }
   I getset(K k){
      auto&t=bucket[hash64(k)&(NHASH-1)];
      I i=t;
      while(i&&vals[i].key!=k)i=vals[i].next;
      if(!i){
         i=vals.size();vals.push_back({k,t,0,0,0});t=i;
      }
      vals[i].len++;
      return i;
   }
   void build(Atlas&a){
      bucket.resize(NHASH);vals.reserve(25000000);vals.push_back({});
      I n=a.a.size()*147;
      vector<I> temp(n);I at=0;
      auto fn=[&](K k,I pos,I x,I y){
          assert(at==pos);temp[at++]=getset(k);
          if(at%50000000==0)cout<<"added "<<at<<" keys "<<vals.size()<<" s "<<seconds()<<endl;
      };
      a.scan(fn,1);
      assert(n==at);I offset=0,mx=0;
      for(auto&r:vals){
         r.base=offset;offset+=r.len;mx=max(mx,r.len);
      }
      assert(offset==n);place.resize(n);
      cout<<"keys "<<vals.size()-1<<" n "<<n<<" max "<<mx<<" sec "<<seconds()<<endl;
      for(I j=0;j<n;j++){
         auto&r=vals[temp[j]];place[r.base+r.used++]=j;
      }
      temp.clear();temp.shrink_to_fit();
      for(auto&r:vals)assert(r.used==r.len);
      cout<<"placed "<<seconds()<<endl;
   }
   void open_(){
      ifstream f("k1.index",ios::binary);assert(f);
      load(bucket,f);load(vals,f);load(place,f);assert(f.peek()==-1);
      assert(bucket.size()==NHASH&&place.size()==7266200*147);
   }
};
}
