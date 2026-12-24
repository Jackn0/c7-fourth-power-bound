#pragma once
#include "gpu.h"
#include "cardgen.h"
namespace bench {
struct Bank {
   vector<search::Coded> l,r;
   vector<I> keys;
   search::Group rec;
   void setup(const table::Store&gen,int h,int sym){
      auto&g=gen.db.list[h];
      int n=g.stock.size();
      rec.n=n;rec.h=h;assert(n<=int(search::MAXREC));
      l.resize(n);r.resize(n);
      vector<Lite>a(n),b(n);
      #pragma omp parallel for schedule(static)
      for(int i=0;i<n;i++){
         Grid p=gen.db.restore(g.stock[i],-1);assert((p[0]|p[1])==g.low);
         a[i].form(p,gen.db,h,2);
         for(auto&z:p)z=act(z,sym);
         b[i].form(p,gen.db,h,2);
         assert((p[0]|p[1])==g.low);
         l[i].z=a[i].z;r[i].z=b[i].z;
         l[i].low=a[i].early;r[i].low=b[i].early;
      }
      auto gather=[&](int k,vector<Lite>&v,vector<search::Coded>&out){
         static vector<pair<I,H>> st(search::NFACE);
         static I stamp=0;
         I start=keys.size();stamp++;keys.push_back(0);
         for(int i=0;i<n;i++){
            if(v[i].early>>k&1){out[i].a[k]=0;continue;}
            I q=v[i].face[k];auto&s=st[q];
            if(s.first!=stamp){
              assert(keys.size()-start<65536);
              s={stamp,H(keys.size()-start)};keys.push_back(q);
            }
            out[i].a[k]=s.second;
         }
         return I(keys.size()-start);
      };
      keys.clear();U offset=0;
      for(int k=0;k<14;k++){
         auto&row=rec.p[k];row.base=offset;
         row.left=keys.size();row.nx=gather(k,a,l);row.right=keys.size();row.ny=gather(k,b,r);
         offset+=U(row.nx)*row.ny;assert(offset<=search::MAXMEL);
      }
      rec.slots=offset;rec.indices=keys.size();assert(keys.size()<=search::MAXIDX);
   }
};
struct Setup {
   table::Store st;
   vector<search::Face> face;
   vector<search::Hash> hash_;
   unique_ptr<Card[]> cards;
   search::Pack p;
   static I hashSlot(U key) {
      return I((key^(key>>18))*0xbca24739U)&(search::HASH_SIZE-1);
   }
   void start(){
      st.init(2);
      cards.reset(new Card[YIELD_LIMIT]);
      st.prep();
      st.produce(cards.get());
      st.panels.clear();st.panels.shrink_to_fit();
      st.changeId.clear();st.changeId.shrink_to_fit();
      st.marks.clear();st.marks.shrink_to_fit();
      L below=0;
      #pragma omp parallel for schedule(dynamic,4000) reduction(+:below)
      for(I i=1;i<NUM_Q;i++){
         auto&s=st.span[i];s.high=cards[s.base].p[7]&4095;
         I last=4096;
         for(I j=s.base;j<s.end;j++){
            I r=cards[j].p[7]&4095;assert(r<=last&&r<st.db.list.size());last=r;below+=r<3600;
         }
      }
      cout<<"validated "<<below<<" sec "<<table::elapsed()<<endl;
      face.resize(search::NFACE);
      #pragma omp parallel for schedule(dynamic,10000)
      for(I i=1;i<search::NFACE;i++){
         auto&z=faces.desc[i];auto&m=face[i];m.small=z.small;m.valid=z.valid;
         for(int k=0;k<14;k++)m.operation[k]=z.ortho[k]|(((st.flips[i]>>(k*2))&1)?0:1u<<21);
      }
      hash_.resize(search::HASH_SIZE);
      I peak=0;
      for(I i=1;i<st.span.size();i++){
          auto k=st.ix.vals[i].key;assert(k);
          I start=hashSlot(k),pos=start;
          while(hash_[pos].key){assert(hash_[pos].key!=k);pos=(pos+1)&(search::HASH_SIZE-1);}
          peak=max(peak,(pos-start)&(search::HASH_SIZE-1));hash_[pos]={k,i,st.span[i].high};
      }
      cout<<"hashed "<<peak<<" sec "<<table::elapsed()<<endl;
      search::start(p,cards.get(),st.span.data(),st.off.data(),(const search::Map*)st.shift.data(),face.data(),hash_.data(),st.bytes);
      cout<<"allocated "<<table::elapsed()<<endl;
   }
};
}
