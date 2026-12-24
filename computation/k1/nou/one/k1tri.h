#pragma once
#include "k1index.h"
namespace dy{
using namespace dual;
struct Sig{U h,x,y;};
U refl(U p,int s){
   U z=0;
   while(p){
     int t=pop(p),i=t/7,j=t%7;
     if(s&1)i=md(1-i);if(s&2)j=md(1-j);if(s&4)swap(i,j);
     z|=bit(i*7+j);
   }
   return z;
}
Sig sig(U p){
   Sig g{};
   for(int i=0;i<4;i++){
      U x=hash64(refl(p,i)),y=hash64(refl(p,i|4));
      g.h+=x+y;g.x+=i&1?0-x:x;g.y+=i&2?0-y:y;
   }
   return g;
}
U fuse(Sig a,Sig c,Sig d){
  return hash64(a.h+c.h+d.h+(a.x*d.y+a.y*c.y+c.x*d.x)*0x9e3779b97f4a7c15ULL);
}
void invariant(array<U,3> h){
   U a=fuse(sig(h[0]),sig(h[1]),sig(h[2]));
   array<int,3> p{0,1,2};
   do{for(int signs=0;signs<8;signs++){
      Sig out[3];
      for(int i=0;i<3;i++){
         int l=i?0:1,r=i==2?1:2;
         int s=((signs>>p[l])&1)+2*((signs>>p[r])&1);
         U v=refl(h[p[i]],p[l]>p[r]?((s>>1)|((s&1)<<1)|4):s);
         out[i]=sig(v);
      }
      assert(a==fuse(out[0],out[1],out[2]));
   }}while(next_permutation(p.begin(),p.end()));
}
constexpr U bits=U(1)<<35,mask=bits-1;
vector<U> bloom;
void put(U x){
   bloom[(x&mask)>>6]|=bit(x&63);
   x=hash64(x);bloom[(x&mask)>>6]|=bit(x&63);
}
bool contains(U x){
   if(!(bloom[(x&mask)>>6]&bit(x&63)))return false;
   x=hash64(x);return (bloom[(x&mask)>>6]&bit(x&63));
}
void read_(){
   ifstream f("k1.bloom",ios::binary);assert(f);
   load(bloom,f);assert(bloom.size()==bits/64&&f.peek()==-1);
}
}
namespace dy{
struct Hit{
   I unit,pos;
   uint8_t slot,op,inv,zero;
};
static_assert(sizeof(Hit)==12);
struct Trio{
   Grid a{},b{},c{};
   I x,y;
   int h[7],v;
   Sig sa[7],sb[7];
   void reshape(Grid&p,const Grid&g,int slot){
      int j=slot%7;
      for(int i=0;i<7;i++)for(U w=g[i];w;){
          int z=pop(w),k=z/7,d=z%7;
          if(slot>=7)swap(k,d);
          p[d]|=bit(7*i+md(k-j));
      }
   }
   void fill(const First&aa,const Grid&bb,int slot,bool fill_sig=true){
      reshape(a,aa.a,slot);reshape(b,bb,slot);
      x=faces.get(aa.x.mask[slot/7][slot%7]);
      Co y0;y0.form(bb);y=faces.get(y0.mask[slot/7][slot%7]);assert(x&&y);
      if(fill_sig)for(int i=0;i<7;i++){
         sa[i]=sig(a[i]|a[nx(i)]);sb[i]=sig(b[i]|b[nx(i)]);
      }
   }
   int check(const Shape&p){
      assert(p.x==faces.board[x]&&p.y==faces.board[y]);c=p.plane;
      v=0;
      for(int i=0;i<7;i++){
         h[i]=pc(a[i])+pc(b[i]&~U(16383))+pc(c[i]&~(U(16383)|3*b0));
         if(h[i]>16)return 0;
         v+=h[i];
      }
      for(int i=0;i<7;i++)if(h[i]+h[nx(i)]<v-53)return 1;
      return 2;
   }
   int ask(){
      for(int i=0;i<7;i++)if(!contains(fuse(sa[i],sb[i],sig(c[i]|c[nx(i)]))))return 2+i;
      return 9;
   }
   void replay(const Sides&db,const Hit&z){
      assert(z.unit<db.pairs.size()&&z.slot<14&&z.op<112&&z.inv<112);
      auto e=db.pairs[z.unit];fill(db.firsts[e.src],db.second(e),z.slot,false);
      Shape q;q.unpack(db.atlas,z.pos);auto t=change(q,z.op,z.inv);validate(t);assert(check(t)==2);
   }
};
}
