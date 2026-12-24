#pragma once
#include "duallib.h"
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
   ifstream f("duo.bloom",ios::binary);assert(f);
   load(bloom,f);assert(bloom.size()==bits/64&&f.peek()==-1);
}
}
