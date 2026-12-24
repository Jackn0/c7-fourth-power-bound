// Independent orientation normal form. No inclusion of catalogue or solver code.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
using U=uint64_t;using I=uint32_t;using Board=array<U,7>;
struct Orientation{
 int to[7];
 I signature;
};
int coord[343][3];U halo[49];Orientation orientation[14];
int mod(int i){return (i+14)%7;}
void prepare(){
 for(int i=0;i<343;i++){
   coord[i][0]=i/49;coord[i][1]=i/7%7;coord[i][2]=i%7;
 }
 for(int i=0;i<49;i++)for(int r=-1;r<=1;r++)for(int s=-1;s<=1;s++)halo[i]|=1ULL<<(7*mod(i/7+r)+mod(i%7+s));
 for(int k=0;k<14;k++)for(int v=0;v<7;v++)orientation[k].to[v]=mod((k<7?v:-v)+k%7);
}
struct Axis{
 I sig=0xffffffffU;int ops[2]{};int n=0;
 void analyse(const int *a){
    for(int b=0;b<14;b++){
       I t=0;
       for(int j=0;j<7;j++){assert(a[j]<=10);t|=I(a[j])<<(4*(6-orientation[b].to[j]));}
       if(t<sig)n=0,sig=t;
       if(t==sig){assert(n<2);ops[n++]=b;}
    }
    assert(n==1||n==2);
 }
};
struct Result{
 Board name;array<I,3> sig;int st;bool ext;
};
Result test(const Board&s,int size){
 int cnt[3][7]{};int x[34][3]{},n=0;U blocked[7]{};
 for(int i=0;i<7;i++){
    assert(s[i]<(1ULL<<49));
    for(U w=s[i];w;w&=w-1){
       int a=countr_zero(w);assert(n<size);
       assert(!(blocked[i]>>a&1));
       for(int j=-1;j<=1;j++)blocked[mod(i+j)]|=halo[a];
       for(int k=0;k<3;k++){int b=coord[49*i+a][k];cnt[k][b]++;x[n][k]=b;}
       n++;
    }
 }
 assert(n==size);bool ext=false;
 for(U m:blocked)if(popcount(m)!=49)ext=true;
 Axis a[3];
 for(int j=0;j<3;j++)a[j].analyse(cnt[j]);
 Board best;best.fill(~U(0));int stab=0;
 array<int,3>p{0,1,2};
 do{
    int r=p[0],s1=p[1],t=p[2];
    if(a[r].sig>a[s1].sig||a[s1].sig>a[t].sig)continue;
    for(int l=0;l<a[r].n;l++)for(int m=0;m<a[s1].n;m++)for(int h=0;h<a[t].n;h++){
       const auto &o=orientation[a[r].ops[l]],&b=orientation[a[s1].ops[m]],&c=orientation[a[t].ops[h]];
       Board w{};
       for(int j=0;j<n;j++)w[o.to[x[j][r]]]|=1ULL<<(7*b.to[x[j][s1]]+c.to[x[j][t]]);
       if(w<best)best=w,stab=0;
       stab+=w==best;
    }
 }while(next_permutation(p.begin(),p.end()));
 assert(stab>0&&16464%stab==0);
 return {best,{a[0].sig,a[1].sig,a[2].sig},stab,ext};
}
void audit(int m,int n){
 double t0=omp_get_wtime();
 string file="../../exact/catalog/all"+to_string(m)+".bin";
 ifstream f(file,ios::binary);assert(f);
 vector<Board>raw(n);assert(f.read((char*)raw.data(),n*sizeof(Board)));assert(f.peek()==-1);
 vector<Result>res(n);
 #pragma omp parallel for schedule(static) num_threads(4)
 for(int i=0;i<n;i++)res[i]=test(raw[i],m);
 map<I,U> freq;map<int,int>stabs;
 U total=0,ext=0,grow=0;
 for(int i=0;i<n;i++){
    auto&r=res[i];int w=16464/r.st;
    raw[i]=r.name;stabs[r.st]++;total+=w;
    if(r.ext)grow++,ext+=w;
    for(I j:r.sig)freq[j]+=w;
 }
 sort(raw.begin(),raw.end());assert(adjacent_find(raw.begin(),raw.end())==raw.end());
 if(m==33){
   ifstream x("catalog33.txt");vector<Board>txt;
   for(int i=0;i<n;i++){
       Board s{};
       for(int k=0;k<m;k++){
         string v;assert(x>>v&&v.size()==3&&v.find_first_not_of("0123456")==string::npos);
         s[v[0]-48]|=1ULL<<((v[1]-48)*7+v[2]-48);
       }
       txt.push_back(test(s,m).name);
   }
   string z;assert(!(x>>z));sort(txt.begin(),txt.end());assert(txt==raw&&ext==0);
   cout<<"matched 33 text catalogue"<<endl;
 }
 cout<<"size "<<m<<" classes "<<n<<" labelled "<<total<<" grow "<<grow<<" ext "<<ext<<endl;
 for(auto [k,v]:stabs)cout<<"stabilizer "<<k<<" entries "<<v<<endl;
 for(auto [k,v]:freq){
   assert(v%3==0);cout<<"profile "<<m<<" "<<hex<<k<<dec<<" "<<v/3<<endl;
 }
 cout<<"elapsed "<<omp_get_wtime()-t0<<endl;
}
int main(){static_assert(sizeof(Board)==56);prepare();audit(33,1016);audit(32,7266200);}
