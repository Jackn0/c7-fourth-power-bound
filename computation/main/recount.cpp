// Independent of all search headers. Reads the three input tables on Zhongwei.
// Use exact 49-bit keys and all 2*14*14 isometries, including stabilizers.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
using namespace std;
using U=uint64_t;
using Chart=array<U,7>;
using Slots=array<int,21>;
struct Orb {
 U mask=0; int size=0,fix=0,ord=4000;
 int seen=0,used=0,cut=0; int need=-1,end=-1;
 U tally=0;
};
vector<Orb> orbs;
vector<int> line;
constexpr int L=(1<<23);
U keys[L];int rep[L];
int key(U m){
 int k=((m^(m>>22))*0x9e3779b97f4a7c15UL)>>(64-23);
 while(keys[k] && m!=keys[k])k=(k+1)&(L-1);
 return k;
}
int alt[392][49];int tablesize=0;
void group(){
 int i=0;
 for(int t=0;t<2;t++)for(int u=0;u<7;u++)for(int v=0;v<7;v++)
 for(int e:{1,-1})for(int f:{1,-1}){
  for(int z=0;z<49;z++){
   int a=z/7,b=z%7;
   if(t)swap(a,b);
   alt[i][z]=7*((7+u+e*a)%7)+(7+v+f*b)%7;
  }
  i++;
 }
 assert(i==392);
}
int code(U m){
 assert(m && !(m>>49));
 int k=key(m);
 if(keys[k])return rep[k];
 int cid=orbs.size();
 auto&o=orbs.emplace_back();o.mask=m;o.size=popcount(m);
 assert(4<=o.size&&o.size<=10);
 int n=0;
 for(auto &a:alt){
  U w=0;
  for(U x=m;x;x&=x-1)w|=U(1)<<a[countr_zero(x)];
  o.mask=min(o.mask,w);o.fix+=m==w;
  int p=key(w);
  if(!keys[p]){keys[p]=w;rep[p]=cid;n++;tablesize++;}
  assert(rep[p]==cid);
 }
 assert(o.fix*n==392 && tablesize<L/2);
 return cid;
}
void ranking(){
 ifstream f("rank2.csv");string s;assert(getline(f,s));
 while(getline(f,s)){
  replace(s.begin(),s.end(),',',' ');
  istringstream in(s);int h,id,b,g,num,c;U v,t;
  assert(in>>h>>id>>b>>v>>g>>num>>c>>t);
  int a=code(v);Orb&o=orbs[a];
  assert(h==int(line.size())&&o.mask==v&&o.ord==4000&&o.size==b&&o.fix==g);
  o.ord=h;o.need=num;o.end=c;o.tally=t;line.push_back(a);
 }
 assert(line.size()==3904);
}
Slots project(const Chart&src,int want){
 // Directly distribute each point to its six incident strips in cyclic axis order.
 U face[21]={};int count=0;
 for(int i=0;i<7;i++)for(U w=src[i];w;w&=w-1){
  int p=countr_zero(w);assert(p<49);int x[]={i,p/7,p%7,i,p/7};count++;
  for(int j=0;j<3;j++){
   U b=U(1)<<(7*x[j+1]+x[j+2]);
   for(int a:{x[j],(x[j]+6)%7}){
    int pos=j*7+a;assert(!(face[pos]&b));face[pos]|=b;
   }
  }
 }
 assert(count==want);Slots s;
 for(int i=0;i<21;i++)s[i]=code(face[i]);
 return s;
}
void add(const Chart&src){
 auto s=project(src,32);
 int target=4000;
 for(int i=0;i<3;i++){
  int buf[7];
  for(int j=0;j<7;j++)buf[j]=orbs[s[7*i+j]].ord;
  sort(buf,buf+7);target=min(target,buf[2]);
 }
 assert(target<3904);orbs[line[target]].cut++;
 for(int j:s){
  Orb&o=orbs[j];o.seen++;
  if(o.ord<=target)o.used++;
 }
}
void nofull(){
 ifstream f("../../exact/catalog/all32.bin",ios::binary);assert(f);
 Chart a;int n=0;while(f.read((char*)a.data(),56)){add(a);n++;}
 assert(n==7266200&&f.eof()&&!f.gcount());
 U nt=0,ne=0,total=0;array<U,11> roots{},size{},pairs{},gr{},plain{},raw{};
 for(auto&o:orbs){
  int k=o.size;nt+=o.seen;
  U num=U(o.used)*(o.used+1)*o.fix/2;
  if(o.ord!=4000){
   assert(o.need==o.used&&o.end==o.cut&&o.tally==num);
   gr[k]++;size[k]+=o.used;roots[k]+=o.cut;pairs[k]+=num;total+=num;
  }
  else assert(!o.used);
  if(k<=6&&o.seen){
   assert(o.used==o.seen);
   plain[k]+=num;raw[k]+=o.seen;
   cout<<"low "<<k<<" "<<o.mask<<" "<<o.fix<<" "<<o.seen<<" "<<num<<"\n";
  }
  ne+=o.used;
 }
 assert(nt==7266200*21&&total==2122517397015ULL);
 for(int k=4;k<=10;k++){
  if(k<=6)assert(plain[k]==pairs[k]&&raw[k]==size[k]);
  cout<<"K0 "<<k<<" "<<gr[k]<<" "<<size[k]<<" "<<roots[k]<<" "<<pairs[k]<<"\n";
 }
 cout<<"slots "<<nt<<" used "<<ne<<" pairs "<<total<<" classes "<<orbs.size()<<" boards "<<tablesize<<endl;
}
void onefull(){
 ifstream f("catalog33.txt");assert(f);
 int row=0;array<array<U,11>,3>cost{},cnt{};string p;
 while(f>>p){
  Chart t{};
  for(int j=0;j<33;j++){
   if(j)assert(f>>p);
   assert(p.size()==3&&p.find_first_not_of("0123456")==string::npos);
   t[p[0]-'0']|=U(1)<<(7*(p[1]-'0')+p[2]-'0');
  }
  Slots s=project(t,33);array<array<pair<U,int>,7>,3> z;
  pair<U,int> best={UINT64_MAX,3};
  for(int i=0;i<3;i++){
   for(int j=0;j<7;j++){
    auto &o=orbs[s[7*i+j]];
    z[i][j]={U(o.seen)*o.fix,7*i+j};
   }
   sort(z[i].begin(),z[i].end());
   best=min(best,make_pair(z[i][0].first+z[i][1].first+z[i][2].first,i));
  }
  for(int j=0;j<3;j++){
   auto [u,y]=z[best.second][j];auto&o=orbs[s[y]];
   int k=o.size;assert(k==8||k==9);
   cnt[j][k]++;cost[j][k]+=u;
   cout<<"task "<<row<<" "<<j<<" "<<y<<" "<<o.mask<<" "<<o.seen<<" "<<o.fix<<" "<<u<<"\n";
  }
  row++;
 }
 U total=0;
 for(int j=0;j<3;j++)for(int k:{8,9}){
  total+=cost[j][k];
  cout<<"K1 "<<j<<" "<<k<<" "<<cnt[j][k]<<" "<<cost[j][k]<<"\n";
 }
 cout<<"rows "<<row<<" pairs "<<total<<endl;
 assert(row==1016 && total==1427796419);
}
int main(){group();ranking();nofull();onefull();cout<<"PASS\n";}
