// Independent upper bound for three dimensions. Standard C++ only. No files.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <array>
#include <bit>
using namespace std;
using U=uint64_t;
constexpr U ALL=(U(1)<<49)-1;
constexpr U bit(int i){return U(1)<<i;}
int pick(U&p){int v=countr_zero(p);p&=p-1;return v;}
U neighbourhood[49];
vector<U> singles,high;U all[12];
void catalog(U S,U pool){
 int c=popcount(S);assert(c<=10);all[c]++;
 if(c==4)singles.push_back(S);
 if(c==10)high.push_back(S);
 while(pool){
   int v=pick(pool);
   catalog(S|bit(v),pool&~neighbourhood[v]);
 }
}
U canonical(U S){
 U m=S;
 for(int t=0;t<=1;t++)for(int dx:{1,-1})for(int dy:{1,-1})
 for(int i=0;i<7;i++)for(int j=0;j<7;j++){
   U out=0;
   for(U v=S;v;){
     int k=pick(v),a=k/7,b=k%7;
     if(t)swap(a,b);
     out|=bit(7*((7+dx*a+i)%7)+(7+dy*b+j)%7);
   }
   if(out<m)return out;
 }
 return S;
}
U closed(U s){
 U x=0;while(s)x|=neighbourhood[pick(s)];return x;
}
vector<U> maximal(vector<U> in){
 sort(in.begin(),in.end(),[](U x,U y){return popcount(x)>popcount(y);});
 vector<U> out;
 for(U m:in)if(none_of(out.begin(),out.end(),[&](U n){return !(m&~n);}))out.push_back(m);
 return out;
}
int main(){
 for(int i=0;i<49;i++)for(int j=0;j<49;j++){
    int x=abs(i/7-j/7),y=abs(i%7-j%7);
    if((x<=1||x==6)&&(y<=1||y==6))neighbourhood[i]|=bit(j);
 }
 catalog(0,ALL);
 for(int k=0;k<=10;k++)cout<<"catalog "<<k<<" "<<all[k]<<endl;
 assert(high.size()==980);
 int rows=0;U tests=0,probes=0;
 for(U F:singles)if(canonical(F)==F){
    vector<U> choices;
    for(U H:high)choices.push_back(ALL^closed(H&closed(F)));
    auto A=maximal(choices);
    for(U B:choices)assert(any_of(A.begin(),A.end(),[&](U x){return !(B&~x);}));
    U pairs=0,positions=0;int peak=0;
    for(U x:A)for(U y:A)if(x<=y){
       U z=x|y;pairs++;peak=max(peak,popcount(z));
       if(popcount(z)<10)continue;
       for(U h:high){
          ++positions;
          if((h&~z)==0){
            cout<<"counterexample "<<F<<" "<<x<<" "<<y<<" "<<h<<endl;
            return 1;
          }
       }
    }
    tests+=pairs;probes+=positions;
    cout<<"row "<<rows++<<" face "<<F<<" choices "<<A.size()<<" pairs "<<pairs<<" tests "<<positions<<" peak "<<peak<<endl;
 }
 cout<<"complete rows "<<rows<<" pairs "<<tests<<" tests "<<probes<<" PASS"<<endl;
}
