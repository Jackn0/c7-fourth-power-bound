// Count labelled 3D sets by independent rows of the 7 x 7 torus.
// No file inputs; computed totals don't enter as stopping conditions.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using U=uint64_t;using V=array<int,7>;
constexpr U full=(1ULL<<49)-1;
U farMask[49],place[392][49];int n=0;
int plus7(int a){return(a+14)%7;}
U rotateMask(U x,int j){
 U y=0;while(x){int i=countr_zero(x);x&=x-1;y|=place[j][i];}return y;
}
template<class F>void each(U pool,U x,U free,int size,F&fn){
 fn(x,free,size);
 while(pool){
   int i=countr_zero(pool);pool&=pool-1;
   each(pool&farMask[i],x|(1ULL<<i),free&farMask[i],size+1,fn);
 }
}
struct Move{int id;int weight;};
struct Choices{int off,sz;};
struct Node{U region;int top=0;Choices to[9]{};};
vector<Node>g;vector<Move>edges;
unordered_map<U,int>num;
vector<pair<U,vector<int>>> bases;
vector<U>ten;
int lookup(U m){auto it=num.find(m);assert(it!=num.end());return it->second;}
void init(){
 for(int i=0;i<49;i++){
    int a=i/7,b=i%7;
    U w=full;
    for(int r=-1;r<=1;r++)for(int s=-1;s<=1;s++)w^=1ULL<<(7*plus7(a+r)+plus7(b+s));
    farMask[i]=w;
    for(int j=0;j<392;j++){
       int p=j/49,c=a,d=b;
       if(p&1)swap(c,d);
       if(p&2)c=-c;if(p&4)d=-d;
       place[j][i]=1ULL<<(7*plus7(c+j/7%7)+plus7(d+j%7));
    }
 }
 U cnt[12]{};
 auto save=[&](U x,U r,int k){
   assert(k<=10);cnt[k]++;
   if(k==10)ten.push_back(x);
   if(k>=2&&k<=8&&num.emplace(r,n).second){g.push_back(Node{r});n++;}
 };
 each(full,0,full,0,save);
 cout<<"2D";for(U k:cnt)cout<<" "<<k;cout<<" residual masks "<<n<<endl;
 for(U x:ten){
    U best=x;vector<int>ops;
    for(int j=0;j<392;j++){
       U z=rotateMask(x,j);
       if(z<x){best=z;break;}if(z==x)ops.push_back(j);
    }
    if(best==x)bases.push_back({x,ops});
 }
 vector<int>jobs(n);iota(jobs.begin(),jobs.end(),0);sort(jobs.begin(),jobs.end(),[&](int a,int b){return popcount(g[a].region)>popcount(g[b].region);});
 vector<vector<Move>>bins(4);
 #pragma omp parallel num_threads(4)
 {
   int thread=omp_get_thread_num();vector<int>lists[9];
   auto&dst=bins[thread];
   #pragma omp for schedule(dynamic,16)
   for(int i=0;i<n;i++){
      int r=jobs[i];auto&z=g[r];
      auto next=[&](U,U v,int k){
         assert(k<=8);
         if(k>=2){lists[k].push_back(lookup(v));z.top=max(z.top,k);}
      };
      each(z.region,0,full,0,next);
      for(int k=2;k<=z.top;k++){
         auto&ls=lists[k];sort(ls.begin(),ls.end());
         int start=dst.size();
         for(int j=0,l;j<ls.size();j=l){
            for(l=j+1;l<ls.size()&&ls[l]==ls[j];l++);
            dst.push_back({ls[j],l-j});
         }
         assert(start<(1<<28));
         z.to[k]={start+(thread<<28),int(dst.size())-start};ls.clear();
      }
   }
 }
 int base=0,off[4];
 for(int i=0;i<4;i++){
   off[i]=base;base+=bins[i].size();
 }
 edges.reserve(base);
 for(auto&v:bins){edges.insert(edges.end(),v.begin(),v.end());vector<Move>().swap(v);}
 for(auto&z:g)for(int j=2;j<=z.top;j++){
    int b=z.to[j].off;z.to[j].off=off[b>>28]+(b&((1<<28)-1));
 }
 cout<<"edges "<<edges.size()<<" bases "<<bases.size()<<endl;
}
inline int countLast(U w,int k){
  int t=0;
  while(popcount(w)>=k){
    if(k==1)return t+popcount(w);
    int i=countr_zero(w);w&=w-1;
    t+=countLast(w&farMask[i],k-1);
  }
  return t;
}
constexpr int C=1<<19;
struct Item{U key=0,val=0;};
struct Count{
 vector<Item> memo=vector<Item>(C);
 V a{};
 U calls=0;
 U visit(int lo,int hi,int u,int v){
    if(lo==hi)return countLast(g[u].region&g[v].region,a[lo]);
    if(g[u].top<a[lo]||g[v].top<a[hi])return 0;
    U key=U(u)+(U(v)<<22)+(U(lo)<<44)+(U(hi)<<48);
    assert((u|v)<(1<<22));
    Item &save=memo[(key*0x9e3779b97f4a7c15ULL)>>45];
    if(save.key==key)return save.val;
    calls++;
    auto x=g[u].to[a[lo]],y=g[v].to[a[hi]];
    bool flip=x.sz>y.sz;if(flip)swap(x,y);
    U ans=0;
    if(lo+1==hi){
        U right=g[flip?u:v].region;int b=a[flip?lo:hi];
        for(int j=x.off;j<x.off+x.sz;j++){
          auto r=edges[j];U w=g[r.id].region&right;
          if(popcount(w)>=b)ans+=U(r.weight)*countLast(w,b);
        }
    }else for(int j=x.off;j<x.off+x.sz;j++){
       auto r=edges[j];
       auto cnt=flip?visit(lo,hi-1,u,r.id):visit(lo+1,hi,r.id,v);
       ans+=r.weight*cnt;
    }
    save={key,ans};return ans;
 }
};
U neighborsOff(U s){U w=full;while(s){w&=farMask[countr_zero(s)];s&=s-1;}return w;}
using Split=array<int,3>;
vector<Split>splits[9];
void precompute(){
 for(auto &[m,ops]:bases)for(U s=m;s;s=(s-1)&m){
    int c=popcount(s);if(c<2||c>8)continue;
    int stab=0;
    for(auto h:ops){
       U z=rotateMask(s,h);if(z<s){stab=0;break;}if(z==s)stab++;
    }
    if(stab)splits[c].push_back({lookup(neighborsOff(m^s)),lookup(neighborsOff(s)),392/stab});
 }
 for(int j=2;j<=8;j++){
    U sum=0;for(auto v:splits[j])sum+=v[2];
    cout<<"first "<<j<<" leaders "<<splits[j].size()<<" labelled "<<sum<<endl;
 }
}
map<V,int>profile[36];
void make(V a,int left,int i){
 if(i==7){
   if(a[0]+a[6]>10||left>3||left<0)return;
   V best{};V word{};
   for(int k=0;k<7;k++)for(int s:{-1,1}){
      V z;for(int p=0;p<7;p++)z[p]=a[plus7(k+p*s)];
      V key={z[0]+z[1],max(z[1]+z[2],z[6]+z[0]),min(z[1]+z[2],z[6]+z[0]),z[0],z[1],z[3],z[4]};
      if(key>best||(key==best&&z>word)){best=key;word=z;}
   }
   assert(best[0]==10);
   profile[35-left][word]++;return;
 }
 for(int j=2;j<=8;j++)if((!i||a[i-1]+j<=10)){
   a[i]=j;make(a,left+5-j,i+1);
 }
}
int main(int argc,char**argv){
 double t=omp_get_wtime();assert(argc==3);
 init();precompute();make({},0,0);
 cout<<"made "<<omp_get_wtime()-t<<endl;
 for(int k=35;k>=32;k--){
   U sum=0;int seq=0;
   for(auto [a,mult]:profile[k]){
     U val=0,tries=0;seq++;
     if(k==32&&(seq-1)%atoi(argv[1])!=atoi(argv[2]))continue;
     auto&ss=splits[a[0]];
     #pragma omp parallel num_threads(4) reduction(+:val,tries)
     {
       Count c;c.a=a;
       #pragma omp for schedule(dynamic)
       for(int j=0;j<ss.size();j++){
          auto [u,v,w]=ss[j];val+=w*c.visit(2,6,u,v);
       }
       tries+=c.calls;
     }
     cout<<"count "<<k<<" "<<seq<<" ";for(int d:a)cout<<d;
     cout<<" "<<mult<<" "<<val<<" "<<val*mult<<" states "<<tries<<" elapsed "<<omp_get_wtime()-t<<endl;
     sum+=val*mult;
   }
   cout<<"end "<<k<<" classes "<<seq<<" mass "<<sum<<endl;
 }
}
