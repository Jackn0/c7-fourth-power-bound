// Two 33-windows A,B of a hypothetical 112 code, and two perpendicular flat axes.
// With r=8 points in A int B, each complementary rectangle of two windows has size >=27.
// Canonicalise the common 2D mask under the dihedral actions and exchange of C,D.
#include<bits/stdc++.h>
using namespace std;
using L=long long;
using U=uint64_t;
using Row=array<int,7>;
using Grid=array<U,7>;
using Vec=array<int,3>;
using Pt=array<Vec,33>;
int pc(U x){return __builtin_popcountll(x);}
int pop(U&x){int v=__builtin_ctzll(x);x&=x-1;return v;}
U bit(int i){return U(1)<<i;}
int md(int x){return (x+70)%7;}
int nx(int x){return (x+1)%7;}
int norm(int x){return min(md(x),md(-x));}
int perm[392][49];
U act(U x,int t){U v=0;while(x)v|=bit(perm[t][pop(x)]);return v;}
void init(){
  for(int i=0;i<49;i++){
      int h=0;
      for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int u:{1,-1})for(int v:{1,-1})for(int flip:{0,1}){
         int x=i/7,y=i%7;if(flip)swap(x,y);
         perm[h++][i]=md(a+x*u)*7+md(b+y*v);
      }
  }
}
map<U,vector<Grid>> pairs;
map<array<int,3>,int> hist;
int total=0;
void read(string file,int r){
  ifstream f(file);assert(f);
  Pt d;string a;
  while(f>>a){
     for(int i=0;i<33;i++){
        if(i)assert(bool(f>>a));
        assert(a.size()==3);
        for(int j=0;j<3;j++){int v=a[j]-48;assert(0<=v&&v<7);d[i][j]=v;}
        for(int j=0;j<i;j++){
          bool ok=false;for(int k=0;k<3;k++)if(norm(d[i][k]-d[j][k])>=2)ok=true;
          assert(ok);
        }
     }
     total++;
     for(int g=0;g<3;g++)for(int t=0;t<7;t++){
        Grid x{};for(auto p:d)x[md(p[g]-t)]|=bit(7*p[(g+1)%3]+p[(g+2)%3]);
        U y=x[0]|x[1];int w=pc(y);assert(w>=6&&w<=10&&!(x[0]&x[1]));
        for(int h=0;h<7;h++){
           U rm=(U(127)<<(h*7))|(U(127)<<(nx(h)*7));
           int v=0;for(U z:x)v+=pc(z&rm);
           hist[{w,v,pc(y&rm)}]++;
        }
        if(w!=r)continue;
        U best=~U(0);int steps[392],n=0;
        for(int j=0;j<392;j++){
           U z=act(y,j);if(z<best)best=z,n=0;
           if(z==best)steps[n++]=j;
        }
        for(int j=0;j<n;j++){
           Grid a,b;
           for(int k=0;k<7;k++)a[k]=act(x[k],steps[j]),b[md(1-k)]=a[k];
           pairs[best].push_back(min(a,b));
        }
     }
  }
  assert(total==1016);
  for(auto [q,n]:hist)cout<<"counts "<<q[0]<<" "<<q[1]<<" "<<q[2]<<" "<<n<<'\n';
}
struct Stats {
  uint8_t c[2][7]{},p[2][7][7]{};
  uint8_t Q[7][7]{};
  void add(U x){
     while(x){
        int i=pop(x),a=i/7,b=i%7;
        c[0][a]++;c[1][b]++;p[0][a][b]++;p[1][b][a]++;
        Q[a][b]++;Q[md(a-1)][b]++;Q[a][md(b-1)]++;Q[md(a-1)][md(b-1)]++;
     }
  }
  void load(Grid g){for(U x:g)add(x);}
};
L countL[10]{},degrees[8][8]{};
int a[2][7],e[2][7],xwin[2][7][7],xpair[7][7];
int flags[2][7];
// For a 10 point planar code any double contains >=2 points. More
// generally a pair of doubles disjoint from any one point each contains <=3.
int hi[4][4][2],lim2[128][128],cap2[7][7];
void two(){
  memset(hi,-1,sizeof(hi));
  function<void(int,int,int,int,U,int,int)> search=[&](int n,int x,int y,int q,U t,int a,int b){
     lim2[a][b]=max(lim2[a][b],n);
     hi[x][y][q]=max(hi[x][y][q],n);
     while(t){
        int i=pop(t);U z=t;int p=i/7,r=i%7;
        for(int u:{-1,0,1})for(int v:{-1,0,1})z&=~bit(7*md(p+u)+md(r+v));
        search(n+1,x+(p<2),y+(r<2),q+(p<2&&r<2),z,a|((p<2)<<r),b|((r<2)<<p));
     }
  };
  search(0,0,0,0,bit(49)-1,0,0);
}
void test(const Stats&A,const Stats&B,const Stats&Y,const Grid&ga,const Grid&gb){
   countL[0]++;
   int d[2]{};
   for(int h=0;h<2;h++){
      for(int j=0;j<7;j++)a[h][j]=A.c[h][j]+B.c[h][j]-Y.c[h][j];
      for(int j=0;j<7;j++){
          int k=a[h][j]+a[h][nx(j)]-16;
          if(k<0)return;
          e[h][j]=k;d[h]+=k==0;
      }
      assert(d[h]>=3);
   }
   countL[1]++;
   for(int j=0;j<7;j++)for(int k=0;k<7;k++){
     int p=A.Q[j][k],t=B.Q[j][k],q=Y.Q[j][k];assert(max(p,t)<=3&&q<=1);
     int qx=0,qy=0;
     U sel=0;
     for(int s:{j,nx(j)})for(int l:{k,nx(k)})sel|=bit(7*s+l);
     for(int b=0;b<7;b++){
        if(ga[b]&sel)qx|=1<<b;
        if(gb[b]&sel)qy|=1<<b;
     }
     assert(pc(qx)==p&&pc(qy)==t);
     int cap=cap2[j][k]=lim2[qx][qy];assert(cap<=hi[p][t][q]);
     int x=p+t-q;xpair[j][k]=x;
     if(x+max(0,5-e[0][j]-e[1][k])>cap)return;
   }
   countL[2]++;
   for(int h=0;h<2;h++)for(int j=0;j<7;j++)if(e[h][j]==0){
      int m=0;
      // The exceptional 10 at u; other six adjacent residuals are 11.
      for(int u=0;u<7;u++){
        bool ok=true;
        for(int k=0;k<7;k++){
           int x=h?xpair[k][j]:xpair[j][k];
           int p=h?A.Q[k][j]:A.Q[j][k],t=h?B.Q[k][j]:B.Q[j][k],q=h?Y.Q[k][j]:Y.Q[j][k];
           int z=5-e[1-h][k]+(k==u);
           if(x+z>(h?cap2[k][j]:cap2[j][k])){ok=false;break;}
           int r=md(k-u);
           int one=16-a[1-h][k]-(r>0&&r%2==0?6:5);
           int l=A.p[h][j][k]+A.p[h][nx(j)][k]+B.p[h][j][k]+B.p[h][nx(j)][k]-Y.p[h][j][k]-Y.p[h][nx(j)][k];
           if(one<0||l+one<2||l+one>8){ok=false;break;}
        }
        if(ok)m|=1<<u;
      }
      flags[h][j]=m;if(!m)return;
   }
   countL[3]++;
   // For pairs of zero-excess windows either both or neither has a special index here.
   bool changed=true;
   while(changed){
     changed=false;
     for(int h=0;h<2;h++)for(int j=0;j<7;j++)if(e[h][j]==0)for(int k=0;k<7;k++)if(e[1-h][k]==0){
         int &v=flags[h][j],w=flags[1-h][k],old=v;
         if(!(w>>j&1))v&=~(1<<k);
         if(w==(1<<j))v&=1<<k;
         if(!v)return;
         changed|=v!=old;
     }
   }
   countL[4]++;
   degrees[d[0]][d[1]]++;
}
int main(int argc,char**argv){
   assert(argc==4);init();int r=atoi(argv[2]);read(argv[1],r);two();
   L all=0,uniq=0;int maxN=0;
   for(auto&[key,bank]:pairs){
     sort(bank.begin(),bank.end());bank.erase(unique(bank.begin(),bank.end()),bank.end());
     L n=bank.size();
     all+=n*(n+1)/2;
     uniq+=n;maxN=max(maxN,int(n));
   }
   cout<<"mask "<<r<<" types "<<pairs.size()<<" entries "<<uniq<<" peak "<<maxN<<" pairs "<<all<<" seconds "<<double(clock())/CLOCKS_PER_SEC<<endl;
   if(r!=8||argv[3][0]=='0')return 0;
   int index=0;
   for(auto&[key,bank]:pairs){
       int n=bank.size();vector<Stats> s(n);
       for(int i=0;i<n;i++)s[i].load(bank[i]);
       Stats y;y.add(key);
       for(int i=0;i<n;i++)for(int j=0;j<=i;j++)test(s[i],s[j],y,bank[i],bank[j]);
       if(++index%50==0)cout<<"progress "<<index<<" seen "<<countL[0]<<" left "<<countL[4]<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;
   }
   assert(countL[0]==all);
   cout<<"passes";for(auto t:countL)cout<<" "<<t;cout<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
   for(int i=0;i<8;i++)for(int j=0;j<8;j++)if(degrees[i][j])cout<<"joint "<<i<<" "<<j<<" "<<degrees[i][j]<<endl;
}
