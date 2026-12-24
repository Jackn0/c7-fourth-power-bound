#pragma once
#define main firstpilot
#include "flatpair3.cpp"
#undef main
namespace dual {
using I=uint32_t;
using K=uint64_t;
using P=array<I,2>;
using T=array<I,7>;
using Map=array<T,2>;
constexpr U one49=(U(1)<<49)-1;
constexpr U b0=0x40810204081ULL;
inline U hash64(U a){
   a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;a*=0x94d049bb133111ebULL;
   return a^(a>>31);
}
inline U image(U x,int m){
   // 1st bit unused in D only operations. m=op*2+flip
   int u=m&1,s=(m>>1)%7,a=m>=14?-1:1;U r=0;
   while(x){int g=pop(x);r|=bit(7*(u?md(1-g/7):g/7)+md(a*(g%7)+s));}
   return r;
}
struct Geometry{
   I small,valid; // op on the last axis for which this face is minimal
   I ortho[14];   // minima under a flip of the first coordinate, at each D operation
};
struct FaceSet{
   static constexpr I N=1<<20;
   U key[N]{};
   I id[N]{};
   vector<U> board{U(0)};
   vector<Geometry> desc;
   I locate(U m)const{
      I t=hash64(m)&(N-1);
      while(key[t]&&key[t]!=m)t=(t+1)&(N-1);
      return t;
   }
   I get(U m)const{return id[locate(m)];}
   I add(U m){
      assert(m);I t=locate(m);
      if(!key[t]){key[t]=m;id[t]=board.size();board.push_back(m);assert(board.size()<N/2);}
      return id[t];
   }
   void finish(){
      auto len=board.size();
      for(I i=1;i<len;i++)for(int j=0;j<28;j++)add(image(board[i],j));
      desc.resize(board.size());
      I normals=0,amb=0;
      for(I i=1;i<board.size();i++){
         Geometry g{};g.small=UINT32_MAX;
         for(int j=0;j<14;j++){
            I x=get(image(board[i],2*j)),y=get(image(board[i],2*j+1));assert(x&&y);
            g.ortho[j]=min(x,y);
            g.small=min(g.small,g.ortho[j]);
         }
         for(int j=0;j<14;j++)if(g.ortho[j]==g.small)g.valid|=1<<j;
         desc[i]=g;
         normals+=g.small==i;amb+=pc(g.valid)>1;
      }
      cout<<"mask input "<<len-1<<" total "<<board.size()-1<<" representatives "<<normals<<" multiple "<<amb<<endl;
   }
   K orbit(I x,I y)const{
      auto&a=desc[x],&b=desc[y];I small=min(a.small,b.small),next=UINT32_MAX;
      if(a.small==small)for(int z=a.valid;z;z&=z-1)next=min(next,b.ortho[__builtin_ctz(z)]);
      if(b.small==small)for(int z=b.valid;z;z&=z-1)next=min(next,a.ortho[__builtin_ctz(z)]);
      return (K(small)<<20)|next;
   }
   vector<int> maps(I x,I y,K k)const{
       vector<int> ok;
       for(int swap_=0;swap_<2;swap_++){
          I a=swap_?y:x,b=swap_?x:y;
          auto&A=desc[a],&B=desc[b];
          if(A.small!=I(k>>20))continue;
          for(int z=A.valid;z;z&=z-1){
             int j=__builtin_ctz(z);
             if(B.ortho[j]!=I(k&((1<<20)-1)))continue;
             for(int r=0;r<4;r++){
               I p=get(image(board[a],2*j+((r>>1)&1)));
               I q=get(image(board[b],2*j+(r&1)));
               if(((K(p)<<20)|q)==k)ok.push_back(8*j+4*swap_+r);
             }
          }
       }
       assert(!ok.empty());return ok;
   }
}faces;
U roll(U v,int i){
    int s=7*i;
    return (v>>s)|((v<<(49-s))&one49);
}
struct Atlas{
  vector<Grid> a;
  void fill(){
    ifstream f("../../exact/catalog/all32.bin",ios::binary);
    a.resize(7266200);
    assert(f.read((char*)a.data(),a.size()*56));
    assert(f.peek()==-1);
  }
  template<class F>void scan(F&fn,int step){
    constexpr int sz=1<<20;
    vector<array<I,7>> turn(faces.board.size());
    for(int i=1;i<(int)turn.size();i++)for(int j=0;j<7;j++)turn[i][j]=faces.get(roll(faces.board[i],j));
    L n=0;
    for(I t=0;t<a.size();t+=step){
       auto&g=a[t];U q[3][7]{},p[3][7]{};
       // z is the axis shared by the two faces, x=(z+1)%3, y=(z+2)%3
       for(int i=0;i<7;i++)for(U u=g[i];u;){
          int k=pop(u);int d[]={i,k/7,k%7,i,k/7};
          for(int z=0;z<3;z++){
             q[z][d[z+1]]|=bit(d[z+2]*7+d[z]);
             p[z][d[z+2]]|=bit(d[z+1]*7+d[z]);
          }
       }
       for(int z=0;z<3;z++){
          I y[7];for(int j=0;j<7;j++)y[j]=faces.get(p[z][j]|p[z][nx(j)]);
          for(int i=0;i<7;i++){
             I x=faces.get(q[z][i]|q[z][nx(i)]);
             if(!x)continue;
             for(int j=0;j<7;j++)if(y[j]){
                I u=turn[x][j],v=turn[y[j]][i];
                // One face may not itself be queried at the original shift.
                if(!u||!v)continue;
                K key=faces.orbit(u,v);fn(key,((t*3+z)*7+i)*7+j,u,v);n++;
             }
          }
       }
       if((t/step+1)%500000==0)cout<<"atlas "<<t+1<<" entries "<<n<<" s "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    cout<<"done "<<(a.size()+step-1)/step<<" entries "<<n<<" s "<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
};
struct View{
   Map mask{};
   uint8_t strip[7][7]{};
   I id;
   void load(const Grid&g,I idx){
      id=idx;
      U m[2][7]{};
      for(int h=0;h<7;h++)for(U z=g[h];z;){
         int p=pop(z),c=p/7,d=p%7;
         m[0][c]|=bit(7*h+d);m[1][d]|=bit(7*h+c);
         for(int a:{c,md(c-1)})for(int b:{d,md(d-1)})strip[a][b]|=1<<h;
      }
      for(int h=0;h<2;h++)for(int j=0;j<7;j++)mask[h][j]=faces.add(m[h][j]|m[h][nx(j)]);
   }
};
struct Anchor{
  U shared;
  vector<Grid> bank;
  vector<View> info;
  int t[2][7]{},q[7][7]{};
  vector<vector<I>> ops;
  void build(U k,const vector<Grid>& b){
     shared=k;bank=b;sort(bank.begin(),bank.end());bank.erase(unique(bank.begin(),bank.end()),bank.end());
     info.resize(bank.size());
     for(I i=0;i<bank.size();i++)info[i].load(bank[i],i);
     for(U z=k;z;){
       int p=pop(z),i=p/7,j=p%7;
       for(int a:{i,md(i-1)}){
          t[0][a]++;
          for(int b:{j,md(j-1)})q[a][b]++;
       }
       t[1][j]++;t[1][md(j-1)]++;
     }
     for(int h=0;h<392;h++)if(act(k,h)==k){
        auto&map=ops.emplace_back();
        for(auto&g:bank){
           Grid u,v;
           for(int i=0;i<7;i++)u[i]=act(g[i],h),v[md(1-i)]=u[i];
           auto it=lower_bound(bank.begin(),bank.end(),min(u,v));
           assert(it!=bank.end()&&*it==min(u,v));map.push_back(it-bank.begin());
        }
     }
     assert(!ops.empty());
  }
  bool canon(I i,I j)const{
     // i <= j; compare the sorted pair lexicographically after all stabilizers
     for(auto&g:ops){
       auto u=g[i],v=g[j];if(u>v)swap(u,v);
       if(u<i||(u==i&&v<j))return false;
     }
     return true;
  }
};
struct Unit{
   uint16_t h,i,j,dummy;
};
struct Value{
   int e[2][7]{};
   int lim[7][7]{};
   int y[2][7]{};
   int top(const Anchor&A,I i,I j){
      auto&p=A.info[i],&q=A.info[j];int r=pc(A.shared);
      for(int h=0;h<2;h++)for(int k=0;k<7;k++){
         int y=pc(faces.board[p.mask[h][k]])+pc(faces.board[q.mask[h][k]])-A.t[h][k];
         int u=e[h][k]=y+r-24;
         if(u<0)return 1;
      }
      int low[2][7]{};
      for(int k=0;k<7;k++)for(int m=0;m<7;m++){
         int x=p.strip[k][m],z=q.strip[k][m],c=A.q[k][m];
         int b=lim2[x][z]-pc(x)-pc(z)+c;
         if(b<max(0,r-3-e[0][k]-e[1][m]))return 2;
         lim[k][m]=b;
         low[0][k]+=b;low[1][m]+=b;
      }
      for(int h=0;h<2;h++)for(int k=0;k<7;k++)if(low[h][k]<2*(8+r-e[h][k]))return 3;
      return 4;
   }
};
vector<Anchor> layers;
void setup(){
  init();two();
  for(int r=8;r<=10;r++){
      pairs.clear();hist.clear();total=0;
      read("catalog33.txt",r);
      I start=layers.size();
      for(auto&[x,v]:pairs)layers.emplace_back().build(x,v);
      cout<<"prepared "<<r<<" from "<<start<<" to "<<layers.size()<<" elapsed "<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
  // Include the seven shifts of the first coordinate as well as both D orientations.
  for(I i=1,m=faces.board.size();i<m;i++)for(int j=1;j<7;j++)faces.add(roll(faces.board[i],j));
  faces.finish();
}
struct Census{
  vector<Unit> records;
  unordered_map<K,I> code;
  vector<I> asks{0},replies{0};
  I key(K k){
     auto [it,fresh]=code.try_emplace(k,asks.size());
     if(fresh){asks.push_back(0);replies.push_back(0);}
     return it->second;
  }
  void collect(){
    L stat[11][6]{},raw[11]{};
    for(I h=0;h<layers.size();h++){
       const auto&A=layers[h];I n=A.info.size();assert(n<65536);
       int r=pc(A.shared);
       raw[r]+=L(n)*(n+1)/2;
       for(I i=0;i<n;i++)for(I j=i;j<n;j++){
          if(!A.canon(i,j))continue;
          stat[r][0]++;Value v;int g=v.top(A,i,j);
          stat[r][g]++;
          if(g!=4)continue;
          records.push_back({uint16_t(h),uint16_t(i),uint16_t(j),0});
          auto&p=A.info[i],&q=A.info[j];
          for(int t=0;t<2;t++)for(int j=0;j<7;j++)asks[key(faces.orbit(p.mask[t][j],q.mask[t][j]))]++;
       }
    }
    for(int r:{8,9,10}){
        cout<<"census "<<r<<" raw "<<raw[r]<<" canonical "<<stat[r][0]<<" exit";
        for(int g=1;g<=4;g++)cout<<" "<<stat[r][g];cout<<endl;
    }
    cout<<"collected "<<records.size()<<" keys "<<code.size()<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;
  }
  array<I,14> list(const Unit&k)const{
      const auto&v=layers[k.h].info;array<I,14>a{};
      for(int t=0;t<2;t++)for(int j=0;j<7;j++)a[7*t+j]=code.at(faces.orbit(v[k.i].mask[t][j],v[k.j].mask[t][j]));
      return a;
  }
};
}
