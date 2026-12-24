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
   static constexpr I N=1<<23;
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
      return (K(small)<<21)|next;
   }
   vector<int> maps(I x,I y,K k)const{
       vector<int> ok;
       for(int swap_=0;swap_<2;swap_++){
          I a=swap_?y:x,b=swap_?x:y;
          auto&A=desc[a],&B=desc[b];
          if(A.small!=I(k>>21))continue;
          for(int z=A.valid;z;z&=z-1){
             int j=__builtin_ctz(z);
             if(B.ortho[j]!=I(k&((1<<21)-1)))continue;
             for(int r=0;r<4;r++){
               I p=get(image(board[a],2*j+((r>>1)&1)));
               I q=get(image(board[b],2*j+(r&1)));
               if(((K(p)<<21)|q)==k)ok.push_back(8*j+4*swap_+r);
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
I highest;
struct Atlas{
  vector<Grid> a;
  void fill(){
    ifstream f("../../exact/catalog/all32.bin",ios::binary);
    a.resize(7266200);
    assert(f.read((char*)a.data(),a.size()*56));
    assert(f.peek()==-1);
  }
  template<class F>void scan(F&fn,int step){
    constexpr int sz=1<<21;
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
template<class T>void load(vector<T>&v,ifstream&f){
   K n;assert(f.read((char*)&n,8));assert(n<1400000000);v.resize(n);
   assert(f.read((char*)v.data(),n*sizeof(T)));
}
template<class T>void save(const vector<T>&v,ofstream&f){
   K n=v.size();f.write((char*)&n,8);f.write((char*)v.data(),n*sizeof(T));assert(f);
}
double seconds(){return double(clock())/CLOCKS_PER_SEC;}
struct Shape{
   // P is a 32 window perpendicular to the two 33 axes. Its coordinates
   // are A,B,Z. plane[d] is a mask on A x B. Strips on A,B give x,y.
   Grid plane{};
   U x=0,y=0;
   Shape()=default;
   void put(int i,int j,int d){
      assert(!(plane[d]&bit(7*i+j)));plane[d]|=bit(7*i+j);
      if(i<2)x|=bit(7*j+d);if(j<2)y|=bit(7*i+d);
   }
   void unpack(const Atlas&db,I index){
      I t=index/147;int z=index/49%3,u=index/7%7,v=index%7;
      const Grid&g=db.a[t];
      for(int i=0;i<7;i++)for(U m=g[i];m;){
          int r=pop(m),a[5]={i,r/7,r%7,i,r/7};
          put(md(a[z+1]-u),md(a[z+2]-v),a[z]);
      }
   }
   int operation(K k)const{
      I a=faces.get(x),b=faces.get(y);
      assert(a&&b&&faces.orbit(a,b)==k);
      return faces.maps(a,b,k).front();
   }
};
void forward(int& i,int&j,int&d,int op){
   if(op&4)swap(i,j);if(op&1)i=md(1-i);if(op&2)j=md(1-j);
   d=md(op/8%7+(op/8>=7?-d:d));
}
void backward(int& i,int&j,int&d,int op){
   d=md((op/8>=7?-1:1)*(d-(op/8%7)));
   if(op&2)j=md(1-j);if(op&1)i=md(1-i);if(op&4)swap(i,j);
}
Shape change(const Shape&s,int f,int inv){
   Shape w;
   for(int d=0;d<7;d++)for(U v=s.plane[d];v;){
      int t=pop(v),x=t/7,y=t%7,z=d;
      forward(x,y,z,f);backward(x,y,z,inv);w.put(x,y,z);
   }
   return w;
}
void validate(const Shape&q){
   int tot=0;
   for(int d=0;d<7;d++)for(U m=q.plane[d];m;){
      int v=pop(m);tot++;for(U t=m|q.plane[nx(d)];t;){
         int u=pop(t);assert(norm(u/7-v/7)>1||norm(u%7-v%7)>1);
      }
   }
   assert(tot==32);
}
}
