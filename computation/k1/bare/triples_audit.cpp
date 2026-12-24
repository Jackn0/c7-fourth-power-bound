// Check both Bloom filters by a new traversal of all charts. Never call
// the filter generator's roll, reflection or hash-combining routines here.
#include "init.h"
using namespace layer;
namespace independent{
using Word=uint64_t;
using Code=uint32_t;
using Family=array<Word,3>;
struct Entry{Word total,s,t;};
constexpr Word im=0x9e3779b97f4a7c15ull;
int rev(int i){return (8-i)%7;}
Word mixed(Word x){
    x=(x^(x>>30))*13787848793156543929ULL;
    x=(x^(x>>27))*10723151780598845931ULL;
    return x^(x>>31);
}
Word image(Word mask,int sx,int sy,int negx,int negy,bool transpose){
    Word out=0;
    for(;mask;mask&=mask-1){
        int pos=__builtin_ctzll(mask),x=pos/7,y=pos%7;
        int a=(sx+(negx?7-x:x))%7,b=(sy+(negy?7-y:y))%7;
        out|=Word(1)<<(transpose?b*7+a:a*7+b);
    }
    return out;
}
Entry entry(Word m){
    Entry e{};
    for(int i=0;i<2;i++)for(int j=0;j<2;j++){
        Word a=mixed(image(m,i,j,i,j,false)),b=mixed(image(m,i,j,i,j,true));
        e.total+=a+b;
        if(!i)e.s+=a;else e.s-=a;
        if(!j)e.t+=b;else e.t-=b;
    }
    return e;
}
Word key(Entry x,Entry y,Entry z){
    Word r=x.total+y.total+z.total;
    r+=im*y.s*z.s;
    r+=im*x.s*z.t;
    r+=im*x.t*y.t;
    return mixed(r);
}
vector<Word> bitmap[2];
bool mark(const vector<Word>&v,Word x){
   return ((v[(x>>6)&0x1fffffff]>>(x%64))&1)!=0;
}
void read(int i){
   ifstream f("k"+to_string(i)+".bloom",ios::binary);
   Word n;assert(f.read((char*)&n,sizeof(n))&&n==536870912ull);
   bitmap[i].resize(n);
   assert(f.read((char*)bitmap[i].data(),8*n)&&f.peek()==-1);
}
vector<array<Code,49>> translated;
vector<Entry> descriptor;
vector<unsigned char> available;
using Planes=array<array<Word,7>,3>;
Word banned[49]{};
Planes getPlanes(const Grid&g,int size){
    Planes z{};int pts=0;
    for(int i=0;i<7;i++){
       Word a=g[i];assert(a<(Word(1)<<49));
       pts+=__builtin_popcountll(a);
       while(a){
          int j=__builtin_ctzll(a);a^=Word(1)<<j;
          assert(!(banned[j]&(a|g[(i+1)%7])));
          int d[]={i,j/7,j%7};
          int q[]={j,i*7+j%7,i*7+j/7};
          for(int k=0;k<3;k++){
             z[k][d[k]]|=Word(1)<<q[k];
             z[k][(d[k]+6)%7]|=Word(1)<<q[k];
          }
       }
    }
    assert(pts==size);
    for(auto&axis:z){
       int s=0;
       for(Word m:axis){
          int n=__builtin_popcountll(m);assert(n>=4&&n<=10);s+=n;
       }
       assert(s==2*size);
    }
    return z;
}
void build(){
    for(int j=0;j<49;j++)for(int k=0;k<49;k++){
        int x=abs(k/7-j/7),y=abs(k%7-j%7);
        if((x<=1||x==6)&&(y<=1||y==6))banned[j]|=Word(1)<<k;
    }
    Code n=faces.board.size();available.assign(n,0);descriptor.resize(n);translated.resize(n);
    for(auto&g:seeds)for(auto&layer:getPlanes(g,33))for(Word m:layer){
        for(int x=0;x<7;x++)for(int y=0;y<7;y++)for(int op=0;op<8;op++){
           Word b=image(m,x,y,op&1,op&2,op&4);
           Code k=faces.get(b);assert(k&&faces.board[k]==b);available[k]=1;
        }
    }
    #pragma omp parallel for schedule(static)
    for(Code i=1;i<n;i++){
        Word a=faces.board[i];
        assert(faces.get(a)==i&&available[i]==int(i<=highest));
        descriptor[i]=entry(a);
        auto ref=dy::sig(a);
        assert(descriptor[i].total==ref.h&&descriptor[i].s==ref.x&&descriptor[i].t==ref.y);
        for(int x=0;x<7;x++)for(int y=0;y<7;y++){
           Word b=image(a,7-x,7-y,false,false,false);
           Code k=faces.get(b);assert(k&&faces.board[k]==b);
           translated[i][7*x+y]=k;
        }
    }
    #pragma omp parallel for schedule(static)
    for(Code i=1;i<n;i++)for(int op=0;op<8;op++){
        Word a=image(faces.board[i],op&1,(op>>1)&1,op&1,op&2,op&4);
        Code k=faces.get(a);assert(k);
        Entry r=descriptor[i];
        if(op&1)r.s=-r.s;if(op&2)r.t=-r.t;if(op&4)swap(r.s,r.t);
        auto d=descriptor[k];assert(r.total==d.total&&r.s==d.s&&r.t==d.t);
    }
}
void run(){
    double t0=omp_get_wtime();seed();atlas.fill();read(0);read(1);build();
    cout<<"validated shifts "<<translated.size()-1<<" signed transforms "<<8*(translated.size()-1)<<" mask33 "<<highest<<" wall "<<omp_get_wtime()-t0<<endl;
    Word number=0,part=0,w0=0,w1=0;
    for(Code first=0;first<atlas.a.size();first+=500000){
       Code stop=min<Code>(atlas.a.size(),first+500000);
       #pragma omp parallel for schedule(dynamic,64) reduction(+:number,part,w0,w1)
       for(Code id=first;id<stop;id++){
          auto q=getPlanes(atlas.a[id],32);
          array<Code,49> m[3][7];bool allow[3][7];
          for(int i=0;i<3;i++)for(int j=0;j<7;j++){
             Code k=faces.get(q[i][j]);assert(k);
             m[i][j]=translated[k];allow[i][j]=available[k];
          }
          for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int c=0;c<7;c++){
             auto&x=descriptor[m[0][a][7*b+c]];
             auto&y=descriptor[m[1][b][7*a+c]];
             auto&z=descriptor[m[2][c][7*a+b]];
             Word k=key(x,y,z),l=mixed(k);
             assert(mark(bitmap[0],k)&&mark(bitmap[0],l));number++;w0+=k;
             if(allow[0][a]||allow[1][b]||allow[2][c]){
                 assert(mark(bitmap[1],k)&&mark(bitmap[1],l));part++;w1+=k;
             }
          }
       }
       cout<<"through "<<stop<<" probes "<<number<<" one "<<part<<" cpu "<<seconds()<<" wall "<<omp_get_wtime()-t0<<endl;
    }
    assert(number==2492306600ull&&part==2487532329ull);
    cout<<"audited "<<number<<" "<<part<<" hashes "<<w0<<" "<<w1<<" cpu "<<seconds()<<" wall "<<omp_get_wtime()-t0<<endl;
}
}
int main(){independent::run();}
