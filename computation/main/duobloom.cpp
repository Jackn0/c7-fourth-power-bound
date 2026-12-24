#include "duobloom.h"
using namespace dy;
namespace dy{
struct Planes{
   static constexpr int SIZE=1<<22;
   U key[SIZE]{},block[49];
   I ix[SIZE]{};
   vector<U> boards{0};
   vector<array<I,49>> offs;
   vector<Sig> signs;
   I slot(U p){
      int j=hash64(p)&(SIZE-1);
      while(key[j]&&key[j]!=p)j=(j+1)&(SIZE-1);
      return j;
   }
   void dfs(U p,U todo,int n){
      if(n>=4){
         I x=slot(p);assert(!key[x]);
         key[x]=p;ix[x]=boards.size();boards.push_back(p);assert(boards.size()<SIZE/2);
      }
      while(todo){int k=pop(todo);dfs(p|bit(k),todo&~block[k],n+1);}
   }
   I get(U p){
      I i=ix[slot(p)];assert(i);return i;
   }
   void prepare(){
      for(int z=0;z<49;z++)for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)block[z]|=bit(7*md(z/7+i)+md(z%7+j));
      dfs(0,one49,0);
      cout<<"boards "<<boards.size()-1<<" sec "<<seconds()<<endl;
      offs.resize(boards.size());signs.resize(boards.size());
      for(I i=1;i<boards.size();i++){
         U v=boards[i];signs[i]=sig(v);
         for(int t=0;t<7;t++){
            for(int s=0;s<7;s++)offs[i][s*7+t]=get(roll(v,s));
            v=((v&~b0)>>1)|((v&b0)<<6);
         }
         assert(v==boards[i]);
      }
      cout<<"offsets ready "<<seconds()<<endl;
   }
}planes;
void make(){
   bloom.resize(bits/64);
   ifstream f("../../exact/catalog/all32.bin",ios::binary);assert(f);Grid a;I t=0;L count=0;
   auto&s=planes.signs;
   while(f.read((char*)a.data(),sizeof(a))){
       U lines[3][7]{};
       for(int i=0;i<7;i++)for(U p=a[i];p;){
         int j=pop(p);lines[0][i]|=bit(j);lines[1][j/7]|=bit(7*i+j%7);lines[2][j%7]|=bit(7*i+j/7);
       }
       I r[3][7][49];bool high[3][7];
       for(int i=0;i<3;i++)for(int j=0;j<7;j++){
          U q=lines[i][j]|lines[i][nx(j)];I id=planes.get(q);high[i][j]=faces.get(q)!=0;
          memcpy(r[i][j],planes.offs[id].data(),49*sizeof(I));
       }
       for(int u=0;u<7;u++)for(int v=0;v<7;v++){
           int h=high[0][u]+high[1][v];if(!h)continue;
           for(int w=0;w<7;w++){
              if(h==1&&!high[2][w])continue;
              I x=r[0][u][v*7+w],y=r[1][v][7*u+w],z=r[2][w][7*u+v];
              U j=fuse(s[x],s[y],s[z]);put(j);count++;
              if(count%100003==1){
                 invariant({planes.boards[x],planes.boards[y],planes.boards[z]});assert(contains(j));
              }
           }
       }
       if(++t%500000==0)cout<<"atlas "<<t<<" inserted "<<count<<" time "<<seconds()<<endl;
   }
   assert(t==7266200&&!f.gcount());
   cout<<"atlas end "<<t<<" inserted "<<count<<" time "<<seconds()<<endl;
   ofstream g("duo.bloom",ios::binary);save(bloom,g);g.close();assert(g);
}
}
int main(){
   setup();
   for(I i=1;i<faces.board.size();i++){
      U m=faces.board[i];assert(faces.get(roll(m,1))&&faces.get(refl(m,4)));
   }
   planes.prepare();make();
}
