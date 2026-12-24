#pragma once
#include "k1face.h"
namespace dual{
struct MaskSet{
   U forbid[49]{};
   void dfs(U p,U todo,int n){
     if(n>=4)faces.add(p);
     while(todo){int h=pop(todo);dfs(p|bit(h),todo&~forbid[h],n+1);}
   }
   void addsmall(){
     for(int i=0;i<49;i++)for(int s=-1;s<=1;s++)for(int t=-1;t<=1;t++)
        forbid[i]|=bit(7*md(i/7+s)+md(i%7+t));
     dfs(0,one49,0);
   }
};
struct Class{
   I type,op; // orbit ID, one operation to the common mask
};
vector<Grid> seeds;
vector<array<I,21>> indices;
vector<Class> mapper;
vector<U> normals;
vector<vector<I>> symmetry;
struct TrioGrid{
   Grid m[3]{};
   TrioGrid(const Grid&p){
      for(int i=0;i<7;i++)for(U w=p[i];w;){
         int t=pop(w),j=t/7,k=t%7;
         m[0][i]|=bit(t);m[1][j]|=bit(7*i+k);m[2][k]|=bit(7*i+j);
      }
   }
};
void seed(){
   init();two();
   ifstream f("catalog33.txt");assert(f);string v;
   while(f>>v){
      Grid a{};
      for(int j=0;j<33;j++){
         if(j)assert(f>>v);assert(v.size()==3);
         a[v[0]-48]|=bit(7*(v[1]-48)+v[2]-48);
      }
      seeds.push_back(a);TrioGrid g(a);
      array<I,21> li{};
      for(int u=0;u<3;u++)for(int i=0;i<7;i++){
         U z=g.m[u][i]|g.m[u][nx(i)];
         if(!faces.get(z)){
            U low=z;
            for(int t=0;t<392;t++)low=min(low,act(z,t));
            I id=normals.size();normals.push_back(low);symmetry.emplace_back();
            for(int t=0;t<392;t++){
                U y=act(low,t);I k=faces.add(y);
                if(k>=mapper.size())mapper.resize(k+1);
                mapper[k]={id,I(t)};
                if(y==low)symmetry[id].push_back(t);
            }
         }
         li[u*7+i]=mapper[faces.get(z)].type;
      }
      indices.push_back(li);
   }
   assert(seeds.size()==1016&&normals.size()==364);
   highest=faces.board.size()-1;
   cout<<"highest "<<highest<<" count "<<seeds.size()<<" types "<<normals.size()<<" cpu "<<seconds()<<endl;
   assert(highest==138670);
   MaskSet all;all.addsmall();assert(faces.board.size()==1785442);
   faces.finish();
}
struct Tiny{
   I pos;uint16_t src,op;
};
static_assert(sizeof(Tiny)==8);
struct KS{
  uint16_t src,slot;I type;
};
using Strips=array<array<U,7>,2>;
struct Co{
   Strips mask{};
   uint8_t strip[7][7]{};
   void form(const Grid&g){
      for(int h=0;h<7;h++)for(U z=g[h];z;){
         int p=pop(z),c=p/7,d=p%7;
         for(int a:{c,md(c-1)})mask[0][a]|=bit(7*h+d);
         for(int b:{d,md(d-1)})mask[1][b]|=bit(7*h+c);
         for(int a:{c,md(c-1)})for(int b:{d,md(d-1)})strip[a][b]|=1<<h;
      }
   }
};
Grid get_grid(const Grid&g,int slot,int op){
   TrioGrid q(g);
   Grid a;for(int i=0;i<7;i++)a[i]=act(q.m[slot/7][md(slot%7+i)],op);return a;
}
struct First{
   Grid a{};Co x;
   int t[2][7]{},q[7][7]{},r;
   K key;
   void begin(KS entry){
      a=get_grid(seeds[entry.src],entry.slot,0);x.form(a);
      key=a[0]|a[1];r=pc(key);assert(r>=7&&r<=10);
      for(U m=key;m;){
          int i=pop(m),c=i/7,d=i%7;
          for(int j:{c,md(c-1)}){
             t[0][j]++;
             for(int l:{d,md(d-1)})q[j][l]++;
          }
          for(int j:{d,md(d-1)})t[1][j]++;
      }
   }
   int fit(const Co&y)const{
      int e[2][7],low[2][7]{};
      for(int h=0;h<2;h++)for(int k=0;k<7;k++){
         int w=pc(x.mask[h][k])+pc(y.mask[h][k])-t[h][k];
         e[h][k]=w+r-23;if(e[h][k]<0)return 1;
      }
      for(int i=0;i<7;i++)for(int j=0;j<7;j++){
         int p=x.strip[i][j],v=y.strip[i][j];
         int cap=lim2[p][v]-pc(p)-pc(v)+q[i][j];
         if(cap<max(0,r-2-e[0][i]-e[1][j]))return 2;
         low[0][i]+=cap;low[1][j]+=cap;
      }
      for(int h=0;h<2;h++)for(int k=0;k<7;k++)if(low[h][k]<2*(9+r-e[h][k]))return 3;
      return 4;
   }
};
struct Sides{
   Atlas atlas;vector<KS> vs;vector<First> firsts;
   vector<Tiny> pairs;
   void restore(){
      ifstream f("k1.base",ios::binary);assert(f);load(vs,f);load(pairs,f);assert(f.peek()==-1);
      for(auto&p:vs)firsts.emplace_back().begin(p);
      atlas.fill();
   }
   Grid second(Tiny e)const{return get_grid(atlas.a[e.pos/21],e.pos%21,e.op);}
};
}
