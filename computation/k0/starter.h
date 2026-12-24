#pragma once
#include "k0tri.h"
#include <omp.h>
using namespace z0;
using namespace dy;
struct Ranked {
   Atlas db;
   vector<Group> list;
   vector<Info> moves;
   vector<H> death;
   vector<array<H,21>> rank;
   void fill(int d){
      seed();db.fill();ifstream f("rank"+to_string(d)+".csv");assert(f);string s;getline(f,s);
      moves.resize(faces.board.size(),Info{USHRT_MAX,0});
      while(getline(f,s)){
         replace(s.begin(),s.end(),',',' ');istringstream in(s);
         I i,t,r,sym,n,roots;U m,sum;
         assert(in>>i>>t>>r>>m>>sym>>n>>roots>>sum);assert(i==list.size()&&int(r)==pc(m)&&L(n)*(n+1)/2*sym==sum);
         auto&g=list.emplace_back();g.low=m;g.expected=n;g.roots=roots;
         for(int k=0;k<392;k++){
             U v=act(m,k);I j=faces.get(v);assert(j);
             if(v==m)g.sym.push_back(k);
             if(moves[j].rank==USHRT_MAX){
                int x=0;while(x<392&&act(v,x)!=m)x++;assert(x<392);
                moves[j]={H(i),H(x)};
             }
             assert(moves[j].rank==i);
         }
         assert(g.sym.size()==sym);g.stock.reserve(n);
      }
      L tot=0;
      vector<I> distinct(list.size());death.resize(db.a.size());rank.resize(db.a.size());
      for(I z=0;z<db.a.size();z++){
          TrioGrid p(db.a[z]);Info e[21];H j=USHRT_MAX;
          for(int a=0;a<3;a++){
            H tmp[7];
            for(int b=0;b<7;b++){
               I k=faces.get(p.m[a][b]|p.m[a][nx(b)]);assert(k);Info h=moves[k];
               e[7*a+b]=h;tmp[b]=h.rank;rank[z][7*a+b]=h.rank;
            }
            nth_element(tmp,tmp+d,tmp+7);j=min(j,tmp[d]);
          }
          assert(j<list.size());death[z]=j;distinct[j]++;
          for(int s=0;s<21;s++)if(e[s].rank<=j){
             list[e[s].rank].stock.push_back({21*z+I(s),e[s].op,0});tot++;
          }
       }
       L sum=0;
       for(I j=0;j<list.size();j++){
          auto&l=list[j];L n=l.stock.size();assert(l.roots==distinct[j]&&n==l.expected);
          sum+=n*(n+1)/2*l.sym.size();
       }
       cout<<"schedule d "<<d<<" groups "<<list.size()<<" vertices "<<tot<<" charts "<<db.a.size()<<" pairs "<<sum<<" sec "<<seconds()<<endl;
       assert(sum==(d==2?2122517397015LL:432705546168LL));
   }
   Grid restore(Record p,int sign)const{
       Grid g=get_grid(db.a[p.pos/21],p.pos%21,p.op);
       if(sign>=0)for(auto&v:g)v=act(v,sign);
       return g;
   }
};
struct Lite{
   I face[14],early=0,z=0;
   void form(const Grid&g,const Ranked&data,int h,int d){
       Co x;x.form(g);
       for(int i=0;i<14;i++){
         U w=x.mask[i/7][i%7];face[i]=faces.get(w);assert(face[i]);
         if(data.moves[face[i]].rank<h)early|=1u<<i;
       }
       for(int i=0;i<7;i++)if(data.moves[faces.get(g[i]|g[nx(i)])].rank<h)z|=1u<<i;
       assert(max({pc(z),pc(early&127),pc(early>>7)})<=d);
   }
};
