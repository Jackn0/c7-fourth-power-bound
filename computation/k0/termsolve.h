#pragma once
#include "terminal.h"
namespace term {
struct PairCheck {
    DB& st;
    int h=0,low[2]{},z[2]{};
    Query q[14]{};Raw a,b;
    Gauge g;
    int maxtrial=50000000,maxreply=20000;
    vector<Layer> layers[7];
    PairCheck(DB&s):st(s){}
    void fill(const Unit&u){
       h=u.h;auto&t=st.db.list[h];assert(u.i<=u.j&&u.j<t.stock.size()&&find(t.sym.begin(),t.sym.end(),u.op)!=t.sym.end());
       a.form(st.db.restore(t.stock[u.i],-1));b.form(st.db.restore(t.stock[u.j],u.op));
       assert((a.g[0]|a.g[1])==t.low&&(b.g[0]|b.g[1])==t.low);
       Lite x,y;x.form(a.g,st.db,h,2);y.form(b.g,st.db,h,2);
       z[0]=y.z;z[1]=x.z;
       low[0]=low[1]=0;
       for(int k=0;k<14;k++){
          q[k]={};
          if(!((x.early|y.early)>>k&1))q[k]=st.get(a.face[k],b.face[k],h);
          if(!q[k].id)low[k/7]|=1<<(k%7);
       }
       assert(pc(low[0])<=2&&pc(low[1])<=2);
    }
    template<bool TEST=false> Shape recover(const Rec&r)const{
       Shape s;s.unpack(st.db.db,r.pos);auto v=change(s,r.r,r.s);
       if constexpr(TEST){
         validate(v);TrioGrid t([&](){
            Grid g{};
            for(int j=0;j<7;j++)for(U m=v.plane[j];m;){
              int k=pop(m);g[k/7]|=bit(7*(k%7)+j);
            }return g;}());
         for(int d=0;d<7;d++)assert((v.plane[d]|v.plane[nx(d)])==faces.board[st.board(r,d)]);
         for(int k=0;k<2;k++){
            int pre=0;
            for(int j=0;j<7;j++)if(st.db.moves[faces.get(t.m[k][j]|t.m[k][nx(j)])].rank<h)pre|=1<<j;
            assert(pre==st.prelow(r,k,h));
         }
       }
       return v;
    }
    bool test(const Rec&r,int C,const Trio&raw){
       int i=C%7,axis=C/7,other=1-axis;
       int block=low[other],needA=st.prelow(r,0,h)|z[0],needB=st.prelow(r,1,h)|z[1];
       if(pc(needA)>2||pc(needB)>2)return false;
       I fid[7]{};
       for(int j=0;j<7;j++)if(!(block>>j&1)){
          I v=st.board(r,j);fid[j]=v;
          if(st.db.moves[v].rank<h){block|=1<<j;if(pc(block)>2)return false;}
       }
       g.cand++;
       int order[7],n=0;
       for(int j=0;j<7;j++)if(!(block>>j&1))order[n++]=j;
       Query*side=q+7*other;
       sort(order,order+n,[&](int u,int v){return side[u].count<side[v].count;});
       // Discard unsupported positions and stop as soon as a third is forced low.
       for(int k=0;k<n;k++){
          int j=order[k];g.win++;
          bool seen=false;
          st.pull(side[j],i,fid[j],[&](const Rec&d){
             g.pull++;
             if(pc(needA|st.prelow(d,0,h))>2||pc(needB|st.prelow(d,1,h))>2)return false;
             int forced=low[axis];
             for(int l=0;l<7;l++)if(!(forced>>l&1)&&st.db.moves[st.board(d,l)].rank<h){
                forced|=1<<l;if(pc(forced)>2)return false;
             }
             return seen=true;
          });
          if(!seen){block|=1<<j;if(pc(block)>2)return false;}
       }
       g.possible++;
       auto c=recover<true>(r);assert(c.x==faces.board[a.face[C]]&&c.y==faces.board[b.face[C]]);
       // The seven nominal D windows admit at least five actual highs.
       int layer[7];
       for(int j=0;j<7;j++){
         layer[j]=pc(raw.a[j])+pc(raw.b[j]&~U(16383))+pc(c.plane[j]&~(U(16383)|3*b0));
         if(layer[j]>17)return false;
       }
       for(auto&x:layers)x.clear();
       bool over[7]{};
       int edges=0;
       for(int k=0;k<n;k++){
          int j=order[k];if(block>>j&1)continue;
          st.pull(side[j],i,fid[j],[&](const Rec&d){
             if(pc(needA|st.prelow(d,0,h))>2||pc(needB|st.prelow(d,1,h))>2)return false;
             int forced=low[axis];
             for(int l=0;l<7;l++)if(!(forced>>l&1)&&st.db.moves[st.board(d,l)].rank<h){
                forced|=1<<l;if(pc(forced)>2)return false;
             }
             auto v=recover(d);
             assert(v.x==faces.board[a.face[other*7+j]]&&v.y==faces.board[b.face[other*7+j]]);
             assert((v.plane[i]|v.plane[nx(i)])==faces.board[fid[j]]);
             layers[j].emplace_back(v,i);g.formed++;
             if(int(layers[j].size())>=maxreply)return over[j]=true;
             return false;
          });
          assert(!layers[j].empty());
          if(over[j])continue;
          for(int m:{j,nx(j)}){
             int l=md(m-1);
             if(over[l]||over[m]||layers[l].empty()||layers[m].empty())continue;
             bool good=false;
             if(U(layers[l].size())*layers[m].size()>2500000)continue;
             for(auto&x:layers[l]){
               for(auto&y:layers[m]){
                 g.check++;
                 if(x.meet(y,raw.a[m],raw.b[m],c.plane[m],15-layer[m])){good=true;break;}
               }
               if(good)break;
             }
             if(good)g.pass++;else g.fail++,edges|=1<<m;
          }
          if(edges){
             bool found=false;
             for(int u=0;u<7;u++)for(int v=u+1;v<7;v++){
               int mask=(1<<u)|(1<<v);
               if((mask&block)!=block)continue;
               int adj=mask|((mask<<1)&127)|(mask>>6);
               if(!(edges&~adj))found=true;
             }
             if(!found)return false;
          }
       }
       return true;
    }
    bool run(Unit u){
       fill(u);g.pair++;
       int order[2][7];I best[2]{};
       for(int k=0;k<2;k++){
          auto&v=order[k];iota(v,v+7,k*7);
          sort(v,v+7,[&](int i,int j){return q[i].count<q[j].count;});
          for(int j=0;j<3;j++)best[k]+=q[v[j]].count;
       }
       int axis=best[0]<=best[1]?0:1;
       if(best[axis]>I(maxtrial)){g.hard++;return true;}
       g.attempt+=best[axis];
       for(int k=0;k<3;k++){
          int C=order[axis][k];auto&v=q[C];
          if(!v.count)continue;
          Trio frame;frame.fill(a,b,C,false);
          for(I j=0;j<v.count;j++){
             g.recheck++;
             Rec r(st.all[st.span[v.id].base+j],v.inv);
             if((g.recheck%7919)==19)recover<true>(r);
             if(test(r,C,frame)){g.hit++;return true;}
          }
          low[axis]|=1<<(C%7);
       }
       return false;
    }
};
}
