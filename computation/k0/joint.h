#pragma once
#include "probes.h"
namespace term {
struct Window {
    I n;
    I fid;
    int j;
};
struct Twine:PairCheck {
     Twine(DB&s):PairCheck(s){}
     int corder[2][7];
     U task=0,search=0,lookup=0,picks=0,surv=0,trip=0;
     bool exists(Query x,I slot,I fid){
        bool y=false;lookup++;
        int shortcut=st.shortcut(x,slot,fid,h);
        if(shortcut&&lookup%11417)return shortcut>0;
        st.pull(x,slot,fid,[&](const Rec&d){return y=true;});
        assert(!shortcut||y==(shortcut>0));return y;
     }
     I size(Query x,I slot,I fid){
        I z=byD(slot,x.inv);I target=st.shift[fid][x.inv&7]&65535;
        I count=0;
        auto*a=st.ptr(x.id,z);
        for(I j=0;j<x.count;j+=BLOCK){
           I n=min(BLOCK,x.count-j),v=DB::code(target,0),lim=DB::code(target,n-1);
           auto e=a+j+min(BLOCK,st.span[x.id].end-st.span[x.id].base-j);
           auto u=lower_bound(a+j,e,v);
           if(u==e||*u>lim)continue;
           count+=upper_bound(u,e,lim)-u;
        }
        return count;
     }
     bool reverse(const Rec&d,int axis,int Cslot,int Dslot,int needA,int needB){
        if(pc(needA|st.prelow(d,0,h))>2||pc(needB|st.prelow(d,1,h))>2)return false;
        int forced=low[axis];
        for(int l:corder[axis]){
           int m=l%7;
           if(m==Cslot||forced>>m&1)continue;
           I f=st.board(d,m);
           if(st.db.moves[f].rank<h||!exists(q[l],Dslot,f)){
             forced|=1<<m;if(pc(forced)>2)return false;
           }
        }
        return true;
     }
     bool examine(const Rec&r,int C,const Trio&raw){
        int i=C%7,axis=C/7,other=1-axis;
        int block=low[other],needA=st.prelow(r,0,h)|z[0],needB=st.prelow(r,1,h)|z[1];
        if(pc(needA)>2||pc(needB)>2)return false;
        Window w[7];int n=0;
        for(int t:corder[other]){
            int j=t%7;if(block>>j&1)continue;
            I f=st.board(r,j);I size_=0;
            if(st.db.moves[f].rank>=h)size_=size(q[t],i,f);
            if(!size_){block|=1<<j;if(pc(block)>2)return false;}
            else w[n++]={size_,f,j};
        }
        g.cand++;
        sort(w,w+n,[](const Window&x,const Window&y){return x.n<y.n;});
        auto*side=q+7*other;
        // Before recovering labels, require a suitable response in at least five positions.
        for(int k=0;k<n;k++){
            auto&e=w[k];g.win++;int j=e.j;
            bool seen=false;
            st.pull(side[j],i,e.fid,[&](const Rec&d){
               g.pull++;
               if(!reverse(d,axis,i,j,needA,needB))return false;
               return seen=true;
            });
            if(!seen){block|=1<<j;if(pc(block)>2)return false;}
        }
        g.possible++;
        auto c=recover<true>(r);assert(c.x==faces.board[a.face[C]]&&c.y==faces.board[b.face[C]]);
        int layer[7];
        for(int j=0;j<7;j++){
             layer[j]=pc(raw.a[j])+pc(raw.b[j]&~U(16383))+pc(c.plane[j]&~(U(16383)|3*b0));
             if(layer[j]>17)return false;
        }
        for(auto&x:layers)x.clear();
        bool over[7]{};
        int edges=0;
        for(int k=0;k<n;k++){
           int j=w[k].j;if(block>>j&1)continue;
           st.pull(side[j],i,w[k].fid,[&](const Rec&d){
              if(!reverse(d,axis,i,j,needA,needB))return false;
              auto v=recover(d);
              assert(v.x==faces.board[a.face[other*7+j]]&&v.y==faces.board[b.face[other*7+j]]);
              assert((v.plane[i]|v.plane[nx(i)])==faces.board[w[k].fid]);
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
       fill(u);g.pair++;I best[2]{};
       for(int k=0;k<2;k++){
          auto&v=corder[k];iota(v,v+7,k*7);
          sort(v,v+7,[&](int i,int j){return q[i].count<q[j].count;});
          for(int j=0;j<3;j++)best[k]+=q[v[j]].count;
       }
       int axis=best[0]<=best[1]?0:1;
       if(best[axis]>I(maxtrial)){g.hard++;return true;}
       g.attempt+=best[axis];
       for(int k=0;k<3;k++){
          int C=corder[axis][k];auto&v=q[C];
          if(!v.count)continue;
          Trio frame;frame.fill(a,b,C,false);
          for(I j=0;j<v.count;j++){
             g.recheck++;
             Rec r(st.all[st.span[v.id].base+j],v.inv);
             if((g.recheck%7919)==19)recover<true>(r);
             if(examine(r,C,frame)){g.hit++;return true;}
          }
          low[axis]|=1<<(C%7);
       }
       return false;
    }
};
}
