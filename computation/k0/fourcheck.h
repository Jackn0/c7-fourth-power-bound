#pragma once
#include "joint.h"
namespace term {
struct Coord {
    int index[2],order[2],mode[2],neg[2],off[2];
    Coord(const Rec&r,int shift){
       int sign=(r.s>=56)?-1:1;
       int dz=md(sign*(int(r.r/8%7)-int(r.s/8%7))-shift);
       int nz=(r.r/56)^(r.s/56);
       int oz=md(nz?dz-1:-dz);
       for(int p=0;p<2;p++){
          int a=p^((r.s>>2)&1)^((r.r>>2)&1);
          order[p]=a;
          index[p]=((r.z+1+a)%3)*7;
          neg[p]=((r.r^r.s)>>(p^((r.s>>2)&1)))&1;
          off[p]=a?r.v:r.u;
       }
       for(int p=0;p<2;p++){
          int ab=off[1-p];
          int op=neg[1-p]+2*nz;
          mode[p]=order[p]?coding(oz,ab,op+4):coding(ab,oz,op);
       }
    }
    I get(const DB&st,const Rec&r,int axis,int slot)const{
       int k=md(off[axis]+(neg[axis]?-slot:slot));
       I original=st.panels[r.pos/147][index[axis]+k];
       return st.changeId[original][mode[axis]];
    }
};
struct Cross:Twine {
    Cross(DB&s):Twine(s){}
    int given[2]{},forced[2]{},ranked[2][7]{};
    bool ready=false;
    Query sides[2][7];
    bool init(const Rec&r,int C){
        int i=C%7;Coord trans(r,0);
        bool qc=task++%4621==0;
        for(int p=0;p<2;p++){
           forced[p]=given[p];
           const Grid&layers=p?a.g:b.g;
           int n=0;
           for(int t=1;t<7;t++)if(!(given[p]>>t&1)){
              I id=faces.get(layers[t]|layers[nx(t)]);assert(id);
              I x=st.changeId[id][C<7?coding(i,0,0):coding(0,i,4)];
              I y=trans.get(st,r,p,t);
              auto&k=sides[p][t];k=st.get(x,y,h);
              if(qc){
                 Shape s=recover<true>(r);
                 U v=0,w=0;
                 for(int d=0;d<7;d++)for(U mask=s.plane[d];mask;){
                    int z=pop(mask),a=p?z%7:z/7,b=p?z/7:z%7;
                    if(a==t||a==nx(t))v|=bit(b*7+d);
                 }
                 for(U z=layers[t]|layers[nx(t)];z;){
                    int q=pop(z),a=q/7,b=q%7;if(C>=7)swap(a,b);
                    w|=bit(md(a-i)*7+b);
                 }
                 assert(v==faces.board[y]&&w==faces.board[x]);
              }
              if(!k.id){forced[p]|=1<<t;if(pc(forced[p])>2)return false;}
              else ranked[p][n++]=t;
           }
           sort(ranked[p],ranked[p]+n,[&](int x,int y){return sides[p][x].count<sides[p][y].count;});
           ranked[p][n]=0;
        }
        return true;
    }
    bool side(const Rec&d,int Cslot,int j){
       Coord trans(d,Cslot);
       bool qc=search++%13751==1;
       for(int p=0;p<2;p++){
           int low=forced[p]|st.prelow(d,p,h);
           if(pc(low)>2)return false;
           for(I k=0;ranked[p][k];k++){
              int t=ranked[p][k];
              if(low>>t&1)continue;
              I f=trans.get(st,d,p,t);
              if(qc){
                 Shape s=recover<true>(d);
                 U v=0;
                 for(int c=0;c<7;c++)for(U mask=s.plane[c];mask;){
                    int z=pop(mask),a=p?z%7:z/7,b=p?z/7:z%7;
                    if(a==t||a==nx(t))v|=bit(b*7+md(c-Cslot));
                 }
                 assert(v==faces.board[f]);
              }
              if(!exists(sides[p][t],j,f)){
                 low|=1<<t;if(pc(low)>2)return false;
              }
           }
       }
       return true;
    }
    vector<Rec> saved[7];
    bool examine2(const Rec&r,int C,const Trio&raw){
       int i=C%7,axis=C/7,other=1-axis;
       int block=low[other];
       given[0]=st.prelow(r,0,h)|z[0];given[1]=st.prelow(r,1,h)|z[1];
       if(pc(given[0])>2||pc(given[1])>2)return false;
       Window w[7];int n=0;
       for(int t:corder[other]){
           int j=t%7;if(block>>j&1)continue;
           I f=st.board(r,j);
           if(st.db.moves[f].rank>=h&&exists(q[t],i,f))w[n++]={0,f,j};
           else{block|=1<<j;if(pc(block)>2)return false;}
       }
       g.cand++;auto*sideq=q+7*other;
       for(int k=0;k<n;k++)w[k].n=size(sideq[w[k].j],i,w[k].fid);
       sort(w,w+n,[](const Window&x,const Window&y){return x.n<y.n;});
       ready=false;
       // All four directions must admit at least five answers.
       bool impossible=false;
       for(int k=0;k<n;k++){
           auto&e=w[k];g.win++;int j=e.j;
           saved[j].clear();
           st.pull(sideq[j],i,e.fid,[&](const Rec&d){
              g.pull++;
              if(!reverse(d,axis,i,j,given[0],given[1]))return false;
              if(!ready){ready=true;if(!init(r,C))return impossible=true;}
              if(!side(d,i,j))return false;
              saved[j].push_back(d);return true;
           });
           if(impossible)return false;
           if(saved[j].empty()){block|=1<<j;if(pc(block)>2)return false;}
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
           st.pull(sideq[j],i,w[k].fid,[&](const Rec&d){
              if(!reverse(d,axis,i,j,given[0],given[1])||!side(d,i,j))return false;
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
             if(examine2(r,C,frame)){g.hit++;return true;}
          }
          low[axis]|=1<<(C%7);
       }
       return false;
    }
};
}
