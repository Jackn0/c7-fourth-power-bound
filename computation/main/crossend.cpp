// Final check in public coordinates of the four axes (local order A,B,C,D).
// C means the chosen third axis, irrespective of its previous name.
// Enumerate all answer charts surviving the star before any new tests.
#include "star.inc"
namespace residual {
using namespace triad;
using Dom=vector<unsigned>;
struct Offer{
   I label[4][7]{};
   int weight;
   void make(int skip,const vector<array<int,3>>&pts){
      int selected[3],m=0;
      for(int k=0;k<4;k++)if(k!=skip)selected[m++]=k;
      assert(m==3);weight=pts.size()-31;assert(weight==1||weight==2);
      for(int a=0;a<3;a++){
        U one[7]{};int i=a?0:1,j=a<2?2:1;
        for(auto&p:pts)one[p[a]]|=bit(7*p[i]+p[j]);
        for(int s=0;s<7;s++){
            U t=one[s]|one[nx(s)];
            I y=faces.get(t);assert(y);
            label[selected[a]][s]=y;
        }
      }
   }
   void initial(const Raw&w,int h,int axis){
      vector<array<int,3>> pts;
      for(int i=0;i<7;i++)for(U words=w.g[i];words;){
          int q=pop(words),a=q/7,b=q%7;
          if(h)swap(a,b);
          pts.push_back({i,a,b});
      }
      make(axis,pts);assert(weight==2);
   }
   void restore(const Side&v,I id,int axis,int t){
      auto sh=decode(v,id);vector<array<int,3>> pts;
      for(int k=0;k<7;k++)for(U u=sh.plane[k];u;){
          int h=pop(u),x=h/7,y=h%7;
          if(axis<2)y=md(y+t);
          pts.push_back({x,y,k});
      }
      make(axis,pts);assert(weight==v.e->weight(id));
   }
};
struct Domains{
   Dom ids[4][7];
   int need[4]={3,3,3,5};
};
struct Counters{
   U records=0,entries=0,star=0,nodes=0,remain=0,branches=0,survive=0,mult=0,sweeps=0;
   void show(){
      cout<<"records "<<records<<" charts "<<entries<<" lastside "<<star<<" sweeps "<<sweeps
          <<" root_pass "<<remain<<" nodes "<<nodes<<" branch "<<branches<<" all_pass "<<survive<<" worst "<<mult<<endl;
   }
};
struct Full{
   vector<Offer> words[4][7];
   Offer anchors[3];
   int slot0[3];
   Counters &ct;
   vector<unsigned char>&mark;
   Full(Counters&u,vector<unsigned char>&m):ct(u),mark(m){}
   void propose(Dom&c,int h,int i,const Side&v,I row){
      auto&pool=words[h][i];
      c.push_back(pool.size());ct.entries++;
      if(h==3)ct.star++;
      auto&y=pool.emplace_back();y.restore(v,row,h,slot0[2]);
      for(int r=0;r<3;r++)if(r!=h)assert(y.label[r][slot0[r]]==anchors[r].label[h][i]);
   }
   int maximum(const Domains&u,int h,int s)const{
     int w=0;for(I i:u.ids[h][s])w=max(w,words[h][s][i].weight);
     return w;
   }
   int possible(const Domains&u,int h)const{
      int p=0;for(int i=0;i<7;i++)p+=maximum(u,h,i);return p;
   }
   // For an option x in direction h, take the best weight at each of
   // the seven slots of r with the same physical cross-section as x.
   bool enforce(Dom&pool, const Domains&u, int h,int i,int r){
      if(pool.empty()||u.need[r]<=0)return false;
      vector<int> score(pool.size());
      for(int j=0;j<7;j++){
         const auto&v=u.ids[r][j];if(v.empty())continue;
         for(I k:v){
            auto&b=words[r][j][k];auto&entry=mark[b.label[h][i]];
            entry=max<int>(entry,b.weight);
         }
         for(I k=0;k<pool.size();k++)score[k]+=mark[words[h][i][pool[k]].label[r][j]];
         for(I k:v)mark[words[r][j][k].label[h][i]]=0;
      }
      I out=0;
      for(I k=0;k<pool.size();k++)if(score[k]>=u.need[r])pool[out++]=pool[k];
      bool reduced=out!=pool.size();pool.resize(out);return reduced;
   }
   bool prune(Domains&u){
      bool changed=true;
      while(changed){
          changed=false;ct.sweeps++;
          for(int h=0;h<4;h++){
             if(u.need[h]<=0)continue;
             for(int r=0;r<4;r++)if(r!=h){
                for(int i=0;i<7;i++)changed|=enforce(u.ids[h][i],u,h,i,r);
                if(possible(u,h)<u.need[h])return false;
             }
          }
      }
      return true;
   }
   // Exhaustively branch only if all four directions still have support.
   // Once need[h]<=0 one may discard any further charts on that axis.
   bool visit(Domains&u,int depth){
      ct.nodes++;
      if(!prune(u))return false;
      if(!depth)ct.remain++;
      int h=-1,s=-1;pair<int,int> rank={INT_MAX,INT_MAX};
      for(int g=0;g<4;g++)if(u.need[g]>0){
         int slack=possible(u,g)-u.need[g];assert(slack>=0);
         for(int i=0;i<7;i++)if(!u.ids[g][i].empty()){
            pair<int,int> price={slack>=maximum(u,g,i),int(u.ids[g][i].size())};
            if(price<rank)rank=price,h=g,s=i;
         }
      }
      if(h<0)return true;
      assert(0<=s&&depth<25);
      Dom cand;swap(cand,u.ids[h][s]);
      for(I k:cand){
         ct.branches++;
         const auto&q=words[h][s][k];Domains part=u;part.need[h]-=q.weight;
         for(int g=0;g<4;g++)if(g!=h&&part.need[g]>0)for(int j=0;j<7;j++){
             auto&v=part.ids[g][j];
             auto it=remove_if(v.begin(),v.end(),[&](I l){return words[g][j][l].label[h][s]!=q.label[g][j];});
             v.erase(it,v.end());
         }
         if(visit(part,depth+1))return true;
      }
      return possible(u,h)>=u.need[h]&&visit(u,depth+1);
   }
   bool test(const Hit3&v,vector<I>&flags,vector<I>&dict){
     int d=v.group;
     Raw a=projection(d,v.i,-1),b=projection(d,v.j,v.sym);
     Due pair;int permit=0;
     for(int k=0;k<14;k++){
       I x=a.face[k],y=b.face[k];I id=ix.get(faces.orbit(x,y));if(!id)continue;
       if(bigcount[id]&&after(x,d)&&after(y,d))permit|=1<<k;
       pair.what[k/7][k%7]={id,I(faces.maps(x,y,ix.vals[id].key)[0])};
     }
     fill(flags.begin(),flags.end(),0);I tag=0;Check c;
     assert(c.check(pair,flags,tag,permit)<0);
     assert(c.mask(0)==v.slot&&c.mask(1)==v.dm&&c.score(0)==v.op&&c.score(1)==v.inv);
     assert(v.pad>=1&&v.pad<=14);
     int H=(v.pad-1)/7,t=(v.pad-1)%7;I rid=v.pos;
     auto&f=c.p[H][t];
     assert(f.hasbig()&&rid>=f.e->split&&binary_search(f.remain.begin(),f.remain.end(),rid));
     Star z;triad::Stats st;
     assert(z.setup(d,a,b,c,H,t,rid,st)&&z.solve(dict,st));
     slot0[0]=slot0[1]=0;slot0[2]=t;
     anchors[0].initial(a,H,0);anchors[1].initial(b,H,1);anchors[2].restore(f,rid,2,t);
     for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)
        assert(anchors[i].label[j][slot0[j]]==anchors[j].label[i][slot0[i]]);
     cout<<"pending "<<d<<" "<<v.i<<" "<<v.j<<" "<<v.sym<<" "<<H<<" "<<t;
     for(int i:{0,1,3})for(I b:anchors[2].label[i])cout<<" "<<b;
     cout<<endl;
     Domains u;
     for(int h=0;h<3;h++)for(int i=0;i<7;i++){
        auto&pool=z.x[h][i];
        if(pool.size())assert(!pool.all&&i!=slot0[h]);
        for(I id:pool.remain)propose(u.ids[h][i],h,i,pool,id);
     }
     for(int j=0;j<7;j++)for(auto&q:z.y[j])propose(u.ids[3][j],3,j,c.p[1-H][j],q.id);
     for(int h=0;h<4;h++)assert(possible(u,h)>=u.need[h]);
     return visit(u,0);
   }
};
int run(int argc,char**argv){
   assert(argc>1);
   vector<Hit3> todo;
   for(int i=1;i<argc;i++){
      ifstream f(argv[i],ios::binary);Hit3 v;assert(f);
      while(f.read((char*)&v,sizeof(v)))todo.push_back(v);
      assert(f.eof()&&!f.gcount());
   }
   if(!todo.empty()){
     compose();merge33();fillcache();
   }
   Counters ct;vector<unsigned char> mark(faces.board.size());
   vector<I> flags(faces.board.size()),dict(faces.board.size());
   for(auto&v:todo){
      Full check(ct,mark);auto before=ct.nodes;
      bool ok=check.test(v,flags,dict);
      ct.records++;ct.survive+=ok;ct.mult=max(ct.mult,ct.nodes-before);
      cout<<"out "<<v.group<<" "<<v.i<<" "<<v.j<<" "<<v.sym<<" "<<v.pad<<" "<<v.pos<<" "<<ok<<" "<<ct.nodes-before<<endl;
   }
   ct.show();assert(ct.records==todo.size());return 0;
}
}
int main(int argc,char**argv){return residual::run(argc,argv);}
