#include "starter.h"
using Unit=array<I,4>;
using Flags=array<U,3>;
struct Node {
   array<I,7> meet{};
   array<U,2> labels{};
   Flags out{};
   int good=0;
   int lhs=0,rhs=0;
   Node(const Shape&s,const Ranked&db,int h){
       Grid p[2]{};
       for(int k=0;k<7;k++){
          meet[k]=faces.get(s.plane[k]|s.plane[nx(k)]);assert(meet[k]);
          if(db.moves[meet[k]].rank>=h)good|=1<<k;
          for(U z=s.plane[k];z;){
             int a=pop(z),x=a/7,y=a%7;
             p[0][x]|=bit(7*y+k);p[1][y]|=bit(7*x+k);
             if(!x)labels[0]|=bit(7*y+k);
             if(!y)labels[1]|=bit(7*x+k);
             if(x>=2&&y>=2){
                int t=(5*(x-2)+y-2)*7+k;out[t/64]|=bit(t%64);
             }
          }
       }
       for(int p0=0;p0<7;p0++){
          if(db.moves[faces.get(p[0][p0]|p[0][nx(p0)])].rank<h)lhs|=1<<p0;
          if(db.moves[faces.get(p[1][p0]|p[1][nx(p0)])].rank<h)rhs|=1<<p0;
       }
   }
};
struct Edge {
   U a,b;int n;
   bool possible(const Node&x,const Node&y)const{
       if(((x.labels[0]^y.labels[0])&a)||((x.labels[1]^y.labels[1])&b))return false;
       if(pc(x.lhs|y.lhs)>2||pc(x.rhs|y.rhs)>2)return false;
       return pc(x.out[0]&y.out[0])+pc(x.out[1]&y.out[1])+pc(x.out[2]&y.out[2])>=n;
   }
};
U quadmask[128];
struct PerAxis {
   vector<Node> c[7];Edge edge[7]{};
   U patterns=0;
   void init(const Grid&a,const Grid&b,int d){
      TrioGrid u(a),v(b);
      patterns=quadmask[127];
      for(int k=0;k<7;k++){
         U x=u.m[d+1][k],y=v.m[d+1][k];
         edge[k]={x,y,15-pc(x)-pc(y&~U(16383))};c[k].clear();
      }
   }
   U count()const{
      U x=0;for(auto&v:c)x+=v.size();return x;
   }
   U update(){
      int avail=0;
      for(int i=0;i<7;i++)if(!c[i].empty())avail|=1<<i;
      return patterns&=quadmask[avail];
   }
   bool path(int p,U&tests)const{
      // There are exactly five selected positions, so each connected component is a path.
      int start=__builtin_ctz(127^p);
      vector<int> alive,tmp;
      for(int t=1;t<=7;t++){
         int i=md(t+start);if(!(p>>i&1)){alive.clear();continue;}
         auto&w=c[i];
         if(alive.empty()){
            for(int k=0;k<(int)w.size();k++)alive.push_back(k);
         }else{
            auto&left=c[md(i-1)];
            if(U(alive.size())*w.size()>20000000)return true;
            tmp.clear();
            for(int k=0;k<(int)w.size();k++)for(int m:alive){
               tests++;
               if(edge[i].possible(left[m],w[k])){tmp.push_back(k);break;}
            }
            alive.swap(tmp);
         }
         if(alive.empty())return false;
      }
      return true;
   }
   bool chain(U&tests){
      int id=0;
      for(int p=0;p<128;p++)if(pc(p)==5){
         U b=bit(id++);
         if(patterns&b&&!path(p,tests))patterns^=b;
      }
      return patterns!=0;
   }
   bool reduce(const PerAxis&other,vector<I>&stamp,I&time){
       for(int j=0;j<7;j++){
          auto&v=c[j];
          for(int k=0;k<7;k++){
             assert(++time);
             for(auto&x:other.c[k])stamp[x.meet[j]]=time;
             for(auto&x:v)if(stamp[x.meet[k]]!=time)x.good&=~(1<<k);
          }
          v.erase(remove_if(v.begin(),v.end(),[&](auto&x){return !(quadmask[x.good]&other.patterns);}),v.end());
       }
       return update()!=0;
   }
};
struct Apply {
   Ranked db;Index ix;
   void start(){
      db.fill(2);ix.open_();
      int m=0;for(int p=0;p<128;p++)if(pc(p)==5){
         U x=bit(m++);
         for(int q=0;q<128;q++)if((p&q)==p)quadmask[q]|=x;
      }
      assert(m==21);
   }
};
struct Audit {
   Apply& st;PerAxis d[2];vector<I> stamp;
   I time=0;
   U input=0,pass=0,tries=0,rounds=0,tests=0;
   Audit(Apply&s):st(s),stamp(faces.board.size()){}
   int solve(Unit u){
      input++;
      auto [h,i,j,op]=u;
      auto&g=st.db.list[h];assert(i<=j&&j<g.stock.size()&&find(g.sym.begin(),g.sym.end(),op)!=g.sym.end());
      Grid a=st.db.restore(g.stock[i],-1),b=st.db.restore(g.stock[j],op);
      Lite x,y;x.form(a,st.db,h,2);y.form(b,st.db,h,2);
      int low=x.early|y.early;
      for(int k=0;k<2;k++)d[k].init(a,b,k);
      for(int t=0;t<14;t++)if(!(low>>t&1)){
         auto key=faces.orbit(x.face[t],y.face[t]);
         I q=st.ix.get(key);if(!q)continue;
         auto&v=st.ix.vals[q];
         int inv=faces.maps(x.face[t],y.face[t],key).front();
         auto&w=d[t/7].c[t%7];
         for(I r=0;r<v.len;r++){
             I z=st.ix.place[v.base+r];if(st.db.death[z/147]<h)continue;
             Shape p;p.unpack(st.db.db,z);
             for(int s:faces.maps(faces.get(p.x),faces.get(p.y),key)){
                auto moved=change(p,s,inv);tries++;
                assert(moved.x==faces.board[x.face[t]]&&moved.y==faces.board[y.face[t]]);
                Node n(moved,st.db,h);n.lhs|=y.z;n.rhs|=x.z;
                if(pc(n.lhs)<=2&&pc(n.rhs)<=2&&pc(n.good)>=5)w.push_back(n);
             }
         }
      }
      if(!d[0].update()||!d[1].update())return 1;
      for(int i=0;i<100;i++){
         rounds++;
         U before=d[0].count()+d[1].count()+pc(d[0].patterns)+pc(d[1].patterns);
         if(!d[0].reduce(d[1],stamp,time)||!d[1].reduce(d[0],stamp,time))return 2;
         if(!d[0].chain(tests)||!d[1].chain(tests))return 3;
         if(before==d[0].count()+d[1].count()+pc(d[0].patterns)+pc(d[1].patterns))break;
      }
      pass++;return 4;
   }
};
int main(int argc,char**argv){
   Apply st;st.start();
   for(int a=1;a<argc;a++){
     ifstream in(argv[a],ios::binary);assert(in);
     Unit x;vector<Unit> cases;while(in.read((char*)x.data(),16))cases.push_back(x);
     assert(in.eof()&&!in.gcount());
     U tot=0,n=0,reps=0,steps=0,tests=0,exit_[5]{};
     #pragma omp parallel reduction(+:tot,n,reps,steps,tests,exit_[:5])
     {
        Audit z(st);
        #pragma omp for schedule(dynamic,1)
        for(I k=0;k<cases.size();k++){
          int ans=z.solve(cases[k]);exit_[ans]++;
          if(ans==4){
            #pragma omp critical
            {
              cout<<"pending";for(auto u:cases[k])cout<<" "<<u;cout<<endl;
            }
          }
        }
        tot+=z.input;n+=z.pass;reps+=z.tries;steps+=z.rounds;tests+=z.tests;
     }
     cout<<"input "<<argv[a]<<" count "<<tot<<" candidates "<<reps<<" rounds "<<steps<<" comparisons "<<tests;
     cout<<" terminal "<<exit_[1]<<" "<<exit_[2]<<" "<<exit_[3]<<" remain "<<n<<" cpu "<<seconds()<<endl;
     assert(tot==cases.size()&&n==exit_[4]&&tot==exit_[1]+exit_[2]+exit_[3]+n);
   }
}
