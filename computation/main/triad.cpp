// Multi-axis check, choosing one surviving extra full chart and testing all
// directions simultaneously.  No claims about shared layers are used here.
#include "final.h"
#define main priority_stage
#include "priority.cpp"
#undef main
namespace triad {
using namespace small;
constexpr I BM=(1U<<21)-1;
struct Stats{
 U tested=0,tall=0,coupons=0,trials=0,remain=0,store=0,unresolved=0;
 U earliest=0,peak=0;
 void add(const Stats&o){
    tested+=o.tested;tall+=o.tall;coupons+=o.coupons;trials+=o.trials;
    remain+=o.remain;store+=o.store;unresolved+=o.unresolved;
    earliest+=o.earliest;peak=max(peak,o.peak);
 }
 void show()const{
    cout<<"cases "<<tested<<" tall "<<tall<<" opp "<<coupons<<" secondary "<<trials<<" survive "<<remain<<" store "<<store<<" left "<<unresolved<<" prep "<<earliest<<" peak "<<peak<<" sec "<<seconds()<<endl;
 }
};
I visible(const Side&v,I t,int j){
   int z=slot(v.op,j);
   return into[v.op&7][v.e->value[z][v.e->x[t][z]]];
}
Shape decode(const Side&v,I t){
   auto&e=*v.e;
   const auto&idx=ix.vals[wanted[&e-&table6[0]-1]];
   I multiplicity=e.x.size()/idx.len;
   assert(multiplicity&&e.x.size()==idx.len*multiplicity);
   I pos=ix.place[idx.base+t/multiplicity];Shape z;z.unpack(tab.db,pos);
   auto ops=faces.maps(faces.get(z.x),faces.get(z.y),idx.key);
   assert(ops.size()==multiplicity);
   Shape s=change(z,ops[t%multiplicity],v.op);
   int n=0;
   for(int j=0;j<7;j++){
      assert(faces.get(s.plane[j]|s.plane[nx(j)])==visible(v,t,j));n+=pc(s.plane[j]);
   }
   assert(n==31+e.weight(t));return s;
}
struct Response{
 I f[3][7]{};
 I id;int w,score;
 Response(const Side&v,I t,int anchor):id(t),w(v.e->weight(t)),score(0){
   Shape s=decode(v,t);
   for(int x=0;x<7;x++)f[2][x]=visible(v,t,x);
   U um[2][7]{};
   for(int t=0;t<7;t++)for(U z=s.plane[t];z;){
      int k=pop(z),a=k/7,b=k%7,c=md(t-anchor);
      um[0][a]|=bit(7*b+c);um[1][b]|=bit(7*a+c);
   }
   for(int h=0;h<2;h++)for(int i=0;i<7;i++){
     auto b=um[h][i]|um[h][nx(i)];f[h][i]=faces.get(b);assert(f[h][i]);
   }
 }
};
struct Star {
 Side x[3][7];
 int fix[3]{};
 vector<Response> y[7];
 int capacity(){
   int m=0;
   for(auto&r:y)if(!r.empty())m+=r.back().w;
   return m;
 }
 int score(int h){
   int m=0;
   for(auto&r:x[h])m+=(r.size()!=0)+r.hasbig();
   return m;
 }
 // h=0 targets an A' chart, anchored on B and C. h=1 reverses A and B.
 bool setup(I d,Raw &a,Raw &b, Check&check,int H,int t,I u,Stats&st){
   auto&v=check.p[H][t];assert(v.e->weight(u)==2);
   Shape c=decode(v,u);fix[2]=t;
   auto&opp=check.p[1-H];
   for(int j=0;j<7;j++){
     I want=visible(v,u,j);auto&q=opp[j];
     if(!q.size())continue;
     assert(!q.all&&is_sorted(q.remain.begin(),q.remain.end()));
     for(I r:q.remain)if(visible(q,r,t)==want)y[j].emplace_back(q,r,t);
     st.coupons+=y[j].size();
   }
   assert(capacity()>=5);
   for(int i=0;i<7;i++)if(i!=t)x[2][i]=check.p[H][i];
   if(score(2)<3)return false;
   for(int h=0;h<2;h++){
      Grid&g=h?a.g:b.g;
      for(int i=0;i<7;i++){
        U mask=0;
        for(U w=g[i]|g[nx(i)];w;){
           int z=pop(w),l=z/7,r=z%7;if(H)swap(l,r);
           mask|=bit(7*md(l-t)+r);
        }
        if(i==0){
           // Check the known physical zero windows on all sides.
           for(int j=0;j<7;j++)for(auto&z:y[j]){
              auto&other=h?b:a;
              assert((z.f[h][0]==[&](){U m=0;
                for(int A=0;A<7;A++)for(U w=other.g[A];w;){
                   int v=pop(w),l=v/7,r=v%7;if(H)swap(l,r);
                   if(r==j||r==nx(j))m|=bit(7*A+md(l-t));
                }
                return faces.get(m);}()));
           }
           continue;
        }
        U other=0;
        for(int j=0;j<7;j++)for(U w=c.plane[j];w;){
           int k=pop(w),u=k/7,v=k%7;if(h)swap(u,v);
           if(u==i||u==nx(i))other|=bit(7*v+j);
        }
        I l=faces.get(mask),r=faces.get(other);
        assert(l&&r&&l<=highest&&r<=highest);
        I id=ix.get(faces.orbit(l,r));if(!id)continue;
        auto &q=x[h][i];q.form({id,I(faces.maps(l,r,ix.vals[id].key)[0])});
        q.resetBig(after(l,d)&&after(r,d));
      }
      if(score(h)<3)return false;
   }
   return true;
 }
 bool solve(vector<I>&dict,Stats&st){
   for(;;){
     bool change=false;
     for(int h:{0,1,2}){
       for(auto&r:y)for(auto&z:r)z.score=0;
       for(int s=0;s<7;s++){
          auto&v=x[h][s];if(!v.size())continue;assert(s!=fix[h]);
          for(int j=0;j<7;j++){
             int w=slot(v.op,j);auto&val=v.e->value[w];
             v.allow[w].assign(val.size(),0);
             auto&back=into[v.op&7];
             for(I l=0;l<val.size();l++){assert(!dict[back[val[l]]]);dict[back[val[l]]]=1+l;}
             for(auto&z:y[j]){
               I k=dict[z.f[h][s]];
               if(k){
                  z.score+=v.seen[w][k-1];
                  v.allow[w][k-1]=max<int>(v.allow[w][k-1],z.w);
               }
             }
             for(I id:val)dict[back[id]]=0;
          }
          change|=v.filter(st.trials);
          if(score(h)<3)return false;
       }
       for(auto&r:y){
          auto e=remove_if(r.begin(),r.end(),[](auto&z){return z.score<3;});
          change|=e!=r.end();r.erase(e,r.end());
       }
       if(capacity()<5)return false;
     }
     if(!change)return true;
   }
 }
};
bool trial(const Hit3&v,Stats&st,ostream&out,vector<I>&flags,vector<I>&dict,I&tag){
   int d=v.group;
   assert(v.i<=v.j&&find(fix33[d].begin(),fix33[d].end(),v.sym)!=fix33[d].end());
   Raw a=projection(d,v.i,-1),b=projection(d,v.j,v.sym);
   Check c;Due pair;int permit=0;
   for(int k=0;k<14;k++){
      I x=a.face[k],y=b.face[k];I id=ix.get(faces.orbit(x,y));if(!id)continue;
      auto &r=ix.vals[id];
      if(bigcount[id]&&after(x,d)&&after(y,d))permit|=1<<k;
      pair.what[k/7][k%7]={id,I(faces.maps(x,y,r.key)[0])};
   }
   if(tag>4000000000u){fill(flags.begin(),flags.end(),0);tag=0;}
   assert(c.check(pair,flags,tag,permit)<0);
   assert(c.mask(0)==v.slot&&c.mask(1)==v.dm&&c.score(0)==v.op&&c.score(1)==v.inv);
   st.tested++;st.earliest+=c.tries;
   bool live=false;
   for(int H=0;H<2;H++)for(int i=0;i<7;i++){
     auto&t=c.p[H][i];if(!t.hasbig())continue;
     assert(!t.all);
     for(auto k=t.remain.rbegin();k!=t.remain.rend()&&*k>=t.e->split;k++){
        Star z;st.tall++;
        if(!z.setup(d,a,b,c,H,i,*k,st)||!z.solve(dict,st))continue;
        live=true;st.remain++;
        U n=0;for(auto &r:z.y)n+=r.size();
        st.store+=n;st.peak=max(st.peak,n);
        Hit3 r=v;r.pad=1+7*H+i;r.pos=*k;
        out.write((char*)&r,sizeof(r));assert(out);
     }
   }
   st.unresolved+=live;return live;
}
int work(int argc,char**argv){
 assert(argc>=3);
 compose();merge33();fillcache();
 string name=argv[1];Stats total;
 for(int arg=2;arg<argc;arg++){
   vector<Hit3> rec;Hit3 r;
   ifstream src(argv[arg],ios::binary);assert(src);
   while(src.read((char*)&r,sizeof(r)))rec.push_back(r);
   assert(src.eof()&&!src.gcount());Stats chunk;
   #pragma omp parallel
   {
      Stats st;vector<I> flags(faces.board.size()),dict(faces.board.size());I tag=0;
      ofstream out(name+to_string(omp_get_thread_num())+".db",ios::binary|ios::app);assert(out);
      #pragma omp for schedule(dynamic,1)
      for(I q=0;q<rec.size();q++)trial(rec[q],st,out,flags,dict,tag);
      out.close();assert(out);
      #pragma omp critical
      chunk.add(st);
   }
   assert(chunk.tested==rec.size());
   cout<<"shard "<<argv[arg]<<" ";chunk.show();total.add(chunk);
 }
 cout<<"total ";total.show();return 0;
}
}
int main(int argc,char**argv){return triad::work(argc,argv);}
