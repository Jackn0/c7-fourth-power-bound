#include "reader.h"
using namespace layer;
// All projected axes of Restored.p[i] are in increasing order. The
// four chosen windows are at 0. Only common boards are used below.
using Grids=array<Grid,4>;
Grid parallel(const Grid& mask,int d){
    Grid u{};
    for(int j=0;j<7;j++)for(U m=mask[j];m;){
       int e=pop(m);int v[]={j,e/7,e%7};
       u[v[d]]|=bit(7*v[d==0?1:0]+v[d==2?1:2]);
    }
    Grid w{};for(int i=0;i<7;i++)w[i]=u[i]|u[nx(i)];
    return w;
}
struct Projected{
    Grid face[4][4]{};
    void make(const Grids&p){
        for(int x=0;x<4;x++)for(int y=0;y<4;y++)if(x!=y){
           face[x][y]=parallel(p[x],y-(y>x));
           if(x>y)assert(face[x][y][0]==face[y][x][0]);
        }
    }
};
struct Node{
    I match[4][7]{};
    I pos,op,inv;
    int retained=0;
};
using Domain=array<array<vector<Node>,7>,4>;
using Enabled=array<array<vector<I>,7>,4>;
struct Summary{
    U solved=0,noList=0,arc=0,failed=0,timeout=0,survive=0;
    U lookups=0,raw=0,accepted=0,steps=0,rounds=0,largest=0;
    void add(const Summary&v){
        solved+=v.solved;noList+=v.noList;arc+=v.arc;failed+=v.failed;timeout+=v.timeout;survive+=v.survive;
        lookups+=v.lookups;raw+=v.raw;accepted+=v.accepted;steps+=v.steps;rounds+=v.rounds;largest=max(largest,v.largest);
    }
    void show(const string&n)const{
        assert(solved==noList+arc+failed+timeout+survive);
        cout<<"report "<<n<<" total "<<solved<<" noList "<<noList<<" arc "<<arc<<" impossible "<<failed
            <<" timeout "<<timeout<<" survive "<<survive<<" lists "<<lookups<<" raw "<<raw<<" accepted "<<accepted<<" largest "<<largest
            <<" steps "<<steps<<" rounds "<<rounds<<" sec "<<seconds()<<endl;
    }
};
Record* rec=nullptr;I* inverseOrder=nullptr;
void build(){
    buildLoc();tables();
    rec=new Record[nsource];inverseOrder=new I[U(nsource)*7];Bank b{rec,inverseOrder};
    U mass=0;
    #pragma omp parallel
    {
       vector<U> tmp;
       #pragma omp for schedule(dynamic,16) reduction(+:mass)
       for(I i=1;i<loc.size();i++){
          b.buildOne(i);b.sorted(i,tmp);mass+=loc[i].len;
       }
    }
    assert(mass==nsource);cout<<"index "<<mass<<" "<<seconds()<<endl;
}
struct Filter{
    Domain ds;Projected a;Summary hist;
    vector<I> tag=vector<I>(faces.board.size());
    I tick=0;U limit=100000,visits=0;
    int allow[4]{};
    void collect(int d,int j){
       // Work in increasing coordinate order A,Y,Z on a new X window.
       int y=d==1?2:1,z=d==3?2:3;assert(y<z&&d+y+z==6);
       auto&v=ds[d][j];hist.lookups++;
       I first=faces.get(a.face[0][d][j]),second=faces.get(a.face[y][d][j]);
       assert(first&&second&&first<=highest);
       K key=faces.orbit(first,second);I id=ix.get(key);if(!id)return;
       auto inverse=faces.maps(first,second,key).front();
       auto take=[&](I position,int op){if(v.size()>64)return;
          Shape s;s.unpack(atlas,position);
          auto p=change(s,op,inverse);assert(p.x==faces.board[first]&&p.y==faces.board[second]);
          bool good=(p.plane[0]|p.plane[1])==a.face[z][d][j];
          if(rec)assert(good);
          if(!good)return;
          auto&n=v.emplace_back();n.pos=position;n.op=op;n.inv=inverse;hist.accepted++;
          Grid g{};
          for(int k=0;k<7;k++)for(U m=p.plane[k];m;){
              int q=pop(m);g[q%7]|=bit(7*(q/7)+k);
          }
          for(int k=0;k<7;k++){
              n.match[y][k]=faces.get(g[k]|g[nx(k)]);
              n.match[z][k]=faces.get(p.plane[k]|p.plane[nx(k)]);
              assert(n.match[y][k]&&n.match[z][k]);
          }
          assert(faces.board[n.match[y][0]]==a.face[y][d][j]);
          assert(faces.board[n.match[z][0]]==a.face[z][d][j]);
       };
       auto&group=ix.vals[id];
       if(!rec){
           for(I i=group.base;i<group.base+group.len;i++){
              I position=ix.place[i];Shape s;s.unpack(atlas,position);
              for(int op:faces.maps(faces.get(s.x),faces.get(s.y),key)){
                 hist.raw++;take(position,op);
              }
           }
       }else{
           auto t=loc[id];assert(t.len);
           hist.raw+=t.len;
           // Move the third face to the canonical coordinates by the
           // same operation that maps the first two there.
           int slot=md(inverse/8%7-(inverse/8>=7));
           U u=0;
           for(U m=a.face[z][d][j];m;){
               int r=pop(m),x=r/7,y=r%7,h=0;
               forward(x,y,h,inverse);assert(h==inverse/8%7);u|=bit(7*x+y);
           }
           I goal=faces.get(u);assert(goal);
           I*start=inverseOrder+U(t.start)*7+U(t.len)*slot;
           auto board=[&](I i){return rec[t.start+i].at[slot]&NF;};
           auto it=lower_bound(start,start+t.len,goal,[&](I x,I y){return board(x)<y;});
           for(;v.size()<=64&&it<start+t.len&&board(*it)==goal;it++){
               auto&r=rec[t.start+*it];take(r.pos,r.at[0]>>25);
           }
       }
       hist.largest=max(hist.largest,U(v.size()));
    }
    int available(int d){
       int n=0;for(int j=1;j<7;j++)n+=!ds[d][j].empty();return n;
    }
    bool arc(){
       bool changed;
       do{
          hist.rounds++;changed=false;
          for(int d=1;d<=3;d++)for(int e=1;e<=3;e++)if(d!=e){
              for(int i=1;i<7;i++){
                 auto&v=ds[d][i];if(v.empty())continue;
                 for(auto&w:v)w.retained=0;
                 for(int j=1;j<7;j++)if(!ds[e][j].empty()){
                    if(!++tick){fill(tag.begin(),tag.end(),0);tick=1;}
                    for(auto&w:ds[e][j])tag[w.match[d][i]]=tick;
                    for(auto&w:v)w.retained+=tag[w.match[e][j]]==tick;
                 }
                 auto it=remove_if(v.begin(),v.end(),[](const Node&w){return w.retained<4;});
                 if(it!=v.end()){changed=true;v.erase(it,v.end());}
              }
              if(available(d)<4)return false;
          }
       }while(changed);
       return true;
    }
    // State holds only positions not yet decided. Passing a budget records
    // the entire original four-window unit as deferred.
    int dfs(const Enabled&a,array<int,4> need){
       if(++visits>limit)return 2;
       int d=0,i=0;size_t cost=SIZE_MAX;bool skip=false;
       for(int e=1;e<=3;e++)if(need[e]){
           int m=0;for(int j=1;j<=6;j++)m+=!a[e][j].empty();
           if(m<need[e])return 0;
           for(int j=1;j<=6;j++)if(!a[e][j].empty()&&a[e][j].size()<cost){
              cost=a[e][j].size();d=e;i=j;skip=m>need[e];
           }
       }
       if(!d)return 1;
       if(skip){auto b=a;b[d][i].clear();int r=dfs(b,need);if(r)return r;}
       need[d]--;
       for(I k:a[d][i]){
          auto&n=ds[d][i][k];
          Enabled b=a;b[d][i].clear();
          for(int e=1;e<=3;e++)if(d!=e&&need[e])for(int j=1;j<=6;j++){
              auto&v=b[e][j];
              erase_if(v,[&](I p){return n.match[e][j]!=ds[e][j][p].match[d][i];});
          }
          int r=dfs(b,need);if(r)return r;
       }
       return 0;
    }
    bool solve(gpu::Found t){
       hist.solved++;
       Restored q;q.form(t);a.make(q.p);
       allow[1]=q.bgood;allow[2]=q.cgood;allow[3]=q.dgood;
       for(int d=1;d<=3;d++){
           int left=pc(allow[d])-5;assert(left>=0);
           for(int j=1;j<7;j++){
              auto&v=ds[d][j];v.clear();
              if(!(allow[d]>>j&1))continue;
              collect(d,j);
              if(v.empty()&&--left<0){hist.noList++;return false;}
           }
       }
       if(!arc()){hist.arc++;return false;}
       Enabled start;
       for(int d=1;d<=3;d++)for(int j=1;j<7;j++){
           auto&v=start[d][j];v.resize(ds[d][j].size());iota(v.begin(),v.end(),0);
       }
       visits=0;int res=dfs(start,{0,4,4,4});hist.steps+=visits;
       if(res==0){hist.failed++;return false;}
       if(res==2)hist.timeout++;else hist.survive++;
       return true;
    }
};
int main(int argc,char**argv){
    assert(argc>=3);scan();plan();ix.open_();
    if(atoi(argv[1]))build();
    cout<<"ready "<<seconds()<<endl;
    for(int fn=2;fn<argc;fn++){
       string name=argv[fn];
       ifstream f(name+".bin",ios::binary);ofstream o(name+".defer",ios::binary);assert(f&&o);
       constexpr size_t CHUNK=32768;
       vector<gpu::Found> batch(CHUNK);vector<int> answer(CHUNK);
       Summary all;
       while(true){
          f.read((char*)batch.data(),CHUNK*24);assert(f.gcount()%24==0);
          int n=f.gcount()/24;if(!n)break;
          #pragma omp parallel
          {
              Filter local;
              #pragma omp for schedule(dynamic,1)
              for(int i=0;i<n;i++)answer[i]=local.solve(batch[i]);
              #pragma omp critical
              all.add(local.hist);
          }
          for(int i=0;i<n;i++)if(answer[i])o.write((char*)&batch[i],24);
          assert(o);
          if(!(all.solved%(CHUNK*4)))all.show("progress");
       }
       assert(f.eof());o.close();assert(o);all.show(name);
    }
}
