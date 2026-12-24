#include "reader.h"
#define main arc_driver
#include "arc64.cpp"
#undef main
// Fix one of B,C,D and propagate equality constraints between the other
// two axes. Large domains are treated as universal until the final pass.
using Raw=array<I,6>;
static Raw toRaw(const gpu::Found& v){Raw x;memcpy(x.data(),&v,sizeof(v));return x;}
struct Replay:Filter{
    bool good(int d,int e){
        int total=0,m=available(e);
        for(int i=1;i<7;i++){
           auto&q=ds[d][i];
           if(q.size()>64){total++;continue;}
           for(auto&w:q)w.retained=0;
           for(int j=1;j<7;j++){
              auto&z=ds[e][j];
              if(z.size()<=64){
                 if(!++tick){fill(tag.begin(),tag.end(),0);tick=1;}
                 for(auto&w:z)tag[w.match[d][i]]=tick;
                 for(auto&w:q)w.retained+=tag[w.match[e][j]]==tick;
              }else for(auto&w:q)w.retained++;
           }
           if(any_of(q.begin(),q.end(),[](const Node& x){return x.retained>=4;}))total++;
        }
        return m>=4&&total>=4;
    }
    bool accept(const Restored&q){
        a.make(q.p);
        for(int d:{2,3}){
           int mask=d==2?q.cgood:q.dgood;
           for(int i=1;i<7;i++){
              ds[d][i].clear();
              if(mask>>i&1)collect(d,i);
           }
        }
        return good(2,3)&&good(3,2);
    }
};
bool smallLayers(const Restored&q){
    for(int j=0;j<7;j++){
        int s=pc(q.p[0][j]);
        for(int k=2;k<=6;k++){
            s+=pc((q.p[2][k]>>(7*j))&127);
            s+=pc((q.p[3][k]>>(7*j))&124);
        }
        if(s>17)return false;
    }
    return true;
}
void audit(){
    vector<Raw> expected,observed;
    for(int i=0;i<2;i++){
       ifstream f(i?"puretest.bin":"nprobe.bin",ios::binary);assert(f);
       vector<gpu::Found> input;gpu::Found r;
       while(f.read((char*)&r,sizeof(r)))input.push_back(r);
       assert(f.eof()&&f.gcount()==0);
       if(!i)assert(input.size()==78641);
       int violations=0;
       #pragma omp parallel reduction(+:violations)
       {
           Replay x;vector<Raw> rows;
           #pragma omp for schedule(dynamic,1)
           for(int k=0;k<(int)input.size();k++){
              Restored q;q.form(input[k]);bool small=smallLayers(q);bool allow=x.accept(q);
              assert(i?allow:small);
              if(!small)violations++;
              if(small&&allow)rows.push_back(toRaw(input[k]));
           }
           #pragma omp critical
           {
              auto&v=i?observed:expected;
              v.insert(v.end(),rows.begin(),rows.end());
           }
       }
       cout<<"compare "<<i<<" n "<<input.size()<<" large "<<violations<<" cpu "<<seconds()<<endl;
    }
    sort(expected.begin(),expected.end());sort(observed.begin(),observed.end());
    assert(expected==observed);cout<<"matched "<<expected.size()<<" cpu "<<seconds()<<endl;
}

struct Compact {
    I b[6]; int credit;
};
struct Range {
    I count=0,base=0,op=0;
    U pointer=0;
    bool any=false;
    vector<Compact> v;
    I prepare(U a,U other,U target){
       count=0;v.clear();any=false;
       I i=faces.get(a),j=faces.get(other);assert(i&&j&&i<=highest);
       K key=faces.orbit(i,j);I id=ix.get(key);if(!id)return 0;
       I inv=canonical(i,j,key);I slot=((inv/8)%7+(inv/8>=7?6:0))%7;
       auto t=loc[id];assert(t.len);
       op=inv; base=t.start;
       I x=inv&7;
       if(x&4)x=4|((x&1)<<1)|((x&2)>>1);
       I z=faces.get(target);assert(z);
       I k=FaceTable[z].map[x];
       U moved=0;
       for(U mask=target;mask;){
          int at=pop(mask),x=at/7,y=at%7,u=0;forward(x,y,u,inv);moved|=bit(7*x+y);
          int q=at/7,r=at%7,v=1;forward(q,r,v,inv);
          assert((u==slot&&v==nx(slot))||(v==slot&&u==nx(slot)));
       }
       assert(faces.board[k]==moved);
       auto board=[&](I r){return rec[base+r].at[slot]&NF;};
       U at=U(t.start)*7+U(t.len)*slot;
       I*data=inverseOrder+at;
       I*start=lower_bound(data,data+t.len,k,[&](I i,I key){return board(i)<key;});
       I*end=upper_bound(start,data+t.len,k,[&](I key,I i){return key<board(i);});
       count=end-start;pointer=start-inverseOrder;
       if(count){
          auto&r=rec[base+*start];
          Shape orig;orig.unpack(atlas,r.pos);
          auto q=change(orig,r.at[0]>>25,op);
          assert(q.x==a&&q.y==other&&(q.plane[0]|q.plane[1])==target);
          for(int i=1;i<7;i++){
             I lab=(op/8%7+((op/8>=7)?6-i:i))%7;
             assert(faces.board[FaceTable[r.at[lab]&NF].map[op&7]]==(q.plane[i]|q.plane[nx(i)]));
          }
       }
       return count;
    }
    void expand(){
       I order[6];for(int j=0;j<6;j++)order[j]=((op/8)%7+((op/8>=7)?5-j:j+1))%7;
       v.resize(count);
       for(I i=0;i<count;i++){
           auto&r=rec[base+inverseOrder[pointer+i]];auto&w=v[i];
           for(int j=0;j<6;j++)w.b[j]=FaceTable[r.at[order[j]]&NF].map[op&7];
       }
    }
    I size()const{return any?UINT32_MAX:v.size();}
};
struct Tally{
    U seen=0,passed=0,raw=0,pairs=0,rounds=0,removed[4]{},stage[8]{};
    void add(const Tally&b){
       seen+=b.seen;passed+=b.passed;raw+=b.raw;pairs+=b.pairs;rounds+=b.rounds;
       for(int i=0;i<4;i++)removed[i]+=b.removed[i];
       for(int i=0;i<8;i++)stage[i]+=b.stage[i];
    }
    void show(string name,double st){
       assert(seen==passed+accumulate(removed+1,removed+4,U(0)));
       cout<<"out "<<name<<" seen "<<seen<<" passed "<<passed<<" raw "<<raw<<" pairs "<<pairs<<" rounds "<<rounds<<" pivots";
       for(int i=1;i<=3;i++)cout<<" "<<removed[i];cout<<" stages";
       for(int i=0;i<8;i++)cout<<" "<<stage[i];
       cout<<" cpu "<<seconds()<<" wall "<<omp_get_wtime()-st<<endl;
    }
};
vector<I> thresholds;
U transpose49(U m){
   U u=0;for(;m;){I x=pop(m);u|=bit(x/7+7*(x%7));}return u;
}
struct Fast{
    Tally stats;
    Projected board;
    Range list[2][6];
    vector<I> mark=vector<I>(faces.board.size());
    I tick=0;
    int allow[4]{};
    bool pair(int p,int d,int e){
       assert(p+d+e==6&&d<e);
       stats.pairs++;
       for(int side=0;side<2;side++){
           int x=side?e:d,y=side?d:e;
           int low=0;
           for(int j=1;j<7;j++){
               auto&r=list[side][j-1];r.count=0;r.any=false;r.v.clear();
               if(allow[x]>>j&1){
                  U a=board.face[0][x][j];
                  if(p>y)a=transpose49(a);
                  r.prepare(a,board.face[p][x][j],board.face[y][x][j]);
               }
               if(!r.count&&++low>2){stats.stage[0]++;return false;}
           }
       }
       for(int k=0;k<(int)thresholds.size();k++){
           I cap=thresholds[k];int wild[2]{};bool extra=false;
           for(int s=0;s<2;s++)for(auto&r:list[s]){
              if(!r.count)continue;
              if(r.count>cap){r.any=true;wild[s]++;continue;}
              if(k==0||r.any){
                 r.any=false;r.expand();extra=true;stats.raw+=r.v.size();
              }
           }
           if(!extra||(wild[0]>=4&&wild[1]>=4))continue;
           bool again;
           do{
               stats.rounds++;again=false;
               for(int s:{0,1}){
                  if(wild[1-s]>=4)continue;
                  int low=0;
                  for(int i=0;i<6;i++){
                    Range&r=list[s][i];if(r.any)continue;
                    if(!r.v.empty()){
                       for(auto&w:r.v)w.credit=wild[1-s];
                       for(int j=0;j<6;j++){
                          auto&t=list[1-s][j];if(t.any||t.v.empty())continue;
                          if(!++tick){fill(mark.begin(),mark.end(),0);tick=1;}
                          for(auto&w:t.v)mark[w.b[i]]=tick;
                          for(auto&w:r.v)w.credit+=mark[w.b[j]]==tick;
                       }
                       auto end=remove_if(r.v.begin(),r.v.end(),[](const Compact&w){return w.credit<4;});
                       if(end!=r.v.end()){again=true;r.v.erase(end,r.v.end());}
                    }
                    if(r.v.empty()&&++low>2){stats.stage[k+1]++;return false;}
                  }
               }
           }while(again);
       }
       return true;
    }
    bool run(gpu::Found t){
       stats.seen++;
       Restored q;q.form(t);board.make(q.p);
       allow[1]=q.bgood;allow[2]=q.cgood;allow[3]=q.dgood;
       // The GPU already did one weak B-pivot pass. Try another pivot first.
       for(int p:{2,3,1})if(!pair(p,p==1?2:1,p==3?2:3)){
           stats.removed[p]++;return false;
       }
       stats.passed++;return true;
    }
};
int main(int argc,char**argv){
    assert(argc>=3);
    istringstream stream(argv[1]);I cap;
    while(stream>>cap){assert(thresholds.empty()||cap>thresholds.back());thresholds.push_back(cap);}
    assert(thresholds.size()>=1&&thresholds.size()<=7);
    cout<<"thresholds";for(I x:thresholds)cout<<" "<<x;cout<<endl;
    scan();plan();ix.open_();build();audit();
    for(int n=2;n<argc;n++){
       if(n==3){
          cout<<"checking producer"<<endl;
          while(!filesystem::exists("bare.complete"))this_thread::sleep_for(chrono::seconds(3));
       }
       string name=argv[n];double start=omp_get_wtime();
       ifstream f(name+".bin",ios::binary);ofstream g(name+"_fast.bin",ios::binary);assert(f&&g);
       constexpr I CHUNK=65536;
       vector<gpu::Found> batch(CHUNK);vector<int> pass(CHUNK);
       Tally total;
       while(true){
          f.read((char*)batch.data(),24*CHUNK);assert(f.gcount()%24==0);
          I m=f.gcount()/24;if(!m)break;
          #pragma omp parallel
          {
             Fast worker;
             #pragma omp for schedule(dynamic,4)
             for(I i=0;i<m;i++)pass[i]=worker.run(batch[i]);
             #pragma omp critical
             total.add(worker.stats);
          }
          for(I i=0;i<m;i++)if(pass[i])g.write((char*)&batch[i],24);
          assert(g);total.show("tick",start);
       }
       assert(f.eof());g.close();assert(g);total.show(name,start);
    }
}
