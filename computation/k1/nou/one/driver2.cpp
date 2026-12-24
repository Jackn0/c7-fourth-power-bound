#include "front.h"
namespace gpu {void setupAugment(const U*grid,const U*key,const I*id,const U*base);}
using namespace layer;
struct Counters{
    U visited=0,firsts=0,done=0,expected=0,tested=0,thirds=0,queries=0,quad=0,reverse=0,possible=0;
    void add(gpu::Counts a){
      tested+=a.tested;thirds+=a.thirds;queries+=a.queries;quad+=a.quad;reverse+=a.reverse;possible+=a.possible;
    }
    void add(Batch&b){
       visited+=b.visited;firsts+=b.firsts;done+=b.s.size();expected+=b.thirds;
    }
    void show(string prefix,U i,double start){
       assert(tested==expected);
       cout<<prefix<<" "<<i<<" visited "<<visited<<" keys "<<firsts<<" rows "<<done<<" tested "<<tested<<" thirds "<<thirds<<" queries "<<queries<<" quad "<<quad<<" reverse "<<reverse<<" possible "<<possible<<" cpu "<<seconds()<<" wall "<<omp_get_wtime()-start<<endl;
    }
};
struct Run{
   gpu::Workspace w;
   vector<gpu::Pair> p;vector<gpu::Source> s;
   gpu::Found*ans=nullptr;
   ofstream out;
   double start=omp_get_wtime();
   void prepare(){
      scan();plan();ix.open_();read_();tables();
      cout<<"loading "<<seconds()<<" wall "<<omp_get_wtime()-start<<endl;
      buildLoc();
      auto*r=new gpu::Rec[nsource];
      auto*v=new I[U(nsource)*7];Bank c{r,v};
      U n=0,h0=0,h1=0;
      #pragma omp parallel
      {
         vector<U> temp;
         #pragma omp for schedule(dynamic,16) reduction(+:n,h0,h1)
         for(I j=1;j<ix.vals.size();j++){
            c.buildOne(j);c.sorted(j,temp);auto l=loc[j];n+=l.len;
            for(I k=0;k<l.len;k++){
              U a=r[l.start+k].pos,b=l.start+k;
              for(int d=0;d<7;d++){
                 a=a*0xb7813ef427fa83a7ULL+r[l.start+k].at[d];
                 b=b*0xc74f118a73321e87ULL+v[U(l.start)*7+U(l.len)*d+k];
              }
              h0+=hash64(a);h1+=hash64(b);
            }
            if(j%1000000==0){
               #pragma omp critical
               cout<<"generated "<<j<<" wall "<<omp_get_wtime()-start<<endl;
            }
         }
      }
      assert(n==nsource);
      cout<<"checks "<<n<<" "<<h0<<" "<<h1<<endl;
      cout<<"loaded "<<seconds()<<" wall "<<omp_get_wtime()-start<<endl;
      gpu::initialize(w,r,v,bloom.data(),FaceTable.data(),Signature.data());
      delete[]r;delete[]v;
      vector<U> primary;
      for(auto &t:tasks)for(U m:t.a.a)primary.push_back(m);
      assert(primary.size()==3048*7);
      gpu::setupAugment(faces.board.data(),faces.key,faces.id,primary.data());
      ans=new gpu::Found[gpu::MaxFourth];s.reserve(gpu::MaxInput);p.reserve(gpu::MaxInput);
      cout<<"device "<<seconds()<<" wall "<<omp_get_wtime()-start<<endl;
   }
   void launch(Counters&all,I u,I v){
      if(u==v)return;
      gpu::Counts c{};
      gpu::submit(w,p.data()+u,s.data()+u,v-u,c,ans);
      if(c.thirds>gpu::MaxThird||c.reverse>gpu::MaxFourth){
         assert(v-u>1);
         cout<<"resize "<<u<<" "<<v<<" "<<c.thirds<<" "<<c.reverse<<endl;
         launch(all,u,(u+v)/2);launch(all,(u+v)/2,v);
         return;
      }
      all.add(c);
      out.write((char*)ans,c.possible*sizeof(*ans));assert(out);
   }
   void one(string label,I stride,I off,I lo,I hi){
      auto parts=split(stride,off,lo,hi);
      U expected=0;
      for(I t=lo;t<hi;t++){
         I id=tasks[t].entry.type;
         expected+=((stock[id].size()+stride-1-off)/stride)*symmetry[id].size();
      }
      cout<<"begin "<<label<<" stride "<<stride<<" off "<<off<<" lo "<<lo<<" hi "<<hi<<" expected "<<expected<<" parts "<<parts.size()<<endl;
      out.open(label+".bin",ios::binary);assert(out);
      Counters all;
      constexpr I nstep=72;
      for(I i=0;i<parts.size();i+=nstep){
          I end=min<I>(parts.size(),i+nstep);
          vector<Batch>b(end-i);
          #pragma omp parallel for schedule(dynamic,1)
          for(I j=i;j<end;j++){
             auto&z=b[j-i];auto u=parts[j];z.s.reserve(16384);z.p.reserve(16384);
             visitPiece(u,stride,[&](const auto&grid,I pos,H op){z.add(u.task,grid,pos,op);});
          }
          s.clear();p.clear();
          for(auto&z:b){
             all.add(z);
             p.insert(p.end(),z.p.begin(),z.p.end());s.insert(s.end(),z.s.begin(),z.s.end());
          }
          assert(s.size()==p.size()&&s.size()<=gpu::MaxInput);
          launch(all,0,p.size());
          if(!i||end==parts.size()||(i/nstep)%10==1)all.show("next",end,start);
      }
      assert(all.visited==expected);
      out.close();assert(out);
      all.show("end",hi,start);
   }
};
int main(int argc,char**argv){
    assert(argc>=6&&argc%5==1);Run r;r.prepare();
    for(int i=1;i<argc;i+=5)r.one(argv[i],atoi(argv[i+1]),atoi(argv[i+2]),atoi(argv[i+3]),atoi(argv[i+4]));
    if(getenv("QUEUE")){
        for(int i=0;;i++){
            string file=string(getenv("QUEUE"))+to_string(i);
            cout<<"waiting "<<file<<endl;
            for(int k=0;k<240&&!filesystem::exists(file);k++)this_thread::sleep_for(chrono::seconds(2));
            if(!filesystem::exists(file))break;
            ifstream q(file);string name;assert(q>>name);
            if(name=="end")break;
            I a,b,c,d;assert(q>>a>>b>>c>>d);
            assert(!filesystem::exists(name+".bin"));
            r.one(name,a,b,c,d);
        }
    }
}
