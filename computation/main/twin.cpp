// Independent optional audit of the preceding exactly-two-full-axes case.
// Open all 14 positions. No union bound, rank, Bloom or density test.
#include "final.h"
#define main obsolete_six
#include "chain6.cpp"
#undef main
struct TwoSrc {I src;H u;};
vector<vector<TwoSrc>> list33;
vector<vector<H>> fix33;
void compose(){
 seed();tab.db.fill();ix.open_();
 list33.resize(normals.size());fix33.resize(normals.size());U total[11]{},nt=0;
 for(I a=0;a<seeds.size();a++){
    TrioGrid g(seeds[a]);int u=0;
    for(int x=0;x<3;x++)for(int i=0;i<7;i++,u++){
      U b=g.m[x][i]|g.m[x][nx(i)];I d=indices[a][u];
      int op=0;while(op<392&&act(b,op)!=normals[d])op++;assert(op<392);
      list33[d].push_back({21*a+I(u),H(op)});
    }
 }
 for(I d=0;d<normals.size();d++){
   for(int s=0;s<392;s++)if(act(normals[d],s)==normals[d])fix33[d].push_back(s);
   auto n=list33[d].size();assert(n&&fix33[d].size());
   auto u=n*(n+1)/2*fix33[d].size();total[pc(normals[d])]+=u;nt+=n;
 }
 assert(nt==21336);
 for(int i=0;i<=10;i++)if(total[i])cout<<"pairs "<<i<<" "<<total[i]<<endl;
 U n=0,peak=0;I keys=0;
 for(I i=1;i<ix.vals.size();i++){
   auto&v=ix.vals[i];I a=v.key>>21,b=v.key&((1<<21)-1);
   if(a>highest||b>highest)continue;
   U t=v.len*faces.maps(a,b,v.key).size();
   assert(t>0);sizes[0][i]=t;n+=t;peak=max(peak,t);keys++;
 }
 cout<<"keys "<<keys<<" count "<<n<<" peak "<<peak<<" sec "<<seconds()<<endl;
}
Raw projection(int d,int i,int op){
 auto s=list33[d].at(i);
 Grid g=get_grid(seeds[s.src/21],s.src%21,s.u);
 if(op>=0)for(auto&v:g)v=act(v,op);
 assert((g[0]|g[1])==normals[d]);
 Raw a;a.form(g);return a;
}
int main(int argc,char**argv){
 assert(argc==3);I jump=atoi(argv[1]);compose();if(!jump)return 0;
 fillcache();
 string pref=argv[2];
 for(I d=0;d<normals.size();d++){
    int n=list33[d].size();U seen=0,hits=0,hard=0,visits=0,sz=0;
    vector<Raw>a(n),b(n);for(int i=0;i<n;i++)a[i]=projection(d,i,-1);
    for(int op:fix33[d]){
       for(int i=0;i<n;i++)b[i]=projection(d,i,op);
       #pragma omp parallel reduction(+:seen,hits,hard,visits,sz)
       {
         vector<I> flags(faces.board.size());I tag=0;
         ofstream out(pref+to_string(omp_get_thread_num())+".db",ios::binary|ios::app);
         assert(out);
         #pragma omp for schedule(dynamic,4)
         for(I i=0;i<I(n);i++){
           for(I j=i+hash64((U(d)<<40)^(U(op)<<24)^i)%jump;j<I(n);j+=jump){
             seen++;Due pair;I mask[2]{};
             for(int k=0;k<14;k++){
               I x=a[i].face[k],y=b[j].face[k];assert(x<=highest&&y<=highest);
               I id=ix.get(faces.orbit(x,y));if(!id)continue;
               mask[k/7]|=1u<<(k%7);
               const auto& v=ix.vals[id];auto mv=faces.maps(x,y,v.key);
               assert(!mv.empty());
               pair.what[k/7][k%7]={id,I(mv[0])};
               sz+=v.len*mv.size();
             }
             if(pc(mask[0])<5||pc(mask[1])<5)continue;
             hits++;Check c;int rc=c.check(pair,flags,tag);visits+=c.tries;
             if(rc<0){
               hard++;Hit3 hit{d,i,j,H(op),uint8_t(c.mask(0)),0,0,uint8_t(c.mask(1)),0,0};
               out.write((char*)&hit,sizeof(hit));
             }
           }
         }
         out.close();assert(out);
       }
    }
    if(jump==1)assert(seen==U(n)*(n+1)/2*fix33[d].size());
    cout<<"twin "<<d<<" board "<<normals[d]<<" n "<<n<<" s "<<fix33[d].size()<<" seen "<<seen<<" with "<<hits<<" left "<<hard<<" raw "<<sz<<" visits "<<visits<<" sec "<<seconds()<<endl;
 }
 return 0;
}
