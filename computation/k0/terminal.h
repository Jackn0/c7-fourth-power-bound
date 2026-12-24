#pragma once
#include "stage.h"
namespace term {
using namespace table;
using Unit=bench::Unit;
constexpr I BLOCK=1u<<18;
struct Location {
    I pos;uint8_t op,pad;H death;
    bool operator<(const Location&b)const{return death>b.death;}
};
static_assert(sizeof(Location)==8);
int rel(int from,int to){
   int p=(from^to)&4;
   return p|((to^(p?((from&1)<<1)|((from&2)>>1):from))&3);
}
int und(int op,int d){return md(op/56?6-d+op/8%7:d-op/8%7);}
struct Query {
    I id,inv,count;
};
struct Rec {
    I pos,r,s;
    int z,u,v;
    Rec(Location t,int inv):pos(t.pos),r(t.op),s(inv),z(pos/49%3),u(pos/7%7),v(pos%7){}
};
struct DB:Store {
    unique_ptr<Location[]> all;
    vector<I> basefast;
    unique_ptr<uint8_t[]> fast;
    uint8_t*address(I q,I k)const{
        return fast.get()+U(basefast[q])*128+U(off[q].m[k]-off[q].m[0])*128;
    }
    int shortcut(const Query&x,I slot,I fid,I h)const{
        if(!basefast[x.id])return 0;
        int target=shift[fid][x.inv&7]&65535;
        int top=address(x.id,byD(slot,x.inv))[target];
        int wanted=1+h/16;
        return top==wanted?0:(top>wanted?1:-1);
    }
    unique_ptr<I[]> posting;
    static I code(I local,I index){assert(local<16384&&index<BLOCK);return (local<<18)|index;}
    const I*ptr(I q,int slot)const{
       auto&w=span[q];
       return posting.get()+U(w.base)*7+U(w.end-w.base)*slot;
    }
    void make(){
       init(2);prep();all.reset(new Location[YIELD_LIMIT]);posting.reset(new I[U(YIELD_LIMIT)*7]);
       basefast.resize(NUM_Q);
       U offset=1;
       for(I i=1;i<NUM_Q;i++)if(span[i].end-span[i].base>=512){
          basefast[i]=offset;
          offset+=(i+1<NUM_Q?off[i+1].m[0]:bytes/16)-off[i].m[0];
       }
       assert(offset*128<11000000000ULL);
       cout<<"fast bytes "<<offset*128<<endl;
       fast.reset(new uint8_t[offset*128]());
       L tested=0;I peak=0;
       #pragma omp parallel reduction(+:tested) reduction(max:peak)
       {
        vector<I> tmp(BLOCK),hist(16384);
        #pragma omp for schedule(dynamic,128)
        for(I i=1;i<NUM_Q;i++){
          auto&link=ix.vals[i];auto&sp=span[i];I cursor=sp.base;
          auto*base=all.get()+sp.base;
          for(I j=0;j<link.len;j++){
             I raw=ix.place[link.base+j],id=raw/147;
             int z=raw/49%3,u=raw/7%7,v=raw%7;
             auto&g=panels[id];
             I x=changeId[g[(z+1)%3*7+u]][faceOp(v,0)],y=changeId[g[(z+2)%3*7+v]][faceOp(u,1)];
             const auto ops=faces.maps(x,y,link.key);assert(ops.size()==sp.unused);
             for(int op:ops)all[cursor++]={raw,uint8_t(op),0,db.death[id]};
          }
          assert(cursor==sp.end);sort(all.get()+sp.base,all.get()+sp.end);
          sp.high=base->death;
          I n=sp.end-sp.base;peak=max(peak,n);
          I* p=posting.get()+U(sp.base)*7;
          for(I j=0;j<n;j++){
             Location t=base[j];Rec rec(t,0);
             auto &r=panels[t.pos/147];int mode=coding(rec.u,rec.v,t.op);int z=rec.z;
             for(int d=0;d<7;d++){
                I fid=changeId[r[z*7+d]][mode],dest=byD(d,t.op);
                p[U(n)*dest+j]=code(shift[fid][0]&65535,j&(BLOCK-1));
                if(basefast[i]){
                   auto&answer=address(i,dest)[shift[fid][0]&65535];
                   if(!answer)answer=1+t.death/16;
                }
             }
             if(t.pos%19727==3){
                Shape q;q.unpack(db.db,t.pos);auto w=change(q,t.op,0);
                assert(w.x==faces.board[link.key>>21]&&w.y==faces.board[link.key&CID_MASK]);
                for(int d=0;d<7;d++)assert((p[U(n)*d+j]>>18)==(shift[faces.get(w.plane[d]|w.plane[nx(d)])][0]&65535));
                tested++;
             }
          }
          for(I st=0;st<n;st+=BLOCK){
             I m=min(BLOCK,n-st);
             for(int d=0;d<7;d++){
                I*a=p+U(n)*d+st;
                if(m<8192)sort(a,a+m);
                else{
                   fill(hist.begin(),hist.end(),0);
                   for(I j=0;j<m;j++)hist[a[j]>>18]++;
                   I s=0;for(I&u:hist){I v=u;u=s;s+=v;}
                   assert(s==m);
                   for(I j=0;j<m;j++)tmp[hist[a[j]>>18]++]=a[j];
                   memcpy(a,tmp.data(),m*4);
                }
                if(i%104729==2||m>=8192)assert(is_sorted(a,a+m));
             }
          }
        }
       }
       cout<<"posting "<<YIELD_LIMIT<<" checked "<<tested<<" largest "<<peak<<" sec "<<elapsed()<<endl;
    }
    Query get(I x,I y,H h)const{
       auto k=faces.orbit(x,y);
       I id=ix.get(k);if(!id||span[id].high<h)return {};
       auto&v=span[id];auto a=all.get()+v.base;I n=v.end-v.base;
       if(a[n-1].death<h){
          I i=1,j=n;while(i<j){I m=(i+j)/2;if(a[m].death>=h)i=m+1;else j=m;}
          n=i;
       }
       assert(n&&a[n-1].death>=h);
       return {id,I(faces.maps(x,y,k)[0]),n};
    }
    I board(const Rec&r,int d)const{
       int k=und(r.r,byD(d,r.s));
       int v=(r.r^r.s)&7;if(r.s&4)v=(v&4)|((v&1)<<1)|((v&2)>>1);
       return changeId[panels[r.pos/147][r.z*7+k]][coding(r.u,r.v,v)];
    }
    int prelow(const Rec&r,int axis,int h)const{
       int a=axis;
       if(r.s&4)a^=1;
       if(r.r&4)a^=1;
       I src=(r.z+1+a)%3;
       const Axis&ma=marks[r.pos/147].dim[src];
       int sign=((r.r^r.s)>>(axis^((r.s>>2)&1)))&1;
       int off=a?r.v:r.u,low=0;
       for(int j=0;j<2;j++)if(ma.rk[j]<h){
          int v=md(ma.loc[j]-off);if(sign)v=md(-v);
          low|=1<<v;
       }
       return low;
    }
    // For every candidate D attached to q, find all whose slot i contains exactly the C/D plane fid.
    template<class Fn>void pull(const Query&q,I i,I fid,Fn&&fn)const{
       int s=byD(i,q.inv);
       I target=shift[fid][q.inv&7]&65535;
       const I*a=ptr(q.id,s);
       for(I j=0;j<q.count;j+=BLOCK){
          I n=min(BLOCK,q.count-j),v=code(target,0),lim=code(target,n-1);
          auto k=lower_bound(a+j,a+j+(min(BLOCK,span[q.id].end-span[q.id].base-j)),v);
          for(auto e=a+j+min(BLOCK,span[q.id].end-span[q.id].base-j);k!=e&&*k<=lim;k++){
              I sel=j+(*k&(BLOCK-1));assert(sel<q.count);
              Rec r(all[span[q.id].base+sel],q.inv);
              assert(board(r,i)==fid);
              if(fn(r))return;
          }
       }
    }
};
struct Layer {
    U a,b,c,lo,hi;
    Layer(const Shape&q,int off):a(0),b(0),c(0),lo(0),hi(0){
       for(int j=0;j<7;j++)for(U p=q.plane[j];p;){
          int z=pop(p),x=z/7,y=z%7,k=md(j-off);
          if(!x)a|=bit(7*y+k);
          if(!y)b|=bit(7*x+k);
          if(!k)c|=bit(z);
          if(x>=2&&y>=2&&k>=2){
             int loc=(x-2)*25+(y-2)*5+k-2;
             if(loc<64)lo|=bit(loc);else hi|=bit(loc-64);
          }
       }
    }
    bool meet(const Layer&v,U sa,U sb,U sc,int overlap)const{
       return !(((a^v.a)&sa)|((b^v.b)&sb)|((c^v.c)&sc))&&pc(lo&v.lo)+pc(hi&v.hi)>=overlap;
    }
};
struct Gauge {
    U pair=0,attempt=0,recheck=0,cand=0,possible=0,win=0,pull=0,formed=0,check=0,pass=0,fail=0,hard=0,hit=0;
    void add(const Gauge&b){
       pair+=b.pair;attempt+=b.attempt;recheck+=b.recheck;cand+=b.cand;possible+=b.possible;
       win+=b.win;pull+=b.pull;formed+=b.formed;check+=b.check;pass+=b.pass;fail+=b.fail;hard+=b.hard;hit+=b.hit;
    }
    void print()const{
       cout<<" pairs "<<pair<<" attempts "<<attempt<<" checked "<<recheck<<" candidates "<<cand<<" admitted "<<possible<<" windows "<<win<<" postings "<<pull<<" recovered "<<formed<<" joins "<<check<<" ok "<<pass<<" fail "<<fail<<" budget "<<hard<<" pending "<<hit;
    }
};
}
