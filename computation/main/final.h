#pragma once
#include "screen.h"
namespace small {
using Wide=array<U,3>;
struct Poss{
    U a=0,b=0;Wide ext{};array<I,7> hit{};
    Poss(const Shape&s){
       for(int d=0;d<7;d++){
         I f=faces.get(s.plane[d]|s.plane[nx(d)]);assert(f);hit[d]=f;
         for(U w=s.plane[d];w;){
           int z=pop(w),x=z/7,y=z%7;
           if(x==0)a|=bit(7*y+d);
           if(y==0)b|=bit(7*x+d);
           if(x>1&&y>1){
              int i=d*25+(x-2)*5+(y-2);
              ext[i/64]|=bit(i%64);
           }
         }
       }
    }
};
U rotate_bands(U p,int j){while(j--)p=((p&~b0)>>1)|((p&b0)<<6);return p;}
struct Linker{
    vector<Poss> p[2][7];
    Grid lx[2]{},ly[2]{};
    L occupied[2][7]{};
    I count[2][7]{};
    L loaded=0,steps=0;
    void form(const Base&a,const Base&b){
       for(int h=0;h<2;h++){
         for(int g=0;g<7;g++)for(int side:{0,1}){
            for(U m=(side?b.g:a.g)[g];m;){
               int i=pop(m),x=i/7,y=i%7;if(h)swap(x,y);
               (side?ly:lx)[h][x]|=bit(7*g+y);
               if(side==0||g>=2)occupied[h][x]++;
            }
         }
         for(int i=0;i<7;i++){
             I x=a.face[7*h+i],y=b.face[7*h+i];
             assert(faces.board[x]==(lx[h][i]|lx[h][nx(i)]));
             assert(faces.board[y]==(ly[h][i]|ly[h][nx(i)]));
             auto k=faces.orbit(x,y);auto&r=ix.vals[ix.get(k)];
             if(!r.len)continue;
             auto inv=faces.maps(x,y,k).at(0);
             auto&z=p[h][i];
             for(I j=0;j<r.len;j++){
                Shape m;m.unpack(tab.db,ix.place[r.base+j]);
                for(int op:faces.maps(faces.get(m.x),faces.get(m.y),k)){
                   Shape q=change(m,op,inv);
                   assert(q.x==faces.board[x]&&q.y==faces.board[y]);
                   if((++loaded)%3343==1)validate(q);
                   z.emplace_back(q);
                }
             }
             count[h][i]=z.size();
         }
       }
    }
    using Ver=array<U,2>;
    int live(int h){
       int m=0;for(int i=0;i<7;i++)if(!p[h][i].empty())m|=1<<i;return m;
    }
    int cross(vector<Ver>&stamp){
       // Require the same physical AB plane at the crossing. Repeatedly remove
       // candidates that are supported in fewer than five perpendicular positions.
       int nloop=0;
       for(;;){
          nloop++;
          for(int h=0;h<2;h++)for(int i=0;i<7;i++)for(auto&u:p[h][i])
            for(int j=0;j<7;j++)stamp[u.hit[j]][h]|=bit(7*j+i);
          bool change_=false;
          for(int h=0;h<2;h++)for(int i=0;i<7;i++){
            auto&q=p[h][i];int k=0;
            for(auto&u:q){
               int n=0;
               for(int j=0;j<7;j++)n+=int(stamp[u.hit[j]][1-h]>>(7*i+j))&1;
               if(n>=5)q[k++]=u;
            }
            // Erase after all lists have been filtered.
            if(k<q.size())change_=true;
            count[h][i]=k;
          }
          // Entries compacted above may overwrite old masks. Clear the full
          // set of distinct indices by tracking all initially touched keys.
          for(I k:affected)stamp[k]={};
          for(int h=0;h<2;h++)for(int i=0;i<7;i++)p[h][i].erase(p[h][i].begin()+count[h][i],p[h][i].end());
          if(pc(live(0))<5||pc(live(1))<5)return nloop;
          if(!change_)return -nloop;
       }
    }
    vector<I> affected;
    int run(vector<Ver>&stamp){
        for(int h=0;h<2;h++)for(int i=0;i<7;i++)for(auto&u:p[h][i])
          for(I v:u.hit)if(!stamp[v][0]){stamp[v][0]=1;affected.push_back(v);}
        for(I v:affected)stamp[v]={};
        return cross(stamp);
    }
    int edge(int h,int i,int need,L&left){
       auto&u=p[h][md(i-1)];auto&v=p[h][i];
       for(auto&x:u)for(auto&y:v){
         if(++steps>20000000)return 1;
         if(((x.a^y.a)&lx[h][i])||((x.b^y.b)&ly[h][i]))continue;
         int m=pc(x.ext[0]&y.ext[0])+pc(x.ext[1]&y.ext[1])+pc(x.ext[2]&y.ext[2]);
         if(m>=need)return 1;
       }
       return 0;
    }
    bool edges(int h){
       int m=live(h),can=m;L left=0;
       for(int i=0;i<7;i++)if((m>>i&1)&&(m>>md(i-1)&1))
            if(!edge(h,i,15-occupied[h][i],left))can^=1<<i;
       for(int w=m;w;w=(w-1)&m)if(pc(w)==5){
         int adj=w&((w<<1)|(w>>6));if((adj&~can)==0)return true;
       }
       return false;
    }
};
}
