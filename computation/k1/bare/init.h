#pragma once
#include "k1tri.h"
#include <omp.h>
namespace layer{
using namespace dy;
using H=uint16_t;using B=uint8_t;
vector<vector<I>> stock;
Atlas atlas;
struct Task{
    KS entry;
    First a;
    vector<array<H,2>> maps; // unused
    array<vector<H>,392> ops;
    I size()const{return stock[entry.type].size()*symmetry[entry.type].size();}
    void gen(I index,I j){
        I id=indices[index][j];entry={H(index),H(j),id};a.begin(entry);
        // for each image of M store all maps to a.key
        for(int h=0;h<392;h++){
            U z=act(normals[id],h);I op=mapper[faces.get(z)].op;
            if(op!=I(h))continue;
            for(int u=0;u<392;u++)if(act(z,u)==a.key)ops[op].push_back(u);
            assert(ops[op].size()==symmetry[id].size());
        }
    }
};
vector<Task> tasks;
void scan(){
    seed();atlas.fill();stock.resize(normals.size());
    I t=0;
    for(auto&v:atlas.a){
        TrioGrid g(v);
        for(int i=0;i<3;i++)for(int j=0;j<7;j++){
           I k=faces.get(g.m[i][j]|g.m[i][nx(j)]);assert(k);
           if(k<=highest)stock[mapper[k].type].push_back(21*t+7*i+j);
        }
        t++;
    }
    cout<<"stock "<<seconds()<<endl;
}
L count(I id){return stock[id].size()*symmetry[id].size();}
void plan(){
    L costs[4][11]{},ng[4][11]{},samples[4]{};
    for(I i=0;i<indices.size();i++){
        auto&s=indices[i];
        array<I,7> order[3];pair<L,int> best={LLONG_MAX,-1};
        for(int j=0;j<3;j++){
            iota(order[j].begin(),order[j].end(),7*j);
            stable_sort(order[j].begin(),order[j].end(),[&](I a,I b){return count(s[a])<count(s[b]);});
            L val=0;for(int v=0;v<3;v++)val+=count(s[order[j][v]]);
            best=min(best,make_pair(val,j));
        }
        for(int v=0;v<3;v++){
            I j=order[best.second][v];
            tasks.emplace_back().gen(i,j);
            auto&f=tasks.back();int r=f.a.r;
            costs[v][r]+=f.size();ng[v][r]++;samples[v]+=f.size();
        }
    }
    for(int v=0;v<3;v++){
       cout<<"stage "<<v<<" total "<<samples[v]<<" cnt";
       for(int r=7;r<=10;r++)cout<<" "<<ng[v][r];cout<<" cost";
       for(int r=7;r<=10;r++)cout<<" "<<costs[v][r];cout<<" cpu "<<seconds()<<endl;
    }
}
}
