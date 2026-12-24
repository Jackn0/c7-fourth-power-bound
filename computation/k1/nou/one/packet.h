#pragma once
#include <stdint.h>
namespace gpu{
using I=uint32_t;
using U=uint64_t;
using L=unsigned long long;
struct Face{
    I turn[7],map[8],pop;
};
struct Sig{U h,x,y;};
struct Rec{I at[7],pos;};
struct Piece{I x,y,base,len,op,w;};
struct Pair{
    Piece p[2][7]; // C=0, D=1
    I rank[3],r;
};
struct Found{
    I task,pos_b,pos_c,pos_d;
    uint16_t op_b;
    uint8_t op_c,op_d,c,d,valid_c,valid_d;
};
static_assert(sizeof(Found)==24);
struct Source{
    I task,pos_b;
    uint16_t op_b;
    uint8_t swap,prev_b;
};
struct Third{I unit,pos,slot,eligible;};
struct Fourth{I nth,slot,pos,valid;};
struct Counts{
    L tested,thirds,queries,quad,reverse,possible;
};
struct Workspace{
    Rec *records;
    I *perms;
    U *bloom;
    Face *faces;
    Sig *sg;
    Pair *pairs;
    Third *third;
    Fourth *fourth;
    Counts *stats;
    Source *source;
    Found *answer;
};
constexpr I MaxInput=1500000,MaxThird=1<<24,MaxFourth=1<<24;
void initialize(Workspace&w,const Rec*r,const I*perm,const U*bloom,const Face*faces,const Sig*sg);
void submit(Workspace&w,const Pair*p,const Source*s,I n,Counts&count,Found*ans);
}
