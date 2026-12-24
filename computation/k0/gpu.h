#pragma once
#include "card.h"
namespace search {
using I=uint32_t;using U=uint64_t;using B=uint8_t;using H=uint16_t;
constexpr I HASH_SIZE=1u<<25, NFACE=1785442, MAXREC=200000,MAXMEL=1u<<28,MAXJOB=1u<<24,MAXIDX=1u<<19;
struct alignas(16) Face { I small,valid,operation[14]; };
struct alignas(16) Hash { U key; I id,high; };
struct alignas(16) Coded { H a[14],z,low; };
struct Hit{I i,j;};
struct Span2{I left,right,base,nx,ny;};
struct Group {
  Span2 p[14];
  I n,h,slots,indices;
};
struct Map {I map[8];};
struct Run{U total,keep,checked,hard,calls,reads;};
struct Pack{
   Card *cards;
   Span *span;
   Offsets *off;
   Map *tr;
   Face *face;
   Hash *hash;
   I *bits;
   Coded *left,*right;
   I *slots,*idx;
   Hit *out;
   I *cnt;
   void *work,*again;
   I *cnt2;
   U *count;
};
struct Settings{int budget,detail,anchor;};
void start(Pack&b,const Card*cards,const Span*span,const Offsets*off,const Map*tr,const Face*face,const Hash*hash,U bytes);
void rebuild(const Pack&b,int h,U bytes);
void load(const Pack&b,const Group&g,const Coded*l,const Coded*r,const I*idx);
void submit(const Pack&b,const Group&g,I first,I last,Settings settings,Run&n,Hit*out);
}
