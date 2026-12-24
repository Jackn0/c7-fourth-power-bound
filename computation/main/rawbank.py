"""Instrument the last stage to retain *all* of its initial options in physical coordinates."""
from pathlib import Path
p=Path('snap.cpp').read_text()
def sub(s,t):
 global p
 assert p.count(s)==1
 p=p.replace(s,t)
sub('struct Offer{','''ofstream keep("banks.bin",ios::binary);
struct Offer{
   void dump(int axis,int site)const{
      unsigned char buf[44]{};buf[0]=7*axis+site;
      for(auto&v:points){
         int i=49*v[0]+7*v[1]+v[2];
         assert(i>=0&&i<343);
         buf[1+(i>>3)]|=1<<(i&7);
      }
      keep.write((char*)buf,44);assert(keep);
   }''')
sub('return visit(u,0);','''auto first=keep.tellp();
     for(int h=0;h<3;h++)anchors[h].dump(h,slot0[h]);
     for(int h=0;h<4;h++)for(int j=0;j<7;j++)
       for(auto&q:words[h][j])q.dump(h,j);
     cout<<"bank "<<v.group<<" "<<v.i<<" "<<v.j<<" "<<v.sym<<" "<<v.pad<<" "<<v.pos<<" "<<first<<" "<<keep.tellp()<<endl;
     return visit(u,0);''')
sub('ct.show();assert(ct.records==todo.size());','keep.close();assert(keep);ct.show();assert(ct.records==todo.size());')
Path('bankexport.cpp').write_text(p.replace('#include "star.inc"','#include "starbank.inc"'))
