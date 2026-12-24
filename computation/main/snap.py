from pathlib import Path
base=Path('crossend.cpp').read_text()
def replace(q,r):
 global base
 assert base.count(q)==1
 base=base.replace(q,r)
replace('int weight;', '''int weight;
   vector<array<int,3>> points;
   void write(int h,int s) const{
      cout<<"chart "<<h<<" "<<s;
      for(auto&p:points)cout<<" "<<p[0]<<p[1]<<p[2];
      cout<<endl;
   }''')
replace('int selected[3],m=0;','points=pts;int selected[3],m=0;')
replace('if(!depth)ct.remain++;','''if(!depth){
         ct.remain++;
         cout<<"start "<<ct.records<<endl;
         for(int i=0;i<3;i++)anchors[i].write(i,slot0[i]);
         for(int i=0;i<4;i++)for(int j=0;j<7;j++)for(I k:u.ids[i][j])
            words[i][j][k].write(i,j);
         cout<<"end "<<ct.records<<endl;
      }''')
replace('if(visit(part,depth+1))return true;', '''if(visit(part,depth+1)){q.write(h,s);return true;}''')
Path('snap.cpp').write_text(base)
