"""Pointwise relaxation of the common extension problem, one position at a time."""
from charts import *
def upper(bank):
    tables=[collections.defaultdict(list)for _ in range(4)]
    for h,s,Q in bank:tables[h][s].append(Q)
    def credit(p,h):
       return sum(max([0]+[len(Q)-31 for Q in V if (p[h]-s)%7>=2 or p[:h]+p[h+1:] in Q])for s,V in tables[h].items())
    return [p for p in it.product(range(7),repeat=4)
        if all(credit(p,h)>=5 for h in range(4))]
if __name__=='__main__':
 for arg in sys.argv[1:]:
    for rec,s,bank,w,ok in split(Path(arg)):
        z=upper(bank)
        bad=[(x,y)for x,y in it.combinations(z,2)if not legal(x,y)]
        print(s,len(bank),'points',len(z),'edges',len(bad),bad[:1])
