import sys
from pathlib import Path
from verify_upper29 import *

def main():
    types,hist,dets=five_types()
    with open('work/fourtypes.dat','w') as out:
        for g in combinations_with_replacement(range(13),4):
            l=lcm(25,*(x.denominator for i in g for x in hist[i]))
            vals=[list(hist[i]) for i in g]
            bits=0
            axes=[]
            for vs in vals:
                axes.append([(int(v*l),1<<(bits+j)) for j,v in enumerate(vs)])
                bits+=len(vs)
            costs={}
            for a,b,c,d in product(*axes):
                q=24*l//25-a[0]-b[0]-c[0]-d[0]
                if q>=0:
                    costs[q]=costs.get(q,0)|a[1]|b[1]|c[1]|d[1]
            sf=squarefree(prod(dets[i] for i in g))
            print(*g,l,sf,(1<<bits)-1,len(costs),file=out)
            for n,b in sorted(costs.items()):print(n,b,file=out)
if __name__=='__main__':main()
