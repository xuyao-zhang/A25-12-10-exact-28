"""Exact exclusion of both 29-word cases containing a seven-word singular block.
Run beside verify_upper29.py. Python 3.9+, standard library only.
"""
from collections import Counter, defaultdict
from itertools import product, permutations, combinations, combinations_with_replacement
from math import prod, gcd, lcm
from verify_upper29 import (five_types, partitions, rank, require, squarefree,
                            projection, inverse_and_det, allowed_halves)

WEIGHT_DUAL = {
    '1,1,1,1,2,4,5': [-7, -7, -7, -7, -8, 8, 7, 6, 6, 6, 0, 0, 0, 6, 6, 0, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,1,1,3,3,5': [-1, -1, -1, -1, 0, 0, 1, 0, 0, 3, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,1,2,2,3,5': [0, -1, -1, -2, -5, 2, 0, 0, 0, 0, 3, 0, 0, 0, 1, 4, 0, 1, 1, 4, 0, 1, 0, 0, 0, 0, 0, 0],
    '1,1,1,2,2,4,4': [0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,1,2,3,3,4': [-1, -1, -1, 1, 0, 0, -1, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,2,2,2,2,5': [0, 0, -3, 0, -3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 4, 1, 0, 1, 1, 0, 1, 0, 0],
    '1,1,2,2,2,3,4': [0, -1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,2,2,2,2,3,3': [0, -1, -1, -1, -1, 1, -1, 0, 0, 0, 0, 0, 2, 0, 0, 3, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,1,2,3,5,7': [-1, -1, -1, -6, -3, 3, 1, 0, 0, 4, 0, 0, 0, 0, 4, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,1,3,3,5,6': [0, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
    '1,1,2,2,3,4,7': [-2, -2, 0, 0, 0, -2, 0, 0, 0, 0, 0, 3, 2, 0, 0, 0, 3, 2, 2, 0, 0, 0, 0, 0, 0, 1, 0, 0],
    '1,1,2,2,3,5,6': [0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0],
    '1,1,2,3,3,4,6': [0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0],
    '1,1,2,3,3,5,5': [0, -2, 0, 1, 1, -1, -1, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,2,2,3,3,4,5': [0, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
    '1,1,2,2,4,6,9': [0, 0, -1, 0, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,2,3,3,7,8': [-2, -2, 1, -1, -1, 1, -1, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,1,2,3,4,6,8': [-1, -1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0],
    '1,1,2,4,4,6,7': [0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
    '1,2,2,3,4,6,7': [0, 0, 0, 0, -1, 0, -1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0],
    '2,2,3,3,4,4,7': [-1, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    '1,2,3,4,5,7,8': [-1, -1, 1, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
}
FINAL_DUAL = [-6, 0, 1, 0, 9, -27, 0, 0, 1, 6, 9, -21, 0, 0, 1, 6, 9, -21, 0, -1, 0, 6, 8, -21, 0, 0, 0, 0, 0, 0, -16, 0, 0, 0, 14, -16, 1, -14, -14, 28, -2, 15, 16, -17, 13, 0, -17, 13, 0, 6, 10, 10, 3, 3, 0]

def check_weights():
    survivors=[]
    tested=0
    full_rank=0
    for d in range(2,33,2):
        for w in partitions(5*d//2,7,1,d-1):
            if gcd(d,*w)!=1:continue
            tested+=1
            sums=[0]
            for x in w:sums += [v+x for v in sums]
            masks=[i for i,z in enumerate(sums) if z==d]
            if len(masks)<7:continue
            pats=[[(i>>j)&1 for j in range(7)] for i in masks]
            if rank(pats)<7:continue
            full_rank+=1
            certificate=WEIGHT_DUAL.get(','.join(map(str,w)))
            if certificate is None:
                survivors.append((d,w))
                continue
            require(len(certificate)==28 and min(certificate[7:])>=0,'pair multipliers')
            require(10*sum(certificate[:7])+4*sum(certificate[7:])<0,'weight separation')
            for bits in pats:
                col=bits+[a*b for a,b in combinations(bits,2)]
                require(sum(x*y for x,y in zip(col,certificate))>=0,'invalid weight certificate')
    require(tested==222919 and full_rank==24 and survivors==[(4,(1,1,1,1,1,2,3)),(4,(1,1,1,1,2,2,2))],
            'unexpected seven-word weights')
    print('Primitive weights:',tested,'; full rank:',full_rank,'; certificates verified:',full_rank-len(survivors),
          '; survivors:',survivors)

def gram7():
    out = {}
    # 5 lights, one double, one triple.
    w=(1,1,1,1,1,2,3)
    for holes in combinations_with_replacement(range(4),5):
        if sum(holes)!=5 or holes.count(0)>1:continue
        pair = tuple(4 if j<5 or (i<5 and j==5) else (1+holes[i] if i<5 else 0)
                     for i,j in combinations(range(7),2))
        out[pair]=w
    # 4 lights, 3 doubles.
    w=(1,1,1,1,2,2,2)
    lightedges=list(combinations(range(4),2));heavyedges=list(combinations(range(3),2))
    for d in (0,1):
        cols=[p for p in product(range(5),repeat=3) if sum(p)==10-d]
        cases=set()
        for c in combinations_with_replacement(cols,4):
            sums=[sum(col[i] for col in c) for i in range(3)]
            if any(n%2 for n in sums):continue
            c=min(tuple(sorted(tuple(col[i] for i in p) for col in c)) for p in permutations(range(3)))
            cases.add(c)
        for c in cases:
            deg=[10-sum(col[i] for col in c)//2 for i in range(3)]
            hh={(a,b):deg[a]+deg[b]-(5+d) for a,b in heavyedges}
            if any(z<0 or z>4 for z in hh.values()):continue
            # Opposite edges among four light vertices have equal multiplicity.
            for a,b,z in product(range(5),repeat=3):
                if a+b+z!=10+2*d:continue
                ll=dict(zip(lightedges,(a,b,z,z,b,a)))
                pairs=tuple(ll[i,j] if j<4 else c[i][j-4] if i<4 else hh[i-4,j-4]
                            for i,j in combinations(range(7),2))
                out[pairs]=w
    return out

def records():
    out=[]
    for pair,w in gram7().items():
        h=[[6*int(i==j) for j in range(6)] for i in range(6)]
        for (i,j),v in zip(combinations(range(7),2),pair):
            if i and j:h[i-1][j-1]=h[j-1][i-1]=v-4
        inv,t=inverse_and_det(h)
        if t<=0:continue
        pats=[bits for bits in product(range(2),repeat=7) if sum(k*b for k,b in zip(w,bits))==4]
        qs=[projection(inv,p[1:]) for p in pats]
        out.append((t,pats,qs,pair))
    return out

def run():
    _,five,dt=five_types()
    seven=records()
    two=[]
    for deficit in range(5):
        inv,t=inverse_and_det([[6,-deficit],[-deficit,6]])
        pats=list(product(range(2),repeat=2))
        two.append((t,pats,[projection(inv,p) for p in pats],(4-deficit,)))
    common=lcm(25,*(x.denominator for h in five for x in h))
    for small_count,others in [(4,[(i,j,a,b) for i,a in enumerate(seven) for j,b in enumerate(two)]),
                               (3,[(i,j,seven[i],seven[j]) for i,j in combinations_with_replacement(range(len(seven)),2)])]:
        groups=defaultdict(list)
        for g in combinations_with_replacement(range(13),small_count):
            groups[squarefree(prod(dt[k] for k in g))].append(g)
        stats=Counter();surv=[]
        for i,j,a,b in others:
            axes=groups.get(squarefree(a[0]*b[0]),[])
            if not axes:continue
            scale=lcm(common,*(x.denominator for x in a[2]+b[2]))
            aq=[int(x*scale) for x in a[2]];bq=[int(x*scale) for x in b[2]]
            hist=[{int(x*scale):n for x,n in h.items()} for h in five]
            for g in axes:
                stats['det']+=1
                gs=[hist[k] for k in g]
                halves=allowed_halves(gs+[set(aq),set(bq)],24*scale//25,len(g))
                if halves is None:continue
                stats['support']+=1
                left,right=halves
                rhs=[n for h in gs for n in h.values()]
                def features(bits):
                    return list(bits)+[x*y for x,y in combinations(bits,2)]
                for r in [a,b]:rhs += [10]*len(r[1][0])+list(r[3])
                columns=set()
                lookup=defaultdict(list)
                for row in right:lookup[sum(row)].append(row)
                for l in left:
                    for r in lookup[24*scale//25-sum(l)]:
                        p=l+r
                        first=[int(x==z) for x,h in zip(p,gs) for z in h]
                        for n,qa in enumerate(aq):
                            if qa!=p[-2]:continue
                            for m,qb in enumerate(bq):
                                if qb==p[-1]:columns.add(tuple(first+features(a[1][n])+features(b[1][m])))
                rr=sorted(columns)
                if rank(rr)==rank(rr+[rhs]):
                    y = FINAL_DUAL
                    require(len(y)==len(rhs) and sum(c*z for c,z in zip(y,rhs))<0,
                            'Target must violate the separating inequality')
                    require(all(sum(c*z for c,z in zip(y,col))>=0 for col in rr),
                            'One coordinate violates the separating inequality')
                    surv.append((g,i,j))
        print('Five-word blocks:',small_count,'counts:',dict(stats),'exact separators used:',len(surv))
        expected = (5872,18,1) if small_count==4 else (10513,47,0)
        require((stats['det'],stats['support'],len(surv))==expected,'Unexpected case counts')


if __name__=='__main__':
    check_weights()
    run()
