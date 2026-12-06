"""Independent ninth-word test. Requires NumPy; all matrix entries are integers or Fractions."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import lcm
from pathlib import Path
import sys
import numpy as np
from verify_upper29 import five_types, inverse_and_det, projection, require

EDGES=[(i,j) for i in range(8) for j in range(i)]
@lru_cache(maxsize=None)
def canonical(s):
    a=[[0]*8 for _ in range(8)]
    for (i,j),x in zip(EDGES,s):
        a[i][j]=a[j][i]=int(x)
    ties={}
    for i in range(8):
        ties.setdefault(tuple(sorted(a[i])),[]).append(i)
    return min(''.join(str(a[o[i]][o[j]]) for i,j in EDGES)
               for groups in product(*(permutations(ties[k]) for k in sorted(ties)))
               for o in [sum(groups,())])

def hits(name):
    return {(int(g),int(d),canonical(s)) for g,d,s in map(str.split,Path(name).read_text().splitlines())}

def actual_local_histograms():
    types,reference,_=five_types()
    out=[]
    for kind,expected in zip(types,reference):
        coordinates=[p for p,n in zip(combinations(range(5),2),kind) for _ in range(n)]
        # Direct coordinate matrix; retain words 1..4 instead of 0..3.
        x=np.array([[5*int(i in c)-2 for c in coordinates] for i in (1,2,3,4)],dtype=np.int64)
        inv,_=inverse_and_det((x@x.T).tolist())
        h=Counter()
        for col in x.T.tolist():
            q=sum(a*b*t for a,row in zip(col,inv) for b,t in zip(col,row))
            h[q]+=1
        require(h==expected,'Five-word projector mismatch')
        out.append(h)
    return out

def residue_features(bits):
    """Parity of the first and second moments, without assuming an ordering of graph edges."""
    v=1
    for i in range(9):
        v=2*v+int(bits[i])
    for i,j in combinations(range(9),2):
        v=2*v+int(bits[i] and bits[j])
    return v

def in_span(cols,rhs):
    piv={}
    for x in cols:
        while x:
            i=x.bit_length()
            if i not in piv:
                piv[i]=x
                break
            x^=piv[i]
    while rhs:
        key=rhs.bit_length()
        if key not in piv:
            return False
        rhs^=piv[key]
    return True

def main():
    primary=hits('work/scan8.hits')
    secondary=hits('work/modscan.hits')
    require(primary==secondary,'Scans differ up to relabeling')
    print('Identical decorated-graph/type combinations up to relabeling:',len(primary),flush=True)
    hist=actual_local_histograms()
    groups=list(combinations_with_replacement(range(13),4))
    @lru_cache(maxsize=None)
    def levels(g):
        hs=[hist[i] for i in groups[g]]
        unit=lcm(25,*(x.denominator for h in hs for x in h))
        offsets=np.cumsum([0]+list(map(len,hs))).tolist()
        table={}
        for elements in product(*[[(int(x*unit),1<<(off+j)) for j,x in enumerate(h)] for off,h in zip(offsets,hs)]):
            z=24*unit//25-sum(e[0] for e in elements)
            if z>=0:
                table[z]=table.get(z,0)|sum(e[1] for e in elements)
        return unit,table,(1<<offsets[-1])-1
    bits=np.array(list(product(range(2),repeat=8)),dtype=np.int64)
    centered=5*bits-2
    # Enumerate the entire possible range for every missing dot product.
    all_d=np.array(list(product(range(5),repeat=8)),dtype=np.int64)
    sums=all_d.sum(axis=1)
    @lru_cache(maxsize=None)
    def budget_d(budget):
        return all_d[(sums>=7)&(sums<=budget)]
    counts=Counter()
    for g,det,s in sorted(secondary):
        H=np.eye(8,dtype=np.int64)*6
        for (i,j),z in zip(EDGES,s):
            H[i,j]=H[j,i]=-int(z)
        inv,exact_det=inverse_and_det(H.tolist())
        require(exact_det==det,'Integer determinant mismatch')
        adj=np.array([[int(x*det) for x in row] for row in inv],dtype=np.int64)
        require(np.array_equal(H@adj,np.eye(8,dtype=np.int64)*det),'Adjugate mismatch')
        cost=np.sum((centered@adj)*centered,axis=1).tolist()
        unit,table,required=levels(g)
        possible=[]
        for idx,n in enumerate(cost):
            q,rem=divmod(n*unit,25*det)
            if not rem and q in table and all(not (bits[idx,i] and bits[idx,j] and H[i,j]==-4) for i,j in EDGES):
                possible.append((idx,table[q]))
        idx=np.array([a for a,_ in possible],dtype=int)
        patterns=bits[idx]
        ds=budget_d(24-sum(map(int,s)))
        u=ds@adj
        keep=(np.sum(ds*u,axis=1)==6*det)
        # A connected singular component of size eight or nine has at least seven
        # strictly positive coefficients on the retained rows (the omitted row has coefficient one).
        keep &= np.sum(u>0,axis=1)>=7
        for d,w in zip(ds[keep].tolist(),u[keep].tolist()):
            counts['norm_and_large_component']+=1
            bnumer=2*(det+sum(w))-5*(patterns@np.array(w,dtype=np.int64))
            viable=(bnumer==0)|(bnumer==5*det)
            cover=0
            for yes,(_,c) in zip(viable,possible):
                if yes:cover|=c
            if cover!=required or np.count_nonzero(viable)<9:continue
            counts['coverage']+=1
            rhs=1<<9  # constant count 25 (odd), then nine even row weights
            for i,j in combinations(range(9),2):
                z=d[i] if j==8 else int(-H[i,j])
                rhs=2*rhs+(z%2)
            cols=(residue_features(row+[int(bit!=0)]) for row,bit in zip(patterns[viable].tolist(),bnumer[viable]))
            if in_span(cols,rhs):
                raise ValueError(('Unexcluded large component',g,s,d))
    print('Independent ninth-row test:',dict(counts),'feasible size eight or nine: 0',flush=True)
if __name__=='__main__':main()
