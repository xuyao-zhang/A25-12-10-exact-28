"""Exact finite checks for the 30-word exclusion and two exclusions at size 29.

Python 3.9+, standard library. Run: python -I verify_upper29.py
The arguments reducing the problem to these finite checks are in the appendix of
proof_en.html (Chinese original: proof_zh.html).
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, isqrt, lcm, prod


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def inverse_and_det(rows):
    n = len(rows)
    a = [[F(x) for x in row] + [F(i == j) for j in range(n)] for i,row in enumerate(rows)]
    det = 1
    for j in range(n):
        pivot = next((k for k in range(j,n) if a[k][j]),None)
        if pivot is None:
            return None,0
        if pivot != j:
            a[pivot],a[j] = a[j],a[pivot]
            det = -det
        v = a[j][j]
        det *= v
        a[j] = [x/v for x in a[j]]
        for k in range(n):
            if k!=j and a[k][j]:
                v = a[k][j]
                a[k] = [x-v*y for x,y in zip(a[k],a[j])]
    return [row[n:] for row in a],int(det)


def rank(vectors):
    # Fraction-free elimination. Return the dimension of the rational row span.
    basis = {}
    for row in vectors:
        v = list(row)
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in basis:
                basis[i] = v
                break
            u = basis[i]
            a,b = u[i],v[i]
            v = [a*x-b*y for x,y in zip(v,u)]
            common = gcd(*v)
            if common>1:
                v = [x//common for x in v]
    return len(basis)


def projection(inverse, bits):
    # Coordinate column of four centered basis words, multiplied by five.
    u = [5*x-2 for x in bits]
    return sum(x*y*m for x,row in zip(u,inverse) for y,m in zip(u,row))/25


def five_types():
    edges = list(combinations(range(5),2))
    actions = [[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
               for p in permutations(range(5))]
    types = set()
    labeled = 0
    # Fill the first vertex star, the remaining second star, and the edge 23.
    # The three degree equations at vertices 2,3,4 then determine the remainder.
    for a in product(range(5),repeat=4):
        if sum(a)!=10:
            continue
        for b in product(range(5),repeat=3):
            if a[0]+sum(b)!=10:
                continue
            for c in range(5):
                d,e = 10-a[1]-b[0]-c,10-a[2]-b[1]-c
                if not (0<=d<=4 and 0<=e<=4 and a[3]+b[2]+d+e==10):
                    continue
                m = a+b+(c,d,e)
                labeled += 1
                types.add(min(tuple(m[i] for i in p) for p in actions))
    require((labeled,len(types))==(554,13),'five-word types')
    histograms, determinants = [],[]
    for m in sorted(types):
        h = [[6*int(i==j) for j in range(4)] for i in range(4)]
        for (i,j),v in zip(edges,m):
            if j<4:
                h[i][j] = h[j][i] = v-4
        inv,t = inverse_and_det(h)
        hist = Counter()
        for pair,frequency in zip(edges,m):
            if frequency:
                hist[projection(inv,[int(i in pair) for i in range(4)])] += frequency
        require(sum(hist.values())==25 and sum(x*n for x,n in hist.items())==4,'projection trace')
        histograms.append(hist)
        determinants.append(t)
    return sorted(types),histograms,determinants


def allowed_halves(axes,target,known_axes):
    left = list(product(*axes[:3]))
    right = list(product(*axes[3:]))
    common = set(map(sum,left)) & {target-sum(p) for p in right}
    if not common:
        return None
    left = [p for p in left if sum(p) in common]
    right = [p for p in right if target-sum(p) in common]
    available = list(zip(*left))+list(zip(*right))
    if any(set(available[i])!=set(axes[i]) for i in range(known_axes)):
        return None
    return left,right


def exclude_thirty(types,hist):
    scale = lcm(25,*(v.denominator for h in hist for v in h))
    levels = [[int(x*scale) for x in h] for h in hist]
    survivors = []
    total = 0
    for g in combinations_with_replacement(range(len(types)),6):
        total += 1
        if allowed_halves([levels[i] for i in g],24*scale//25,6):
            survivors.append(g)
    require(survivors==[(2,)*6],'diagonal survivors')
    h = {int(1800*x):n for x,n in hist[2].items()}
    require(all((1800*x).denominator==1 for x in hist[2]),'scale')
    patterns = [p for p in combinations_with_replacement(sorted(h),6) if sum(p)==1728]
    require(patterns and all(p.count(348)==p.count(403) for p in patterns),'balance identity')
    require(h[348]!=h[403],'balance contradiction')
    print('Five-word types: 554 labeled, 13 up to permutation.')
    print('30-word test:',total,'multisets, one survives support, zero survive frequency.')
    print('Surviving block:',types[2],'; scaled frequencies:',sorted(h.items()))
    print('Possible coordinate patterns:',patterns)


def partitions(total,count,lower,upper):
    if count==0:
        if not total:
            yield ()
        return
    for v in range(max(lower,total-(count-1)*upper),min(upper,total//count)+1):
        for tail in partitions(total-v,count-1,v,upper):
            yield (v,)+tail


def exclude_six():
    remaining = []
    considered = 0
    for d in range(2,15,2):
        for weights in partitions(5*d//2,6,1,d-1):
            if gcd(d,*weights)!=1:
                continue
            considered += 1
            rows = [bits for bits in product(range(2),repeat=6) if sum(b*w for b,w in zip(bits,weights))==d]
            if len(rows)>=6 and rank(rows)==6:
                remaining.append((d,weights))
    require(remaining==[(4,(1,1,1,1,3,3)),(4,(1,1,1,2,2,3)),(6,(1,1,2,2,4,5))],'six-word types')
    print('Six-word singular block:',considered,'weight candidates;',remaining,'all excluded in text.')


def squarefree(n):
    r = 1
    p = 2
    while p*p<=n:
        count = 0
        while n%p==0:
            n //= p
            count += 1
        if count%2:
            r *= p
        p += 1
    return r*n


def four_extra(hist,dets):
    edges = list(combinations(range(4),2))
    actions = [[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges] for p in permutations(range(4))]
    multisets = defaultdict(list)
    for g in combinations_with_replacement(range(13),5):
        multisets[squarefree(prod(dets[k] for k in g))].append(g)
    common = lcm(25,*(x.denominator for h in hist for x in h))
    base = [{int(x*common):n for x,n in h.items()} for h in hist]
    counts = Counter()
    for v in product(range(5),repeat=6):
        if any(tuple(v[i] for i in action)<v for action in actions):
            continue
        if any(sum(z==4 and i in e for e,z in zip(edges,v))>1 for i in range(4)):
            continue
        h = [[6*int(i==j) for j in range(4)] for i in range(4)]
        for (i,j),z in zip(edges,v):
            h[i][j] = h[j][i] = -z
        inv,det = inverse_and_det(h)
        if det<=0 or any(inverse_and_det([r[:k] for r in h[:k]])[1]<=0 for k in (2,3)):
            continue
        counts['blocks'] += 1
        masks = list(product(range(2),repeat=4))
        q = [projection(inv,p) for p in masks]
        scale = lcm(common,*(x.denominator for x in q))
        hs = [{k*(scale//common):n for k,n in b.items()} for b in base]
        values = [int(x*scale) for x in q]
        target = 24*scale//25
        for g in multisets[squarefree(det)]:
            counts['square'] += 1
            groups = [hs[i] for i in g]
            compatible = allowed_halves(groups+[set(values)],target,5)
            if compatible is None:
                continue
            counts['support'] += 1
            left,right = compatible
            rhs = [n for b in groups for n in b.values()]+[10]*4+[4-z for z in v]
            columns = set()
            for a in left:
                for b in right:
                    if sum(a)+sum(b)!=target:
                        continue
                    first = [int(x==level) for x,hh in zip(a+b[:2],groups) for level in hh]
                    for y,p in zip(values,masks):
                        if y==b[-1]:
                            columns.add(tuple(first+list(p)+[p[i]*p[j] for i,j in edges]))
            rank0 = rank(sorted(columns))
            rank1 = rank(sorted(columns)+[rhs])
            require(rank1==rank0+1,('unexcluded four extra words',g,v))
            counts['inconsistent'] += 1
    require(tuple(counts[k] for k in ('blocks','square','support','inconsistent'))==(351,17406,21,21),'four-extra count')
    print('29-word case with five five-word blocks and four extra words:',dict(counts))


if __name__=='__main__':
    types,histograms,determinants = five_types()
    exclude_thirty(types,histograms)
    exclude_six()
    four_extra(histograms,determinants)
