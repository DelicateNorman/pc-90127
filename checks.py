"""Independent finite checks for PC-90127. Python 3.12; no dependencies."""
from cmath import cosh, exp
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from math import atan, log, comb, pi, tan, tanh, prod

def need(b, note):
    if not b:
        raise ValueError(note)

def local():
    worst = n = 0
    for a, b, angle in product((.02, .5, 4), (0, .02, .5, 4),
                               (0, .07, .8, 1.51, pi/2-1.e-5)):
        arg = lambda z: atan(tanh(z)*tan(angle))
        p, q = (arg(a+b)+arg(a-b))/2, (arg(a+b)-arg(a-b))/2
        plus, minus = (abs(2*cosh(a+d+1j*angle)) for d in (b, -b))
        k, scale = log(plus/minus)/2, (plus*minus)**.5
        need(min(p, q, k) >= 0 and (k > 0 or not b), "local signs")
        for s, r in product((-1, 1), repeat=2):
            direct = sum(exp(x*(a*s+b*r+1j*angle)) for x in (-1, 1))
            fitted = scale*exp(k*s*r+1j*(p*s+q*r))
            worst = max(worst, abs(direct-fitted)/max(1, abs(direct)))
            n += 1
    need(worst < 1.e-12, "local fit")
    print("local floating cases", n, "max scaled error < 1e-12")

def response(fields, edges, mark):
    # Field (p,q) means tan(angle)=p/q. Edge (u,v,p,q) has tanh J=p/q.
    need(sum(Q(p,q) for p,q in fields) < Q(3,2), "total-angle control")
    re = im = norm = num = 0
    for spins in product((-1, 1), repeat=len(fields)):
        a = prod(q+spins[u]*spins[v]*p for u,v,p,q in edges)
        b = 0
        for (p,q), s in zip(fields, spins):
            if p:
                a, b = a*q-b*s*p, b*q+a*s*p
        norm += a
        im += b
        re += spins[mark]*a
        num += spins[mark]*b
    need(im == re == 0 and norm > 0, "spin reversal or denominator")
    return Q(num, norm)

ZERO = (0,1)
def lift(edges, n=3):
    out = []
    for a,b,p,q,perm in edges:
        need(sorted(perm) == list(range(n)), "bad matching")
        need(a != b and 0 < p < q, "bad edge")
        out.extend((a*n+j,b*n+k,p,q) for j,k in enumerate(perm))
    return out

def add(x,y):
    need(x*y < 1, "angle sum")
    return (x+y)/(1-x*y)

def branches():
    # Two rank-three pieces, joined by the edge 0--1 of the tree.
    match = [(0,1,2),(1,0,2),(0,2,1),(1,2,0)]
    arms = [[(j,2+j,p,7,match[(k+j)%4])
             for k,p in enumerate((1,2,4,3))] for j in range(2)]
    spine = [(0,1,3,5,match[0])]
    base = lambda edges: [e[:4] for e in edges]
    fields = [ZERO,(1,19),(2,17),(1,13)]
    joined = spine+arms[0]+arms[1]
    pulled = [f for f in fields for _ in range(3)]
    sep = lift(spine)
    local_g, local_h = [], []
    for j in range(2):
        port = [(0,1,p,q,m) for _,_,p,q,m in arms[j]]
        f = fields[j+2]
        local_g.append(response([ZERO,f], base(port),0))
        local_h.append(response([ZERO]*3+[f]*3, lift(port),0))
        # Separate the two junctions of this arm off the selected copy.
        lab = {3*j:3*j, 3*j+1:12+2*j, 3*j+2:13+2*j}
        sep.extend((lab[u],v,p,q) for u,v,p,q in lift(arms[j]))
    simple = lambda m: add(m[0], Q(3,5)*add(m[1],Q(1,19)))
    g = response(fields,base(joined),0)
    d = response(pulled+[ZERO]*4,sep,0)
    h = response(pulled,lift(joined),0)
    need(g == simple(local_g) and d == simple(local_h), "pinned reduction")
    need(g < d < h, "sample should separate both comparisons")
    print("rank-six example: base, split, joined (exact comparison)")
    for r in [g,d,h]:
        print(r)

def repeated():
    # A degree-two spin has BOTH edges to a marked vertex in G;
    # use distinct matchings in H. Its elimination creates a fibre cycle.
    for a,b in product((1,3,8), repeat=2):
        id3,rot = (0,1,2),(1,2,0)
        edges = [(0,1,a,9,id3), (0,1,b,9,rot),
                 (0,2,2,7,id3), (0,2,1,4,rot)]
        f = [ZERO, (1,7), (1,13)]
        g = response(f,[e[:4] for e in edges],0)
        h = response([j for j in f for _ in range(3)],lift(edges),0)
        extra = Q(9*(a+b),7*(81+a*b))
        rest = [(0,1,p,q,m) for u,v,p,q,m in edges[2:]]
        ef = (extra.numerator, extra.denominator)
        low = response([ef]*3+[f[2]]*3, lift(rest),0)
        old = response([ZERO,f[2]],[e[:4] for e in rest],0)
        need(add(old,extra) == g and g < low < h, "repeated-neighbour bound")
        one = response([ef,ZERO,ZERO]+[f[2]]*3,lift(rest),0)
        bare = response([ZERO]*3+[f[2]]*3,lift(rest),0)
        need(add(bare,extra)==one < low, "restore only one angle")
    print("9 repeated-neighbour and single-angle tests passed")

def counts(n,edges,free):
    # Unnormalised counts with k spins down, conditioning on the other sites.
    fixed = sorted(set(range(n))-set(free))
    idx = {v:i for i,v in enumerate(fixed)}
    width = n+1+sum((p+q).bit_length() for u,v,p,q in edges)
    inside, pairs = [], {u:[] for u in free}
    for u,v,p,q in edges:
        if v in pairs:
            u,v = v,u
        need(v in idx, "free set must be independent")
        if u in pairs:
            pairs[u].append((idx[v],p,q))
        else:
            inside.append((idx[u],idx[v],p,q))
    packed = 0
    for s in product((-1,1),repeat=len(fixed)):
        term = prod(q+p*s[i]*s[j] for i,j,p,q in inside)
        for nn in pairs.values():
            lo = hi = 1
            for i,p,q in nn:
                lo *= q+p*s[i]
                hi *= q-p*s[i]
            term *= lo+(hi<<width)
        packed += term<<(width*s.count(-1))
    c = [(packed>>(width*k))% (1<<width) for k in range(n+1)]
    need(c == c[::-1] and min(c)>0 and packed>>((n+1)*width)==0, "packed count")
    return c

def direction(c,a,b):
    # In u=tan^2 t, inspect coefficients at u=a/b-z after clearing b.
    n = len(c)-1
    d = n//2
    coef = [(-1)**j*sum(w*(-1)**h*comb(k,h)*comb(n-k,2*j-h)
                        for k,w in enumerate(c) for h in range(2*j+1))
            for j in range(d+1)]
    sh = [(-1)**j*sum(comb(k,j)*coef[k]*a**(k-j)*b**(d-k)
                      for k in range(j,d+1)) for j in range(d+1)]
    if min(sh)<0:
        return -1
    return int(sh[0]>0)

def certify(g,h,a,b):
    need(0<a and 0<b and direction(g,a,b)==1 and direction(h,a,b)==-1,
         "not a strict separator")

def rejected(f,*args):
    try:
        f(*args)
    except ValueError:
        return
    raise AssertionError("false witness accepted")

def elimination(n,edges,u,order):
    # Test the independent-neighbour reduction, not arbitrary star-mesh orders.
    center = [b if a==u else a for a,b in edges if u in (a,b)]
    need(len(set(center))==3 and sorted(center)==sorted(order),"wrong triple")
    need(not any(a in center and b in center for a,b in edges),"adjacent")
    for v in order:
        nn = [b if a==v else a for a,b in edges if v in (a,b)]
        need(len(nn)==3, "not a star")
        edges = [(a,b) for a,b in edges if v not in (a,b)]
        edges.extend(combinations(nn,2))
    need(n-len(order)==5 and all(a!=b for a,b in edges),"terminal graph")

def samples():
    cube = [(a,a^t) for a in range(8) for t in (1,2,4) if a<(a^t)]
    wagner = [(a,(a+1)%8) for a in range(8)]+[(a,a+4) for a in range(4)]
    for name,graph,free in [('cube',cube,[0,3,5,6]),('Wagner',wagner,[0,2,5])]:
        for root in range(8):
            nbr = [b if a==root else a for a,b in graph if root in (a,b)]
            for order in permutations(nbr):
                elimination(8,graph,root,order)
            rejected(elimination,8,graph,root,[nbr[0]]*3)
        edges = [(a,b,3+i%5,9,[(1,0,2),(0,2,1)][i] if i<2 else (0,1,2))
                 for i,(a,b) in enumerate(graph)]
        g = counts(8,[e[:4] for e in edges],free)
        h = counts(24,lift(edges),[3*v+j for v in free for j in range(3)])
        certify(g,h,1,32)
        rejected(certify,h,g,1,32)
        rejected(certify,g,h,1,1000)
        rejected(certify,g,h,1,1)
        rejected(certify,g,g,1,32)
        print(name, "48 orders checked; tan^2(t_H) < 1/32 < tan^2(t_G)")
    triangle = [(0,1),(0,2),(0,3),(1,2)]
    rejected(elimination,8,triangle,0,[1,2,3])
    rejected(lift,[(0,1,3,7,(0,0,2))])
    # A disjoint pair of two-spin edges has a double first root.
    c = counts(4,[(0,1,1,2),(2,3,1,2)],[0,2])
    need([direction(c,j,1) for j in (1,2,3)] == [1,0,-1],"double zero")
    print("negative and double-root controls passed")

if __name__ == "__main__":
    local()
    repeated()
    branches()
    samples()
