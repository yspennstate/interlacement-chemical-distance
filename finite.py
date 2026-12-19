"""Exact finite checks for projection and thinning identities.

Python 3.10+, standard library only.  Nothing is sampled.  Run with
assertions enabled.  Output is a table of polynomial coefficients.
The example has a permanent path and eight optional paths.  It has
no lattice interlacement law and does not test a shape theorem.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import csv
import sys


def segment(a, b):
    x, y = a
    i, j = b
    assert (i == x) != (j == y)
    n = abs(x-i)+abs(y-j)
    return tuple((x+k*((i-x)//n), y+k*((j-y)//n)) for k in range(n+1))


def path(*p):
    return (p[0],)+sum((segment(a,b)[1:] for a,b in zip(p,p[1:])), ())


BASE = path((0,3),(5,3))
PATHS = (
    path((0,3),(0,0)),
    path((5,3),(5,0)),
    path((1,3),(1,0),(3,0)),
    path((4,3),(4,0),(2,0)),
    path((2,3),(2,1),(0,1),(0,0)),
    path((3,3),(3,1),(5,1),(5,0)),
    path((0,3),(0,2),(5,2),(5,3)),
    path((2,3),(2,0),(0,0)),
)
K = len(PATHS)
COUNT = 1 << K
ROOT = (0,0)
GOAL = (5,0)
SITES = tuple(product(range(6),range(4)))
EDGES = tuple((a,b) for a,b in combinations(SITES, 2)
              if sum(abs(i-j) for i,j in zip(a,b)) == 1)
PAIRS = tuple(combinations(SITES, 2))


def subsets(m):
    r = m
    while True:
        yield r
        if not r:
            break
        r = (r-1) & m


def objects(w):
    return set(w) | {tuple(sorted(e)) for e in zip(w,w[1:])}


PERMANENT = objects(BASE)
CARRIERS = {e: sum((1 << j) for j,w in enumerate(PATHS) if e in objects(w))
            for e in SITES+EDGES}


def squared(a, b):
    return (a[0]-b[0])**2+(a[1]-b[1])**2


class Graph:
    def __init__(self, m):
        graph = defaultdict(set)
        self.present = set(PERMANENT)
        for w in [BASE]+[w for j,w in enumerate(PATHS) if m >> j & 1]:
            self.present.update(objects(w))
            for a,b in zip(w,w[1:]):
                graph[a].add(b)
                graph[b].add(a)
        self.proj = {x:min(graph,key=lambda y:(squared(x,y),y)) for x in SITES}
        self.D = {}
        for x in graph:
            dist = {x:0}
            q = deque([x])
            while q:
                a = q.popleft()
                for b in graph[a]:
                    if b not in dist:
                        q.append(b)
                        dist[b] = dist[a]+1
            assert len(dist) == len(graph)
            self.D[x] = dist
        self.X = self.d(ROOT,GOAL)
        a = self.proj[ROOT]
        b = self.proj[GOAL]
        self.gamma = []
        while a != b:
            v = min(v for v in graph[a] if self.D[v][b] == self.D[a][b]-1)
            self.gamma.append(tuple(sorted((a,v))))
            a = v
        assert len(self.gamma) == self.X

    def d(self,x,y):
        return self.D[self.proj[x]][self.proj[y]]


def witness(G):
    # Fix the middle subset M. Its sub-subsets are equally likely at t/u=1/2.
    n = 0
    for m,g in enumerate(G):
        T = [G[t] for t in subsets(m)]
        for a,b in PAIRS:
            x,y = g.proj[a],g.proj[b]
            keep = [h for h in T if x in h.present and y in h.present]
            assert 4*len(keep) >= len(T)
            assert all(h.proj[a]==x and h.proj[b]==y and h.d(a,b)>=g.d(a,b)
                       for h in keep)
            assert 4*sum(h.d(a,b) for h in T) >= len(T)*g.d(a,b)
            n += 1
    return n


def loss(G):
    # Fix the upper and reserve sets. Each remaining upper path is in
    # the middle set with conditional probability 1/2.
    n = checks = max_k = 0
    for v,g in enumerate(G):
        for t in subsets(v):
            M = [G[t|m] for m in subsets(v^t)]
            for e in g.present:
                count = sum(e not in h.present for h in M)
                if e in G[t].present:
                    assert count == 0
                else:
                    k = (CARRIERS[e]&v).bit_count()
                    assert k >= 1 and (count << k) == len(M)
                    max_k = max(k,max_k)
                checks += 1
            n += len(M)
    assert n == 4**K and max_k >= 2
    return n,checks,max_k


def thinning(G):
    # Sum h=v-u=1/4 inequalities over the common mark coupling.
    # All 4**K assignments have weight 4**(-K).
    sums = Counter()
    for v,g in enumerate(G):
        a,b = g.proj[ROOT],g.proj[GOAL]
        for m in subsets(v):
            h = G[m]
            loss = sum(h.d(*e) for e in g.gamma if e not in h.present)
            end = h.d(ROOT,a)+h.d(GOAL,b)
            back = g.d(ROOT,h.proj[ROOT])+g.d(GOAL,h.proj[GOAL])
            assert max(h.X-g.X,0) <= loss + end
            assert max(g.X-h.X,0) <= back
            for t in subsets(m):
                r = G[t]
                sums["configurations"] += 1
                sums["lost"] += loss
                sums["middle_end"] += end
                sums["up"] += max(g.X-h.X,0)
                sums["down"] += max(h.X-g.X,0)
                sums["reserve_loss"] += sum(r.d(*e) for e in g.gamma
                                            if e not in h.present)
                sums["reserve_all"] += sum(r.d(*e) for e in g.gamma)
                sums["reserve_end_loss"] += sum(r.d(x,y) for x,y in
                    ((ROOT,a),(GOAL,b)) if y not in h.present)
                sums["reserve_end_all"] += r.d(ROOT,a)+r.d(GOAL,b)
    assert sums["configurations"] == 4**K
    assert 0 < sums["lost"] <= 4*sums["reserve_loss"] <= 2*sums["reserve_all"]
    assert 0 < sums["middle_end"] <= 4*sums["reserve_end_loss"] <= 2*sums["reserve_end_all"]
    assert min(sums["up"],sums["down"]) > 0
    return dict(sorted(sums.items()))


def coefficients(G):
    # Each optional path has a rate-one Poisson clock. With p=1-exp(-s),
    # present sets at time s have weights p^|M| (1-p)^(8-|M|).
    # In the variable q=1-p, differentiation in time is -q*d/dq.
    # Compare coefficients rather than function values at chosen times.
    def poly(values):
        out = [0]*(K+1)
        for m,y in enumerate(values):
            i = m.bit_count()
            for j in range(i+1):
                out[K-i+j] += (-1)**j * comb(i,j) * y
        return tuple(out)

    def derivative(P):
        return tuple(-k*a for k,a in enumerate(P))

    def add(values):
        return [sum(values[m | (1<<j)]-v for j in range(K))
                for m,v in enumerate(values)]

    X = [g.X for g in G]
    pos,neg = [],[]
    for m,x in enumerate(X):
        delta = [X[m | (1<<j)]-x for j in range(K)]
        pos.append(sum(max(d,0) for d in delta))
        neg.append(sum(max(-d,0) for d in delta))
    assert max(pos)>0 and max(neg)>0
    P,A,B = poly(X),poly(pos),poly(neg)
    deriv = derivative(P)
    assert tuple(a-b for a,b in zip(A,B)) == deriv
    Y = X
    Q = P
    all_rows = [P,A,B]
    for order in range(1,6):
        Y = add(Y)
        Q = derivative(Q)
        assert Q == poly(Y)
        all_rows.append(Q)
    def at(q,P):
        return sum(y*q**i for i,y in enumerate(P))
    def integral(P):
        # Integrate P(exp(-s)) over s in [log(4/3), log(4)].
        assert P[0]==0
        return sum(P[i]*(F(3,4)**i-F(1,4)**i)/i for i in range(1,K+1))
    assert at(F(1,2),P) == F(sum(X),COUNT)
    assert integral(A)-integral(B) == at(F(1,4),P)-at(F(3,4),P)
    print("upward, downward, net",integral(A),integral(B),integral(deriv),
          file=sys.stderr)
    print("empty, full, mean at half",X[0],X[-1],at(F(1,2),P),
          file=sys.stderr)
    return all_rows


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    G = [Graph(i) for i in range(COUNT)]
    print("middle-pair checks",witness(G),file=sys.stderr)
    print("assignments, carrier checks, maximum multiplicity",*loss(G),
          file=sys.stderr)
    print("joint thinning sums",thinning(G),file=sys.stderr)
    rows = coefficients(G)
    w = csv.writer(sys.stdout,lineterminator="\n")
    w.writerow(["power_q","distance","up","down"]+[f"d{j}" for j in range(1,6)])
    for i,col in enumerate(zip(*rows)):
        w.writerow((i,)+col)


if __name__=="__main__":
    main()
