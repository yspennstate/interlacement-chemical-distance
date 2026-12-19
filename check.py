"""Independent exact check for finite.csv. Uses an integer vertex encoding,
a min-plus distance matrix and polynomial interpolation on an integer grid.
No outside libraries, input paths, network calls or random choices.
Run in the directory containing finite.csv and finite-report.txt.
"""
from ast import literal_eval
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import csv

# Label (x,y) by 4*x + y, so integer order agrees with lexicographic order.
BACKBONE = [3, 7, 11, 15, 19, 23]
EXTRA = (
    [3, 2, 1, 0],
    [23, 22, 21, 20],
    [7, 6, 5, 4, 8, 12],
    [19, 18, 17, 16, 12, 8],
    [11, 10, 9, 5, 1, 0],
    [15, 14, 13, 17, 21, 20],
    [3, 2, 6, 10, 14, 18, 22, 23],
    [11, 10, 9, 8, 4, 0],
)
V = range(24)
BIT = range(8)
ALL = range(256)
def sq(x,y):
    return (x//4-y//4)**2 + (x%4-y%4)**2

def network(mask):
    sites,edges=set(),set()
    paths=[BACKBONE] + [EXTRA[i] for i in BIT if mask & (1<<i)]
    for w in paths:
        sites.update(w)
        for a,b in zip(w,w[1:]):
            assert sq(a,b)==1
            edges.add((min(a,b),max(a,b)))
    p=[min(sites,key=lambda y:(sq(x,y),y)) for x in V]
    d=[[int(i!=j)*1000 for j in V] for i in V]
    for i,j in edges:
        d[i][j]=d[j][i]=1
    for k in sites:
        for i in sites:
            for j in sites:
                if d[i][k]+d[k][j]<d[i][j]:
                    d[i][j]=d[i][k]+d[k][j]
    D=[[d[p[i]][p[j]] for j in V] for i in V]
    assert max(map(max,D))<24
    v=p[0]
    route=[]
    while D[v][20]:
        y=min(x for x in sites if (min(v,x),max(v,x)) in edges
              and D[v][20]==D[x][20]+1)
        route.append((v,y))
        v=y
    return p,D,sites|edges,route

def polynomial(values):
    # Evaluate at p=i/8. Solve in the basis 1,q,...,q^8 with q=1-p.
    A=[]
    for i in range(9):
        q=Q(8-i,8)
        A.append([q**k for k in range(9)]+[
            sum(values[m]*(1-q)**m.bit_count()*q**(8-m.bit_count())
                for m in ALL)])
    for k in range(9):
        A[k]=[x/A[k][k] for x in A[k]]
        for j in range(9):
            if k!=j:
                A[j]=[x-A[j][k]*y for x,y in zip(A[j],A[k])]
    assert all(row[-1].denominator==1 for row in A)
    return [int(row[-1]) for row in A]

def iterated_differences(X):
    # Inclusion-exclusion at order k, collapsed by the distinct subset
    # of labels present in each of the j surviving insertion positions.
    # Number of ordered j-tuples with range size r is r!*S(j,r)
    # for each fixed subset of r labels, by inclusion-exclusion.
    out=[]
    for k in range(1,6):
        weights=[]
        for r in range(k+1):
            weights.append(sum(
                (-1)**(k-j)*comb(k,j)*8**(k-j)*
                sum((-1)**(r-i)*comb(r,i)*i**j for i in range(r+1))
                for j in range(r,k+1)))
        out.append(polynomial([sum(X[m|w]*weights[w.bit_count()]
            for w in ALL if w.bit_count()<=k) for m in ALL]))
    return out

def run():
    P,D,S,G=map(list,zip(*(network(m) for m in ALL)))
    X=[d[0][20] for d in D]
    assert X[0]==5 and X[255]==7
    report=Path("finite-report.txt").read_text(encoding="utf8").splitlines()
    A=literal_eval(next(x for x in report if x.startswith("joint thinning sums "))
                   .split("sums ",1)[1])
    pos=[sum(max(0,X[m^(1<<i)]-X[m]) for i in BIT if not m&(1<<i)) for m in ALL]
    neg=[sum(max(0,X[m]-X[m^(1<<i)]) for i in BIT if not m&(1<<i)) for m in ALL]
    rows=[polynomial(v) for v in [X,pos,neg]]+iterated_differences(X)
    with open('finite.csv', newline='',encoding='utf8') as data:
        reader=csv.reader(data)
        assert next(reader)==['power_q','distance','up','down','d1','d2','d3','d4','d5']
        got=[list(map(int,line)) for line in reader]
    assert got==[[i]+list(r) for i,r in enumerate(zip(*rows))]
    assert all(rows[1][i]-rows[2][i]==-i*rows[0][i] for i in range(9))

    # Compute the sums without enumerating 4^8 assignments.
    # Condition on (M,V), then on (T,V) in the last four sums.
    sums={k:0 for k in A}
    carriers=0
    for v in ALL:
        pg=P[v]
        for m in ALL:
            if m&~v:
                continue
            carriers+=len(S[v])
            weight=1<<m.bit_count()
            sums['configurations']+=weight
            sums['up']+=weight*max(X[v]-X[m],0)
            sums['down']+=weight*max(X[m]-X[v],0)
            cost=sum(D[m][x][y] for x,y in G[v] if (min(x,y),max(x,y)) not in S[m])
            sums['lost']+=weight*cost
            sums['middle_end']+=weight*sum(D[m][x][pg[x]] for x in [0,20])

            # Now m denotes T. There are 2^(|V|-|T|) middle configurations.
            # For a lost edge or site every non-reserve carrier must be absent.
            w=1<<(v^m).bit_count()
            def counted(o):
                if o in S[m]:
                    return 0
                k=sum(o in S[1<<i] for i in BIT if v&(1<<i))
                assert k>0 and k<=(v^m).bit_count()
                return w>>k
            for x,y in G[v]:
                sums['reserve_all']+=w*D[m][x][y]
                sums['reserve_loss']+=counted((min(x,y),max(x,y)))*D[m][x][y]
            for x in [0,20]:
                sums['reserve_end_all']+=w*D[m][x][pg[x]]
                sums['reserve_end_loss']+=counted(pg[x])*D[m][x][pg[x]]
    assert sums==A, (sums,A)
    assert carriers==318573
    assert sum(X)==sum(rows[0][i]*2**(8-i) for i in range(9))
    print('verified all coefficients, jump responses, 5 derivatives,',
          carriers,'carrier incidences and',len(sums),'joint thinning sums')
    print('mean at half',Q(sum(X),256),'distance range',min(X),max(X))
    print('distance coefficients',*rows[0])
    print('positive response coefficients',*rows[1])
    print('negative response coefficients',*rows[2])
    for name,L in [('rise',pos),('drop',neg)]:
        m=next(m for m in ALL if L[m])
        i=next(i for i in BIT if (X[m|(1<<i)]-X[m])*(1 if name=='rise' else -1)>0)
        k=m|(1<<i)
        print(name,'masks',m,k,'distance',X[m],X[k],
              'endpoints',[(P[w][0],P[w][20]) for w in [m,k]])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run()
