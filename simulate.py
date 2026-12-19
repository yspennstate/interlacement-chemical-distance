"""Independent increments on a graph with eight optional paths.

This program studies a finite sensitivity estimator. It never simulates
infinite lattice interlacements. For the graph and distances see finite.py.
All eight paths arrive at rate one. Use python3 simulate.py > sensitivity.csv.
The streams and sample sizes are fixed before the simulation.
"""
import csv
from fractions import Fraction as F
from math import log, log1p, sqrt
import random
import sys
import finite


N = 65536
LEVELS = tuple(range(2, 12))
BASE_SEED = 27665717
K = finite.K
C = 1 << K
X = tuple(finite.Graph(m).X for m in range(C))
V = tuple(sum(X[m | (1 << i)] - X[m] for i in range(K)) for m in range(C))


def moments(j):
    # u=log 2, h=-log(1-1/2**j). Every initial mask has mass 1/256.
    # Draw all new arrivals independently even when their path is present.
    # Thus the conditional mean is a finite sum over 256 increments.
    L = 1 << j
    step = -log1p(-1/L)
    weight = [(L-1)**(K-m.bit_count()) for m in range(C)]
    size = L**K
    assert sum(weight) == size
    first, second, varfirst = [], [], []
    for m in range(C):
        a = sum((X[m | b]-X[m])*w for b,w in enumerate(weight))
        b = sum((X[m | b]-X[m])**2*w for b,w in enumerate(weight))
        first.append(a)
        second.append(b)
        varfirst.append(a*a)
    mean = F(sum(first),C*size)
    vc = F(sum(second),C*size)-mean**2
    vr = F(sum(varfirst),C*size*size)-mean**2
    a0 = F(sum(X),C)
    a1 = a0+mean
    av = F(sum(V),C)
    vv = F(sum(x*x for x in V),C)-av**2
    # The second draw of the independent estimator is unconditioned.
    later = F(sum(x*x*(L+1)**m.bit_count()*(L-1)**(K-m.bit_count())
                  for m,x in enumerate(X)),(2*L)**K)
    vi = F(sum(x*x for x in X),C)-a0*a0+later-a1*a1
    assert vr <= vc and vi > 0
    assert a1 == F(sum(x*(L+1)**m.bit_count()*(L-1)**(K-m.bit_count())
                        for m,x in enumerate(X)),(2*L)**K)
    assert a0 == F(1043,128)
    # Variance of a pathwise one-sided block difference.
    exact = [('independent',float(mean)/step,float(vi)/step**2),
             ('coupled',float(mean)/step,float(vc)/step**2),
             ('conditional',float(mean)/step,float(vr)/step**2),
             ('generator',float(av),float(vv))]
    return step, [a/size for a in first], exact


def trial(j):
    h, cond, expect = moments(j)
    rng = random.Random(BASE_SEED + j)
    totals = [0.0]*4
    squares = [0.0]*4
    mask = (1 << j) - 1
    for _ in range(N):
        m = rng.getrandbits(K)
        a = rng.getrandbits(K)
        bits = rng.getrandbits(K*j)
        b = sum((1 << i) for i in range(K) if ((bits >> (i*j)) & mask) == 0)
        # Both endpoint differences use the same independent increment b.
        # Their samples are paired across methods but iid across trials.
        for k,z in enumerate(((X[a|b]-X[m])/h,(X[m|b]-X[m])/h,
                              cond[m]/h,V[m])):
            totals[k] += z
            squares[k] += z*z
    for k,(name,target,var) in enumerate(expect):
        avg = totals[k]/N
        s2 = (squares[k]-totals[k]*avg)/(N-1)
        se = sqrt(var/N)
        yield [j,format(h,'.14g'),name,N,format(target,'.14g'),
               format(var,'.14g'),format(avg,'.14g'),format(s2,'.14g'),
               format(se,'.14g'),format((avg-target)/se,'.12g')]


def main():
    if not __debug__:
        raise RuntimeError('Assertions are required')
    assert K == 8
    print('u =', log(2), 'seed offset =', BASE_SEED, file=sys.stderr)
    print('initial distribution', sorted(finite.Counter(X).items()), file=sys.stderr)
    print('initial mean derivative',F(sum(V),C),file=sys.stderr)
    print('generator variance',F(sum(v*v for v in V),C)-F(sum(V),C)**2,file=sys.stderr)
    print('initial variance',F(sum(x*x for x in X),C)-F(sum(X),C)**2,file=sys.stderr)
    print('first-order coupled variance constant',
          F(sum((X[m|(1<<i)]-x)**2 for m,x in enumerate(X) for i in range(K)),C),
          file=sys.stderr)
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(['j','h','method','n','exact_mean','exact_variance',
                  'estimate','sample_variance','se_from_exact_variance','std_error_units'])
    for j in LEVELS:
        out.writerows(trial(j))


if __name__ == '__main__':
    main()
