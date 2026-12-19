"""Signed variations in the eight-path experiment, by arrival rank.
Uses all equally likely orders and, separately, all possible predecessors.
Prints exact fractions. No file input, downloads or simulation.
"""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial
import csv
import sys

# Graph construction and distances from check.py.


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


def positive_negative(x):
    return max(x, 0), max(-x, 0)


def main():
    distance = [network(m)[1][0][20] for m in ALL]
    assert distance[0] == 5 and distance[-1] == 7
    assert Q(sum(distance), 256) == Q(1043, 128)
    # Condition on the order of first arrivals. Each rank has a
    # configuration just before and just after inserting one path.
    rise = [0] * 8
    fall = [0] * 8
    orders = 0
    for order in permutations(BIT):
        mask = 0
        orders += 1
        for k, path in enumerate(order):
            new = mask | (1 << path)
            up, down = positive_negative(distance[new] - distance[mask])
            rise[k] += up
            fall[k] += down
            mask = new
        assert mask == 255
    assert orders == factorial(8)
    assert sum(rise) - sum(fall) == 2 * orders

    # The j-th arrival lies in the interval exactly when fewer than
    # j marks are at or below 1/4 and at least j are at or below 3/4.
    # Ties have probability zero. Verify this count by all 4**8 words.
    seen = [0] * 8
    net = 0
    for word in product(range(4), repeat=8):
        a = sum(1 << i for i in BIT if word[i] < 1)
        b = sum(1 << i for i in BIT if word[i] < 3)
        net += distance[b] - distance[a]
        for k in range(bin(a).count("1"), bin(b).count("1")):
            seen[k] += 1
    assert Q(net, 4**8) == Q(4723, 4096)

    table = csv.writer(sys.stdout, lineterminator="\n")
    table.writerow(["rank", "probability", "rise_if_present", "fall_if_present",
                    "rise", "fall", "net"])
    total_rise = total_fall = Q(0)
    for k in BIT:
        probability = Q(sum(comb(8, i) * (3**i - 3**(8-i))
                            for i in range(k+1, 9)), 4**8)
        assert probability == Q(seen[k], 4**8) > 0
        assert seen[k] == seen[7-k]
        # Alternative enumeration of the (predecessor set, arriving path).
        pairs = [positive_negative(distance[m | (1 << i)] - distance[m])
                 for m in ALL if bin(m).count("1") == k
                 for i in BIT if not m & (1 << i)]
        assert len(pairs) == comb(8, k) * (8-k)
        up = Q(sum(x for x, _ in pairs), len(pairs))
        down = Q(sum(x for _, x in pairs), len(pairs))
        assert up == Q(rise[k], orders) and down == Q(fall[k], orders)
        pos, neg = up * probability, down * probability
        total_rise += pos
        total_fall += neg
        table.writerow([k+1, probability, up, down, pos, neg, pos-neg])
    assert sum(seen) == 4 * 4**8
    assert total_rise == Q(5963863, 1720320)
    assert total_fall == Q(3980203, 1720320)
    assert total_rise - total_fall == Q(net, 4**8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    main()
