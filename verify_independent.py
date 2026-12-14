#!/usr/bin/env python3
"""Check the formulas against literal mesh occupancy and classical avoidance.

Uses every permutation through size seven, with no separable-cut logic.
Checks finite consequences of the proof, not a substitute for the proof.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, isqrt

def cell(x, y):
    return 1 << (3*x+y)

ENDPOINT_DIAGONALS = [
    (cell(0,0)|cell(1,1), cell(0,1)|cell(1,0)),
    (cell(1,1)|cell(2,2), cell(1,2)|cell(2,1)),
]
BOTH = [all(not (m & a) or not (m & b)
            for a,b in ENDPOINT_DIAGONALS) for m in range(512)]
S81 = sum(cell(*c) for c in [(0,0),(1,1),(1,2),(2,0)])
S97 = sum(cell(*c) for c in [(0,1),(1,0),(1,1),(2,1)])
MAIN_DIAG = sum(cell(i,i) for i in range(3))
UNOCCUPIED_SUBSETS = []
for active in range(512):
    free = 511 ^ active
    ms = [0]
    for m in range(512):
        if m and m & free == m:
            ms.append(m)
    UNOCCUPIED_SUBSETS.append(ms)

def literal(n):
    pairs = list(combinations(range(n),2))
    fours = list(combinations(range(n),4))
    maxima, how_many = [0]*512, [0]*512
    hist = defaultdict(Counter)
    for p in permutations(range(n)):
        if any(p[j]<p[l]<p[i]<p[k] or p[k]<p[i]<p[l]<p[j]
               for i,j,k,l in fours):
            continue
        counts = [0]*512
        for i,j in pairs:
            a,b = p[i],p[j]
            if a>b:
                continue
            active = 0
            for k,v in enumerate(p):
                if k!=i and k!=j:
                    x = int(k>i)+int(k>j)
                    y = int(v>a)+int(v>b)
                    active |= cell(x,y)
            for m in UNOCCUPIED_SUBSETS[active]:
                counts[m] += 1
        for m,x in enumerate(counts):
            if x>maxima[m]:
                maxima[m],how_many[m] = x,1
            elif x==maxima[m]:
                how_many[m] += 1
        hist[S81][counts[S81]] += 1
        hist[S97][counts[S97]] += 1
    return maxima,how_many,hist

@lru_cache(None)
def schroeder(n):
    if n<=1:
        return n
    return schroeder(n-1)+sum(schroeder(i)*schroeder(n-i) for i in range(1,n))

@lru_cache(None)
def upow(k,n):
    if k==0:
        return int(n==0)
    return sum((schroeder(j)+int(j==1))*upow(k-1,n-j)//2
               for j in range(1,n+1))

def c81(n,k):
    return (int(n==1)+schroeder(n-1) if k==0 else
            sum(schroeder(j)*upow(k,n-j) for j in range(1,n+1)))

def c97(n,k):
    return comb(n,k)*comb(2*n-k-2,n-k-1)//n

def blocks_factor(m,a,b):
    out = 1
    for size, offset in [(a,0),(b,1)]:
        shaded = any(m & cell(i+offset,j+offset)
                     for i in range(2) for j in range(2))
        out *= 1 if shaded else schroeder(size)
    return out

def quadratic_extremizers(m,n):
    if n==1 or not m & MAIN_DIAG:
        return 1
    a,b = n//2,n-n//2
    if m & (cell(0,0)|cell(2,2)):
        return blocks_factor(m,a,b)+(blocks_factor(m,b,a) if a!=b else 0)
    return n if n%2 else n//2

def main():
    assert sum(BOTH)==116
    census = [literal(n) for n in range(1,8)]
    m3,m4 = census[2][0],census[3][0]
    groups = {m: (0 if m3[m]==2 else 1 if m4[m]==2 else
                  3 if m==511 else 2) for m in range(512) if not BOTH[m]}
    assert Counter(groups.values())=={0:252,1:48,2:95,3:1}
    for n,(maxima,how_many,hist) in enumerate(census,1):
        assert sum(hist[S81].values())==schroeder(n)
        for m,r in enumerate(maxima):
            if BOTH[m]:
                goal = n*(n-1)//2 if not m & MAIN_DIAG else n*n//4
                assert how_many[m]==quadratic_extremizers(m,n),(n,m,how_many[m])
            else:
                goal = (n-1,n//2,int(n>=2),int(n==2))[groups[m]]
            assert r==goal,(n,m,r,goal)
        for k in range(n):
            assert hist[S81][k]==c81(n,k),(n,k,hist[S81],c81(n,k))
            assert hist[S97][k]==c97(n,k),(n,k,hist[S97],c97(n,k))
        if n>=2:
            assert sum(x==max(hist[S97].values()) for x in hist[S97].values())==(
                1+(isqrt(n*(n-1)//2)**2==n*(n-1)//2))
    print("PASS: 512 masks, 7 sizes, quadratic extremizer counts, and both scalar distributions by literal enumeration.")
if __name__=="__main__":
    main()
