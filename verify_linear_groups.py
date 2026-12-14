#!/usr/bin/env python3
"""Obtain the exact class counts for the all-size linear-extremum proof."""
from collections import Counter
from itertools import permutations

def cell(i,j):
    return 1 << (i+3*j)

def literal(perm,mask):
    ans=0
    for j,v in enumerate(perm):
        for i,u in enumerate(perm[:j]):
            if not u<v:
                continue
            occupied=0
            for k,w in enumerate(perm):
                if k not in (i,j):
                    occupied|=cell(int(k>i)+int(k>j),int(w>u)+int(w>v))
            ans += not bool(occupied & mask)
    return ans

def wide(mask,x,y):
    return not (mask & (cell(x,y)|cell(x+1,y+1))) or not (mask & (cell(x+1,y)|cell(x,y+1)))

p3=tuple(permutations(range(1,4)))
p4=tuple(p for p in permutations(range(1,5)) if p not in ((2,4,1,3),(3,1,4,2)))
C=Counter()
for M in range(512):
    w=wide(M,0,0) and wide(M,1,1)
    u3=max(literal(p,M) for p in p3)
    u4=max(literal(p,M) for p in p4)
    if w:
        C['quadratic']+=1
        continue
    if u3>=2:
        assert (u3,u4)==(2,3)
        C['n-1']+=1
    elif u4==2:
        assert u3==1
        C['floor(n/2)']+=1
    elif M!=511:
        assert (u3,u4)==(1,1)
        C['constant one for n>=2']+=1
    else:
        assert (u3,u4)==(0,0)
        C['only n=2']+=1
assert dict(C)=={'quadratic':116, 'n-1':252, 'floor(n/2)':48, 'constant one for n>=2':95, 'only n=2':1}
for k,v in C.items():
    print(k,v)

