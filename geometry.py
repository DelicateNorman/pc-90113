"""Exact combinatorial checks of the square transfer in the entropy bound."""
from math import isqrt
from fractions import Fraction as Q

def check(cond,why):
    if not cond:raise ArithmeticError(why)

def test(d):
    n=1<<d
    E=[i for i in range(n) if i.bit_count()%2==0]
    O=[i^1 for i in E]
    nbr=[[i^(1<<j) for j in range(d)] for i in range(n)]
    N={u:sum(1<<E.index(i) for i in nbr[u]) for u in O}
    total=small=large=0
    for mask in range(1<<len(E)):
        t={u:(mask&N[u]).bit_count() for u in O}
        high={u for u in O if t[u]*2>d}
        low=set(O)-high
        W=high|{e for j,e in enumerate(E) if mask>>j&1}
        for a in E:
            if a in W:continue
            r=sum(u in high for u in nbr[a])
            if r==0:continue
            if r*4>=d:
                large+=1
                continue
            small+=1
            hits=[sum(a^u^v in W for u in nbr[a] if u in high)
                  for v in nbr[a] if v in low]
            check(sum(hits)*4>=d*r,'commuting faces')
            check(all(j<=min(r,t[v]) for j,v in zip(hits,[v for v in nbr[a] if v in low])),
                  'hit count')
        total+=1
    print('d, subsets, small cases, large cases:',d,total,small,large)
if __name__=='__main__':
    for d in range(2,6):test(d)
