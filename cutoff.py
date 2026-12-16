"""Exact small-cube checks: the strict event and the deletion map."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

def check(cond,reason):
    if not cond:raise ArithmeticError(reason)

def vertices(d):
    E=[i for i in range(1<<d) if i.bit_count()%2==0]
    O=[i^1 for i in E]
    return E,O

def sides(d):
    E,O=vertices(d)
    m=len(E)
    L=[sum(1<<O.index(i^(1<<j)) for j in range(d)) for i in E]
    N=[0]*(1<<m)
    out=Counter()
    for a in range(1<<m):
        if a:N[a]=N[a&(a-1)] | L[(a&-a).bit_length()-1]
        r=m-N[a].bit_count()
        for j in range(r+1):
            out[a.bit_count(),j]+=comb(r,j)
    return out

def recursion(d):
    # Count by deletion or inclusion of a vertex, with exact bivariate degrees.
    neigh=[sum(1<<(i^(1<<j)) for j in range(d)) for i in range(1<<d)]
    @lru_cache(None)
    def visit(S):
        if not S:return Counter({(0,0):1})
        i=(S&-S).bit_length()-1
        rest=S^(1<<i)
        a=i.bit_count()%2
        out=visit(rest).copy()
        for (x,y),n in visit(rest&~neigh[i]).items():
            out[x+1-a,y+a]+=n
        return out
    return visit((1<<(1<<d))-1)

def probability(data,d,z,inclusive=False):
    threshold=Q(z*(1<<d),10*(1+z))
    p=q=0
    for (i,j),c in data.items():
        w=z**(i+j)*c
        q+=w
        if min(i,j)>threshold or (inclusive and min(i,j)==threshold):p+=w
    return p/q

def check_sizes():
    for d in range(1,6):
        data=sides(d)
        check(data==recursion(d),('count',d))
        print('Q',d,'independent sets',sum(data.values()))
    z=Q(5,11)
    p=probability(data,5,z)
    q=probability(data,5,z,True)
    check(sum(data.values())==254475,'count')
    check(round(10**6*p)==256673 and round(10**6*q)==638271,'cutoff')
    print('Q5 at 5/11, strict',p,'inclusive',q)
    check(probability(data,5,z-Q(1,10**9))>q-Q(1,10**6),'left limit')
    check(probability(data,5,z+Q(1,10**9))<p+Q(1,10**6),'right limit')

def check_glue(d):
    # In a half of size m use bit strings as vertex indices.
    m=1<<(d-1)
    E,_=vertices(d-1)
    even=sum(1<<i for i in E)
    def ok(S):
        for i in range(m):
            if S>>i&1:
                for j in range(d-1):
                    if S>>(i^(1<<j))&1:return False
        return True
    A=[s for s in range(1<<m) if ok(s)]
    pairs=safe=0
    for s in A:
        out=Counter()
        for t in A:
            z=t&~s
            check(ok(z) and z&s==0,'gluing')
            out[z,(s&t).bit_count()]+=1
            pairs+=1
            for p in (Q(1,7),Q(1,3),Q(7,13),Q(3,4)):
                if min((s&even).bit_count(),(t&even).bit_count())<=Q(21,100)*p*m:continue
                if (s&t).bit_count()>p*m/100:continue
                full=s|(z<<m)
                e=sum((full>>x)&1 for x in range(2*m) if x.bit_count()%2==0)
                check(min(e,full.bit_count()-e)>2*m*p/10,'parity')
                safe+=1
        for (z,c),n in out.items():
            check(n<=comb(s.bit_count(),c),'preimage')
    print('Q',d,'ordered half pairs',pairs,'cutoff implications',safe)

if __name__=='__main__':
    check_sizes()
    for d in [3,4,5]:check_glue(d)
