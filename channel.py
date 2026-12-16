"""Rational diagnostics for the auxiliary mark channel, not an asymptotic test."""
from fractions import Fraction as F
from itertools import product
from math import prod

def require(ok,reason):
    if not ok:raise ValueError(reason)

def star(d,k,alpha):
    """Direct comparison, all patterns on a star with first k sites free."""
    eps=F(1,d**3)
    q0=(1-alpha)**k
    mass=[0,0,0];event=0
    for m in range(1<<d):
        l=m.bit_count()
        P=0 if m>>k else alpha**l*(1-alpha)**(k-l)
        Q=alpha**l*(1-alpha)**(d-l)
        mix=eps*Q+(1-eps)*(m==0)
        mass[0]+=P;mass[1]+=Q;mass[2]+=mix
        if P:
            require(P==Q*(1-alpha)**(k-d),'high ratio')
            if m:
                require(P==mix*(1-alpha)**(k-d)/eps,'low ratio')
                event+=P
            else:require(P*(1-eps)<=mix,'zero symbol')
    require(mass==[1,1,1] and event==1-q0,'star normalization')

def root_floor(x,d):
    def floor_root(n):
        a,b=0,n+1
        while b-a>1:
            m=(a+b)//2
            if m**d<=n:a=m
            else:b=m
        return a
    t=F(floor_root(x.numerator),floor_root(x.denominator))
    if t**d==x:return t,t
    a,b=0,10**14+1
    y=x.numerator*10**(14*d)//x.denominator
    while b-a>1:
        m=(a+b)//2
        if m**d>y:b=m
        else:a=m
    return F(a,10**14),F(b,10**14)

def folded(d,alpha,power):
    # Identify odd with even by bit zero. Each odd star is a closed
    # neighborhood in the folded cube Q_{d-1}.
    m=1<<(d-1)
    masks=[sum(1<<(i^flip) for flip in [0]+[1<<j for j in range(d-1)])
           for i in range(m)]
    eps=F(1,d**3)
    for xi in range(1<<m):
        totals=[F(0),F(0)]
        for y in range(1<<m):
            w=F(1)
            for i,mask in enumerate(masks):
                k=(mask&y).bit_count()
                q=alpha**k*(1-alpha)**(d-k)
                w*=q if (xi>>i)&1 else eps*q+(1-eps)*(k==0)
            lo,hi=root_floor(w,power)
            totals[0]+=lo;totals[1]+=hi
        if totals[0]>1:raise ValueError('overmass')
        require(totals[1]<=1,'inconclusive')

if __name__=='__main__':
    for d in range(2,9):
        for k,alpha in product(range(d+1),[F(1,17),F(1,2),F(9,10)]):
            star(d,k,alpha)
    print('126 exact star tests passed')
    for d in (2,3):
        for a in (F(1,3),F(1,2)):
            folded(d,a,d)
            try:folded(d,a,d+1)
            except ValueError as e:
                if str(e)!='overmass':raise
            else:raise ArithmeticError('accepted wrong cover multiplicity')
    print('40 overlapping-star reference measures; rejected 4 wrong powers')
