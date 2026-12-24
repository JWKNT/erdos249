"""An exact two-prime return on the multiplicative parameter set."""
from fractions import Fraction
from functools import lru_cache
from math import prod, isqrt, gcd


@lru_cache(None)
def certify(p):
    # Lucas criterion. Exhibit an element of order p-1 modulo p.
    if p<10000:
        assert p>1 and all(p%l for l in range(2,isqrt(p)+1))
        return
    t=p-1
    divisors=set()
    for l in range(2,500000):
        if l*l>t:
            break
        while t%l==0:
            divisors.add(l)
            t//=l
    if t==6798248367021469:
        assert 43628927*155819747==t
        divisors.update((43628927,155819747))
    elif t>1:
        divisors.add(t)
    for q in divisors:
        certify(q)
    assert any(pow(a,p-1,p)==1 and all(pow(a,(p-1)//q,p)!=1 for q in divisors)
               for a in range(2,101))


def phi(n,factors):
    assert prod(factors)==n
    for p in set(factors):
        certify(p)
        n-=n//p
    return n


A,B,D=97268380,78144110,2530*31250
assert gcd(A,B)==2530
common=(2,5,11,23)
fa=phi(A,common+(2,47,409))
fb=phi(B,common+(67,461))
assert 6*fa+2*A==3*fb+4*B
assert (A+D)==9*2530*2**6*11**2 and (B-D)==-3*2530*11**2
for p in (19,257,313,37):
    certify(p)
assert all((A-j*D)%p==0 for j,p in ((1,257),(2,3),(2,19)))
assert all((B-(j+1)*D)%p==0 for j,p in ((1,313),(2,37),(3,3)))
assert -3%11 not in {t*t%11 for t in range(11)} and 37%11==4

x=2**3*5**4*11**6
n,v=A*x,B*x-1
assert D*x%27==1 and x%8==0
p,q=(n+1)//9,v//3
assert (n+1,v)==(9*p,3*q)
a,b,c,d=fa*x,phi(n+1,(3,3,p)),phi(v,(3,q)),fb*x
assert 2*a+b==2*c+d and (a-c)//2==-84434339294983332
factors=[
    ((67,9551,1346400146747),(2,53,6530049889420283)),
    ((2,3,26687,5380799282459),(5227,73757,1795422323)),
    ((227,783707,4843041773),(2,2,3,3,7,29,94716104033737)),
    ((2,2,1757771,122539332869),(5,47,3209,19991,45914543)),
    ((3,5,7,13,13,19,2555454739529),(2,113,397,7714777738777)),
]
before=sum((phi(n-j,l)-phi(v-j,r))<<(j-1) for j,(l,r) in enumerate(factors,1))
middle=2*before+a-c
after=2*middle+b-d
assert before%64==32 and middle%16==8 and after==4*before
k=311483379725347719
assert k+5<=v-1-k<n-1-k<=2*k+2
assert (n-1-k)%4==0 and (v-1-k)%4==3
certify(v-1-k)
print('Verified x, n, v, K:',x,n,v,k)
print('Verified both prime quotients, levels 5, 3, 7 and odd pairing.')


# Local products in the separation bound for smooth-visibility.md.
def prime_factors(w):
    factors=set()
    for l in range(2,isqrt(w)+1):
        while w%l==0:
            factors.add(l)
            w//=l
    if w>1:
        factors.add(w)
    return factors


def local_product(c,h):
    primes=(prime_factors(h)&set(common))|(prime_factors(c+31250*h)-set(common))
    return prod(Fraction(p-1,p) for p in primes)


ratio=Fraction(A,B)
assert ratio==Fraction(38446,30887)<Fraction(1245,1000)
assert Fraction(fa,2*B)<Fraction(212,1000)
truncated=sum((ratio*local_product(38446,j)-local_product(30887,j-1))/2**(j-1)
              for j in range(2,11))
assert -3907 < 10**6*truncated < -3906
assert truncated+Fraction(3,10000)+Fraction(5,4*512)<Fraction(-1,1000)
assert (1-Fraction(497,1000)+Fraction(245,1000))*Fraction(4,3)<1
print('Verified real separation and spacing constants. Truncated sum:',float(truncated))
