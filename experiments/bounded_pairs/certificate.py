"""Check the bounded-gap totient certificate. No third-party packages."""
from itertools import combinations
from math import gcd,prod

TABLE = {
    9: (1,),
    32: (3,),
    36: (-1, 5, 11),
    72: (5, 7, 11, 17),
    96: (11, 13),
    144: (-1, 5, 29, 31, 35),
    288: (-17, -11, -7, -5, -1, 5, 7, 13, 23, 35, 47, 49, 53, 55, 59, 67, 73, 77, 79, 83),
    576: (29, 31, 35, 41, 43, 53, 55, 59, 83, 85, 89, 91, 101, 103)
}
forms = [(a,b) for a,row in TABLE.items() for b in row]
assert len(forms)==len(set(forms))==50
assert all(gcd(a,b)==1 and 576%a==0 for a,b in forms)
def phi(n):
    return sum(gcd(i,n)==1 for i in range(1,n+1))
for p in range(2,51):
    if phi(p)!=p-1: continue
    t=next(t for t in range(p) if all((a*t+b)%p for a,b in forms))
    print(p,t)
diffs=set()
gaps=set()
for (a,b),(c,d) in combinations(forms,2):
    assert a*d!=b*c
    g=gcd(a,c)
    r,s=c//g,a//g
    D=prod(p for p in (2,3) if (r*s)%p==0)
    u,v=D*r,D*s
    assert u*a==v*c
    assert phi(u)*a==phi(v)*c
    diffs.add(abs(phi(u)*(b-1)-phi(v)*(d-1)))
    gaps.add(abs(u*b-v*d))
assert diffs==set(range(2,139,2))
assert 0 not in gaps and max(gaps)==366
print('Maximum positive totient difference',max(diffs))
print('Maximum column gap',max(gaps))
