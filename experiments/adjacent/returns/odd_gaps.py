"""Enumerate odd gaps for fixed-multiplier returns. All tests are exact."""
from fractions import Fraction
from math import prod, lcm

def prime_divisors(n):
    p = 2
    while p*p <= n:
        if n%p == 0:
            yield p
            while n%p == 0:
                n //= p
        p += 1
    if n>1:
        yield n


def support_candidates(g):
    # Shared primes divide g(g^2-1). Other odd primes must
    # divide q-1 for a larger prime q already on the same slot.
    seen = set()
    todo = [g-1,g,g+1]
    while todo:
        for p in prime_divisors(todo.pop()):
            if p not in seen:
                seen.add(p)
                todo.append(p-1)
    return sorted(seen, reverse=True)


weights = (2,1,-2,-1)


def supports(g):
    offsets = (0,1,-g,1-g)
    primes = support_candidates(g)
    def extend(j, terms, radicals):
        if j == len(primes):
            if sum(terms) == 0:
                yield radicals
            return
        p = primes[j]
        # Choose -n mod p, including the possibility that no slot is hit.
        classes = {u%p for u in offsets}
        if len(classes)<p:
            yield from extend(j+1, terms, radicals)
        for r in classes:
            hit = [u%p == r for u in offsets]
            if sum(hit)==1 and terms[hit.index(True)]%p:
                continue
            updated = tuple(t*(p-1 if b else p) for t,b in zip(terms,hit))
            enlarged = tuple(a*(p if b else 1) for a,b in zip(radicals,hit))
            yield from extend(j+1, updated, enlarged)
    return list(extend(0, weights, (1,1,1,1)))


def phi(n):
    result = n
    for p in prime_divisors(n):
        result -= result//p
    return result


def constants(g, roots):
    coeffs = tuple(w*phi(a) for w,a in zip(weights,roots))
    assert sum(Fraction(c,a) for c,a in zip(coeffs,roots)) == 0
    target = sum(Fraction(c*i,a) for c,i,a in zip(coeffs,(0,1,-g,1-g),roots))
    return coeffs,target


found = [(g,r) for g in range(3,1001,2) for r in supports(g)]
assert found == [(69,(1265,14,322,1)), (559,(4030,1,39,62)),
                 (897,(322,1,1265,14)), (961,(2,2015,39,62))]
for g,r in found:
    print(g,r,*constants(g,r))
    if g<961:
        # Multiplier / radical has no new prime factors.
        options = [{1} if a==1 else {0,1,2} if a%3==0 else {1,2} for a in r]
        c,t = constants(g,r)
        residues = {0}
        for choices,b in zip(options,c):
            residues = {(u+b*v)%3 for u in residues for v in choices}
        assert t%3 not in residues


A = (1024,10075,4563,1984)
I = (0,1,-961,-960)
assert tuple(prod(prime_divisors(a)) for a in A) == found[-1][1]
c,t = constants(961,A)
assert sum(c) == t == 1648
step, base = lcm(*A), 1869466624
assert step==3621196800
forms = [(step//a,(base+i)//a) for i,a in zip(I,A)]
assert all((base+i)%a==0 for i,a in zip(I,A))
assert len(set(Fraction(b,x) for x,b in forms))==4
for p in prime_divisors(6*step):
    assert any(all((x*j+b)%p for x,b in forms) for j in range(p))

n = step*17488+base
assert n == 63329359105024
assert all(phi(x*17488+b)==x*17488+b-1 for x,b in forms)
assert all(phi(n+i)==phi(a)*((n+i)//a-1) for i,a in zip(I,A))
v,k = n-961,24698450050700
assert 2*phi(n)+phi(n+1)==2*phi(v)+phi(v+1)
assert (phi(n)-phi(v))//2 == -3653616870000
assert k+5<=v-1-k<n-1-k<=2*k+2
assert (phi(n-1-k)-phi(v-1-k))%4==2
diffs = [phi(n+i)-phi(v+i) for i in range(-8,2)]


def valuation(z):
    assert z%512
    return (z & -z).bit_length()-1


assert [valuation(sum(d<<i for i,d in enumerate(reversed(diffs[:h]))))
        for h in (8,9,10)] == [6,5,8]
print('Verified gap 961 with levels 6, 5, 8 and odd pairing.')
