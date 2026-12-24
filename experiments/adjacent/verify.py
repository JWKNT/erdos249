"""An explicit tuple for consecutive totient growth, standard Python 3.9+."""
import math
k = 54
lifts = [
    0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 1,
    0, 2, 0, 8, 0, 0, 25, 2, 8, 1, 32, 11, 42, 86, 59, 14,
    440, 258, 565, 1578, 118, 3270, 330, 6742, 7327, 10874,
    574, 1652, 138029, 21677, 101678, 48398, 982162, 1871933,
    950702, 2089316,
]
assert len(lifts) == k
primes = [p for p in range(2,351) if all(p%q for q in range(2,p))]
mods = [p**((k-2)//(p-1)+1) for p in primes]
W = math.prod(mods)
S = W * 2**40
basis = [(W//m)*pow(W//m,-1,m) for m in mods]
h = [0]
for i in range(1,k):
    f = sum(g*(1+(i-1)%(p-1))*p**((i-1)//(p-1))
            for p,g in zip(primes,basis))
    h.append(f%W + i*S + lifts[i]*W)
assert all(0 <= 100000*(x-i*S) < S for i,x in enumerate(h))
d = [math.lcm(*(abs(x-y) for y in h if x!=y)) for x in h]
small = math.prod(p for p in primes if p<=k)
d[0] *= small
for p in primes:
    if p<=k:
        def val(n):
            a=0
            while n%p==0:
                a+=1
                n//=p
            return a
        assert val(d[0])>max(map(val,d[1:]))
assert max(d)<2**40045
assert h[-1]<2**758
print('maximum offset and weight bit lengths',
      h[-1].bit_length(), max(d).bit_length())
max_product_bits = 0
for j in range(k):
    for i in range(j):
        gap = h[j]-h[i]
        assert math.gcd(d[i],d[j]) == gap
        product = (d[i]//gap)*(d[j]//gap)
        max_product_bits = max(max_product_bits, product.bit_length())
assert max_product_bits <= 78532
assert 2*(2*1023+2*7854)+3*(2+78530) < 272000
assert 4*(3+3*272000) < 3300000
print('maximum multiplier product bit length', max_product_bits)
print('all',k*(k-1)//2,'gcd checks passed')
