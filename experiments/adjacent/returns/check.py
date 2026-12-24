"""Verify return witnesses by trial division and 180 terms of each tail."""
import csv
import itertools
from functools import lru_cache
from pathlib import Path

@lru_cache(None)
def phi(n):
    result = n
    p = 2
    while p*p <= n:
        if n % p == 0:
            result -= result//p
            while n % p == 0:
                n //= p
        p += 1
    return result - result//n if n > 1 else result

def level(n, v):
    x = sum((phi(n-i)//2-phi(v-i)//2) << i for i in range(64))
    assert x % (1 << 64)
    return (x & -x).bit_length()

def error(n, v, m):
    # 180 terms, then a rigorous bound using s_i <= (i+2)/2.
    x = 0
    for i in range(1, 181):
        x = 2*x + phi(n+i)//2-phi(v+i)//2
    rem = n+182
    return tuple(max(0, 2*abs(x)+t) << (64-m) for t in (-rem, rem))


def check(row):
    j, mode, n, v, k, g = [row[h] for h in ('j','mode','n','v','K','g')]
    assert 2**j <= v < n < 2**(j+1) and 5*n <= 7*v
    assert n//3+6 <= k and 2*k+6 <= v
    assert k+5 <= v-1-k < n-1-k <= 2*(k-8)+2
    assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
    d = phi(n)-phi(v)
    assert d and phi(n+1)-phi(v+1) == -2*d
    m, u, final = [level(n+i,v+i) for i in (-1,0,1)]
    assert (m,u,final) == (row['M_before'],row['M_middle'],m+2)
    assert (u < m) == (mode != 0)
    if mode == 3:
        assert g == next(i for i in range(1,9) if phi(n-i) == phi(v-i))
    alpha, beta = error(n-1,v-1,m)
    if mode == 2:
        mid = error(n,v,u)
        alpha, beta = max(alpha,mid[0]),max(beta,mid[1])
    assert row['lo100']<<145 <= alpha <= beta <= row['hi100']<<145
    assert row['hi100'] < row['other100']

with Path(__file__).with_name('scan.tsv').open() as f:
    rows = [{k:int(v) for k,v in r.items()} for r in csv.DictReader(f,delimiter='\t')]
assert [(r['j'],r['mode']) for r in rows] == list(itertools.product(range(9,22),range(4)))
for row in rows:
    check(row)
print('Verified', len(rows), 'witnesses.')
for key in ('constant','returns','drops','prior','adjacent','under16','under1024'):
    print(key, sum(r[key] for r in rows[::4]))
for mode in range(4):
    best = min(rows[mode::4],key=lambda r:r['hi100'])
    print(mode, *(best[k] for k in ('n','v','K','g','M_before','M_middle')), best['hi100']/2**100)

n, v = 38068, 37396
assert [level(n+i,v+i) for i in range(-5,2)] == [2,3,4,6,13,4,15]
assert [(phi(n+i)-phi(v+i))//2 for i in range(-4,2)] == [0,-3840,144,2752,-168,336]
assert phi(n-4) == phi(v-4) == 11520
assert error(821538,590651,4)[0] > 9733 << 245


# A new depth for an existing return, legal over the entire extended range.
n, v, k = 51246, 47202, 18039
offsets = [-1431, -831, 390, 879, 947, 989, 1040, 1326, 1482, 1752, 2045, 2916]
assert [level(n+i,v+i) for i in (-1,0,1)] == [20,2,22]
assert [(phi(n+i)-phi(v+i))//2 for i in (0,1)] == [-90,180]
assert error(n-1,v-1,20)[1]*10**6 < 293 << 245
assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
assert k+1+max(offsets)+3 <= v-1-k < n-1-k <= 2*(k+min(offsets))+2
for i in offsets:
    assert phi(n+i) == phi(v+i)
    assert level(n+i,v+i) == 1 + level(n+i-1,v+i-1) <= k+i
print('Verified 12 equal-totient offsets on the same two positions.')


# The shared prime x supplies the opposite corners n and v+1.
x = 11599201
n, v, k = 46*x, 52*x-1, 208089671
assert x%441 == 19 and x%8 == 1
assert (n+1)%7 == v%21 == 0
assert ((n+1)//7, v//21) == (76223321, 28721831)
assert all(phi(p) == p-1 for p in (x, (n+1)//7, v//21))
assert phi(n)-phi(v) == -6*(9*x+11)//7
assert 2*(phi(n)-phi(v)) + phi(n+1)-phi(v+1) == 0
diffs = [phi(n-1-i)-phi(v-1-i) for i in range(8)]
assert diffs == [43119568,-355155888,320184384,-425341774,
                 229407872,-136885056,77878080,-328726104]
assert sum(d << i for i,d in enumerate(diffs))%512 == 256
assert [level(n+i,v+i) for i in (-1,0,1)] == [8,3,10]
assert k+5 <= n-1-k < v-1-k <= 2*k+2
assert (phi(n-1-k), phi(v-1-k)) == (162736786, 218363040)
assert (phi(n-1-k)-phi(v-1-k))%4 == 2
print('Verified the three-prime return with levels 8, 3, 10.')


def tail_sign(n, v):
    # At denominator 2^80, each uncomputed remainder lies in [0,(n+82)/2].
    assert n > v
    z = 0
    for j in range(1,81):
        z = 2*z + (phi(n+j)-phi(v+j))//2
    assert 2*abs(z) > n+82
    return '+' if z > 0 else '-'


def sign_words(radius):
    return {''.join(s) for s in itertools.product('+-',repeat=2*radius+1)
            if s[radius-1] == s[radius]}


def verify_cover(n,v,k,radius,expected,rows):
    assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
    assert phi(n) != phi(v)
    assert 2*(phi(n)-phi(v)) + phi(n+1)-phi(v+1) == 0
    assert [level(n+d,v+d) for d in (-1,0,1)] == expected
    before,after = set(),set()
    for row in rows:
        assert [int(row[h]) for h in ('n','v','K')] == [n,v,k]
        u = int(row['offset'])
        assert abs(u) > radius+1
        lower, upper = k+1+min(-1,u-radius), k+1+max(1,u+radius)
        assert upper+3 <= v-1-k < n-1-k <= 2*lower+2
        a,b = n+u,v+u
        assert phi(a) == phi(b)
        assert level(a,b) == level(a-1,b-1)+1
        levels = [level(a+d,b+d) for d in range(-radius,radius+1)]
        assert max(levels) <= lower and min(levels) == int(row['min_level'])
        s = ''.join(tail_sign(a+d,b+d) for d in range(-radius,radius+1))
        assert row['word'] == s
        (before if u < 0 else after).add(s)
    return before,after


with Path(__file__).with_name('signs.tsv').open() as f:
    words = list(csv.DictReader(f,delimiter='\t'))
assert len(words) == 96
n,v,k = 2650208,2648018,1135193
left,right = verify_cover(n,v,k,2,[18,4,20],words[:32])
assert left == right == sign_words(2)
assert (phi(n)-phi(v))//2 == -53160
for d,m in ((-1,18),(1,20)):
    assert error(n+d,v+d,m)[1]*100000 < 2113 << 245
n,v,k = 2285251,2285131,979364
left,right = verify_cover(n,v,k,3,[8,3,10],words[32:])
assert left | right == sign_words(3)
print('Verified all 16 five-step sign words on each side, and all 64 seven-step words on a second pair.')


# A six-position gap with unit weights and bounded totient differences.
for p,k,screen in ((1669,21032,False),(271849,3479704,True)):
    q = 16*p-3
    n,v = 32*p-1,2*q-1
    assert all(phi(t)==t-1 for t in (p,q,n,v))
    assert n-v == 6
    assert [phi(n+d)-phi(v+d) for d in (0,1)] == [6,-12]
    assert all(phi(t-j) % (1 << (7-j)) == 0
               for t,h in ((n,4),(v,6)) for j in range(1,h+1)) == screen
    assert [level(n+d,v+d) for d in (-1,0,1)] == [6,1,8]
    assert k+5 <= v-1-k < n-1-k <= 2*k+2
    assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
assert (n-1-k,v-1-k) == (5219462,5219456)
assert (phi(n-1-k)//2,phi(v-1-k)//2) == (1304865,1182720)
print('Verified both gap-six returns with levels 6, 1, 8.')


for r,q,k,m in ((17,14303,3009353,10),(131,23,38424,5)):
    u = 16*r-9
    n,v = 32*r*q,2*u*q
    assert n-v == 18*q and q%4 == 3 and r!=q!=u
    assert (n+1)%27 == (v+1)%9 == 0
    assert all(phi(t)==t-1 for t in (r,u,q,(n+1)//27,(v+1)//9))
    assert [phi(n+d)-phi(v+d) for d in (0,1)] == [-6*(q-1),12*(q-1)]
    assert [level(n+d,v+d) for d in (-1,0,1)] == [m,2,m+2]
    assert k+5 <= v-1-k < n-1-k <= 2*k+2
    assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
print('Verified the variable-gap returns with levels 10, 2, 12 and 5, 2, 7.')


# Shared-prime specializations. Verify with the integers themselves.
def weighted_level(n,v,a,b):
    z = sum((a*phi(n-h)-b*phi(v-h)) << h for h in range(40))
    assert z%(1 << 40)
    return (z & -z).bit_length()-1


for side,i,j,a,b,p,k,expected in (
    (0,299,269,1,1,14272201,1535688846,[8,5,10]),
    (1,50,40,1,1,318001,5867130,[7,6,9]),
    (1,100,90,2,3,415801,15135166,[8,6,10]),
    (0,26,23,5,4,6369841,58602587,[7,6,9]),
):
    n,v=(i+side)*p-side,(j+side)*p-side
    assert (n+1-side)%(i+1-side)==(v+1-side)%(j+1-side)==0
    for prime in (p,(n+1-side)//(i+1-side),(v+1-side)//(j+1-side)):
        assert phi(prime)==prime-1
    d=a*phi(n)-b*phi(v)
    assert d and 2*d + a*phi(n+1)-b*phi(v+1)==0
    assert [weighted_level(n+h,v+h,a,b) for h in (-1,0,1)]==expected
    assert k+5 <= v-1-k < n-1-k <= 2*k+2
    assert (a*phi(n-1-k)-b*phi(v-1-k))%4==2
print('Verified four shared-prime returns, including two with unit coefficients.')


# Two differences of prime parameters. The four signs stay fixed.
ts = (967596,923346,1057728,1019778)
assert 253*(ts[0]-ts[1]) == 295*(ts[2]-ts[3])
assert all(phi(1+h*t) == h*t for h in (575,552,550) for t in ts)
ns = [i*(1+575*t) for i,t in zip((24,24,22,22),ts)]
weights = (1,-1,-1,1)
k = 5096869932
assert k+5 <= min(ns)-1-k < max(ns)-1-k <= 2*k+2
assert [phi(n-1-k)%4 for n in ns] == [2,0,0,0]
assert phi(ns[0]-1-k) == ns[0]-2-k
assert [phi(n)+phi(n+1)//2 for n in ns] == [
    w*t for w,t in zip((10120,10120,11800,11800),ts)
]
assert len(set(phi(n)+phi(n+1)//2 for n in ns)) == 4


def prefix_bits(n):
    return sum((phi(n-i)//2) << i for i in range(16)) % 2**16


def split(bits):
    assert bits % 2**16 != 0
    return (bits & -bits).bit_length()


assert [split(prefix_bits(n-1)) for n in ns] == [7,6,5,4]
assert [split(sum(w*prefix_bits(n+j) for n,w in zip(ns,weights)))
        for j in (-1,0,1)] == [4,2,6]
assert [sum(w*phi(n+j)//2 for n,w in zip(ns,weights))
        for j in (0,1)] == [-7331250,14662500]
print('Verified the four-unit return with levels 4, 2, 6 and four distinct weighted sums.')


# Adjacent near-cancellation. Bound e_after/e_before with signed tail intervals.
for n,k,levels,d,h,lo in (
    (1781175,694663,[8,2,10],-18486,5120,956180),
    (4898289,1910377,[7,4,9],253128,-1024,1002309),
    (5769365,2250053,[6,3,8],535716,1536,997621),
):
    q = n-1-k
    assert k+5 <= q-1 < q <= 2*k+2
    assert q%20 == 11 and phi(q)==q-1 and phi(q-1)%4==0
    assert [level(n+j,n-1+j) for j in (-1,0,1)] == levels
    assert (phi(n)-phi(n-1))//2 == d
    assert (phi(n+1)-phi(n))//2 == h-2*d
    assert h and h%(1<<levels[2]) == 0 and levels[2] == levels[0]+2
    z = 0
    for r in range(1,81):
        z = 2*z+(phi(n+1+r)-phi(n+r))//2
    # |2^80 * (s_{n+1}-s_n) - z| <= (n+83)/2.
    for a in (2*z-n-83,2*z+n+83):
        den = a+(h<<81)
        assert den>0 and lo*den < 10**6*a < (lo+1)*den
print('Verified three adjacent recoveries, including endpoint error ratios on both sides of 1.')


# The unique fixed-multiplier family at gap two.
for t,n,k,ms,screen in (
    (392,84698,33038,[3,2,5],True),
    (3872,836378,326198,[5,2,7],False),
    (30192,6521498,2543426,[7,2,9],False),
):
    p,q=9*t+1,8*t+1
    r,s=12*p+1,24*p+1
    assert all(phi(w)==w-1 for w in (p,q,r,s))
    assert n==2*r==27*q-1==24*p+2==s+1
    assert [phi(w) for w in (n,n+1,n-2,n-1)] == [12*p,16*(p-1),8*(p-1),24*p]
    assert 2*phi(n)==phi(n-1) and 2*phi(n-2)==phi(n+1)
    assert (phi(n)-phi(n-2))//2==2*(p+2)
    assert all(phi(n-j)%(1<<(7-j))==0 for j in (3,4,5)) == screen
    assert [level(n+j,n-2+j) for j in (-1,0,1)]==ms
    assert k+5<=n-3-k<n-1-k<=2*k+2
    assert phi(n-1-k)%4==2 and phi(n-3-k)%4==0
print('Verified three exact gap-two returns with strict drops and odd pairing.')


# Cross-check short.tsv by a divisor sum and a sieve in parameter space.
with Path(__file__).with_name('short.tsv').open() as file:
    table = {}
    for row in list(csv.reader(file, delimiter='\t'))[1:]:
        end, gap, special, *values = map(int, row)
        table[end, gap, special] = values

maximum = 10**8
last = (maximum-26)//216
possible = bytearray([1])*(last+1)
for l in range(2,10001):
    if phi(l)!=l-1:
        continue
    for slope, offset in ((9,1), (8,1), (108,13), (216,25)):
        if slope % l:
            first = -offset*pow(slope,-1,l) % l
            if slope*first+offset == l:
                first += l
            for t in range(first,last+1,l):
                possible[t] = 0
family = {216*t+26 for t,ok in enumerate(possible) if t and ok}

# sum_{d|n} phi(d) = n
bound = 100001
totients = list(range(bound+1))
for d in range(1, bound//2+1):
    for n in range(2*d, bound+1, d):
        totients[n] -= totients[d]


def inspect(n,g):
    v = n-g
    assert 2*phi(n)+phi(n+1) == 2*phi(v)+phi(v+1)
    if phi(n)==phi(v):
        return [1,1,0,0,0]
    m,b,h = [level(n+j,v+j) for j in (-1,0,1)]
    assert h == m+2
    if b>=m:
        return [1,0,0,0,0]
    assert any((phi(n-1-k)-phi(v-1-k))%4 == 2
               for k in range(n//3+1, v//2+1)
               if k+5<=v-1-k<n-1-k<=2*k+2 and h<=k+2)
    return [1,0,1,1,int((m,b,h)==(3,2,5))]


def verify_counts(rows,g,special,last_power):
    counts = {10**j:[0]*5 for j in range(3,last_power+1)}
    for n in rows:
        result = inspect(n,g)
        for end,total in counts.items():
            if n <= end:
                for i,x in enumerate(result):
                    total[i] += x
    for end,total in counts.items():
        assert total == table[end,g,special]


verify_counts(family,2,1,8)
for g in (1,2):
    verify_counts((n for n in range(101,bound) if (g==1 or n not in family)
                   and 2*totients[n]+totients[n+1]==2*totients[n-g]+totients[n-g+1]),g,0,5)
print('Verified all rows through 100000 and the',len(family),'family hits through',maximum)

# All 84 hits outside the four-prime family, checked by trial division.
with Path(__file__).with_name('outside.tsv').open() as file:
    outside = [tuple(map(int,r)) for r in list(csv.reader(file, delimiter='\t'))[1:]]
assert len(outside)==len({r[0] for r in outside})==table[maximum,2,0][0]
strict, separate, both = [], [], []
for n,d,m,u,k,res in outside:
    assert 101<=n<=maximum and n not in family
    assert (phi(n)-phi(n-2))//2==d
    assert res==2*phi(n)-phi(n-1)==2*phi(n-2)-phi(n+1)
    assert [level(n+j,n-2+j) for j in (-1,0,1)]==[m,u,m+2]
    assert k+5<=n-3-k<n-1-k<=2*k+2 and m+2<=k+2
    assert (phi(n-1-k)-phi(n-3-k))%4==2
    if m>u:
        strict.append(n)
    if not res:
        separate.append(n)
        if m>u:
            both.append(n)
assert len(strict)==33 and len(separate)==7 and both==[566414,4774598,5369018]
print('Verified all 84 other gap-two hits, including 3 strict separate cancellations.')


# Split the outside list by cofactor type after removing all twos and threes.
def cofactor_type(w):
    for prime in (2,3):
        while w%prime==0:
            w//=prime
    if w==1:
        return '-'
    return 'P' if phi(w)==w-1 else 'C'


breakdown=[[0]*3 for _ in range(5)]
unit=[]
parity_hits=[]
for n,d,m,u,k,res in outside:
    shape=''.join(cofactor_type(n+j) for j in (0,1,-2,-1))
    if '-' in shape:
        unit.append(n)
    counts=breakdown[shape.count('C')]
    counts[0]+=1
    counts[1]+=int(m>u)
    counts[2]+=int(m>u and res==0)
    if n%6==2 and shape[0]==shape[-1]=='P' and '-' not in shape:
        assert n%4==2 and res==0
        if m>u:
            parity_hits.append(n)
    if n==46654:
        assert shape=='PCCP' and res==15552 and m>u
assert unit==[5308418] and parity_hits==both
assert breakdown==[[1,0,0],[3,3,0],[17,7,3],[31,11,0],[32,12,0]]
print('Verified cofactor breakdown and parity test:',breakdown)
