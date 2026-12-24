"""Check the three-gap bound, triangle identity, full orders and odd certificates."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd
import sys
from check_unit_loops import a, future, label, phi, primes, valuation


@lru_cache(None)
def prime_divisors(n):
    ans = []
    for p in primes:
        if p*p > n:
            break
        if n % p == 0:
            ans.append(p)
            while n % p == 0:
                n //= p
    if n > 1:
        ans.append(n)
    return ans


def mask_check(limit):
    def choices(n):
        return [((1 << n)-1)//((1 << (n//p))-1) for p in prime_divisors(n)] or [1]
    masks = {n: choices(n) for n in range(1,2*limit+1)}
    count = 0
    for d in range(1,limit+1):
        for e in range(d,limit+1):
            for x,y,z in product(masks[d],masks[e],masks[d+e]):
                mult = x*y*z // gcd(x,y,z)
                assert mult >= (1 << (d+e))-int(d == e == 1)
                count += 1
    return count


def full_order(g, c):
    # Test whether multiplication by 2^(g/p) fixes c modulo 2^g-1.
    mod = (1 << g)-1
    r = c % mod
    if r == 0:
        return False
    for p in prime_divisors(g):
        t = g//p
        if ((r >> (g-t)) | ((r << t) & mod)) == r:
            return False
    return True


def range_word():
    @lru_cache(None)
    def block(x, power):
        if not power:
            return a(x+1)
        width = 1 << (power-1)
        return (block(x,power-1) << width)+block(x+width,power-1)

    def word(x, y):
        """Sum 2^(y-i) a_i over x<i<=y."""
        z = 0
        while x < y:
            power = min(valuation(x), (y-x).bit_length()-1)
            z = (z << (1 << power))+block(x, power)
            x += 1 << power
        return z
    return word


def trial(j, width_log, word):
    X, k = 1 << j, 3
    groups = defaultdict(list)
    for i in range((12*X+4)//5,27*X//10+1):
        groups[label(i,k),future(i) >> (128+width_log)].append(i)
    tested = large = triples = nonzero = edges = full = all_full = 0
    best = None
    max_size = 0
    for indices in groups.values():
        m = len(indices)
        if m < 3:
            continue
        tested += 1
        large += int(m >= 6)
        max_size = max(max_size,m)
        values = [future(i) for i in indices]
        assert max(values)-min(values)+indices[-1]+130 < 1 << (128+k)
        good = set()
        gaps = set()
        local = {i:word(indices[0],i) for i in indices}
        for x,y in combinations(indices,2):
            g = y-x
            c = word(x,y)
            ok = full_order(g,c)
            if g < 1024:
                mod = (1 << g)-1
                q = mod//gcd(mod,c)
                assert ok == (q > 1 and all(pow(2,g//p,q) != 1 for p in prime_divisors(g)))
            if ok:
                good.add((x,y))
                gaps.add(g)
        edges += m*(m-1)//2
        full += len(good)
        all_full += int(len(good) == m*(m-1)//2)
        on_line = True
        for x,y,z in combinations(indices,3):
            triples += 1
            d, n = y-x, z-x
            a1, a2 = local[y]-local[x],local[z]-local[x]
            W = (a1 << n)-a1-(a2 << d)+a2
            assert W % (1 << k) == 0 and abs(W) < ((1 << n)-1) << k
            if not W:
                continue
            on_line = False
            nonzero += 1
            assert (x,y) in good or (x,z) in good or (y,z) in good
            # Test the first differing bit on labels with the true past.
            t = valuation(W)+1
            assert k < t <= n+k
            found = False
            for start,end in ((x,y),(x,z),(y,z)):
                diff = label(start,t) ^ label(end,t)
                if not diff:
                    continue
                found |= start == x
                bit = 1+valuation(diff)
                assert k < bit <= t
                assert (label(start,bit)-label(end,bit)) % (1 << bit) == 1 << (bit-1)
                bound = abs(future(start)-future(end))+end+130
                upper = ((bound*10**9-1) >> (128+bit))+1
                row = (upper,start,end,bit)
                best = row if best is None else min(best,row)
            assert found
        if on_line:
            assert len(gaps) <= 1
        else:
            assert 3*len(gaps) >= m-2
    if best:
        _,x,y,bit = best
        K = next(K for K in range(X,21*X//20+1)
                 if (x-K)%4 == 3 and phi(x-K)==x-K-1 and not a(y-K)%2)
        assert K+3 <= x-K < y-K <= 2*K+2 and bit <= K
    else:
        best,K = (0,0,0,0),0
    print(j,width_log,tested,large,max_size,edges,full,all_full,triples,nonzero,
          *best,K,sep='\t',flush=True)


if __name__ == '__main__':
    print('mask_test',mask_check(350),file=sys.stderr)
    print('j\tlog2_width\tbins\tbins_6plus\tmax_size\tedges\tfull\tall_full_bins\ttriples\tnonzero\tbest_1e9\te\tf\tm\tK')
    for j in range(14,20):
        word = range_word()
        for width in (-2,1):
            trial(j,width,word)
        del word
        phi.cache_clear()
        future.cache_clear()
        prime_divisors.cache_clear()
