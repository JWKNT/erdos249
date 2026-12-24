"""Two independent windows. Only the final verification reads the omitted block."""
from collections import defaultdict
from functools import lru_cache
from math import gcd
from check_unit_loops import a, future, label, phi, valuation


def window(lo, hi, k, B):
    """Use the interval plus k-1 past and 128 future positions for binning."""
    groups = defaultdict(list)
    for i in range(lo, hi+1):
        if label(i, k):
            continue
        z = future(i)
        groups[(2*B*z) >> (128+k)].append(i)
    pairs = []
    for indices in groups.values():
        # Sort inside bins by position. Each endpoint is used at most once.
        pairs.extend(zip(indices[::2], indices[1::2]))
    return sorted(pairs)


def local_word():
    @lru_cache(None)
    def chunk(start, power):
        if not power:
            return a(start+1)
        mid = start+(1 << (power-1))
        return (chunk(start, power-1) << (mid-start))+chunk(mid, power-1)

    def word(x, y):
        """C_(y-x)(y). Use only a[x+1] to a[y]."""
        assert x <= y
        total = 0
        while x < y:
            power = min((y-x).bit_length()-1, valuation(x), 9)
            total = (total << (1 << power))+chunk(x, power)
            x += 1 << power
        return total
    return word


def trial(j):
    X = 1 << j
    n, H, k, B = 255*X//100, X//24, 3, 2
    D = H
    assert 128 < H
    left = window(n-3*H, n-2*H, k, B)
    right = window(n+k, n+H, k, B)
    assert left and right and n-2*H+128 <= n-D
    word = local_word()

    def depth(e, f):
        K = next(K for K in range(X,21*X//20+1)
                 if (e-K)%4 == 3 and phi(e-K)==e-K-1 and not a(f-K)%2)
        assert K+3 <= e-K < f-K <= 2*K+2
        return K

    def odd_data(i, j):
        # Fractional part of C/(2^gap-1), with the reduced odd denominator.
        d = (1 << (j-i))-1
        z = word(i,j) % d
        factor = gcd(z,d)
        return z//factor, d//factor

    # Map the left candidates by the odd denominator and the residue at n.
    phases = defaultdict(int)
    denoms = defaultdict(int)
    for l,t in left:
        z,q = odd_data(l,t)
        phases[q, (z << (n-t)) % q] += 1
        denoms[q] += 1

    split = odd_incompatible = integral = 0
    integer_cycle = above_half = above_nine_tenths = max_loss = full_order = 0
    best = None
    maximum = 0
    for e,f in right:
        z,q = odd_data(e,f)
        odd_incompatible += len(left)-denoms[q]
        integer_cycle += int(q == 1)
        # Compare exactly with 2^(gap/2) and 2^(9 gap/10).
        gap = f-e
        large = q*q > 1 << gap
        above_half += int(large)
        if large:
            full_order += 1
        elif q > 1:
            assert pow(2, gap, q) == 1
            full_order += int(all(pow(2,t,q) != 1 for t in range(1,gap) if gap%t == 0))
        above_nine_tenths += int(q**10 > 1 << (9*gap))
        max_loss = max(max_loss, gap-q.bit_length())
        g = e-n
        # V_n = v / (2^g q) exactly.
        # C_gap may not be replaced by its fractional part before dividing.
        c = word(e,f)
        d = (1 << (f-e))-1
        v = q*(word(n,e)+c//d)+z
        if v % (1 << g):
            split += 1
            m = 1+valuation(v)
            assert k < m <= g
            assert (label(e,m)-label(f,m)) % (1 << m) == 1 << (m-1)
            score = abs(future(e)-future(f))+f+130
            assert B*score < 1 << (128+k)
            maximum = max(maximum, m)
            upper = (score*10**9+(1 << (128+m))-1) >> (128+m)
            K = depth(e,f)
            assert m <= K
            entry = (upper,e,f,m,K)
            best = entry if best is None else min(best,entry)
        else:
            integral += phases[q,(v >> g) % q]

    # Independently check the forecast identity for one full cell.
    l,t = left[0]
    e,f = right[0]
    J, A = (1 << (t-l))-1, ((1 << (f-e))-1) << (e-n)
    right_num = word(n,e)*(A >> (e-n))+word(e,f)
    left_num = (word(l,t) << (n-t))-J*(word(t,n-D) << D)
    numerator = A*left_num-J*right_num
    # All predictions and counts above use the two exterior windows only.
    delta = numerator-word(n-D,n)*A*J
    base = n-3*H-k
    assert delta == (A << (n-l))*(word(base,t)-word(base,l))-J*(word(base,f)-word(base,e))
    assert best and 0 <= integral <= len(left)*len(right)-odd_incompatible
    upper,e,f,m,K = best
    print(j,H,len(left),len(right),split,maximum,len(left)*len(right),odd_incompatible,integral,
          integer_cycle,above_half,above_nine_tenths,full_order,max_loss,upper,e,f,m,K,sep='\t',flush=True)
    phi.cache_clear()
    future.cache_clear()


if __name__ == '__main__':
    print('j\tH\tleft\tright\teven_den\tmax_m\tcells\todd_mismatch\tintegral\tQ1\tQ_half\tQ_90\tfull_order\tmax_loss\tbest_1e9\te\tf\tm\tK')
    for j in range(14,21):
        trial(j)
