"""Check the short translation argument with integers and bounded tail intervals."""
from functools import lru_cache

from partners import a, level
from rounded_pair import prefix

X = 1 << 22
H = 8  # Finite test width only. The interval theorem is asymptotic.


@lru_cache(None)
def partial(i, d):
    return sum(a(i+j) << (d-1-j) for j in range(d))


@lru_cache(None)
def interval(n, v):
    # Integer bounds for T times the common denominator using the first 8H+96 terms.
    d = 8*H+96
    u = 2*(partial(n, d)-partial(v, d))
    return u-v-d-1, u+n+d+1, 1 << (d+1)


def odd_approx(n, v, G):
    lo, hi, den = interval(n, v)
    scale = 1 << (8*H)
    for l in range(1, G+1):
        N0 = (l*scale*lo+den//2)//den
        err = max(abs(l*scale*w - N0*den) for w in (lo, hi))
        if (G+1)*err <= den:
            assert N0 % (1 << (7*H)) != 0
            d = level(N0)-1
            N, k, t = N0 >> d, l >> (level(l)-1), 8*H+level(l)-1-d
            assert H <= t <= 9*H and k % 2 and N % 2
            assert max(abs((k << t)*w-N*den) for w in (lo, hi))*(G+1) <= den
            return t, k
    raise AssertionError("Insufficient precision or a failed bound")


@lru_cache(None)
def odd_depth(i, j, b, c):
    for K in range(X, 103*X//100+1):
        u, w = i-1-K, j-1-K
        assert K+5 <= w < u <= 2*K+2
        if (b*a(u)-c*a(w)) % 2:
            return K
    raise AssertionError("No odd pairing in range")


def check(n, v, G):
    t, k = odd_approx(n, v, G)
    i, j = n+t, v+t
    b, c = 1, 1
    if (a(i-1)-a(j-1)) % 2:
        if a(i-1) % 2:
            i -= 1
            b = 2
        else:
            j -= 1
            c = 2
    assert (b*a(i-1)-c*a(j-1)) % 2 == 0 and i > j
    d = (X*G*G-1).bit_length()+6
    z = k*(b*partial(i, d) - c*partial(j, d))
    q = 1 << d
    odd = 2*(z//(2*q))+1
    assert 2*(G+1)*abs(z-odd*q) <= 3*q
    return t, b*k, -c*k, odd_depth(i, j, b, c)


def unit_example(H0, t, odd, K, valuations, left, right):
    n, v = 10908057+t, 10574877+t
    assert H0 <= t <= 9*H0 and n % 4 == v % 4 == 1
    assert odd % 2 and odd_depth(n, v, 1, 1) == K
    p, q = prefix(n), prefix(v)
    assert tuple(level(x)-1 for x in (p, q, p-q)) == valuations
    d = 96
    r = 2*(partial(n, d)-partial(v, d) - (odd << d))
    # Certify the residual in (1/left, 1/right).
    assert left*(r-v-d-1) > (2 << d) > right*(r+n+d+1)
    print(f"Unit signs at {n}, {v}: K={K}, 1/{left} < T-({odd}) < 1/{right}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    for n, v in [(10929739, 10924037), (10908057, 10574877),
                 (10808366, 10648599), (10798791, 10605748),
                 (11202904, 11088490)]:
        rows = [check(n, v, G) for G in range(2, 2**H+1)]
        print(n, v, len(rows), "checks, G=256 gives t, coefficients, K", rows[-1])
    unit_example(8, 36, -96729, 4194313, (3, 1, 1), 9, 8)
    unit_example(24000, 168884, 541025, 4194318, (4, 2, 2), 100000, 96000)
