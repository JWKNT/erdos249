"""Find strict tail orders at one depth per bit. No floating point or packages."""
from itertools import permutations
from math import isqrt


def totients(lo, hi):
    """Return phi on [lo,hi], indexed from zero, by a segmented sieve."""
    rem = list(range(lo, hi+1))
    phi = rem.copy()
    # After stripping smaller factors, composite divisors cannot hit.
    for r in range(2, isqrt(hi)+1):
        for i in range(-lo % r, len(rem), r):
            if rem[i] % r == 0:
                phi[i] -= phi[i]//r
                while rem[i] % r == 0:
                    rem[i] //= r
    for i, r in enumerate(rem):
        if r > 1:
            phi[i] -= phi[i]//r
    return phi


def search(X, d, m, k=3):
    # p = 1+2^m mod 2^(m+1), and p-K must be 3 mod 4.
    step = 2*3*5*7*11*13
    K = ((X+step-1)//step)*step
    if (1+(1 << m)-K) % 4 != 3:
        K += step
    lo, hi = (247*X+99)//100, 5*X//2
    assert X <= K <= 105*X//100
    assert K+3 <= lo-K and hi+k*d-K <= 2*K+2 and m < K
    start, end = lo-m, hi+k*d+96
    current = totients(lo-K, hi+k*d-K)
    phi = totients(start, end)
    bit = 1 << (m-1)
    best = {}
    count = 0
    for p in range(lo+(1+2*bit-lo) % (4*bit), hi+1, 4*bit):
        if phi[p-start] != p-1 or current[p-lo] != p-K-1:
            continue
        if any(current[p-lo+i*d] % 4 for i in range(1, k+1)):
            continue
        ends = [p+i*d for i in range(k+1)]
        labels = [sum((phi[n-start-j]//2) << j for j in range(m)) % (2*bit)
                  for n in ends]
        if labels != [bit]+[0]*k:
            continue
        count += 1
        # 2^96 s_n is inside [b, b+(n+98)/2] since phi(t) <= t.
        vals = [sum((phi[n-start+j]//2) << (96-j) for j in range(1, 97))
                for n in ends]
        order = tuple(sorted(range(k+1), key=vals.__getitem__))
        margin = min(2*(vals[j]-vals[i])-ends[i]-98
                     for i, j in zip(order, order[1:]))
        if margin <= 0:
            continue
        upper = max(2*abs(v-vals[0])+ends[-1]+98 for v in vals[1:])
        if order not in best or (upper, p) < best[order][:2]:
            best[order] = (upper, p, margin)
    return K, count, best


if __name__ == "__main__":
    print("log2X", "d", "m", "K", "eligible", "order", "p", "margin97", "upper97", sep="\t")
    for j, m, k in [(24, 1, 4), (24, 2, 3), (25, 3, 3)]:
        d = 210
        assert d**3 <= 1 << j < (11*d)**3
        K, count, best = search(1 << j, d, m, k)
        assert set(best) == set(permutations(range(k+1)))
        for order, (upper, p, margin) in sorted(best.items()):
            print(j, d, m, K, count, "".join(map(str, order)), p, margin, upper, sep="\t")
