"""Adjacent signed unit columns. Run python3 -B twice_prime.py > twice_prime.tsv.

Both scans use e=2p in [2.45X,2.65X], p odd prime, a_(e-1) even.
'one' requires p=3 mod 4 and minimizes |s_e-s_(e-1)|.
'any' allows either prime class and minimizes that error divided by 2^m
over nonzero differences modulo 2^j, m=1+v2(difference).
Candidate counts precede the choice of K. Tail bounds have denominator
2^96, absolute difference bounds 2^97, and relative bounds 2^(97+m).
"""
from check_close_one import phi, tail96, totients

BITS = 96


def midpoint(f, i, j):
    diff = sum(((f[i-v]-f[i-v-1])//2) << v for v in range(j)) % (1 << j)
    return (diff & -diff).bit_length()  # 0 if there is no split through j


def bounds(e, z):
    # 2^96 s_e = z + s_(e+96), with 0 < s_(e+96) <= (e+98)/2.
    # 2(s_e-s_(e-1)) = s_e-a_e.
    d = z - ((e//2-1)//2 << BITS)
    top = d + (e+99)//2
    lo = 0 if d <= 0 <= top else min(abs(d), abs(top))
    return lo, max(abs(d), abs(top))


def candidates(j):
    x = 1 << j
    first, stop = (49*x+19)//20, 53*x//20+1
    span = 1 << 17
    for base in range(first, stop, span):
        end = min(stop, base+span)
        left = base-j
        f = totients(left, end+BITS)
        # For e=2p and p odd, phi(e)=phi(p), so this tests primality.
        for e in range(base+(2-base) % 4, end, 4):
            i = e-left
            if f[i] != e//2-1 or f[i-1] % 4:
                continue
            m = midpoint(f, i, j)
            assert (m == 1) == (e % 8 == 6)
            if m:
                z = sum((f[i+t]//2) << (BITS-t) for t in range(1, BITS+1))
                lo, hi = bounds(e, z)
                yield e, m, lo, hi


def winner(j, mode, n, item, next_lo):
    e, m, lo, hi = item
    assert hi << (j-m) < next_lo  # disjoint from every competing interval
    p, x = e//2, 1 << j
    k = next(k for k in range(x, 21*x//20+1)
             if (e-k) % 20 == 11 and phi(e-k) == e-k-1)
    assert phi(p) == p-1 and phi(e-1) % 4 == 0
    assert k+3 <= e-k-1 < e-k <= 2*k+2 and phi(e-k-1) % 4 == 0
    diff = sum(((phi(e-v)-phi(e-v-1))//2) << v for v in range(m))
    assert diff % (1 << m) == 1 << (m-1)
    l, r = tail96(e-1), tail96(e)
    assert bounds(e, r) == (lo, hi)
    assert 2*l == r + ((phi(e)//2) << BITS) - phi(e+BITS)//2
    print(j, mode, n, p, e, m, k, l, l+(e+98)//2, r, r+(e+99)//2, lo, hi,
          sep="\t", flush=True)


def scan(j):
    # Use common denominator 2^(97+j) for both objective comparisons.
    # In the one-bit scan the factor of 1/2 is constant.
    best, runner, count = {}, {}, {"one": 0, "any": 0}
    for item in candidates(j):
        e, m, lo, hi = item
        lower = lo << (j-m)
        for mode in (("one", "any") if m == 1 else ("any",)):
            count[mode] += 1
            if mode not in best or lower < best[mode][0]:
                if mode in best:
                    runner[mode] = best[mode][0]
                best[mode] = lower, item
            elif mode not in runner or lower < runner[mode]:
                runner[mode] = lower
    for mode in count:
        winner(j, mode, count[mode], best[mode][1], runner[mode])


if __name__ == "__main__":
    print("j", "mode", "candidates", "p", "e", "m", "K",
          "left_lo96", "left_hi96", "right_lo96", "right_hi96",
          "abs_lo97", "abs_hi97", sep="\t")
    for j in range(11, 26):
        scan(j)
