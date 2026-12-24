"""Check the two examples in chen-sums.md using integers and rigorous tail bounds."""
from partners import a, level

BITS = 80
X = 1 << 20


def check(sites, individual, common, single, combined, increment, tail_cap, bits):
    assert len(sites) in (4, 8) and len(set(sites)) == len(sites)
    assert all(24*X <= 10*i <= 27*X for i in sites)
    assert len(individual) * 2 == len(sites) == len(single)
    for K in (*single, common):
        assert X <= K and 100*K <= 103*X
        assert all(K+5 <= i-K-1 <= 2*K+2 for i in sites)
        mask = [a(i-K-1) % 2 for i in sites]
        if K == common:
            assert all(x+y == 1 for x, y in zip(mask[::2], mask[1::2]))
        else:
            assert sum(mask) == 1 and mask[single.index(K)] == 1

    P = A = T = 0
    for j, (n, v) in enumerate(zip(sites[::2], sites[1::2])):
        d = a(n) - a(v)
        assert d != 0 and 2*d+a(n+1)-a(v+1) == 0
        p = sum((a(n-h)-a(v-h)) << (h-1) for h in range(1, BITS+1))
        t = sum((a(n+h)-a(v+h)) << (BITS-h-1) for h in range(BITS))
        triple = (level(p), level(2*p+d), level(4*p))
        assert triple == individual[j]
        assert triple[1] < triple[0] and triple[0]+2 == triple[2] <= BITS
        sign = 1 if j < len(sites)//4 else -1
        P += sign*p
        A += sign*d
        T += sign*t
        print(f"{sign:+d} ({n}, {v})  levels {triple}, A={d}")

    assert A == increment
    assert (level(P), level(2*P+A), level(4*P)) == combined
    m, r, last = combined
    assert r < m and m+2 == last <= BITS
    # Twice the discarded tail at site i, in units 2^-BITS,
    # is bounded by i+BITS+1, using a_j <= j/2 at every j.
    radius = sum(i+BITS+1 for i in sites)
    upper = 2*abs(T)+radius
    assert 2*abs(T) > radius
    num, den = tail_cap
    assert den*upper < num << (BITS+1)
    assert upper << bits < 1 << (BITS+1+m)
    print(f"combined {combined}, A={A}, 0 < |T| < {num}/{den}, |T|/2^m < 2^-{bits}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    check((2700177, 2604531, 2760898, 2537026),
          ((10, 4, 12), (10, 4, 12)), 1048699,
          (1048585, 1048579, 1048586, 1048598),
          (24, 6, 26), 33504, (14, 10), 23)
    check((2742441, 2695461, 2656450, 2626120,
           2791455, 2782005, 2736558, 2613162),
          ((8, 4, 10), (9, 5, 11), (7, 4, 9), (7, 6, 9)), 1071622,
          (1048578, 1048713, 1048582, 1048580, 1048576, 1048605, 1048594, 1048635),
          (33, 6, 35), 23776, (252, 100000), 41)
