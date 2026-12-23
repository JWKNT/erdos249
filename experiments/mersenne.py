"""First repeated subset sum modulo 2**g-1, with independent checks.

Run python3 -B experiments/mersenne.py from erdos249.
"""
from functools import lru_cache
from math import gcd

from halfway import trial_a


@lru_cache(None)
def a(n):
    return trial_a(n)


def choices(weights, modulus):
    """Yield (value, positive mask, negative mask) for ternary vectors."""
    def visit(i, z, k, j):
        if i == len(weights):
            yield z, k, j
        else:
            yield from visit(i+1, z, k, j)
            yield from visit(i+1, (z+weights[i]) % modulus, k | (1 << i), j)
            yield from visit(i+1, (z-weights[i]) % modulus, k, j | (1 << i))
    yield from visit(0, 0, 0, 0)


def first(weights, modulus):
    """Minimize the second mask k, then the first mask j, with j < k."""
    for m, weight in enumerate(weights):
        # Highest nonzero sign must be +. At the first collision the
        # masks are disjoint, since removing a common bit improves k.
        cut = m//2
        low = {}
        for residue, p, q in choices(weights[:cut], modulus):
            if residue not in low or (p, q) < low[residue]:
                low[residue] = (p, q)
        best = None
        for residue, p, q in choices(weights[cut:m], modulus):
            item = low.get((-weight-residue) % modulus)
            if item is None:
                continue
            pair = (1 << m | p << cut | item[0], q << cut | item[1])
            if best is None or pair < best:
                best = pair
        if best is not None:
            return best
    raise ValueError("no repeated sum")


def brute(weights, modulus):
    seen = {}
    for k in range(1 << len(weights)):
        z = sum(w for i, w in enumerate(weights) if k >> i & 1) % modulus
        if z in seen:
            return k, seen[z]
        seen[z] = k
    return None


def self_test():
    from random import Random
    rnd = Random(249)
    for g in range(1, 12):
        for _ in range(20):
            modulus = rnd.randrange(1, 1 << g)
            weights = [rnd.randrange(modulus) for _ in range(g)]
            assert first(weights, modulus) == brute(weights, modulus)


def match(x):
    n = (x-1).bit_length()
    g = n + 2*(n-1).bit_length()
    b = 2*x+3
    M = (1 << g)-1
    R = [0]
    for i in range(1, 2*g):
        R.append(2*R[-1] + a(b+i))
    weights = [(R[g+i]-R[i]) % M for i in range(g)]
    k, j = first(weights, M)
    if k < 1 << 15:
        assert brute(weights[:k.bit_length()], M) == (k, j)
    y = [((k >> i) & 1)-((j >> i) & 1) for i in range(g)]
    P, remainder = divmod(sum(z*(R[g+i]-R[i]) for i, z in enumerate(y)), M)
    V = k-j
    assert 0 <= j < k <= M and not k & j and remainder == 0
    # Rebuild the rolling weights and numerator from direct sums.
    explicit = [sum(a(b+i+t) << (g-t) for t in range(1, g+1))
                for i in range(g)]
    assert weights == [w % M for w in explicit]
    assert sum(z*w for z, w in zip(y, explicit)) % M == 0
    assert M*P == sum(z*sum(a(b+t) << (i-t) for t in range(1, i+1))
                      for i, z in enumerate([-t for t in y]+y) if z)
    return g, k, j, P, V, V//gcd(V, P), y


def witness(x, P, V, y):
    b = 2*x+3
    total = P
    for m in range(1, x+1):
        total += V*a(b+1-m) << (m-1)
        if total % (1 << m):
            break
    else:
        raise ValueError("no split")
    terms = [(b+i, z) for i, z in enumerate([-t for t in y]+y) if z]
    direct = sum(z*sum(a(i-r) << r for r in range(m)) for i, z in terms)
    assert direct % (1 << m) == 1 << (m-1)
    for K in range(x, (19*x+19)//20-1, -1):
        if m <= K and all(K+3 <= i-K <= 2*K+2 for i, z in terms):
            f0 = sum(z*a(i-K) for i, z in terms)
            if f0 % 2:
                return m, K, f0
    raise ValueError("no odd pairing in range")


def main():
    self_test()
    print("n g k j P V v signed m K F0 det_nu2", flush=True)
    for n in range(10, 28):
        x = 1 << n
        g, k, j, P, V, v, y = match(x)
        _, _, _, P2, V2, _, _ = match(x+1)
        det = 4*P*V2-P2*V-(2*a(2*x+4)+a(2*x+5))*V*V2
        order = (det & -det).bit_length()-1
        m, K, f0 = witness(x, P, V, y)
        assert not det or m <= order+1 or (P2+V2*sum(a(2*x+5-r) << r
                                         for r in range(order+1))) % (2 << order)
        print(n, g, k, j, P, V, v, 2*sum(map(abs, y)), m, K, f0,
              order if det else "inf", flush=True)


if __name__ == "__main__":
    main()
