"""Check the local nonnegative conversion, not a full phase test.

Run python3 -B experiments/paired_local_sieve.py from the repository root.
"""
from collections import Counter
from math import isqrt

X, Y = 2048, 32
LIMIT = 4 * X
R, D = (LIMIT + Y - 1) // Y, isqrt(LIMIT)
U = (R + Y - 1) // Y
DIV = [[] for _ in range(LIMIT + 1)]
for f in range(1, LIMIT + 1):
    for a in range(f, LIMIT + 1, f):
        DIV[a].append(f)
T = max(map(len, DIV))
MU = [0] * (Y + 1)
MU[1] = 1
for n in range(2, Y + 1):
    MU[n] = -sum(MU[d] for d in DIV[n][:-1])
C = [sum(MU[d] for d in DIV[r] if d <= Y) if r % 2 else 0
     for r in range(LIMIT + 1)]
PHI = list(range(LIMIT + 1))
for p in range(2, LIMIT + 1):
    if PHI[p] == p:
        for a in range(p, LIMIT + 1, p):
            PHI[a] -= PHI[a] // p
BRANCH = Counter()


def reserve(f):
    return (8 * R * T * T + f - 1) // f


def coefficients(a):
    """Return coefficients before the neighbor correction and the local t."""
    counts = Counter({f: reserve(f) for f in DIV[a] if 2 <= f <= Y})
    t = 0
    for r in DIV[a][1:-1]:
        c = C[r]
        if c == 0:
            continue
        d = a // r
        assert r > Y and d <= R
        if d <= Y or (c > 0 and d <= D):
            counts[d] += c
            BRANCH["kept"] += 1
            continue
        w, b = d, 1
        while w > Y and DIV[w][1] <= U:
            p = DIV[w][1]
            w //= p
            b *= p if w % p == 0 else p - 1
        assert w * U > Y and b <= U**2
        if w <= Y:
            counts[w] += c * b
            BRANCH["stripped"] += 1
            continue
        for e in DIV[w][1:-1]:
            assert e <= Y
            counts[e] -= c * b
            BRANCH["proper"] += 1
        if a % 2 == 0:
            counts[2] += c * b * (w - 1)
            BRANCH["even"] += 1
            continue
        p = DIV[r][1]
        assert p <= (Y if c < 0 else D)
        q, v = divmod(b * (w - 1), p - 1)
        assert v % 2 == 0
        counts[p] += c * q
        t -= c * v
        BRANCH["odd minus" if c < 0 else "odd plus"] += 1
    return counts, t


def check():
    assert isqrt(R) < Y < D < R and U < Y
    next_t = 0
    corrected = 0
    for a in range(LIMIT, D, -1):
        counts, t = coefficients(a)
        assert t % 2 == 0 and abs(t) <= D * T**2
        if a % 2 == 0:
            assert not t
            counts[2] -= next_t // 2
            corrected += bool(next_t)
        else:
            assert not next_t
        for f, n in counts.items():
            assert 2 <= f <= D and f < a and a % f == 0
            assert 0 <= f * n <= 16 * R * T**2
        value = sum(n * PHI[f] for f, n in counts.items())
        original = sum(C[r] * PHI[a // r] for r in DIV[a][1:-1])
        extra = sum(reserve(f) * PHI[f] for f in DIV[a] if 2 <= f <= Y)
        assert value == original + extra + t - next_t // 2
        next_t = t
    assert len(BRANCH) == 6 and corrected
    print("X Y R D u T", X, Y, R, D, U, T)
    print("inputs, nonzero neighbor corrections", LIMIT - D, corrected)
    print("branches", sorted(BRANCH.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
