"""Exact polynomial checks of the weight constructions. Run with python3 -B."""
from collections import Counter


def check_height(m, b, n, h, refs):
    q, B = 1 << (m-1), 1 << b
    factor = len(refs)*n*(B+3)
    peak = (q+factor-1)//factor
    left = m+6*n*h
    right = left+2*h
    weights = {}

    def edge(x, row, ref, delta, weight):
        key = (x-m-ref*h, row, ref, delta)
        assert 0 <= key[0] <= 16*n*h and n <= row < 2*n
        assert key not in weights
        weights[key] = weight

    for i in refs:
        for delta in (0, b):
            for r in range(n, 2*n):
                for a, sign in [(left, 1), (right, -1)]:
                    edge(a, r, i, delta, -sign*peak)
                    edge(a-(2*r-i)*h+delta, r, i, delta, sign*peak)
    excess = peak*factor-q
    i = refs[0]
    for r in range(n, 2*n-1):
        d = left-m-2*r*h
        take = min(excess, peak)
        weights[d, r, i, 0] -= take
        weights[d, r+1, i, 0] += take
        excess -= take
    assert not excess

    def bridge(x, k, i, count):
        for r in range(n+k, 2*n):
            y = x+(2*r-i)*h
            u = x+2*k*h
            if y in (left, right):
                continue
            if (x-m-i*h, r, i, 0) in weights or (u-m-i*h, r-k, i, 0) in weights:
                continue
            edge(x, r, i, 0, -peak)
            edge(u, r-k, i, 0, peak)
            count -= 1
            if not count:
                return
        raise AssertionError("Insufficient distinct paths")

    for i in refs:
        for delta in (0, b):
            for x, count in [(left-(4*n-2-i)*h+delta, 1),
                             (left+(2*n-i)*h-delta, 1 << delta)]:
                bridge(x, n//2, i, count)
                bridge(x+2*(n//2)*h, n-n//2, i, count)
    poly = Counter()
    for (d, r, i, delta), w in weights.items():
        poly[d+2*r*h+m-delta] += w << delta
        poly[d+i*h+m] -= w
    assert {j: v for j, v in poly.items() if v} == {left: q, right: -q}
    assert max(map(abs, weights.values())) == peak
    print("m b N h refs peak", m, b, n, h, refs, peak)


def check_two_steps(p, l):
    n, m, b = 10000, 23, 4
    h, k = 12*p, 12*l
    C = 24*p*l*(3*n//(2*max(p, l)))
    assert all(22*n <= 10*(C//s) <= 38*n for s in (h, k))
    rows = [v for j in range(1, l)
            for v in [(h, 1, j*h+k, k), (h, -1, j*h, 0)]]
    rows += [(k, 1, h, h), (k, -1, l*h, 0)]
    poly = Counter()
    for s, w, a, c in rows:
        z, rem = divmod(C+c-a, s)
        assert rem == 0
        i = z % 2
        r, d = (z+i)//2, a-i*s
        assert n <= r < 2*n and d >= 0
        for j, v in [(d+s*2*r+m-b, 1 << b), (d+i*s+m, -1)]:
            poly[j+s] += v*w
            poly[j] -= v*w
    y, v = C+m-b, l << b
    assert {j: a for j, a in poly.items() if a} == {y: v, y+h+k: v, y+h: -v, y+k: -v}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    for params in [(33, 3, 257, 420), (40, 4, 512, 840), (45, 6, 1025, 4620)]:
        for references in [(0,), (1,), (0, 1)]:
            check_height(*params, references)
    for first, second in [(11, 13), (29, 31), (103, 107)]:
        check_two_steps(first, second)
        check_two_steps(second, first)
    print("Six ordered step pairs passed")
