"""Minimum prefix for four signed terms with odd pairing and close forward sums."""
from itertools import combinations
from math import isqrt
from halfway import trial_a


def segment(start, size):
    """Return phi/2 for consecutive integers, removing all small factors."""
    rem = list(range(start, start+size))
    phi = rem.copy()
    for p in range(2, isqrt(start+size-1)+1):
        for i in range((-start) % p, size, p):
            if rem[i] % p == 0:  # smaller divisors already removed
                phi[i] -= phi[i]//p
                while rem[i] % p == 0:
                    rem[i] //= p
    for i, r in enumerate(rem):
        if r > 1:
            phi[i] -= phi[i]//r
    return [z//2 for z in phi]


def search(cur, at, w, limit):
    """Minimize (width, plus pair, minus pair). Orient plus at odd current sum."""
    width = len(cur)
    size = limit+1
    bins = {}
    for i, j in combinations(range(width), 2):
        if (cur[i] ^ cur[j]) & 1:
            key = ((w[i]+w[j])//size, (at[i] ^ at[j]) & 1)
            bins.setdefault(key, []).append((i, j))
    best = None
    for i, j in combinations(range(width), 2):
        if (cur[i] ^ cur[j]) & 1:
            continue
        z, parity = w[i]+w[j], (at[i] ^ at[j]) & 1
        r = z//size
        for q in (r-1, r, r+1):
            for u, v in bins.get((q, parity), ()):
                if u != i and u != j and v != i and v != j and abs(z-w[u]-w[v]) <= limit:
                    pair = (max(j, v)+1, u, v, i, j)
                    if best is None or pair < best:
                        best = pair
    return best


def brute(cur, at, w, limit):
    valid = []
    for i, j in combinations(range(len(cur)), 2):
        if (cur[i]+cur[j]) % 2 == 0:
            continue
        for u, v in combinations(range(len(cur)), 2):
            if (cur[u]+cur[v]) % 2 or len({i, j, u, v}) < 4:
                continue
            if (at[i]+at[j]-at[u]-at[v]) % 2 == 0 and abs(w[i]+w[j]-w[u]-w[v]) <= limit:
                valid.append((max(j, v)+1, i, j, u, v))
    return min(valid, default=None)


def self_test():
    from random import Random
    rng = Random(249)
    for _ in range(160):
        rows = [[rng.randrange(70) for i in range(11)] for j in range(3)]
        limit = rng.randrange(10)
        assert search(*rows, limit) == brute(*rows, limit)
    for start in (3, 87, 1111, 2**20):
        assert segment(start, 200) == [trial_a(start+i) for i in range(200)]


def solve(n):
    x = 1 << n
    b = 2*x+3
    length = n+(n-1).bit_length()+5
    limit = (1 << length)//n
    width = 16
    while width <= x:
        cur = segment(x+3, width)
        at = segment(b, width+length)
        w = [sum(at[i+t] << (length-t) for t in range(1, length+1))
             for i in range(width)]
        ans = search(cur, at, w, limit)
        if ans is not None:
            break
        width *= 2
    else:
        raise ValueError("no admissible quadruple")
    h, i, j, u, v = ans

    # Independently check all four positions, the error, oddness and first split.
    def f(t):
        return sum(s*trial_a(x+3+k+t) for s, k in ((1, i), (1, j), (-1, u), (-1, v)))

    f0 = f(0)
    diff = sum(f(x+t) << (length-t) for t in range(1, length+1))
    assert len({i, j, u, v}) == 4 and max(i, j, u, v) < h <= x
    assert f0 % 2 == 1 and f(x) % 2 == 0
    assert abs(diff) <= limit and diff == w[i]+w[j]-w[u]-w[v]
    total = 0
    for m in range(1, x+1):
        total += f(x+1-m) << (m-1)
        if total % (1 << m):
            assert m > 1 and total % (1 << m) == 1 << (m-1)
            return n, h, i, j, u, v, f0, length, diff, m
    raise ValueError("no split")


if __name__ == "__main__":
    self_test()
    print("n H plus1 plus2 minus1 minus2 F0 length diff m", flush=True)
    for n in range(8, 33):
        print(*solve(n), flush=True)
