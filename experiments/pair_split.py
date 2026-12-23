"""Find a first pair equal at low precision and certify its first differing bit.

Uses only integer arithmetic. Run python3 -B experiments/pair_split.py.
"""
from argparse import ArgumentParser
from math import gcd, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certificate import totients


def parameters(x):
    # L is floor(log2 X), H = floor(X/sqrt(L)).
    ell = x.bit_length() - 1
    h = isqrt(x*x // ell)
    # r = ceil(log2(X sqrt(L))).
    r = ((x*x*ell - 1).bit_length() + 1) // 2
    return h, r


def direct(phi, i, m):
    return sum((phi[i-r] // 2) << r for r in range(m)) % (1 << m)


def first_pair(phi, x):
    h, r = parameters(x)
    start = 2*x + 3
    mask = (1 << r) - 1
    w, seen = 0, {}
    for j in range(start-r+1, start+h):
        w = (2*w + phi[j]//2) & mask
        if j < start:
            continue
        if w in seen:
            return seen[w], j
        seen[w] = j
    return None


def inspect(phi, x):
    h, r = parameters(x)
    pair = first_pair(phi, x)
    if pair is None:
        return None
    i, j = pair
    assert direct(phi, i, r) == direct(phi, j, r)
    # Increase precision geometrically until a difference appears.
    d = r
    while d < 2*h:
        d = min(2*d, 2*h)
        delta = direct(phi, i, d) - direct(phi, j, d)
        if delta:
            m = (delta & -delta).bit_length()
            assert r < m <= d
            break
    else:
        raise ValueError(f"No split through {2*h} bits at X={x}")
    for k in range(x, (19*x+19)//20 - 1, -1):
        u, v = i-k, j-k
        f = (phi[u] - phi[v]) // 2
        if f % 2 and k+3 <= u < v <= 2*k+2 and m <= k:
            assert (direct(phi, u+k, m) - direct(phi, v+k, m)) % (1 << m) == 1 << (m-1)
            return i, j, m, k, f
    raise ValueError(f"No odd shift for pair at X={x}")


def self_test():
    phi = [sum(gcd(t, u) == 1 for u in range(1, t+1)) for t in range(1024)]
    for x in range(64, 320):
        h, r = parameters(x)
        assert h*h*(x.bit_length()-1) <= x*x < (h+1)**2*(x.bit_length()-1)
        assert 1 << (2*r-2) < x*x*(x.bit_length()-1) <= 1 << (2*r)
        seen = {}
        expected = None
        for i in range(2*x+3, 2*x+3+h):
            w = direct(phi, i, r)
            if w in seen:
                expected = seen[w], i
                break
            seen[w] = i
        assert first_pair(phi, x) == expected


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--last", type=int, default=21)
    args = parser.parse_args()
    self_test()
    phi = totients(3*(1 << args.last)+3)
    print("j | H | r | i | j' | m | K | F0")
    for e in range(10, args.last+1):
        x = 1 << e
        result = inspect(phi, x)
        if result is None:
            print(e, "no low collision")
        else:
            print(e, *parameters(x), *result, sep=" | ")
