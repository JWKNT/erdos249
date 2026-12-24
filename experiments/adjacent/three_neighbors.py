"""Finite checks of (1) and (7) in three-neighbors.md. Standard library only."""
from argparse import ArgumentParser
from array import array
from math import gcd, isqrt, lcm

BITS = 112
SHIFTS = (-1, -2, 1)


def totients(limit):
    values = array("I", range(limit+1))
    for p in range(2, limit+1):
        if values[p] == p:
            for n in range(p, limit+1, p):
                values[n] -= values[n] // p
    return values


def candidate(a, p, X, bound):
    """Return the unique (h,D) at k0, with the first extra bit that rules it out."""
    k = (X*X-1).bit_length()
    assert 2*X*bound**2 < (1 << k)
    block = sum(a[p-j] << j for j in range(k))
    ans = []
    for D in range(1, bound+1, 2):
        h = (-D*block) % (1 << k)
        if 0 < h <= 2*D*X and gcd(h, D) == 1:
            ans.append((h, D))
    assert len(ans) <= 1
    if not ans:
        return None
    h, D = ans[0]
    carry = h
    for j in range(k+100):
        carry += D*a[p-j]
        if carry % 2:
            assert j >= k
            return h, D, j+1-k
        carry //= 2
    raise RuntimeError("Candidate survived 100 extra bits")


def minimum_pair(x, y, width, limit):
    """Minimize max(A,B) for |Ax-By| < width with A odd and A,B positive."""
    assert 0 < width < min(x, y)
    # Endpoints of a Stern-Brocot interval. Their errors are u and -v.
    a, b, u = 1, 0, x
    c, d, v = 0, 1, y
    while max(a+c, b+d) <= limit:
        if u-v >= width:
            t = (u-width)//v
            a, b, u = a+t*c, b+t*d, u-t*v
        elif v-u >= width:
            t = (v-width)//u
            c, d, v = c+t*a, d+t*b, v-t*u
        else:
            A, B = a+c, b+d
            if A % 2 == 0:
                if u == v:
                    return None
                m, n, z = (c, d, v) if u > v else (a, b, u)
                t = (z-width)//abs(u-v)+1
                A, B = m+t*A, n+t*B
            if max(A, B) > limit:
                return None
            assert A % 2 and gcd(A, B) == 1 and abs(A*x-B*y) < width
            return A, B
    return None


def check_search():
    """Compare against exhaustive enumeration at small sizes including ties."""
    for x in range(2, 32):
        for y in range(2, 32):
            for width in range(1, min(x, y)):
                limit = 15
                result = minimum_pair(x, y, width, limit)
                best = min((max(A, B) for A in range(1, limit+1, 2)
                            for B in range(1, limit+1) if abs(A*x-B*y) < width),
                           default=None)
                assert (max(result) if result else None) == best


def certified_pair(a, p, X, bound, T):
    def tail(n):
        return sum(a[n+j] << (BITS-j) for j in range(1, BITS+1))

    x = tail(p)
    pairs = []
    for shift in SHIFTS:
        i = p+shift
        y = tail(i)
        allowance = bound*T*(p+i+2*BITS+4)
        unit = 1 << (BITS+1)
        result = minimum_pair(2*bound*x, 2*bound*y, unit+allowance, T)
        if result:
            A, B = result
            # Recheck against the narrower window to certify the true tails.
            assert 2*bound*abs(A*x-B*y)+allowance < unit
            pairs.append((max(A, B), A, B, i))
    if not pairs:
        return None
    height, A, B, i = min(pairs)
    assert gcd(A, B) == 1 and (A*a[p]-B*a[i]) % 2 == 1
    for K in range(X, 21*X//20+1):
        u, v = p-K, i-K
        if u % 4 == 3 and 2*a[u] == u-1 and a[v] % 2 == 0:
            assert K+3 <= min(u, v) <= max(u, v) <= 2*K+2
            assert (A*a[u]-B*a[v]) % 2 == 1
            return height, p, i, A, B, K
    raise RuntimeError("No legal depth")


def check(X, a, table):
    # Use a larger denominator range than the asymptotic theorem.
    bound = isqrt((X-1)//2)
    T = X**63
    for _ in range(5):
        T = isqrt(T)
    assert T**32 <= X**63 < (T+1)**32
    n = 0
    cases = []
    pairs = []
    for p in range(247*X//100+1, 5*X//2+1):
        if p % 8 != 3 or 2*a[p] != p-1 or any(a[p+i] % 2 for i in SHIFTS):
            continue
        W = a[p], a[p]+2*a[p-1], a[p+1]
        assert W[1] == a[p]+2*a[a[p]] and W[2] == 2*a[a[p]+1]
        if gcd(*W)**320 < X**11 or lcm(*W)**160 < X**331:
            continue
        n += 1
        test = candidate(a, p, X, bound)
        if test:
            cases.append((*test, p))
        pair = certified_pair(a, p, X, bound, T)
        if pair:
            pairs.append(pair)
        if table:
            print(X, bound, p, *(pair[2:] if pair else ("-",)*4),
                  *(test or ("-",)*3), sep="\t")
    pairs.sort()
    if table:
        return
    print(f"X={X} Dmax={bound} primes={n} candidates={len(cases)} "
          f"max_extra={max((c[2] for c in cases), default=0)} pairs={len(pairs)}")
    if pairs:
        print("  optimal shifts", [sum(i-p == j for _, p, i, *_ in pairs) for j in SHIFTS])
        print("  first by height (height,p,i,A,B,K)", pairs[0])
        print("  median height (lower)", pairs[(len(pairs)-1)//2][0])
        print("  last by height", pairs[-1])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true", help="write all witnesses as TSV")
    args = parser.parse_args()
    if args.table:
        print("X\tDmax\tp\ti\tA\tB\tK\th\tD\tfirst_failed_extra_bit")
    check_search()
    scales = (2**16, 2**18, 2**20)
    phi = totients(5*max(scales)//2 + BITS+1)
    half = array("I", (v//2 for v in phi))
    for scale in scales:
        check(scale, half, args.table)
