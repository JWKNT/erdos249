"""Local tests of distinct subset sums with exact integers and a short sieve."""
from argparse import ArgumentParser
from math import gcd, isqrt


def dimensions(n):
    if n < 4:
        raise ValueError('n must be at least 4')
    ell = (n-1).bit_length()
    s = (ell-1).bit_length()
    return ell+s, 2*ell+3*s+2


def totient_interval(n, length):
    """Compute phi from n+1 through n+length by a segmented sieve."""
    end = n+length
    limit = isqrt(end)
    sieve = bytearray(b'\x01')*(limit+1)
    rest = list(range(n+1, end+1))
    phi = rest.copy()
    for p in range(2, limit+1):
        if not sieve[p]:
            continue
        if p*p <= limit:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
        for i in range((-n-1) % p, length, p):
            phi[i] -= phi[i]//p
            while rest[i] % p == 0:
                rest[i] //= p
    for i, p in enumerate(rest):
        if p > 1:
            phi[i] -= phi[i]//p
    return phi


def minimum(P, M, bound):
    """Return a minimizing u and min |u P| mod M for 1 <= u <= bound."""
    if M <= 0 or bound < 1:
        raise ValueError('need a positive modulus and bound')
    a, b = M, P % M
    u, v = 0, 1
    while b:
        q, r = divmod(a, b)
        w = u+q*v
        if w > bound:
            break
        a, b, u, v = b, r, v, w
    return v, b


def test(n):
    m, d = dimensions(n)
    phi = totient_interval(n, d+m)
    P = 0
    for x in phi:
        P = 2*P+x//2
    u, r = minimum(P, 1 << (d+m), (1 << m)-1)
    # Lower bound for the *circular* distance of any two distinct inputs.
    lower = max(0, (r-(m*(n+d+m) << (m-1))+(1 << m)-1) >> m)
    return m, d, u, r, lower


def self_test():
    for M in range(1, 55):
        for P in range(M):
            for bound in range(1, M+3):
                u, r = minimum(P, M, bound)
                residues = [min(i*P % M, -i*P % M) for i in range(1, bound+1)]
                assert r == min(residues) == residues[u-1]
    for n in list(range(4, 90))+[127, 128, 129, 310, 511, 1000]:
        m, d, _, _, lower = test(n)
        phi = [sum(gcd(i, j)==1 for j in range(1, i+1))
               for i in range(n+1, n+m+d+1)]
        assert phi == totient_interval(n, d+m)
        sums = [0]
        for i in range(m):
            w = sum((phi[i+j]//2) << (d-1-j) for j in range(d))
            sums += [(x+w) % (1 << d) for x in sums]
        sums.sort()
        sums.append(1 << d)
        assert min(b-a for a,b in zip(sums, sums[1:])) >= lower


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('n', type=int, nargs='*')
    args = parser.parse_args()
    if args.self_test:
        self_test()
    print('n m D u min_residue certified_separation')
    for n in args.n or [10**j for j in range(2, 13)]:
        print(n, *test(n))


if __name__ == '__main__':
    main()
