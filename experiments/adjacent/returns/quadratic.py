"""Verify the gap-two example via Lucas primality certificates, standard Python."""
from math import gcd


def factors(v):
    """Distinct prime factors by trial division."""
    out = []
    j = 2
    while j*j <= v:
        if v % j == 0:
            out.append(j)
            while v % j == 0:
                v //= j
        j = 3 if j == 2 else j + 2
    if v != 1:
        out.append(v)
    return out


def certify(p):
    assert p >= 2
    if p == 2:
        return
    divs = factors(p-1)
    # Full order p-1 in the unit group forces phi(p) >= p-1.
    for a in range(2, min(100, p)):
        if pow(a, p-1, p) == 1 and all(
                pow(a, (p-1)//l, p) != 1 for l in divs):
            return
    raise ValueError("no certificate", p)


def check():
    t = 20
    d = 23678986
    m = (7*t+1)*(t-9)
    p = (t*d+1)//9
    q = (m*d+82-2*t)//576
    r = p+t*(7*p-1)
    s = p-d
    n = 64*p*q
    P, Q = (n-2)//6, (n+1)//81
    assert 9*p == t*d+1 and 576*q == m*d+82-2*t
    assert r+s == 64*(p+q)-16 and r*s == n-1
    assert n+1 == 81*Q and n-2 == 6*P
    assert min(p,q,r,s,P,Q) > 207877
    print("p,q,r,s,P,Q =",p,q,r,s,P,Q)
    for z in (p, q, r, s, P, Q):
        certify(z)
    assert n == 214725181010003648
    assert p != q and r != s
    A, B, C, D = 32*(p-1)*(q-1), 54*(Q-1), 2*(P-1), (r-1)*(s-1)
    assert 2*A-D == 2*C-B == 48
    assert (A-C) % 16 == 8 and (C+D//2) % 32 == 16
    assert (n-3) % 865 == 0
    assert (n-3)//865 % 8 == 5 and gcd((n-3)//865, 865) == 1
    assert n % 64 == 0 and (n-4) % 4817 == 0
    assert (n-5) % (3*7*37) == 0
    assert (n-6) % (11*31*202021) == 0
    assert (n-7) % 207877 == 0
    for l in (5, 173, 4817, 3, 7, 37, 11, 31, 202021, 207877):
        certify(l)
    K = 85890072404001162
    u, v = n-1-K, n-3-K
    certify(v)
    assert v % 4 == 3 and u % 5 == 0 and K+5 <= v < u <= 2*K+2
    print("Verified n =", n, "K =", K, "levels 5,3,7 and residual 48")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    check()
