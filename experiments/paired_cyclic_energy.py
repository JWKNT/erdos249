"""Finite reduced cyclic energy check. Run python3 -B experiments/paired_cyclic_energy.py."""
from fractions import Fraction
from math import comb, gcd, lcm

from paired_disjoint import H, PI, P, N, value
from paired_power import PAIRS, a, check_partner


def check():
    m, center, partner, K = PAIRS[-1]
    X, G = 1 << (m - 1), center - partner
    n = 4 * ((852 * X + 3999) // 4000)
    t = 3 * n - 3 + 3
    M, Q = 128, 92681
    T1, T2 = 24, 34
    L = lcm(T1, T2)
    assert (m, G, n, P, H, N) == (23, 3684, 3573548, 7, 140, 128)
    assert Q**4 <= X**3 < (Q+1)**4
    assert T1 - 2 < m <= T1 and (T2 - 2)**2 < 2*m*m <= T2**2 and gcd(T1, T2) == 2
    assert H % 4 == 0 and 3*H % PI == 0 and G % 12 == 0
    assert M == N == 128 and M & (M-1) == 0
    assert n % 4 == 0 and 852*X <= 1000*n <= 878*X
    check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
    starts = [0, 1, 2] + list(range(2*N, 2*(N+M)))
    offsets, labels = [], {}
    for ell in starts:
        x = n + ell*H
        assert x % 4 == 0 and 85*X <= 100*x <= 100*(x+8) <= 88*X
        for j in (0, 8):
            depth = K+3*(x+j)+2-partner
            assert depth+3 <= partner-1-K < center-1-K <= 2*depth+2
        b = t + 3*ell*H
        offsets.extend((b, b+G))
        vals = [value(b+G+s)-value(b+s) for s in range(1, m+2)]
        for j in (0, 1):
            labels[ell,j] = sum(v << (m-1-k) for k, v in enumerate(vals[j:j+m]))
        labels[ell,2] = vals[-1]
    offsets.sort()
    assert min(b-a for a,b in zip(offsets, offsets[1:])) >= m+1
    assert offsets[-1]+m+1 < 3*X

    U = 1 << m
    def difference(ell,j):
        return labels[ell+1,j]-labels[ell,j]

    def ctr(numer):
        return (numer + U//2) % U - U//2

    # Precompute the two autocorrelations on the cyclic grid.
    kernel = [0]*M
    for T in (T1,T2):
        w = [(-1)**b * (L//T)**3 *
             sum((-1)**j * comb(4,j) * max(0,b-j*T)**3 for j in range(5))
             for b in range(4*T+1)]
        assert sum(w) == 0 and all((-1)**b * v >= 0 for b,v in enumerate(w))
        for b, wb in enumerate(w):
            for c, wc in enumerate(w):
                kernel[(c-b) % M] += wb*wc
    coeffs = [0]*M
    for q in range(1, M+1):
        mult = 1+(Q-q)//M
        for j, v in enumerate(kernel):
            coeffs[q*j % M] += mult*v
    assert sum(coeffs) == 0 and all(coeffs[-j] == coeffs[j] for j in range(M))
    denom = 2*Q*M*L**6

    def energy_num(z):
        return sum(c*sum(x*z[(r+j) % M] for r,x in enumerate(z))
                   for j,c in enumerate(coeffs))

    for i in (0, 1):
        actual, omitted = [], []
        for r in range(N, N+M):
            def num(j):
                return difference(2*r,j)-difference(i,j)
            actual.append(ctr(num(1))-2*ctr(num(0)))
            omitted.append(num(2))
        correction = [(x-v)//U for x,v in zip(actual,omitted)]
        assert all(x-v == U*y for x,v,y in zip(actual,omitted,correction))
        assert len(set(correction)) > 1
        ea = Fraction(energy_num(actual), denom*U**2)
        ev = Fraction(energy_num(omitted), denom*U**2)
        ey = Fraction(energy_num(correction), denom)
        shift = [sum(c*omitted[(r+j) % M] for j,c in enumerate(coeffs))
                 for r in range(M)]
        # Each nonzero cyclic frequency has even order d dividing M.
        # In a complete q period the additional correlations for d | j are nonnegative.
        lower = (Q//M)*M*kernel[0]
        assert all(kernel[j] >= 0 for j in range(0,M,2)) and lower > 0
        ratio = Fraction(2*(max(shift)-min(shift)),U*lower)
        print("i",i,"M",M,"Q",Q,"delta", min(correction), max(correction))
        print("actual",ea,"omitted",ev,"correction",ey)
        print("EA EV EY",float(ea),float(ev),float(ey),"ratio",ratio,float(ratio),
              "observed ratio",float(abs(ea-ev-ey)/ey))
        assert ea > (491 if i == 0 else 503) and 0 < ev < Fraction(854,1000)
        assert ey > 0 and ratio < Fraction(784,1000)
        assert abs(ea-ev-ey) <= ratio*ey


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
