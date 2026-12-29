"""Integer certificate for the signed transfer on two doubling angles."""

from fractions import Fraction as F
from math import factorial
import numpy as np


M = 256
N = 2*M
K = 10**9
COEFF = F(533, 500)


PI = F("3.141592653589793238")


def series_bounds():
    def atan_bounds(x):
        lo = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(40))
        return lo, lo+x**81/81

    l1, u1 = atan_bounds(F(1, 2))
    l2, u2 = atan_bounds(F(1, 3))
    assert PI < 4*(l1+l2) < 4*(u1+u2) < PI+F(1, 10**18)
    x = F(1, 3)
    log_lo = 2*sum(x**j/j for j in range(1, 32, 2))
    log_hi = log_lo+2*x**33/(33*(1-x*x))

    def exp_sum(y, n):
        return sum(y**j/factorial(j) for j in range(n))

    assert F(".83498887") < exp_sum(-1/(8*log_lo), 12)
    assert exp_sum(-1/(8*log_hi), 13) < F(".83498888")

    def cosine_hi(x):
        return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(17))

    sd = sum(1-cosine_hi(PI/2**i) for i in range(12))
    assert sd > F("3.39464")


def cos_table():
    pi = PI
    table = []
    for j in range(N):
        x = pi*min(j, N-j)/M
        val = sum((-1)**h*x**(2*h)/factorial(2*h) for h in range(16))
        table.append(int(K*val))
    return np.array(table, dtype=np.int64)


def interpolate_upper(v):
    # Four times the interpolated values, rounded up after division.
    w = np.empty((N, N), dtype=np.int64)
    top = np.roll(v, -1, axis=0)
    right = np.roll(v, -1, axis=1)
    diagonal = np.roll(top, -1, axis=1)
    w[::2, ::2] = 4*v
    w[1::2, ::2] = 2*(v+top)
    w[::2, 1::2] = 2*(v+right)
    w[1::2, 1::2] = v+top+right+diagonal
    return (w+3)//4


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    series_bounds()
    c = cos_table()
    t = np.arange(N)
    num, den = COEFF.numerator, COEFF.denominator
    assert np.max(np.abs(c)) <= K+2
    r = c[None, :]-c[(t[:, None]+t[None, :]) % N]
    r -= num*(K-c[:, None])//den
    r += 7 + (30*K+M*M-1)//(M*M)
    r[0] = 0
    v = np.zeros((M, M), dtype=np.int64)
    for _ in range(40):
        assert np.max(v) <= 2*K
        u = (interpolate_upper(v)+r).reshape(2, M, 2, M).max(axis=(0, 2))
        v = np.maximum(v, u)
    assert np.max(v) <= 2*K
    assert np.all(v[0] == 0)
    assert np.all(r+interpolate_upper(v) <= v[t[:, None] % M, t[None, :] % M])
    print("Potential range", int(v.min()), int(v.max()))
    rho_lo = F(".83498887")
    rho_hi = F(".83498888")
    qlo, qhi = F(".76299"), F(".76302")
    assert qlo**2 < rho_lo**3 < rho_hi**3 < qhi**2
    a_lo = (1-COEFF/rho_lo*(1-qlo))/(1+(2*rho_hi-1)*(1-qlo))
    a_hi = (1-COEFF/rho_hi*(1-qhi))/(1+(2*rho_lo-1)*(1-qhi))
    assert F(".60") < a_lo <= a_hi
    assert F("1.462")/rho_lo+2*rho_hi*a_hi < F("2.76")
    assert a_lo*rho_lo**2*F("3.39464") > F("1.4244")
    print("Verified signed transfer", COEFF, "and normalized coefficient above 1.4244")


if __name__ == "__main__":
    check()
