"""Rational upper bounds for the inverse-branch recursion in paired-intact-shifts.md."""

from fractions import Fraction as F
from math import comb

P, Q = F(314159, 100000), F(314160, 100000)  # lower and upper bounds for pi


def growth_upper(y):
    return 2/P * sum((1 + (j == 8))*comb(2*j, j)*y**(2*j+2) /
                     (4**j*(2*j+1)*(2*j+2)) for j in range(9))


def spatial_bounds():
    assert (1+Q**2/24)**2 < 2
    a = [Q/2**i for i in (2, 3, 4)]
    c = F(395, 1000)
    assert Q**2/24-sum(x**4/24-x**6/720 for x in (P/4, P/8)) < c
    assert (Q**4/5832)**2 < 2*F(12, 1000)**2
    assert 4/P*((1+Q/4)*F(707107, 1000000)-1) < F(335, 1000)
    assert F(707107, 1000000)**2 > F(1, 2)
    sine = [x - x**3/6 + x**5/120 for x in a]
    coeff = [F(75683, 100000), -F(6120, 100000), F(180, 100000)]
    assert sum(x*y for x,y in zip(a,sine))+Q**2/(3*4**4) < coeff[0]
    assert -sum(x**3*y/6 for x,y in zip(a,sine)) < coeff[1]
    assert sum(x**5*y/120 for x,y in zip(a,sine)) < coeff[2]
    assert coeff[0] + 3*coeff[1] > 0 and sum(coeff) < F(7, 10)
    assert sum(x*y / (2*(i+j)+3)
               for i,x in enumerate(coeff)
               for j,y in enumerate(coeff)) < F(174, 1000)


def check():
    spatial_bounds()
    c = F(395, 1000)
    grid = [(F(i,5000), growth_upper(F(i+1,5000))) for i in range(3540)]
    assert F(3540,5000)**2 >= F(1,2)
    for g, A, limit in [(F(10,11)**8, 163, 8338), (F(2,3)**8, 282, 6912),
                         (F(0), 294, 6775)]:
        a = F(A,1000)
        energy = ((1-g)*F(512,1000) + 4*g*Q*Q/27)/(3+g)
        base = (1-g)*2/P + g + a*((1-g)*(1 + energy - 2/Q)/4 + g*F(174,1000))
        excess = max((1-g)*(1+a*(c-x))*u -
                     a*(1+(1/Q-F(1,4))*(1-g))*x*x for x,u in grid)
        assert base + excess < F(limit,10000)
        print("atom mass", g, "certified upper bound", limit, "/ 10000")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
