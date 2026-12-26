"""Finite checks for unequal gaps. Run python3 -B experiments/paired_grid_uniform.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations

from paired_grid_adjacent import M, WEIGHTS, SCALE, grid_values, double_terms, rho_bounds


def support_counter():
    """Use the three separated directions as coordinates, and solve for the two gaps."""
    directions = [a for a in product((-1, 0, 1), repeat=5) if a > (0,)*5]
    vertices = list(product((0, 1), repeat=5))
    counts = Counter()
    for v, w in combinations(directions, 2):
        a, b = v[3:]
        c, d = w[3:]
        det = a*d-b*c
        if not det:
            continue
        first = tuple(b*w[i]-d*v[i] for i in range(3))
        second = tuple(c*v[i]-a*w[i] for i in range(3))
        if not any(first) or not any(second):
            continue
        coeff = Counter()
        for e in vertices:
            offset = tuple(det*e[i] + first[i]*e[3] + second[i]*e[4] for i in range(3))
            coeff[offset] += (-1)**sum(e)
        counts[sum(x != 0 for x in coeff.values())] += 1
    assert counts == {16:216, 18:432, 20:936, 22:1624, 28:848}
    print("two independent relations, support counts", counts)


def check_variance():
    values = grid_values()
    assert 16 * M * max(map(abs, values.tolist())) < 2**63
    for _ in range(4):
        values = double_terms(values)
    total = int(values.sum())
    assert total == 320204078578464
    integral = (F(total, M*SCALE*sum(WEIGHTS)) +
                8*F(22, 7*M)**2*F(12427508, sum(WEIGHTS)))
    assert integral < F("15.03503")
    p = rho_bounds()[1]
    small = (1-p**8)*(1-integral/16)
    large = (1-p**12)*(1-integral/16)
    assert small > F(".04605") and large > F(".05338")
    assert 1-F(".04605") < F(".97671")**2
    assert 1-F(".05338")*F(2,39) < F(".99864")**2
    print("16 terms", total, "integral upper bound", integral)
    print("short and unrestricted bounds verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    support_counter()
    check_variance()
