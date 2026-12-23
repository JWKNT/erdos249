"""Independent finite checks for rare.md, correction.md and maxima.md.

Run python3 experiments/support/rare_audit.py from the repository root.
No external dependencies or floating-point operations.
"""
from fractions import Fraction
from itertools import permutations, product
from math import prod


def check_minors():
    """Compute each maximal minor of the derivative matrix by permutations."""
    for h in range(1, 8):
        a = [[int(i+1 == j)-2*int(i == j) for j in range(h+1)]
             for i in range(h)]
        for omitted in range(h+1):
            columns = [j for j in range(h+1) if j != omitted]
            det = 0
            for order in permutations(columns):
                inversions = sum(u > v for i, u in enumerate(order)
                                 for v in order[i+1:])
                det += (-1)**inversions * prod(a[i][v] for i, v in enumerate(order))
            assert det == (-2)**omitted


def weights(r, primes, residues):
    # Multiply all truncated terms by the common denominator 2^r prod p.
    return [(1 << (r-i))*prod(p-int((i-t) % p == 0)
                               for p, t in zip(primes, residues))
            for i in range(1, r+1)]


def check_profiles():
    r = 11
    primes = (2, 3, 5, 7, 11)
    scale = (1 << r)*prod(primes)
    rows = [weights(r, primes, t) for t in product(*(range(p) for p in primes))]
    best = max(map(sum, rows))
    assert all(w[0] == scale//2 and w[1] == scale//8 for w in rows if sum(w) == best)

    # Check each signed endpoint bound after allowing each coordinate to
    # vary independently from zero to its full Euler-product weight.
    blocks = 0
    for j in range(1, 9):
        for h in range(1, 3 if j == 1 else 4):
            lam = 17 if (j, h) == (1, 2) else 15  # ten times lambda
            dual = deleted = 0
            for w in rows:
                u = sum(w[j-1:j-1+h])
                v = sum(w)-u
                deleted = max(deleted, v)
                for x in (1, 2):
                    # For each sign take only the entries of favorable sign.
                    a = 10*(1+x)*v
                    b = (10*(1+x)-lam*x)*u
                    dual = max(dual, a+max(0, b), max(0, -b))
            assert dual == 30*deleted
            assert deleted < best
            blocks += 1

    # Explicit assignment giving the lower bound used in maxima.md.
    ps = primes+(13,)
    value = Fraction(sum(weights(15, ps, (2, 3, 5, 6, 10, 12))),
                     (1 << 15)*prod(ps))
    assert value == Fraction(384352151, 492011520) > Fraction(781, 1000)
    print(f"Checked {len(rows)} residue assignments and {blocks} deleted blocks at r={r}.")
    print(f"All finite signed bounds attained. B_15 >= {value}.")


if __name__ == "__main__":
    check_minors()
    print("Derivative minors checked through h=7.")
    check_profiles()
