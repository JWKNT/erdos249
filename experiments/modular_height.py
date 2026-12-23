"""Check modular heights and minimize the exact weighted equation on the same columns.

Run from the repository root with python-flint installed. No floating point arithmetic.
"""
from itertools import product
from math import gcd, prod
import json
from flint import fmpz, fmpz_mat as Matrix
from exact import minimum_basis

# Selected examples with small, explicitly chosen odd moduli.
# (modulus, depth, prime)
CASES = (
    (3, 22, 10111),
    (5, 22, 11159),
    (7, 22, 17659),
    (9, 22, 44171),
    (15, 22, 267959),
    (15, 23, 174931),
    (15, 24, 74027),
    (21, 86, 1965443),
    (27, 36, 1166903),
)


def exhaustive_modular(a, v, modulus):
    """Search by increasing height, without using the order of the binary moment."""
    for height in range(1, modulus+1):
        for y in product(range(-height, height+1), repeat=len(a)):
            if sum(x*c for x, c in zip(y, a)) % 2 == 0:
                continue
            if sum(x*c for x, c in zip(y, v)) % modulus == 0:
                return height, list(y)
    raise ArithmeticError("no modular witness")


def exact_height(a, v, depth):
    """Find a saturated kernel of one integer form, then enumerate the odd coset."""
    h = len(a)
    if h == 1:
        assert v[0] > 0
        return None, None
    column = Matrix([[x] for x in v])
    H, U = column.hnf(transform=True)
    assert H == U*column and abs(U.det()) == 1
    assert int(H[0, 0]) and all(int(H[i, 0]) == 0 for i in range(1, h))
    kernel = Matrix(U.tolist()[1:])
    B, T = kernel.lll(transform=True)
    assert B == T*kernel and abs(T.det()) == 1
    rows = [list(map(int, r)) for r in B.tolist()]
    result = minimum_basis(depth, h, a, rows, B*B.transpose())
    y = result.get("y")
    if y is None:
        assert all(sum(x*c for x, c in zip(r, a)) % 2 == 0 for r in rows)
    else:
        assert sum(x*c for x, c in zip(y, a)) % 2 == 1
        assert sum(x*c for x, c in zip(y, v)) == 0
        assert max(map(abs, y)) == result["minimum"]
        # Independently bound the coordinates of every shorter vector
        # by a right inverse. Exhaust that integral box as a second check.
        right = B.transpose()*(B*B.transpose()).inv()
        radius = result["minimum"]-1
        bounds = [(radius*sum(abs(right[i, j]) for i in range(h))).floor()
                  for j in range(h-1)]
        assert prod(2*int(t)+1 for t in bounds) < 1_000_000
        for coeffs in product(*(range(-int(t), int(t)+1) for t in bounds)):
            candidate = [sum(x*z for x, z in zip(col, coeffs)) for col in zip(*rows)]
            if sum(x*c for x, c in zip(candidate, a)) % 2:
                assert max(map(abs, candidate)) > radius
    return result["minimum"], y


def run(modulus, d, p):
    width = modulus.bit_length()
    assert fmpz(p).is_prime() and p % 4 == 3 and modulus % 2
    a = [int(fmpz(p+j).euler_phi())//2 for j in range(width+d)]
    assert all(a[i] % (2*modulus) == a[d+i] % modulus == 0
               for i in range(1, width))
    v = [sum(a[i+j] << (d-j) for j in range(1, d+1)) for i in range(width)]
    q = modulus//gcd(v[0], modulus)
    assert q == modulus
    for h in range(1, width+1):
        peak, y = exhaustive_modular(a[:h], v[:h], modulus)
        assert peak == 1+(q-1)//((1 << h)-1)
        exact, z = exact_height(a[:h], v[:h], d)
        assert exact is None or exact >= peak
        yield dict(p=p, d=d, h=h, modulus=modulus, order=q, modular=peak,
                   modular_y=y, exact=exact, exact_y=z)


if __name__ == "__main__":
    for case in CASES:
        for row in run(*case):
            print(json.dumps(row))
