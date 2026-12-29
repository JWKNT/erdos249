"""Integer certificate for the two-angle inequality in Crossed Steps §7."""
from math import comb, factorial


def chebyshev_columns(n, linear, levels):
    """Degree n Bernstein coefficients of T_{2^i}(linear), scaled by n!."""
    p = linear
    result = []
    for i in range(levels + 1):
        result.append([
            sum(p[j] * comb(k, j) * (factorial(n) // comb(n, j))
                for j in range(min(k + 1, len(p))))
            for k in range(n + 1)
        ])
        if i < levels:
            q = [0] * (2 * len(p) - 1)
            for j, a in enumerate(p):
                for k, b in enumerate(p):
                    q[j + k] += 2 * a * b
            q[0] -= 1
            p = q
    return list(zip(*result))


def coefficient(c, z):
    """One tensor coefficient of the polynomial, scaled by 2 * 64! * 32!."""
    one = factorial(64) * factorial(32)
    A = [2 * (one - x * y) for x, y in zip(c, z)]
    B = [one - v * factorial(32) for v in c[1:]]
    s = 10500 * A[0] - 10000 * B[0]
    weights = [(3171, -3137), (1937, -1855), (883, -783),
               (386, -307), (192, -18)]
    for i, (a, b) in enumerate(weights, 1):
        s += a * (A[i] - A[0]) + b * (B[i] - B[0])
    return s


def split(row):
    """Left and right Bernstein coefficients, scaled by 2^degree."""
    left, right = [], []
    while row:
        shift = len(row) - 1
        left.append(row[0] << shift)
        right.append(row[-1] << shift)
        row = [x + y for x, y in zip(row, row[1:])]
    return left, right[::-1]


def certify(grid, depth=0):
    """Count certified rectangles, bisecting in alternating variables."""
    if all(min(row) >= 0 for row in grid):
        return 1, depth
    if depth >= 19:
        raise ValueError("Uncertified rectangle at depth 19")
    leaves = high = 0
    for mat in zip(*(split(row) for row in grid)):
        count, height = certify(list(zip(*mat)), depth + 1)
        leaves += count
        high = max(high, height)
    return leaves, high


if __name__ == "__main__":
    cs = chebyshev_columns(64, [0, 1], 6)
    zs = chebyshev_columns(32, [-1, 2], 5)
    print(certify([[coefficient(c, z) for z in zs] for c in cs]))
