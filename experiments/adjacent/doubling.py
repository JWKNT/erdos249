"""Check the positive margins for the first 8192 doubled prime endpoints.

All comparisons are integer comparisons. Products are rounded down after
each factor. See ../../doubling.md for the error bounds.
"""
H = 8192
J = 12
Y = H * J + 1
UNIT = 1 << 40


def primes(n):
    live = bytearray([1]) * (n + 1)
    for r in range(2, n + 1):
        if live[r]:
            yield r
            for v in range(r*r, n+1, r):
                live[v] = 0


def check():
    products = [[UNIT] * J for _ in range(H)]
    # U_r = 1. A factor at (k,j) is present iff 2^k + j = 0 mod r.
    for r in primes(Y):
        a = 1
        for row in products:
            a = (a * 2) % r
            j = r - a if a else r
            while j <= J:
                row[j-1] = row[j-1] * (r-1) // r
                j += r
    drops = []
    for row in products:
        z = sum(x >> j for j, x in enumerate(row, 1))
        inherited = sum(drops[-u] >> (1 << u)
                        for u in range(1, min(5, len(drops)) + 1))
        d = z - UNIT // 2 - inherited
        if not UNIT < 256 * d or d >= UNIT:
            raise ValueError((len(drops) + 1, d))
        drops.append(d)
    m = min(drops)
    print(f"{H} rows passed. Minimum {m}/{UNIT} at k={drops.index(m)+1}.")


if __name__ == "__main__":
    check()
