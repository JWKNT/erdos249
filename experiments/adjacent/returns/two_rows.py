"""Exact two-position pairs and minimal four-site certificates. Run without -O."""
from partners import a, level


def check(X, m, centers, K, common, expected, error_bits):
    assert len(set(centers)) == 4
    M = 1 << m
    nbits = 64
    assert nbits <= X
    for n in centers:
        assert 225 * X <= 100 * n <= 270 * X
    for depth in (K, common):
        assert X <= depth <= 103 * X // 100
        assert all(depth+5 <= i-1-depth <= 2*depth+2 for i in centers)
    single = [a(i-1-K) % 2 for i in centers]
    together = [a(i-1-common) % 2 for i in centers]
    assert sum(single) == 1
    assert sum(together[:2]) == sum(together[2:]) == 1

    # Low residues and truncated tails, calculated from the totients directly.
    p = [sum(a(n-j) << (j-1) for j in range(1, nbits+1)) % (1 << nbits)
         for n in centers]
    t = [sum(a(n+j) << (nbits-1-j) for j in range(nbits)) for n in centers]
    w = [2*a(n)+a(n+1) for n in centers]
    print(f'X={X}, centers={centers}, W={w}, p mod M={[i % M for i in p]}')
    print(f'K={K}: {single}, K={common}: {together}')
    rows = [(1, -1, 0, 0), (0, 0, 1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
    rhs = []
    for j, (row, triple, bits) in enumerate(zip(rows, expected, error_bits)):
        def dot(values):
            return sum(c*v for c, v in zip(row, values))

        assert dot(w) == 0
        P, A, T = dot(p), dot(map(a, centers)), dot(t)
        d, r, last = map(level, (P, 2*P+A, 4*P))
        assert (d, r, last) == triple and r < d and last == d+2 <= nbits
        if j < 2:
            assert d == m and dot(together) % 2
        else:
            assert P % M == 0 and dot(single) % 2
            rhs.append(dot(v % M for v in p) // M % 2)
        # For each site the omitted tail times 2^nbits is at most
        # (n + nbits + 1)/2 since a_i <= i/2.
        radius2 = sum(abs(c)*(n+nbits+1) for c, n in zip(row, centers))
        assert 2*abs(T) > radius2
        assert (2*abs(T)+radius2) << bits < 1 << (nbits+d+1)
        print(f'  {row}  A={A}  levels={triple}  0 < |error| < 2^-{bits}')
    assert sorted(rhs) == [0, 1]
    print(f'  opposite right sides {rhs}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    check(2_500_000, 25, (6331945, 5655247, 6548229, 5819956),
          2_500_000, 2_500_253,
          [(25, 4, 27), (25, 3, 27), (26, 3, 28), (28, 3, 30)], [9, 7, 7, 10])
    check(8_400_000, 25, (21939272, 20351644, 22638932, 22598208),
          8_400_004, 8_400_040,
          [(25, 4, 27), (25, 6, 27), (26, 4, 28), (28, 4, 30)], [7, 7, 7, 14])
