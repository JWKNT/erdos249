"""Check four-sign obstructions to lifting the low prefix by one bit."""
from collections import Counter, defaultdict
from pathlib import Path


def data(X, M):
    hi = 27*X//10 + 80
    a = list(range(hi+1))
    for p in range(2, hi+1):
        if a[p] == p:
            for i in range(p, hi+1, p):
                a[i] -= a[i]//p
    low = [0]*(hi+1)
    for i in range(3, hi+1):
        a[i] //= 2
        low[i] = (2*low[i-1] + a[i]) % M
    return a, low


def certify(X, M, rows, a, low):
    # Uses no prefix data above M. Summing the row equations gives 0 = 1.
    total = 0
    incidence = Counter()
    for row in rows:
        assert len(row) == len(set(row)) == 4
        assert all(24*X <= 10*i <= 27*X for i in row)
        i, j, k, l = row
        d = a[i]+a[j]-a[k]-a[l]
        assert d and 2*d+a[i+1]+a[j+1]-a[k+1]-a[l+1] == 0
        diff = low[i-1]+low[j-1]-low[k-1]-low[l-1]
        assert diff % M == 0
        total += diff//M
        incidence.update(row)
    assert total % 2 and all(r % 2 == 0 for r in incidence.values())
    return len(incidence)


def exhibit(X, M, rows, a):
    # Only after certification, compute the actual extra bit and a depth.
    high = [0]*len(a)
    for i in range(3, len(a)):
        high[i] = (2*high[i-1]+a[i]) % (2*M)
    def tail64(i):
        return sum(a[i+j] << (63-j) for j in range(64))

    found = []
    for row in rows:
        i, j, k, l = row
        if (high[i-1]+high[j-1]-high[k-1]-high[l-1]) % (2*M) != M:
            continue
        for K in range(X, 103*X//100+1):
            positions = tuple(u-1-K for u in row)
            assert all(K+5 <= u <= 2*K+2 for u in positions)
            if sum(a[u] % 2 for u in positions) != 1:
                continue
            d = a[i]+a[j]-a[k]-a[l]
            m = M.bit_length()
            r = (d & -d).bit_length()
            assert r < m and m+2 <= K
            partial = tail64(i)+tail64(j)-tail64(k)-tail64(l)
            # Each omitted nonnegative tail times 2^64 is at most
            # (max(row)+65)/2. There are two on each side.
            remainder = max(row)+65
            if abs(partial) > remainder:
                found.append((r, abs(partial)+remainder, K, positions,
                              row, d, (m, r, m+2)))
            break
    assert found
    _, bound, K, positions, row, d, levels = min(found)
    bits = (64+levels[0])-bound.bit_length()
    print(f"  centers {row}, d={d}, K={K}, positions {positions}, "
          f"levels {levels}, 0 < |e| < 2^(-{bits})")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    groups = defaultdict(list)
    for line in Path(__file__).with_name("lift.txt").read_text().splitlines():
        X, M, *row = map(int, line.split())
        groups[X, M].append(tuple(row))
    scales = [4096, 8192, 16384, 32768]
    expected = {(X, M) for X in scales for M in (8*X, X*X//512)}
    assert set(groups) == expected
    for (X, M), rows in groups.items():
        a, low = data(X, M)
        sites = certify(X, M, rows, a, low)
        print(f"X={X}, M={M}, {len(rows)} rows, {sites} sites, no lift")
        exhibit(X, M, rows, a)
