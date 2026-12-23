"""Check the finite modular step of five-count.md on actual totients.

This tests the gap identity, including lifts that wrap at the modulus.
It does not estimate the size of the sieved family.
"""
from collections import defaultdict


def half_totients(bound):
    phi = list(range(bound + 1))
    for p in range(2, bound + 1):
        if phi[p] == p:
            for n in range(p, bound + 1, p):
                phi[n] -= phi[n] // p
    return [v // 2 for v in phi]


def audit(K, T):
    a = half_totients(3*K + 2)
    M = K << (2*T + 6)
    assert M <= 1 << K and M & (M-1) == 0
    labels = [0] * len(a)
    positions = range(K+3+T, 2*K+3)
    labels[K+3] = sum(a[K+3+j] << (K-j)
                      for j in range(K-M.bit_length()+2, K+1)) % M
    for n in range(K+4, 2*K+3):
        labels[n] = (2*labels[n-1] + a[K+n]) % M
    pairs = wrapped = order_tests = 0
    candidates = defaultdict(int)
    for j in range(1, T+1):
        entries = sorted(((labels[n]-labels[n-j]) % M,n) for n in positions)
        twice = entries + [(x+M,n) for x,n in entries]
        for first, (x,n) in enumerate(entries):
            last = first + 1
            while twice[last][0] <= x + K:
                m = twice[last][1]
                candidates[max(n,m),min(n,m)] += 1
                last += 1
    for (n,m), count in candidates.items():
        if count < 2:
            continue
        w = labels[n] - labels[m]
        delta = a[K+n] - a[K+m]
        cs = 0
        close = []
        for j in range(1, T+1):
            cs += (a[K+n-j+1]-a[K+m-j+1]) << (j-1)
            t = w - labels[n-j] + labels[m-j]
            assert ((t << j) - ((1 << j)-1)*w - cs) % M == 0
            t = (t + M//2) % M - M//2
            if abs(t) <= K:
                close.append((j, t, (t << j)-cs))
        for i, (j, tj, vj) in enumerate(close):
            for k, tk, vk in close[:i]:
                assert ((1 << k)-1)*vj == ((1 << j)-1)*vk
                pairs += 1
                wrapped += vj != ((1 << j)-1)*w
                for r in (3, 5, 7, 11, 13, 17, 19):
                    if (tj % r or tk % r or not delta % r
                            or any(a[K+n-u] % r or a[K+m-u] % r
                                   for u in range(1, j))):
                        continue
                    assert pow(2, k, r) == pow(2, j, r)
                    order_tests += 1
    return pairs, wrapped, order_tests


if __name__ == "__main__":
    results = [audit(K, 3) for K in (128, 512, 2048, 8192, 32768)]
    assert results == [(0, 0, 0), (57, 0, 0), (585, 0, 4),
                       (10008, 0, 96), (157812, 11, 1506)]
    print("Gap identities, wraparound and order checks passed.", results)
