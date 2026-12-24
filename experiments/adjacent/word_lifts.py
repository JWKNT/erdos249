"""Check the residue choice in long-prime-word.md, with modeled partner labels.

The first prime uses true totients. The partner obeys (9), so its nearby
labels are modeled by the variable (q-1)/2. This tests no prime counts.
"""


def check(prefix, h):
    """Test all words, finding the least number of extra bits per word."""
    b = (h + 1).bit_length()
    assert h + b + h <= 3 * h
    assert len(prefix) == h + 1
    mask = (1 << h) - 1
    forbidden = [set() for _ in range(1 << h)]
    for j, value in enumerate(prefix):
        if value % (1 << j) == 0:
            center = value >> j
            forbidden[(prefix[0] - center) & mask].add(center)
    extra = []
    for word, centers in enumerate(forbidden):
        base = (prefix[0] - word) & mask
        for t in range(b + 1):
            blocked = {(x >> h) % (1 << t) for x in centers}
            if len(blocked) < 1 << t:
                lift = next(u for u in range(1 << t) if u not in blocked)
                break
        else:
            raise AssertionError("No allowable lift")
        extra.append(t)
        partner = base + (lift << h)
        assert (prefix[0] - partner) & mask == word
        for j, value in enumerate(prefix):
            diff = value - (partner << j)
            assert diff % (1 << (j + h + t)) != 0
            if j == 0 and word:
                assert (diff & -diff) == (word & -word)
    assert sum(1 << (t - 1) for t in extra if t) <= h + 1
    assert sum(extra) <= h + 1
    return extra


def main():
    limit = 4096
    phi = list(range(limit + 11))
    for p in range(2, len(phi)):
        if phi[p] == p:
            for n in range(p, len(phi), p):
                phi[n] -= phi[n] // p
    prefix = [0] * len(phi)
    for n in range(3, len(phi)):
        prefix[n] = 2 * prefix[n - 1] + phi[n] // 2
    primes = [p for p in range(3, limit + 1) if phi[p] == p - 1]
    print("h primes words needing_extra max_extra stress_max")
    for h in range(3, 11):
        hist = [0] * ((h + 1).bit_length() + 1)
        for p in primes:
            for t in check(prefix[p:p + h + 1], h):
                hist[t] += 1
        # Synthetic integral recurrence with every forbidden class at w=0.
        stress = [(1 + (j << h)) << j for j in range(h + 1)]
        worst = check(stress, h)
        assert worst[0] == (h + 1).bit_length()
        print(h, len(primes), sum(hist), sum(hist[1:]),
              max(t for t, n in enumerate(hist) if n), max(worst))


if __name__ == "__main__":
    main()
