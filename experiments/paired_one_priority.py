"""Finite one-divisor priority experiment. Run python3 -B experiments/paired_one_priority.py.

This is the 128-row disjoint example with illustrative prime bands. The bands,
cutoffs, ordering seed and records are fixed in advance. The script checks the
proper-divisor arithmetic and the circular discrepancies using integers. Only
displayed first-harmonic moduli and conversion to decimals use floating point.
No limiting law is tested.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from math import cos, fsum, gcd, hypot, isqrt, sin, tau
from random import Random


X, M, N = 1 << 22, 23, 128
CENTER, PARTNER, DEPTH = 10826222, 10822538, 4194314
G = CENTER-PARTNER
START_N, H, P, PI = 3573548, 140, 7, 210
BASE, STEP = 3*START_N-3, 3*H
SLOTS = range(9, 17)
CUTOFFS = (16, M)
TOP, UNIT = 80, 1 << 80
ROWS = range(N, 2*N)
ENDPOINTS = tuple((u, v) for u in (0, 1) for v in (0, 1))
SEED = 249
PRIMES = tuple(p for p in range(2, isqrt(4*X)+1)
               if all(p % j for j in range(2, isqrt(p)+1)))
# The reduced bands are max(P,Y_s/512) < p <= min(256,Y_s/4).
BANDS = {s: tuple(p for p in PRIMES if P < p <= 256
                  and 4*p <= (X >> s) < 512*p) for s in SLOTS}
FALLBACK = next(p for p in PRIMES if p > 2*P)


def start(j, ell, v):
    return BASE+j+STEP*ell+v*G


def assign_priorities():
    """Only divisibility is used. Return one choice for each remote list."""
    assert FALLBACK == 17 and all(BANDS.values())
    hits, indices, counts = {}, set(), Counter()
    for j in range(12):
        for u, v in ENDPOINTS:
            seen = set()
            for r in ROWS:
                base = start(j, 2*r+u, v)
                choices = [((base+s)//p, s, p) for s in SLOTS
                           for p in BANDS[s] if (base+s) % p == 0]
                counts[len(choices)] += 1
                for d, s, p in choices:
                    assert d not in seen
                    seen.add(d)
                if not choices:
                    # At this scale 17 exceeds the shorter cutoff. Check each
                    # actual fallback explicitly instead of assuming it fits.
                    s = FALLBACK-base % FALLBACK
                    assert 1 <= s <= min(CUTOFFS)
                    choices = [((base+s)//FALLBACK, s, FALLBACK)]
                for d, s, p in choices:
                    assert d*p == base+s and 1 < d < base+s < 4*X
                    assert gcd(p, PI) == 1 and d > TOP
                    indices.add(d)
                hits[j, u, v, r] = choices

    # The restriction to the indices queried by any test suffices to specify
    # the order. Repeat appearances of d use exactly the same priority.
    order = sorted(indices)
    Random(SEED).shuffle(order)
    rank = {d: i for i, d in enumerate(order)}
    selected = {key: min(options, key=lambda t: rank[t[0]])
                for key, options in hits.items()}
    total = sum(k*c for k, c in counts.items())
    assert sum(counts.values()) == 12*4*N and total == 29792
    assert counts[0] == 9 and counts[1] == 154 and len(order) == 7040
    assert len({d for d, s, p in selected.values()}) == 2124
    print("Candidate count -> lists", sorted(counts.items()))
    print("Candidate occurrences", total, "fallback lists", counts[0],
          "lists with a priority choice", sum(c for k, c in counts.items() if k > 1))
    print("Seed", SEED, "distinct indices in order", len(order),
          "distinct indices selected", len({d for d, _, _ in selected.values()}))
    print("Selection slot -> lists", sorted(Counter(s for _, s, _ in selected.values()).items()))
    return selected


def factor(n):
    assert 1 <= n <= 4*X
    for p in PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            power = 0
            while n % p == 0:
                n //= p
                power += 1
            yield p, power
    if n > 1:
        yield n, 1


def phi(n):
    result = n
    for p, _ in factor(n):
        result -= result//p
    return result


def check_example():
    """Verify the finite odd partner, strict levels and the disjoint intervals."""
    assert (X.bit_length(), G, STEP, PI) == (M, 3684, 420, 2*3*5*7)
    assert G % 12 == 0 and 40*G <= 3*X and STEP % PI == 0
    assert START_N % 4 == H % 4 == 0
    assert 852*X <= 1000*START_N <= 878*X
    assert X <= DEPTH and 100*DEPTH <= 103*X
    for i in (CENTER, PARTNER):
        pos = i-1-DEPTH
        assert 24*X <= 10*i <= 27*X and DEPTH+5 <= pos <= 2*DEPTH+2
        assert phi(pos)//2 % 2 == int(i == CENTER)

    def difference(j):
        return (phi(CENTER+j)-phi(PARTNER+j))//2

    diff = difference(0)
    assert diff and difference(1) == -2*diff
    prefix = sum(difference(-j) << (j-1) for j in range(1, 65))
    levels = tuple((z & -z).bit_length() for z in (prefix, 2*prefix+diff, 4*prefix))
    assert 0 < levels[1] < levels[0] and levels[0]+2 == levels[2] <= 64
    tail = sum(difference(1+j) << (64-j) for j in range(1, 65))
    assert 2*abs(tail) > CENTER+67
    starts = []
    for ell in (0, 1, 2, *range(2*N, 4*N)):
        x = START_N+ell*H
        assert 85*X <= 100*x and 100*(x+8) <= 88*X
        for a in (x, x+8):
            depth = DEPTH+3*a+2-PARTNER
            assert depth+3 <= PARTNER-1-DEPTH < CENTER-1-DEPTH <= 2*depth+2
        starts.extend(start(0, ell, v) for v in (0, 1))
    starts.sort()
    assert len(starts) == 518
    assert min(b-a for a, b in zip(starts, starts[1:])) == 96 > TOP+11
    # Sum over s > TOP of (base+s)/2^s is (base+TOP+2)/2^TOP.
    # All eight lists, including a list with terms removed, obey this bound.
    maximum = starts[-1]+11
    assert maximum+TOP < 3*X and 8*(maximum+TOP+2) < UNIT >> 53
    print("X m n G H P N", X, M, START_N, G, H, P, N, "strict levels", levels)


@lru_cache(None)
def terms(x):
    """Enumerate (d,phi(d)) multiplicatively and check V by its sieve formula."""
    divisors = [(1, 1)]
    for p, exponent in factor(x):
        old = divisors[:]
        power = 1
        for _ in range(exponent):
            power *= p
            divisors.extend((d*power, ph*(power-power//p)) for d, ph in old)
    assert sum(ph for d, ph in divisors) == x
    result = tuple((d, ph) for d, ph in divisors if 1 < d < x and gcd(x//d, PI) == 1)
    smooth = x
    for p in (2, 3, 5, 7):
        if x % p == 0:
            smooth -= smooth//p
    assert sum(ph for d, ph in result) == smooth-int(gcd(x, PI) == 1)-phi(x)
    return result


@lru_cache(None)
def lists(base, remove=0):
    """Numerators with denominator 2^TOP, and every removed occurrence."""
    raw, sums, deleted = 0, {}, []
    for s in range(1, TOP+1):
        for d, ph in terms(base+s):
            if d == remove:
                deleted.append((s, ph))
            else:
                raw += ph << (TOP-s)
        if s in (*CUTOFFS, TOP):
            sums[s] = raw
    return sums, deleted


def occurrence(base, d, limit):
    """A divisor d>limit has at most one occurrence, with tested cofactor."""
    assert d > limit
    s = d-base % d
    return s <= limit and gcd((base+s)//d, PI) == 1


def discrepancy(phases, records):
    """Exact numerator of the mean conditional circular discrepancy over N*UNIT."""
    groups = defaultdict(list)
    for x, label in zip(phases, records):
        groups[label].append(x % UNIT)
    assert sum(map(len, groups.values())) == N and len(groups) <= N//len(SLOTS)
    # Range of the empirical CDF minus the uniform CDF, taking both
    # one-sided values at each jump. Repeated phases are allowed.
    numerator = 0
    for values in groups.values():
        b = len(values)
        jumps = [i*UNIT-b*x for i, x in enumerate(sorted(values))]
        numerator += UNIT+max(jumps)-min(jumps)
    assert 0 <= numerator <= N*UNIT
    return numerator


def first_harmonic(phases):
    angles = [tau*((x % UNIT)/UNIT) for x in phases]
    return hypot(fsum(map(cos, angles)), fsum(map(sin, angles)))/N


def describe(phases, intact):
    labels = [0]*N, [r % 16 for r in ROWS], [(16*(x % UNIT))//UNIT for x in intact]
    return tuple(discrepancy(phases, z) for z in labels)+(first_harmonic(phases),)


def check():
    choices = assign_priorities()
    check_example()
    signs = {e: (-1)**sum(e) for e in ENDPOINTS}
    stats, overlap = defaultdict(list), Counter()
    exponents, next_slots, total_deletions = [], [], 0
    for j in range(12):
        for endpoint in ENDPOINTS:
            batches = {(k, i): defaultdict(list) for k in CUTOFFS for i in (0, 1)}
            for r in ROWS:
                bases = {e: start(j, 2*r+e[0], e[1]) for e in ENDPOINTS}
                base = bases[endpoint]
                d, s, p = choices[j, endpoint[0], endpoint[1], r]
                modified, deleted = lists(base, d)
                assert deleted == [(s, phi(d))]
                theta = signs[endpoint]*(phi(d) << (TOP-s))
                # At a later slot s+j*d the cofactor is p+j. Find the first
                # such admissible cofactor, and bound all later terms too.
                jump = next(a for a in range(1, PI+1) if gcd(p+a, PI) == 1)
                following = s+jump*d
                assert following > TOP and occurrence(base, d, TOP)
                # Even if every slot from "following" contributed phi(d),
                # the remaining absolute mass is <= 2*phi(d)*2^-following.
                exponent = following-(2*phi(d)-1).bit_length()
                assert exponent*M*M >= X
                exponents.append(exponent)
                next_slots.append(following)
                for (k, i), angles in batches.items():
                    references = {e: start(j, i+e[0], e[1]) for e in ENDPOINTS}
                    others = [b for e, b in bases.items() if e != endpoint]
                    overlap[k, i] += sum(occurrence(b, d, k) for b in others)
                    overlap[k, i] += sum(occurrence(b, d, M) for b in references.values())
                    total_deletions += 1

                    def signed(length, ref_length, drop):
                        remote = sum(signs[e]*(modified if drop and e == endpoint
                                                else lists(b)[0])[length]
                                     for e, b in bases.items())
                        ref = sum(signs[e]*lists(b)[0][ref_length] for e, b in references.items())
                        return remote-ref

                    intact, changed = signed(k, M, False), signed(k, M, True)
                    full, full_changed = signed(TOP, TOP, False), signed(TOP, TOP, True)
                    assert intact-changed == full-full_changed == theta
                    omitted = intact-full
                    assert changed-full_changed == omitted
                    for name, val in (("A", intact), ("Theta", theta), ("A'", changed),
                                      ("A'-U'", full_changed), ("U'", omitted)):
                        angles[name].append(val)
            for (k, i), angles in batches.items():
                for name, values in angles.items():
                    stats[k, name].append(describe(values, angles["A"]))

    assert total_deletions == 12*4*N*2*2 and not any(overlap.values())
    assert min(d for d, s, p in choices.values()) == 43277
    assert min(next_slots) == 86565 and min(exponents) == 86548
    print("Exact one-term deletions across both cutoffs and references", total_deletions)
    print("Other occurrences left intact, by (K,i)", dict(overlap))
    print("Smallest selected divisor", min(d for d, s, p in choices.values()))
    print("Earliest later slot", min(next_slots), "absolute |U-U'| <= 2^-"+str(min(exponents)))
    print("Infinite-angle error for U' and A'-U' < 2^-53, discrepancy error < 2^-52.")
    print("Ranges across 12 starts, four endpoints and two references (96 tests per K).")
    print("A bits = first four fractional bits of the intact angle A.")
    print("Reported first harmonics use floating point. Discrepancy checks use integers.")
    print("K  phase      circle D        D | r mod 16      D | A bits       |mean exp|")
    for (k, name), samples in sorted(stats.items()):
        assert len(samples) == 96
        ranges = []
        for idx, column in enumerate(zip(*samples)):
            scale = N*UNIT if idx < 3 else 1
            ranges.append(f"{min(column)/scale:.5f}-{max(column)/scale:.5f}")
        # Exact finite inequalities. The correction 2^-52 for A'-U' is
        # included even for fibers with ties at an interval boundary.
        if name == "A":
            assert 1000*min(t[2] for t in samples) > 947*N*UNIT
        if name in ("Theta", "A'", "A'-U'"):
            margin = (N*UNIT) >> 52
            for col, cap in enumerate((196, 475, 478)):
                assert 1000*(max(t[col] for t in samples)+margin) < cap*N*UNIT
        print(f"{k} {name:8}", *ranges)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
