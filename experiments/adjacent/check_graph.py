"""Finite tests for neighbor-energy.md and edge-obstruction.md. Python 3.9+."""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random


def counts(values, sign):
    return Counter(x + sign * y for x in values for y in values)


def energy(values):
    return sum(c * c for c in counts(values, -1).values())


def check_graph(edges, modulus, s):
    # Edges have distinct v-2u even after reduction. Each w is an integer
    # representative of an affine projection, with u coefficient s.
    assert len({(v - 2 * u) % modulus for u, v, _ in edges}) == len(edges)
    U, V, W = (set(column) for column in zip(*edges))
    H = max(map(len, (U, V, W)))
    N = len(edges)
    A = U | V | W
    for sign, power in ((-1, 6), (1, 8)):
        D = len({(x + sign * y) % modulus for x in A for y in A})
        assert D * H ** (2 * power) >= N ** (power + 1)
    # Test (2) even before low-degree pruning.
    rW = counts(W, -1)
    h = {z: sum(rW[s * (2 * u - z - a)] for u in U for a in U) for z in U}
    neighbors = defaultdict(set)
    for u, v, _ in edges:
        neighbors[v].add(u)
    checked = 0
    for size in range(1, len(U) + 1):
        for selected in combinations(U, size):
            R = set(selected)
            n = sum(len(R & B) for B in neighbors.values())
            T = sum(h[z] for z in R)
            assert T >= sum(energy(R & B) for B in neighbors.values())
            assert T * H**8 >= n**6
            assert T * energy(R) * H**9 >= n**8
            checked += 1
    return checked


def graphs():
    rng = Random(249)
    total = wraps = 0
    for _ in range(256):
        modulus = rng.choice([8, 16, 32])
        r, s = rng.choice([(3, -2), (4, -4), (1, 1), (1, -1), (2, -3)])
        t = rng.randrange(-modulus, modulus)
        pairs = list(product(rng.sample(range(modulus), 7), repeat=2))
        rng.shuffle(pairs)
        buckets = defaultdict(dict)
        for u, v in pairs:
            lift, w = divmod(r * v + s * u + t, modulus)
            buckets[lift][(v - 2 * u) % modulus] = (u, v, w)
        lift = max(buckets, key=lambda b: len(buckets[b]))
        wraps += lift != 0
        total += check_graph(list(buckets[lift].values()), modulus, s)
    print(f"256 graphs, {wraps} nonzero lifts, {total} nonempty subsets")


def digits():
    # f(5)/f(22) = 44/25, with f(m) = phi(m)/m.
    r, s = 44, 25
    C, B, L = 2 * s + r, 16 * max(r, s) ** 2, r // 8
    E = [x + B * y for x, y in product(range(L), repeat=2)]
    D, synthetic = set(), set()
    for e, f in product(E, repeat=2):
        D.add(2 * r * f - 2 * C * e)
        synthetic.add(C * e + 2 * r * f)
    assert len(D) == len(synthetic) == len(E)**2
    assert max(map(abs, D | synthetic)) < B**2
    assert len(counts(E, -1)) <= B
    # Real prime pairs in this class. Test arbitrary digits by making
    # the translation depend on the chosen pair. This only tests the
    # algebra and does not measure the number of translations needed.
    def prime(p):
        return p > 1 and all(p % i for i in range(2, int(p**0.5) + 1))

    centers = 0
    for p in range(29, 20000):
        q, rem = divmod(22 * p + 1, 5)
        if rem or not prime(p) or not prime(q):
            continue
        a, b = 5 * (p - 1), 2 * (q - 1)
        c = s * b - r * a
        assert c == 180
        centers += 1
        for e, f in product(E, repeat=2):
            t = a - (2 * r * f - 2 * C * e)
            u, v, z = C * e, t + 2 * r * f, -r * f
            w = 2 * v + b
            assert v - 2 * u == a and u - 2 * z in synthetic
            assert s * w == C * t + c + 2 * r * C * (f - e)
            k, h = (q - z) % 64, (p - u) % 64
            assert ((z + k) % 64, (u + h) % 64) == (q % 64, p % 64)
            assert (v + 2 * h) - 2 * (u + h) == a
            assert (w + 4 * h) - 2 * (v + 2 * h) == b
    assert centers
    print(f"{centers} actual centers, {len(D)} digit pairs per center")


if __name__ == "__main__":
    graphs()
    digits()
