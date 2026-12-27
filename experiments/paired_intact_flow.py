"""Pure integer check of paired-intact-height §§3–4. Run python3 -B experiments/paired_intact_flow.py."""
from collections import Counter

STEPS = (3, 5, 7)
PATHS = ((0, 3, 6, 1), (0, -3, -6, 1), (0, 5, 8, 1),
         (0, -5, -2, 1), (0, 7, 4, 1), (0, -7, -4, 1))
J = len(STEPS)


def fold(poly, n):
    result = [0]*n
    for x, v in poly.items():
        result[x % n] += v
    return result


def solve(rhs, step):
    # (y^step - 1) H = rhs on a cycle.
    n = len(rhs)
    h = [0]*n
    for i in range(1, n):
        h[i*step % n] = h[(i-1)*step % n]-rhs[i*step % n]
    assert [h[(i-step) % n]-h[i] for i in range(n)] == rhs
    return h


def marginals(p, l, a, b):
    assert sum(a[::2])-sum(a[1::2]) == sum(b[::2])-sum(b[1::2])
    # Equalize totals by adding constant vectors.
    diff = sum(b)-sum(a)
    assert diff % 2 == 0
    x = (diff//2)*pow(p, -1, l) % l
    y = (p*x-diff//2)//l
    a = [v+x for v in a]
    b = [v+y for v in b]
    assert sum(a) == sum(b)
    cell = {(k % (2*p), k % (2*l)): k for k in range(2*p*l)}
    h = Counter()
    for i, v in enumerate(a):
        h[cell[i, i % 2]] += v
    for j in range(2, 2*l):
        h[cell[j % 2, j]] += b[j]
        h[j % 2] -= b[j]
    assert fold(h, 2*p) == a and fold(h, 2*l) == b
    return h


def demand(g, amount, A):
    polynomial = Counter()
    for (p, v), w in g.items():
        polynomial[v+p] += w
        polynomial[v] -= w
    assert {v: w for v, w in polynomial.items() if w} == {
        0: -amount, 1: amount, A: amount, A+1: -amount}


def flow(count, A, start):
    g = {}
    for path in PATHS[:count]:
        assert path[0] == 0 and path[-1] == 1
        for x, y in zip(path, path[1:]):
            p = abs(y-x)
            assert p in STEPS
            for shift, sign in ((0, 1), (A, -1)):
                edge = p, min(x, y)+shift
                assert edge not in g
                g[edge] = sign if y > x else -sign
    demand(g, count, A)

    def residues(p):
        return fold({v: w for (s, v), w in g.items() if s == p}, 2*p)

    def cycles(p, l, h):
        nonlocal start
        for k, value in h.items():
            sign = 1 if value > 0 else -1
            for _ in range(abs(value)):
                t = start+(k-start) % (2*p*l)
                for edge, w in (((p, t), -sign), ((p, t+l), sign),
                                ((l, t), sign), ((l, t+p), -sign)):
                    assert edge not in g
                    g[edge] = w
                start += 2*p*l+4*max(STEPS)+1

    p, l, r = STEPS
    initial = len(g)
    cycles(r, p, dict(enumerate(solve([-v for v in residues(r)], p))))
    assert not any(residues(r))
    a = solve([-v for v in residues(p)], l)
    b = solve(residues(l), p)
    cycles(p, l, marginals(p, l, a, b))
    assert all(not any(residues(s)) for s in STEPS)
    assert all(abs(w) == 1 for w in g.values())
    demand(g, count, A)
    return g, start, (len(g)-initial)//4, sum(a)-sum(b)


def check(A, q):
    alpha, u = divmod(q, 2*J)
    assert u in (2, 4)
    e, fresh, ne, de = flow(2*J, A, A+20)
    f, _, nf, df = flow(u, A, fresh)
    assert all(e[k] == f[k] for k in e.keys() & f.keys())
    C = 1*54*(16+3)  # s=1, N=54, B=16, with no slack for q=2**29
    M = (q+2*J*C-1)//(2*J*C)
    weights = {k: alpha*e.get(k, 0)+f.get(k, 0) for k in e.keys() | f.keys()}
    assert max(map(abs, weights.values())) == alpha+1 <= C*M
    assert 2*J*C*(M-1) < q <= 2*J*C*M
    demand(weights, q, A)
    if q == 2**29:
        assert alpha+1 == C*M
    if A % 210:
        assert ne and nf and de and df
    print(A, q, u, ne, nf, de, df, alpha+1, C*M)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    print('A q u cycles-e cycles-f imbalance-e imbalance-f peak capacity')
    # 4*100*J*7 is divisible by all the residue moduli. Enlarge the
    # path interval by one to force genuine residue corrections.
    for length in (100*J*7, 100*J*7+1):
        for q in (2**20, 2**21, 2**29):
            check(4*length, q)
