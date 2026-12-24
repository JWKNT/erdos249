"""Independent trial division checks for the best two-position examples."""
from fractions import Fraction
from pathlib import Path
import sys

from check_lift_scan import phi, prefix, v2


def check(row):
    j, kind, total, half, small, n, v, m, t, k = row
    assert 12 <= j <= 26 and 0 <= kind <= 2 and total >= half >= small >= 0
    assert 2**(j-1) <= n < v < 2**j and 5*v <= 7*n
    assert phi(n) == phi(v)
    assert 1 <= m <= 16 and v2(v-n) == m
    assert 1 <= t <= 40
    for w, parity in ((n, 1), (v, 0)):
        assert phi(w-1) == w-2 and prefix(w-2, m) == 0
        i = w-1-k
        assert k+5 <= i <= 2*k+2 and phi(i)//2 % 2 == parity
    for offset, level in ((-1, m), (0, m+1), (1, t)):
        assert (prefix(n+offset, level)-prefix(v+offset, level)) % (1 << level) == 1 << (level-1)
    change = phi(n+1)-phi(v+1)
    nu = v2(change) if change else float('inf')
    assert (nu < m+2 and t == nu, nu > m+2 and t == m+2, nu == m+2 and t > m+2)[kind]
    raw = sum((phi(n+1+i)-phi(v+1+i)) << (48-i) for i in range(1, 49))
    upper = Fraction(abs(raw)+v+51, 1 << (49+t))
    assert (not half or upper < Fraction(1, 2)) and (not small or upper < Fraction(1, 16))
    return upper


def main(path):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()[1:]]
    assert [(r[0], r[1]) for r in rows] == [(j, k) for j in range(12, 27) for k in range(3)]
    for kind in range(3):
        group = [r for r in rows if r[1] == kind]
        scores = [(check(row), row) for row in group]
        score, row = min(scores)
        print(kind, 'counts', [sum(r[i] for r in group) for i in (2, 3, 4)])
        print('witnesses below half and 1/16', sum(s < .5 for s, _ in scores),
              sum(s < 1/16 for s, _ in scores))
        print('best', row, score, float(score))
        n, v, m, t, k = row[-5:]
        print('phi', phi(n), phi(n+1), phi(v+1), 'positions', n-1-k, v-1-k)
        print('current entries', phi(n-1-k)//2, phi(v-1-k)//2,
              'R1', (prefix(n+1, t)-prefix(v+1, t)) % (1 << t))
        print('bound on q', float(1/(2*score)))


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('single_pair.tsv'))
