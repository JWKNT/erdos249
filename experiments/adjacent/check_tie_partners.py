"""Trial-division checks of every saved anchor, partner, level and depth."""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from check_lift_scan import phi, prefix, v2


def check(row):
    j, g, count, n, m, k, *partners = row
    assert count >= 1 and 12 <= j <= 26 and 1 <= g <= 8
    assert len(partners) == 8 and all(v == 0 for v in partners[g:])
    centers = [n] + partners[:g]
    assert len(set(centers)) == g+1 and 1 <= m <= 16
    assert (max(centers)+1)//3 <= k <= (max(centers)+1)//3+10000
    assert v2(phi(n+1)) == m+2
    scores = []
    for r, w in enumerate(centers):
        assert 2**(j-1) <= w < 2**j and 10*abs(w-n) <= n
        assert phi(w-1) == w-2 and phi(w) == phi(n)
        assert prefix(w-2, m+g-1) == 0
        pos = w-1-k
        assert k+5 <= pos <= 2*k+2
        if not r:
            assert phi(pos) == pos-1 and pos % 4 == 3
            continue
        assert phi(pos) % 4 == 0 and v2(n-w) == m
        assert v2(phi(w+1)) >= m+3+g
        assert v2(n-w+phi(n+1)//4) == m+r
        for off, level in ((-1, m), (0, m+1), (1, m+2+r)):
            assert (prefix(n+off, level)-prefix(w+off, level)) % (1 << level) == 1 << (level-1)
        raw = sum((phi(n+1+i)-phi(w+1+i)) << (48-i) for i in range(1, 49))
        scores.append(Fraction(abs(raw)+max(n, w)+51, 1 << (49+m+2+r)))
    return max(scores)


def main():
    path = Path(__file__).with_name('tie_partners.tsv')
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()[1:]]
    assert len({r[:2] for r in rows}) == len(rows)
    groups = defaultdict(list)
    for row in rows:
        groups[row[1]].append((check(row), row))
    print('Verified sets', len(rows), 'pairs', sum(r[1] for r in rows))
    for g, values in sorted(groups.items()):
        error, row = min(values)
        print('G', g, 'scales', len(values), 'anchors', sum(r[2] for _, r in values))
        print('best', row[:6+g], 'maximum error', float(error))
    j, g, count, n, m, k, *vs = max(rows, key=lambda r: (r[1], r[0]))
    print('Largest scale with maximum G')
    for w in [n]+vs[:g]:
        print(w, phi(w), phi(w+1), v2(phi(w+1)), w-1-k, phi(w-1-k)//2)


if __name__ == '__main__':
    main()
