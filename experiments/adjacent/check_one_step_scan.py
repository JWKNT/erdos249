"""Check the one-step comparisons independently, by trial division."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

from check_lift_scan import phi, prefix, v2


def check(row):
    j, J, m, n, v, y, z, K, K1 = row
    X = 1 << j
    centers = (n, v, y, z)
    assert 18 <= j <= 24 and 3 <= J <= 8 and 1 <= m <= J
    assert len(set(centers)) == 4 and n < v and y < z and n < y
    assert 24*X <= 10*min(centers) < 10*max(centers) <= 27*X
    for w in centers:
        assert phi(w-1) == w-2 and prefix(w-2, m) == 0
    for k, odds in ((K, [1, 0, 1, 0]), (K1, [1, 0, 0, 0])):
        assert X <= k <= X+10000 and 100*k <= 103*X
        for w, odd in zip(centers, odds):
            i = w-1-k
            assert k+5 <= i <= 2*k+2
            assert phi(i)//2 % 2 == odd
            if odd:
                assert i % 4 == 3 and phi(i) == i-1

    def tail(a, b):
        assert phi(a) == phi(b) and v2(a-b) == m
        assert v2(prefix(a-1, m)-prefix(b-1, m)) == m-1
        # H_1 truncated to 48 terms, scaled by 2**49.
        return sum((phi(a+1+i)-phi(b+1+i)) << (48-i) for i in range(1, 49))

    left, right = tail(n, v), tail(y, z)
    assert left >> 45 == right >> 45
    assert prefix(n-1, m) == prefix(y-1, m)
    assert prefix(v-1, m) == prefix(z-1, m)

    def delta(f):
        return f(n)-f(v)-f(y)+f(z)

    assert (n-v-y+z) % (1 << (J+1)) == 0
    assert delta(lambda w: prefix(w-2, J-1)) % (1 << (J-1)) == 0
    assert delta(lambda w: prefix(w-1, J)) % (1 << J) == 0
    change = delta(lambda w: phi(w+1))
    residue = delta(lambda w: prefix(w+1, J+2)) % (1 << (J+2))
    assert (change-2*residue) % (1 << (J+3)) == 0
    low = change % (1 << (m+3)) == 0
    error = max(n, v)+51 + max(y, z)+51
    upper = Fraction(abs(left-right)+error, 1 << 49)
    lower = Fraction(abs(left-right)-error, 1 << 49)
    assert upper < Fraction(1, 16) + Fraction(1, 1 << 22)
    if residue:
        assert v2(change) == v2(residue)+1
    return change, bool(residue), low, lower, upper


def main(path):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()[1:]]
    assert rows and len(set(rows)) == len(rows)
    counts = {J: Counter() for J in range(3, 9)}
    hits = []
    for row in rows:
        j, J, m = row[:3]
        change, split, low, lower, upper = check(row)
        count = counts[J]
        count['rows'] += 1
        count['split'] += split
        count['low'] += low
        count['later'] += low and split
        count['separated'] += lower > 0
        count['m>=2'] += m >= 2
        count['m>=2 split'] += m >= 2 and split
        if split:
            hits.append((upper/(1 << v2(change)), row, change, lower, upper))
    for J, count in counts.items():
        print(J, dict(count))
    print('distinct ordered quadruples', len({r[3:7] for r in rows}))
    for title, group in [('all', hits), ('low match', [e for e in hits if v2(e[2]) >= e[1][2]+3])]:
        score, row, change, lower, upper = min(group)
        print('best', title, row)
        print('change', change, 'valuation', v2(change), 'absolute error interval', lower, upper)
        print('normalized upper', score, float(score), 'denominator bound', 1/(2*score))


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('one_step_scan.tsv'))
