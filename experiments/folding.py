"""Certify the same-moment 4, 2, 1 steps with integer arithmetic."""
import json
from pathlib import Path

from rounding import best_score
from minwidth import C, P, PREC, finite_data, rectangle, totients


def moment(y):
    # Collect by bytes, with signed carries to avoid superlinear additions.
    acc = carry = 0
    low = bytearray()
    for i, x in enumerate(y):
        acc += x << (i % 8)
        if i % 8 == 7 or i == len(y)-1:
            carry, digit = divmod(acc+carry, 256)
            low.append(digit)
            acc = 0
    return (carry << (8*len(low)))+int.from_bytes(low, 'little')


def verify_row(row):
    k, m = row['k'], row['m']
    a = [v//2 for v in totients(2*k+m+2)[k+3:]]
    y = [int(c)-1 for c in row['y']]
    assert len(y) == m and k//2 < m <= k
    u = moment(y)
    n = (1 << (m-2))-1
    assert 3*n < abs(u) <= 4*n
    pairings = []
    for s in range(3):
        cap = 1 << s
        z = y[:m-s]
        for i, v in row.get(str(cap), []):
            z[i] = v
        assert all(type(x) is int for x in z)
        assert max(map(abs, z)) == cap and moment(z) == u
        f = sum(x*b for x, b in zip(z, a))
        assert f % 2
        pairings.append(f)
        # W_i is the depth-k weighted sum beginning after column i.
        w = total = 0
        for b in a[1:k+1]:
            w = 2*w+b
        for i, x in enumerate(z):
            if x:
                total += x*w
            if i+1 < len(z):
                w = 2*w-(a[i+1] << k)+a[i+1+k]
        assert total == 0

    # One outer rectangle covers both shorter widths at once.
    q, d, weights = finite_data(a, k, m)
    t = ((C << k)-P) << PREC
    radius = 3*d*(sum(map(abs, weights))+(C+P)*m)//t
    assert radius < d
    assert 3*n >= (1 << (m-1))-1
    for x, r in rectangle(k, m, q, d, radius):
        if x > 3*n:
            continue
        for h, cap in [(m-2, 3), (m-1, 1)]:
            if x > cap*((1 << h)-1):
                continue
            signed = [w if r >= 0 else -w for w in weights[:h]]
            upper, _ = best_score(x, signed, cap)
            assert t*abs(r) > d*(upper+cap*(C+P)*h)
    print(k, m-2, m-1, m, '4 2 1', *reversed(pairings), flush=True)


if __name__ == '__main__':
    rows = [json.loads(line) for line in
            Path(__file__).with_name('fold_vectors.jsonl').read_text().splitlines()]
    assert [row['k'] for row in rows] == [256, 575, 1049, 2086, 4121, 8307, 16420, 32891, 65630]
    print('K h h+1 h+2 heights pairings')
    for row in rows:
        verify_row(row)
