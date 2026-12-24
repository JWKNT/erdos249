"""Count separately vanishing gap and earlier prefix terms in lift_scan.tsv."""
from pathlib import Path
from check_lift_scan import prefix, phi


def check(row):
    j, D, p, m, n, v, y, z, K = row
    centers = n, v, y, z
    d = D+1+m
    assert d+8 <= 64

    def delta(f):
        return f(n)-f(v)-f(y)+f(z)

    gap = n-v-y+z
    old = delta(lambda w: prefix(w-2, 64))
    early = delta(lambda w: prefix(w-1, 64))
    late = delta(lambda w: prefix(w+D, 64))
    block = sum(delta(lambda w: phi(w+i)//2) << (D-i) for i in range(1, D+1))
    assert all(phi(w-1) == w-2 for w in centers) and delta(phi) == 0
    assert (early-2*old-gap//2) % (1 << 64) == 0
    assert (late-(early << (D+1))-block) % (1 << 64) == 0
    assert block % (1 << d) == late % (1 << d) == 0
    full = (1 << d) > max(centers)+D+2
    for k in range(1, 8):
        J = m+k
        if gap % (1 << (J+1)) or old % (1 << (J-1)):
            break
        assert (late-block) % (1 << (d+k)) == 0
        separate = all(prefix(w-2, J-1) == 0 for w in centers)
        split = block % (1 << (d+k)) != 0
        immediate = block % (1 << (d+1)) != 0
        yield k, (1, immediate, split, separate, separate and split, full, full and split)


def main():
    rows = Path(__file__).with_name('lift_scan.tsv').read_text().splitlines()[1:]
    print('k qualified immediate split separate separate_split full full_split')
    counts = [[0]*7 for _ in range(8)]
    for line in rows:
        for k, summary in check(tuple(map(int, line.split()))):
            counts[k] = [a+b for a, b in zip(counts[k], summary)]
    for k in range(1, 8):
        print(k, *counts[k])


if __name__ == '__main__':
    main()
