"""Choose close triples with one hidden trit per site, then reveal and score."""
from collections import defaultdict
from math import gcd
from check_unit_loops import a, label, phi


def cost(g):
    """v_3(2^g - 1)."""
    if g % 2:
        return 0
    r = 1
    while g % 3 == 0:
        r += 1
        g //= 3
    return r


def coeff(n, h, mod):
    """(2^n-1)/(2^h-1), computed modulo mod."""
    assert n % h == 0
    b, d = pow(2, h, mod), n//h
    s, w = 0, 1
    while d:
        if d & 1:
            s = (b*s+w) % mod
        b, w = b*b % mod, (b+1)*w % mod
        d //= 2
    return s


def equations(group, mod):
    if len(group) < 3:
        return
    i = group[0]
    b = min(group[1:], key=lambda t: cost(t-i))
    for c in group[1:]:
        if c == b:
            continue
        j, l = sorted((b, c))
        h = gcd(j-i, l-i)
        x, y = coeff(j-i, h, mod), coeff(l-i, h, mod)
        assert (y if c == j else x) % 3 != 0
        yield (i, j, l), ((x-y) % mod, y, -x % mod)


def choose(lo, hi, k, sites, masked):
    """Input contains the site positions and only the exposed parts of a."""
    bins, tail, past = defaultdict(list), 0, 0
    for t in range(lo+1, lo+129):
        tail += masked[t] << (128-(t-lo))
    for t in range(lo-k+1, lo):
        past = 2*past + masked[t]
    for i in range(lo, hi+1):
        past = (2*past+masked[i]) % (1 << k)
        if i-k+1 in sites:
            bins[past, tail >> (128+k-1)].append(i)
        tail = 2*tail - (masked[i+1] << 128) + masked[i+129]
    rows = [row for g in bins.values() for row in equations(g, 9)]
    assert len(rows) == sum(max(0, len(g)-2) for g in bins.values())
    return bins, rows


def trial(j, k, kind, all_a, pool):
    X = 1 << j
    lo, hi = (12*X+4)//5, 27*X//10
    sites = set()
    last = lo-k-3
    masked = all_a.copy()
    for t in pool:
        if t > hi-k+1:
            break
        if t-last >= k+2:
            sites.add(t)
            last = t
            masked[t] -= 2*((masked[t]//2) % 3)
    bins, rows = choose(lo, hi, k, sites, masked)
    # Even simultaneous changes in every trit move each masked tail by <1.
    assert 4*(1 << (k+2)) < 8*((1 << (k+2))-1)
    sample = {t+k-1 for t in sites}
    assert len(sample) == sum(map(len, bins.values()))
    prefix, z = {}, 0
    for i in range(lo, hi+1):
        z = (2*z+all_a[i]) % 9
        if i in sample:
            prefix[i] = z
    needed = {i for triple, _ in rows for i in triple}
    values = {i:sum(all_a[i+h] << (128-h) for h in range(1,129))
              for i in needed}
    raw = reduced = lift = 0
    best = None
    for triple, row in rows:
        i, b, c = triple
        residue = sum(x*prefix[t] for t, x in zip(triple,row)) % 9
        direct = ((pow(2,c-i,9)-1)*(prefix[b]-prefix[i])
                  -(pow(2,b-i,9)-1)*(prefix[c]-prefix[i])) % 9
        assert direct == residue*(pow(2,gcd(c-i,b-i),9)-1) % 9
        assert label(i,k) == label(b,k) == label(c,k)
        diameter = max(values[t] for t in triple)-min(values[t] for t in triple)
        assert diameter+c+130 < ((1 << (k-1))+1) << 128
        raw += int(direct % 3 != 0)
        lift += int(residue != 0)
        if not residue % 3:
            continue
        reduced += 1
        found = False
        for t in (b,c):
            m = k+1
            while m <= c-i+k and label(i,m) == label(t,m):
                m += 1
            if m > c-i+k:
                continue
            found = True
            assert (label(i,m)-label(t,m)) % (1 << m) == 1 << (m-1)
            bound = abs(values[i]-values[t])+t+130
            score = 1+((bound*10**9-1) >> (128+m))
            record = score, i, t, m, b, c, residue
            best = record if best is None else min(best,record)
        assert found
    if best:
        _, e, f, m, _, _, _ = best
        K = next(K for K in range(X,21*X//20+1)
                 if (e-K)%4 == 3 and phi(e-K) == e-K-1 and not a(f-K)%2)
        assert K+3 <= e-K < f-K <= 2*K+2 and m <= K
    else:
        assert not reduced
        best, K = (0,)*7, 0
    print(j,k,kind,len(sites),len(bins),len(rows),raw,reduced,lift,
          *best,K,sep='\t',flush=True)


if __name__ == '__main__':
    for n in range(1,60):
        for h in range(1,n+1):
            if n % h == 0:
                assert coeff(n,h,9) == ((1 << n)-1)//((1 << h)-1) % 9
    print('j\tk\tpool\tsites\tbins\trank\traw3\tmod3\tmod9\tbest_1e9\te\tf\tm\tmiddle\tlast\tresidue9\tK')
    for j in range(14,22):
        X = 1 << j
        lo, hi = (12*X+4)//5, 27*X//10
        data = {i:a(i) for i in range(lo-6,hi+130)}
        for kind in ('prime','hit'):
            pool = [t for t in range(lo,hi+1)
                    if (phi(t) == t-1 if kind == 'prime' else data[t] % 3)]
            for k in (3,6):
                trial(j,k,kind,data,pool)
        phi.cache_clear()
