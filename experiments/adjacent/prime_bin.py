"""Find two prime centers with equal exterior keys and different low residues."""
from collections import defaultdict
from check_unit_loops import a, phi, label, valuation, future


def keys(lo, hi, sites, masked, k, d):
    # The low d bits at each site are absent.
    bins = defaultdict(list)
    tail = sum(masked[lo+h] << (128-h) for h in range(1,129))
    R = 1 << (128+k-2)
    for p in sites:
        i = p+k
        while lo < i:
            lo += 1
            tail = (tail << 1)-(masked[lo] << 128)+masked[lo+128]
        C = sum(masked[i-h] << h for h in range(k+d)) % (1 << (k+d))
        bins[C,tail//R].append(p)
    return bins


def run(j, k, d, all_a, primes):
    X = 1 << j
    lo, hi = (12*X+4)//5, 27*X//10
    sites, masked = [], all_a.copy()
    for p in primes:
        if p+k <= hi and (not sites or p-sites[-1] >= k+d):
            sites.append(p)
            masked[p] -= masked[p] % (1 << d)
    bins = keys(lo,hi,sites,masked,k,d)
    pairs = mixed = clean = zero = many = screened = 0
    best = None
    for (C, _), group in bins.items():
        for q in group[1:]:
            p = group[0]
            pairs += 1
            m = k+valuation(q-p)
            if m > k+d:
                continue
            mixed += 1
            zero += int(C == 0)
            if all(masked[t+k-h] % (1 << (k+d-h)) == 0
                   for h in range(k+d) if h != k for t in (p,q)):
                assert C == 0
                screened += 1
            clean += int(C % (1 << k) == 0)
            e, f = p+k, q+k
            assert (label(e,m)-label(f,m)) % (1 << m) == 1 << (m-1)
            assert label(e,m-1) == label(f,m-1)
            bound = abs(future(e)-future(f))+f+130
            assert bound < ((1 << (k-2))+1) << 128
            score = 1+((bound*10**9-1) >> (128+m))
            record = score, e, f, m, C
            best = record if best is None else min(best,record)
        if len(group) >= 3:
            many += int(len({(p//2) % (1 << d) for p in group[1:]}) >= 2)
    if best:
        _, e, f, m, _ = best
        K = next(K for K in range(X,21*X//20+1)
                 if (e-K)%4 == 3 and phi(e-K) == e-K-1 and not a(f-K)%2)
        assert K+3 <= e-K < f-K <= 2*K+2 and m <= K
    else:
        best, K = (0,)*5, 0
    print(j,k,d,len(sites),len(bins),pairs,mixed,clean,zero,screened,many,
          *best,K,sep='\t',flush=True)


if __name__ == '__main__':
    print('j\tk\td\tsites\tbins\tcomparisons\tsplit\tlow_zero\tC_zero\tscreened\twitness_bins\tbest_1e9\te\tf\tm\tC\tK')
    for j in range(14,22):
        X = 1 << j
        lo, hi = (12*X+4)//5, 27*X//10
        data = {i:a(i) for i in range(lo-10,hi+129)}
        primes = [p for p in range(lo,hi+1) if phi(p)==p-1]
        for k, d in [(3,1),(3,3),(5,1),(5,3)]:
            run(j,k,d,data,primes)
        phi.cache_clear()
        future.cache_clear()
