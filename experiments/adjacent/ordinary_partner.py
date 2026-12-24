"""Compare the prime-only and ordinary zero-label partner pools at fixed K."""
from bisect import bisect_left
from check_unit_loops import a, label, phi, future, valuation


def matching(centers, pool, shift, tail, pad):
    """Assign the earliest available point to intervals sorted by right end."""
    intervals = []
    for e,m in centers:
        radius = (1 << (128+m-shift))-pad
        intervals.append((tail[e]+radius, tail[e]-radius, e, m))
    successor = list(range(len(pool)+1))

    def available(t):
        while successor[t] != t:
            successor[t] = successor[successor[t]]
            t = successor[t]
        return t

    for right,left,e,m in sorted(intervals):
        t = available(bisect_left(pool,(left,)))
        if t < len(pool) and pool[t][0] <= right:
            successor[t] = available(t+1)
            yield e,pool[t][1],m


def trial(j):
    X = 1 << j
    lo,hi = (12*X+4)//5,27*X//10
    k, r, K = 3, 4, X+3
    data = {i:a(i) for i in range(lo-k,hi+129)}
    tail = {hi:future(hi)}
    for i in range(hi,lo,-1):
        tail[i-1] = (tail[i]+(data[i] << 128)-data[i+128]) >> 1
    all_odd = 0
    centers, selected, ordinary, primes = [], [], [], []
    for i in range(lo,hi+1):
        past = sum(data[i-h] << h for h in range(r)) % (1 << r)
        odd = a(i-K) % 2
        all_odd += odd
        p = i-k
        screened = (phi(p)==p-1 and
                    all(data[i-h] % (1 << (r-h)) == 0 for h in range(k)))
        if odd and past:
            centers.append((i,1+valuation(past)))
            if screened and p % 4 == 3:
                assert past == 1 << k
                selected.append((i,r))
        elif not odd and not past:
            ordinary.append((tail[i],i))
            if screened and p % 4 == 1:
                primes.append((tail[i],i))
    ordinary.sort()
    primes.sort()
    for kind,targets,pool in [('prime_prime',selected,primes),
                              ('prime_zero',selected,ordinary),
                              ('all_zero',centers,ordinary)]:
        pad = hi+130
        counts = []
        for h in (4,7,10,13):
            pairs = list(matching(targets,pool,h,tail,pad))
            assert len({i for e,f,m in pairs for i in (e,f)}) == 2*len(pairs)
            for e,f,m in pairs:
                assert (label(e,m)-label(f,m)) % (1 << m) == 1 << (m-1)
                assert (a(e-K)-a(f-K)) % 2
                assert K+3 <= min(e,f)-K and max(e,f)-K <= 2*K+2
                assert abs(tail[e]-tail[f])+pad <= 1 << (128+m-h)
            counts.append(len(pairs))
        best = None
        for e,m in targets:
            at = bisect_left(pool,(tail[e],))
            for z,f in pool[max(0,at-1):at+1]:
                score = 1+(((abs(tail[e]-z)+pad)*10**12-1) >> (128+m))
                row = score,e,f,m
                best = row if best is None else min(row,best)
        if best:
            _,e,f,m = best
            assert (label(e,m)-label(f,m)) % (1 << m) == 1 << (m-1)
            assert a(e-K)%2 and not a(f-K)%2 and tail[e]==future(e) and tail[f]==future(f)
        print(j,K,kind,all_odd,len(targets),len(pool),*counts,*(best or [0]*4),
              sep='\t',flush=True)
    phi.cache_clear()
    future.cache_clear()


if __name__ == '__main__':
    print('j\tK\tsample\todd\ttargets\tpartners\tm4\tm7\tm10\tm13\tbest_1e12\te\tf\tm')
    for j in range(14,22):
        trial(j)
