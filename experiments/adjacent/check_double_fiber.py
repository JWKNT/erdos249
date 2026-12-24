"""Certify a scan from double_fiber.cpp with independent trial division."""
import csv
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from check_cross_gain import phi as trial_phi

phi = lru_cache(maxsize=150000)(trial_phi.__wrapped__)


def a(n):
    return phi(n) // 2


def split(n, k):
    z = 0
    for i in range(64):
        z += (a(n-i) - a(k-i)) << i
        if z % (2 << i):
            return i+1
    raise ValueError("Need more prefix bits")


def certify(j, n, k):
    assert phi(n-1) == phi(k-1) and phi(n+1) == phi(k+1)
    delta = a(n)-a(k)
    assert delta
    m, b = split(n-2, k-2), split(n, k)
    assert (split(n-1, k-1), split(n+1, k+1)) == (m+1, b+1)
    # 4p_left + delta = p_right. At least two valuations attain the minimum.
    levels = sorted([m+1, b-1, (delta & -delta).bit_length()-1])
    assert levels[0] == levels[1]
    # For Z=delta s_n, scores are |Z+delta| / 2^(m+2), |Z| / 2^b.
    # Initial discarded error is at most 2X. Stop early on two clear failures.
    z, X = 0, 1 << j
    for h in range(1, 129):
        z = 2*z + a(n+h) - a(k+h)
        if h < 128 and h % 4:
            continue
        x, y = abs(z + (delta << h)), abs(z)
        if x - 2*X >= 1 << (m+1+h) and y - 2*X >= 1 << (b-1+h):
            return m, b, None, None
    for w, e in [(x, m+2), (y, b)]:
        for cutoff in [j, 2]:
            assert abs(cutoff*w - (1 << (e+128))) > cutoff*2*X
    # Common denominator 2^196.
    return m, b, (x+2*X) << (66-m), (y+2*X) << (68-b)


def main():
    stats = defaultdict(Counter)
    best = {}
    seen = set()
    for row in csv.DictReader(sys.stdin, delimiter='\t'):
        j,n,k,K = map(int,row.values())
        assert (n,k) not in seen
        seen.add((n,k))
        assert 2**j <= n < k < 2**(j+1)
        c = stats[j]
        c['pairs'] += 1
        m,b,left,right = certify(j,n,k)
        if not K:
            continue
        i,l = n-2-K,k-2-K
        assert K+6 <= i < l <= 2*K+2
        assert i%4 == 3 and phi(i) == i-1 and (a(i)-a(l))%2
        c['legal'] += 1
        c['max_m'] = max(c['max_m'], m, b)
        c['higher'] += max(m,b)>j
        if left is None:
            continue
        c['half'] += 1
        if max(left,right) < 1 << 195:
            c['both'] += 1
            print('Both sides below half:',j,n,k,K,m,b,
                  left/2**196,right/2**196,file=sys.stderr)
        c['target'] += j*min(left,right) < 1 << 196
        cand = (min(left,right),n,k,K,m,b,'L' if left<=right else 'R')
        if j not in best or cand < best[j]:
            best[j]=cand
    print('j pairs legal max_m higher half both target n k K m_left m_right side upper_num'.replace(' ','\t'))
    total = Counter()
    for j in sorted(stats):
        c = stats[j]
        total.update(c)
        w = best.get(j, (0,0,0,0,0,0,'-'))
        print(j,*[c[t] for t in 'pairs legal max_m higher half both target'.split()],
              *w[1:],w[0],sep='\t')
    print('Overall', {k:v for k,v in total.items() if k!='max_m'},file=sys.stderr)
    w = min(best.values())
    print('Best',w[0]/2**196, w[1:],file=sys.stderr)


if __name__ == '__main__':
    main()
