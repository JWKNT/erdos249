"""Small three-form specialization of the local cluster construction."""
from array import array
from collections import Counter
import sys


def level(phi, center):
    # v_2(P_{center-1}) + 1, or 65 if the first 64 bits vanish.
    prefix = sum((phi[center-h]//2) << (h-1) for h in range(1,65))
    return min(65, (prefix & -prefix).bit_length())


def isolated(phi, center, gap, m):
    # The designated term's valuation is m-1. Require all others >=m.
    return all(phi[center-h] % (1 << (m-h+2)) == 0
               for h in range(1,m+1) if h != gap)


def odd_depth(phi, e, f, extra):
    for depth in range((f+2)//3, (e-extra-3)//2+1):
        u, v = e-depth, f-depth
        if u % 4 == 3 and phi[u] == u-1 and phi[v] % 4 == 0:
            assert depth+extra+3 <= u < v <= 2*depth+2
            return depth
    return 0


def check(j, phi):
    x = 1 << j
    length = 2*((j+13)//2)
    M = (1 << length)-1
    c = Counter()
    example = (0,)*5
    for t in range(x//8, 2*x//8-1, 2):
        if phi[t+1] != t or phi[2*t+1] != 2*t:
            continue
        c['primes'] += 1
        a,b,d = 8*t+2, 8*t+4, 8*t+8
        assert x <= a < b < d < 2*x and phi[b] == phi[d] == 4*t
        m = 1 + ((phi[a]//2) & -(phi[a]//2)).bit_length()
        n = 3 + ((phi[b]//2) & -(phi[b]//2)).bit_length()
        if m >= n or not isolated(phi,b,2,m) or not isolated(phi,d,4,n):
            continue
        assert level(phi,b) == m and level(phi,d) == n
        c['isolated'] += 1
        e,f = b-1,d-1
        depth = odd_depth(phi,e,f,length+32)
        if not depth:
            continue
        c['legal'] += 1
        # Equation (7), tested in integers.
        terms = j-m+5
        assert 1 <= terms <= length
        diff = [phi[f+i]-phi[e+i] for i in range(1,length+33)]
        assert diff[0] == 0
        v = sum((diff[i]//2) << (terms-i-1) for i in range(terms))
        modulus = 1 << (m+terms)
        fails = 16*abs(v % modulus - modulus//2) >= modulus
        c['outside'] += fails
        # Equation (6), anchored directly at e for this finite experiment.
        block = sum(diff[i] << (length-i-1) for i in range(length))
        for offset in range(33):
            if offset:
                block = 2*block - (diff[offset-1] << length) + diff[offset+length-1]
            if all(8*min(h*block % M, -h*block % M) >= M for h in (1,3)):
                c['by32'] += 1
                c['immediate'] += offset == 0
                c['max_delay'] = max(c['max_delay'], offset)
                if fails and offset == 0 and not example[0]:
                    example = (t,depth,m,n, v % modulus)
                break
    return (*[c[f] for f in fields], *example)


if __name__ == '__main__':
    phi = array('I')
    assert phi.itemsize == 4
    phi.fromfile(sys.stdin.buffer, (1 << 26) + 2*720 + 65)
    fields = 'primes isolated legal outside immediate by32 max_delay'.split()
    print('j',*fields,'t','K','m','m_next','remainder',sep='\t')
    for j in range(10,26):
        print(j,*check(j,phi),sep='\t')
