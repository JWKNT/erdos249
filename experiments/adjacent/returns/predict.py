"""Finite disjoint-block checks. No divisor cutoff and no asymptotic constants."""
from array import array

def sieve(bound):
    tot = array('I',range(bound+1))
    for p in range(2,bound+1):
        if tot[p]==p:
            for j in range(p,bound+1,p):
                tot[j] -= tot[j]//p
    return tot


def test(x,phi):
    lo,hi = 24*x//10,27*x//10
    mask = 2**64-1
    out = [[0]*5 for _ in range(13)]
    for parity in (0,1):
        # Never query a start of the other parity. Warm up with 32 blocks.
        seen = {}
        label = 0
        for n in range(lo+parity-64,hi+1,2):
            a = phi[n]//2
            w = 2*a+phi[n+1]//2
            if n>=lo:
                first = seen.setdefault(w, [])
                first.append((label,a,n))
            label = (4*label+w)&mask
        for starts in seen.values():
            if len(starts)<2:
                continue
            for d in range(1,13):
                known,waiting = {},{}
                bits = 2**d-1
                row = out[d]
                for p,a,n in starts:
                    key = p&bits
                    if key in known:
                        row[0] += 1
                        if (a-known[key])&bits:
                            row[1] += 1
                    else:
                        known[key] = a
                    if key in waiting:
                        q,b,v = waiting.pop(key)
                        if (a-b)&bits:
                            row[2] += 1
                            # Distinct labels mod 2^64 guarantee visible outer levels.
                            if p!=q:
                                row[3] += 1
                                m = ((p-q)&(q-p)).bit_length()
                                u = ((a-b)&(b-a)).bit_length()
                                assert u<=d<m<=64 and m+2<=x
                                assert 2*(phi[n]-phi[v])+phi[n+1]-phi[v+1]==0
                                for k in range(x,103*x//100+1):
                                    if (phi[n-1-k]-phi[v-1-k])%4==2:
                                        assert k+5<=v-1-k<n-1-k<=2*k+2
                                        row[4] += 1
                                        break
                    else:
                        waiting[key] = p,a,n
    for d,row in enumerate(out[1:],1):
        print(x,d,*row,sep='\t')


if __name__=='__main__':
    print('X','d','predictions','wrong','disjoint_drops','visible_disjoint','odd_visible_disjoint',sep='\t')
    phi=sieve(2700001)
    for j in range(3,7):
        test(10**j,phi)
