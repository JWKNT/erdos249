"""Exact certificate for four-time tests on one edge or two edges."""
from fractions import Fraction as F
from math import factorial, ceil
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions.")

N, W, H, S = 1024, 512, 10**5, 10**8
pi = F("3.14159265")
def arctan(m):
    lower = sum(F((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(20))
    return lower, lower + F(1,41*m**41)
a,b = arctan(2)
c,d = arctan(3)
assert pi < 4*(a+c) < 4*(b+d) < F("3.14160")

def upper(i):
    x = 2*pi*min(i,N-i)/N
    return ceil(S*sum((-x*x)**k/factorial(2*k) for k in range(13)))

C=[upper(i) for i in range(N)]
offsets=[
    [(0,0)],
    [(0,0),(512,0)],
    [(0,512),(256,0)],
    [(0,512),(256,512)],
    [(0,512),(768,0)],
    [(0,512),(768,512)]
]
cover=set()
bounds=[]
for line in Path(__file__).with_suffix('.csv').read_text().splitlines():
    mode,lo,hi,a,b,*weights = map(int,line.split(','))
    assert 0<=mode<len(offsets) and 256<=lo<hi<=W and 0<=a<b<=N//2
    O=offsets[mode]
    assert len(weights)==len(O)*4 and min(weights)>=0 and sum(weights)==H
    cover.update((mode,w,i) for w in range(lo,hi) for i in range(a,b))
    A,B=([sum(weights[4*j+l]*C[((x-o[i])<<l)%N]
              for j,o in enumerate(O) for l in range(4))
          for x in range(N)] for i in range(2))
    for w in (lo,hi):
        vertex=max(w*A[x]+(W-w)*max(B[x-i] for i in range(a,b+1))
                   for x in range(N))
        moments=sum(h*4**(i%4) for i,h in enumerate(weights))
        error=F(5*(2*W-w)*moments,N*N*W*H)
        bounds.append(F(vertex,W*H*S)+error)
for mode,lo,hi,a,b in [
        (0,256,301,466,512),(1,256,301,184,256),(1,301,512,0,256),
        *((i,256,301,0,92) for i in range(2,6))]:
    assert all((mode,w,i) in cover for w in range(lo,hi) for i in range(a,b))
assert max(bounds)<F('.208156')
print('Rectangles',len(bounds)//2,'upper bound',float(max(bounds)))
