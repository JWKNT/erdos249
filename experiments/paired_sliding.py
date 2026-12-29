"""Exact integer certificate for all four-time envelope bounds."""
from fractions import Fraction as F
from math import ceil, factorial
import numpy as np

N = 112
S = 10**8
pi0 = F(3141592653589793, 10**15)
def atan_lower(d,k):
    return sum(F((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(k+1))
assert 16*atan_lower(5,15)-4*atan_lower(239,14)>pi0
assert (16*atan_lower(5,14)-4*atan_lower(239,15))**2<10
def upper(i):
    t = pi0 * min(i,2*N-i)/N
    return ceil(S*sum((-t*t)**j/factorial(2*j) for j in range(11)))
C = np.array([upper(i) for i in range(2*N)],dtype=np.int64)
assert abs(C).max()<=S+1 and N*100*(S+1)<2**62
v = np.arange(N)[:,None]
x = np.arange(N)[None,:]
def cosine(r):
    return C[(2*r)%(2*N)]
def absolute(r):
    d = (r+N//2)%N - N//2
    return C[d%(2*N)]

for i,j in [(0,0),(0,1),(1,0),(1,1)]:
    A = 65*absolute(v-x)+25*cosine(v)
    P = 6*cosine(2*(v-i*x)+np.arange(N)[:,None,None])
    Q = 4*cosine(4*(v-j*x)+np.arange(N)[:,None,None])
    I = max(int((A+D+Q).max(axis=1).sum(axis=1).max()) for D in P)
    U = F(I,N*100*S)+F(5*(65+2*25+12*(5+4*i)+8*(17+16*j)),200*N*N)
    print(i,j,I,float(U))
    assert U<F(793,1000)
assert F(793,1000)+F(207,1000)*F(2,3)**4<F(8340,10000)
