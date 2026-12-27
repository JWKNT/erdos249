"""Two-level trigonometric inequality and scan bounds in paired-level-scan.md."""
import numpy as np
from fractions import Fraction as F
from math import factorial as fac

Q=10**6
W,Z,K=256,128,128
N=2*W
C=[]
for j in range(N//2+1):
    x=F(2*31415926536*j,N*10**10)
    C.append(int(Q*sum((-1)**i*x**(2*i)/fac(2*i) for i in range(11))))
c=np.array(C+C[-2:0:-1],dtype=np.int64)
i=np.arange(Z)[:,None]*N//Z
j=np.arange(W//2)[None,:]*N//W
first=4*abs(c[i//2]*c[j])
w=2*j
b=(i+np.arange(K)[None,:]*(N//K))%N
scalar=2*c[b.T]
m=0
for h in range(K):
    y=first+scalar[:,:,None]*c[(w+h*(N//K))%N]
    m=max(m,int(y.max(axis=2).sum(axis=1).max()))
g=F(m,3*Z*Q**2)
upper=g+F(10)*(F(2,W**2)+F(2,3*K**2)+F(1,2*Z**2))+F(9,Q)
assert m==443501745927540 and upper<F('1.15598')
for p,target in [(F(1,8),F('.73997')),(F('.023'),F('.71756'))]:
    z=(1-p)**8
    f=8*p*(1-p)**7
    assert 1-F('.84402')*f/(1+f-z*z)<target

delta = F('.15598')
for p, target in [(F(1, 50), F('.687951')), (F(23, 1000), F('.687968')),
                  (F(1, 8), F('.715805'))]:
    z = (1-p)**8
    f = 8*p*(1-p)**7
    mu = f/(1+f-z*z)
    q = f/(1-z)
    D = 1+z+z*z
    G = z*z/D
    u = (1-q*(1-G))/(1-2*q*q*z/D**2)
    nu = (1-u+q*u*(1-G))/2
    bound = 1-(1-3*delta)*mu-2*delta*nu
    assert bound < target
    print(f"p = {p}, mean modulus below {target} in the limit")
print("grid numerator", m)
print("upper with all errors", upper)
