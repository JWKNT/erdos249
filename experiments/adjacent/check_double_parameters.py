"""Check the exponent arithmetic and small instances of the rectangular model."""
from fractions import Fraction as F
from itertools import product
from math import log2


def margins(u, eps):
    m, n, l, r = F(3,8)+u, F(1,4)-u, F(3,8), F(5,8)-3*u/2
    theta = F(7,32)
    assert m+n+l == 1
    return (n-eps, F(2,3)-5*eps-n-l, m-eps-l, r-m, n+l-eps-r,
            1-eps+r-2*n-3*l,
            2-2*theta-eps+r*(2+theta)-(7-4*theta)*n-(4-theta)*l)


def exponents():
    # All the margins are affine. Check the endpoints of 0 < u <= 1/100.
    for u in (F(0),F(1,100)):
        eps = u/100
        d = margins(u, eps)
        assert (min(d) > 0 if u else min(d) == 0)
        assert d[-2] == u/2-eps
        assert d[-1] == (4-11*F(7,32)/2)*u-eps
        assert 2*eps+u/10 <= u/2
    for sigma, saving, score in [(F(5,8),F(1,64),F(127,128)),
                                 (F(1),F(5,8),F(11,16))]:
        assert (1+F(5,8))*sigma-1 == saving
        assert 1-saving/2 == score


def check_model(U,V,B):
    G = U*V
    H = 10*B*G+1
    J = H+4*G
    T = 100*B*B*G
    samples = []
    for u,v,x,y in product(range(1,U+1),range(V),range(B),range(B)):
        t = [T+H*x, T+2*H*x-u, T+J*y+2*U*v, T+2*J*y+4*U*v+v+1]
        left,mid,right = [2*r-s for r,s in zip(t,t[1:])]
        assert left == T+u and right == T-v-1
        assert mid == T+4*H*x-J*y-2*(u+U*v)
        samples.append((left, mid, right, t, (x+y)%2))
    assert len({p[1] for p in samples}) == G*B*B
    for i,step in [(0,H),(2,J)]:
        achieved = set()
        for p in samples:
            for q in samples:
                if p[i]!=q[i]:
                    continue
                diff = abs(p[3][i]-q[3][i])
                assert 2*diff == abs(p[3][i+1]-q[3][i+1])
                if not diff:
                    continue
                m = (diff & -diff).bit_length()
                assert diff >= step << (m-1)
                if diff == step << (m-1) and p[-1]!=q[-1] and p[2-i]==q[2-i]:
                    achieved.add(m)
        assert set(range(1,int(log2(B))+1)) <= achieved


if __name__ == '__main__':
    exponents()
    for u,v,b in product((1,3),(1,2),(2,4,8)):
        check_model(u,v,b)
    print("Exponent margins and 12 finite rectangular models verified.")
