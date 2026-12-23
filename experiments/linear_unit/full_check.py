"""Fixed arithmetic checks for full.md. No search for the large auxiliary products."""
from fractions import Fraction
from math import gcd

from check import A, B, E, L, base, factors, phi, rows, verify_rows

N = 232415983800
K = 27545598477
J = 15 * 60584160
base2 = 1122959280 + 9*60584160
A2 = (304, 292, 285, 273)
B2 = (0, 12, 0, 12)
C1 = (1, 1, 36, 6)
C2 = (1, 1, 30, 6)
rows2 = [
    (0, 2, 0, 15, 16, 246263, 13286, 1, 30, 8),
    (1, 3, 0, 273, 292, 14087, 760, 1, 2*3*7*13*73, 144),
    (0, 1, 1, 73, 76, 50602, 2730, 2, 19*73, 72),
    (2, 3, 1, 91, 95, 43299, 2336, 1, 5*7*13*19, 72),
]
rows2 = [(i,j,h,m,n,a+9*b,15*b,r,d,v) for i,j,h,m,n,a,b,r,d,v in rows2]
P = list(factors(N))
assert N == 8*27*25*7*11*13*19*31*73
assert P == [2,3,5,7,11,13,19,31,73]


def verify(base, step, A, B, C, rows, table):
    verify_rows(rows, base, step, A, B)
    W = []
    forms = []
    for a,b,c,e in zip(A,B,C,E):
        assert (base+b) % a == N % c == step % (a*c) == 0
        constant = K+1+(base+b)//a
        assert constant % c == 0
        slope = step//(a*c)
        assert set(factors(slope)) <= set(P)
        forms.append((constant//c, slope))
        W.append(Fraction(e*phi(c)*slope,2))
    for p, indices in zip(P, table):
        assert ''.join(str(i+1) for i,(_,a) in enumerate(forms) if a%p) == indices
        assert all(b%p or a%p for b,a in forms)
        assert all((N//c)%p == 0 for c in C)
        bad = {u for u in range(p) if any((b+a*u)%p == 0 for b,a in forms)}
        if p == 3:
            assert bad == {0}
        for _,_,_,_,_,x,y,_,avoid,_ in rows:
            if avoid%p == 0:
                bad.update(u for u in range(p) if (x+y*u)%p == 0)
        assert 2*len(bad) < p
    return W


w1 = verify(base, L, A, B, C1, rows, ['', '34', '', '3','4','1','1234','2','1234'])
w2 = verify(base2, J, A2, B2, C2, rows2, ['', '34','3','4','1234','4','13','1234','2'])
assert sum(w1) == -15065 == -5*23*131
assert w2 == [1494675, -1556100, -425152, 554800]
assert 425152 == 2**6 * 7 * 13 * 73 and gcd(425152, 3*15065) == 1
for p,role in [(7,3),(13,3),(73,1)]:
    assert [i for i,t in enumerate(w2) if t%p] == [role]
span = 118*(Fraction(999,292000)+Fraction(4,15*285)-Fraction(1,304000)-Fraction(1,819000))
assert span > Fraction(513,1000)
print("Local tables, steps, coprimality inputs and one-copy span verified.")
print("Span lower factor", span)
