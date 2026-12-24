"""Independent finite check of the variable-gap instance."""
from math import prod
from quadratic import certify


def half_totient(n, fs):
    assert prod(fs) == n
    for p in set(fs):
        certify(p)
        n = n//p*(p-1)
    return n//2


def run():
    C, k = 32, 2745702
    g = C+4
    p, q = 16*k+C+3, 39*k+13*(C//4)+9
    r, s = 13*p-4, 12*k+C+3
    n, v = 4*p*q, 4*p*q-g
    P, Q = v//C, n+1
    for x in (p, q, r, s, P):
        certify(x)
    # Lucas test using the known factorization of Q-1.
    assert Q-1 == 4*p*q
    assert any(pow(a, Q-1, Q) == 1 and all(
               pow(a, (Q-1)//l, Q) != 1 for l in (2, p, q))
               for a in range(2, 100))
    assert n == 18817078012584388 and v == C*P and v+1 == r*s
    assert p != q and r != s
    A, B, J, D = 2*(p-1)*(q-1), Q-1, (C//2)*(P-1), (r-1)*(s-1)
    assert 2*A-D == 2*J-B == -68 and (A-J) % 16 == 8
    fs = [[3,206993,30302277553], [2,29,2658757,122024081],
          [5,1733,2171618928169], [2]*6+[3,13,7538893434529],
          [7,53,50719886826373]]
    gs = [[3,61,857,42491,2823731], [2,5,5,461,658969,1238843],
          [31,163,1035403,3596611], [2,2,3,7,619,47939,7549067],
          [18817078012584347]]
    before = sum((1 << j)*(half_totient(n-1-j, fs[j]) -
                           half_totient(v-1-j, gs[j])) for j in range(5))
    assert before % 32 == 16
    K = 7526831205033572
    u, w = v-1-K, n-1-K
    certify(u)
    assert K+5 <= u < w <= 2*K+2 and u % 4 == 3 and w % 5 == 0
    print("Verified n =", n, "K =", K, "gap 36, levels 5,3,7 and residual -68")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    run()
