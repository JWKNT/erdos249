"""Run python3 -B check_ternary.py > ternary.tsv. Uses only the standard library.

Third differences at n=X, lambda=2, a=3..7. The summatory check reconstructs
the sampled prefix residues for a<=5 without using any sieved totients.
"""

from array import array
from functools import cache
from math import comb, factorial


def summatory_residues(indices, d):
    """Formulas (5) and (6) modulo 3**d, starting from integer power sums."""
    @cache
    def powers(n):
        # Sum j**k over 1<=j<=n by telescoping (j+1)**(k+1)-j**(k+1).
        s = []
        for k in range(d + 1):
            v = (n + 1)**(k + 1) - 1
            v -= sum(comb(k + 1, i) * s[i] for i in range(k))
            s.append(v // (k + 1))
        return s

    @cache
    def moments(n):
        s = powers(n)[1:]
        lo = 2
        while lo <= n:
            q = n // lo
            hi = n // q
            left, right, small = powers(lo - 1), powers(hi), moments(q)
            for k in range(d):
                s[k] -= (right[k] - left[k]) * small[k]
            lo = hi + 1
        return s

    modulus = 3**d
    for n in indices:
        w = [-x for x in moments(n)]
        step = 2
        while step <= n:
            for k, value in enumerate(moments(n // step)):
                w[k] += 2 * step**k * value
            step *= 2
        coeff, total = [1], 0
        for i in range(d):
            # coeff represents the rising factorial j(j+1)...(j+i-1).
            value, rem = divmod(sum(c * x for c, x in zip(coeff, w)), factorial(i))
            assert rem == 0
            total += 3**i * value
            coeff = [x + i * y for x, y in zip([0] + coeff, coeff + [0])]
        yield pow(2, n, modulus) * total % modulus


def check(a):
    # floor(cuberoot(a))! = 1 for 3 <= a <= 7.
    x, g, modulus = 3**(2*a), 2 * 3**a, 3**(3*a)
    h = x // (6 * g)
    indices = range(x, x + 3*h*g + 1, g)
    end = indices[-1]+1
    phi = array("I", range(end + 1))
    for p in range(2, end + 1):
        if phi[p] == p:
            for j in range(p, end + 1, p):
                phi[j] -= phi[j] // p
    f, v, j = [], 0, 0
    for n in indices:
        while j < n:
            j += 1
            v = (2*v + phi[j]) % modulus
        f.append(v)
    checked = len(indices) if a <= 5 else 0
    if checked:
        assert list(summatory_residues(indices, 3*a)) == f
    hits = 0
    for b in range(1, h + 1):
        residue = (f[3*b] - 3*f[2*b] + 3*f[b] - f[0]) % modulus
        hits += 32 * min(residue, modulus - residue) >= modulus
    # Two fixed positions u,u+1. Use the first allowed K with u prime 3 mod 4.
    k = next(t for t in range((34*x+99)//100, 36*x//100 + 1)
             if (x-t) % 4 == 3 and phi[x-t] == x-t-1)
    u = x-k
    assert phi[u] % 4 == 2 and phi[u+1] % 4 == 0
    length = x // (12*g)
    assert k+3*length*g+3 <= u and u+1 <= 2*k+2
    # Compute 2*(W(u+1)-W(u)) directly for each depth.
    w, y, j = [], 0, 0
    for step in range(3*length+1):
        while j < k + step*g:
            j += 1
            y = (2*y + phi[u+j+1] - phi[u+j]) % modulus
        w.append(y)
    diff = [(f[i]+phi[x+i*g+1]) % modulus for i in range(len(w))]
    pair_hits = 0
    for b in range(1, length+1):
        def third(values):
            return (values[3*b]-3*values[2*b]+3*values[b]-values[0]) % modulus
        residue = third(w)
        assert residue == third(diff)
        pair_hits += 32 * min(residue, modulus-residue) >= modulus
    print(a, x, g, modulus, h, hits, f"{hits/h:.8f}", int(16*hits >= h),
          checked, k, u, length, pair_hits, sep="\t")


if __name__ == "__main__":
    print("a", "X", "g", "M", "H", "hits", "fraction", "meets_H_over_16",
          "summatory_checks", "K", "u", "pair_steps", "pair_hits", sep="\t")
    for a in range(3, 8):
        check(a)
