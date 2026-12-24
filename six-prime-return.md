# One exact nonconstant return at offsets two and three

Under Dickson's prime tuple conjecture we can combine equal
incoming totients, two prime predecessors and the exact identity
$$
       2\{\varphi(n+2)-\varphi(v+2)\}
           +\varphi(n+3)-\varphi(v+3)=0
$$
with **both differences nonzero**. This is $t=1,h=2$ in the
weighted block. A single finite example below is unconditional.

## 1. Consequence for the same two positions

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$, $\Delta f_j=f_{n+j}-f_{v+j}$
and $M_j=1+v_2(\Delta P_j)$. Assume that every admissible list
of at most six distinct nonproportional affine linear forms
with integer coefficients and positive leading coefficients
takes simultaneous prime values infinitely often. Admissibility
means that for every prime there is a parameter where none of
the forms vanish modulo that prime.

Fix integers $m\ge2$, $s>2m$ and any $\epsilon>0$. There are
arbitrarily large $n<v$ with $n-1,v-1$ prime,
$\varphi(n)=\varphi(v)$ and
$$
 \begin{gathered}
 v_2(v-n)=s,\qquad P_{n-2}\equiv P_{v-2}\equiv0\bmod 2^s,\\
 (M_{-1},M_0,M_1,M_2,M_3)=(s,s+1,s+2,2m,s+4),\\
 \Delta P_3=4\Delta P_1,\qquad \Delta s_3=4\Delta s_1,\\
 v-n<\epsilon n,\qquad
          \max_{-1\le j\le3}|\Delta s_j|<\epsilon n .
 \end{gathered}                                                    \tag{1}
$$
In particular the real and binary recovery is exact across the
block, and the last increase exceeds one by $s+3-2m$ bits.
These levels give actual midpoints at depths $K+1+j$,
$-1\le j\le3$, on positions $n-1-K,v-1-K$ with signs $+1,-1$
and odd current pairing for $\gg n/\ln n$ choices of $K$.

All requested parameters are fixed before using the conjecture.
One may let $s$ grow and $\epsilon$ tend to zero by diagonal
selection. There is no bound here on the resulting $n$ in
terms of $s,\epsilon$, and no conclusion that a normalized
error tends to zero.

## 2. The four prime factors

Take a prime $q\ge5$ for which $b=5q-2$ is prime and
$v_2(q-1)=m$. We may take $q$ arbitrarily large by applying
the two-form case to $q$ and $5q-2$ in the classes
$q=1+2^m\bmod 2^{m+1}$ and $q=2\bmod3$. Both are units at two
and three. Elsewhere these forms exclude at most two classes,
with $5q-2$ a unit at five.

Put $a=5q-3$, $n=au$, $v=bu$. Require every prime of $a$
to divide $u$ and require $b\nmid u$. Then
$$
               \varphi(n)=a\varphi(u)=(b-1)\varphi(u)=\varphi(v).
$$
In addition to $n-1,v-1$, require the four numbers
$$
      \frac{n+2}{2},\quad\frac{n+3}{3q},\quad
      \frac{v+2}{2q},\quad\frac{v+3}{3}                           \tag{2}
$$
to be large primes. For a fixed divisor $d$ and a prime
$p>d$ one has $\varphi(dp)=\varphi(d)(p-1)$. Applying this
to (2) gives
$$
   \Delta\varphi_2=\frac{(2q-1)u+(q-1)^2}{q},
       \qquad \Delta\varphi_3=-2\Delta\varphi_2.                 \tag{3}
$$
For instance the slope of $\Delta\varphi_2$ is
$a/2-b(q-1)/(2q)$ and the slope of $\Delta\varphi_3$ is
$2a(q-1)/(3q)-2b/3$. This proves the return identity,
including the two factor-four equalities in (1), by the recurrences for
$P_i$ and $s_i$. The same identity works in the order $n>v$
by interchanging the names.

## 3. Making the six forms admissible

Prescribe the following independent conditions.

* Take $u=2^s\bmod2^{s+1}$ and $u=0\bmod9$.
  Both numerators at offset two have exact valuation one at
  two. The numerators at offset three each contain exactly one
  factor three. The other units at two and three follow since
  $q>3$ and the two predecessors are $-1$ at these primes.
* Take $u=1+qz\bmod q^2$ with $z$ avoiding the roots
  $5-3z=0$ and $5-2z=0$ modulo $q$. This gives exact valuation
  one at $q$ for $n+3$ and $v+2$. The other four numerators
  are $-4,-3,-1,1$ modulo $q$ in the order
  $n-1,v-1,n+2,v+3$.
* Take $u=0$ at every remaining odd prime of $a$, and at
  five if $q\ne5$. These primes are at least five, so
  none divides a numerator. Take $u=1\bmod b$. The three
  numerators on the first slope reduce to $-2,1,2$ there
  and on the second slope to $-1,2,3$.

These prescriptions make all six prime candidates integral
and units at the primes of their common modulus. In particular
$2^{s+1}9q^2$ is a multiple of each denominator in (2),
and the extra powers preserve the unit checks after division.

We can still impose arbitrarily many conditions that a
particular $cu+j$, $c=a,b$ and $j\notin\{-1,2,3\}$, vanish
at a new large prime. For that form omit primes dividing
the slopes, existing moduli or any determinant with the six
numerators. These determinants are nonzero. For the same
slope the offsets differ, while across slopes proportionality
would require one of $a,b$ to divide a member of $\{-1,2,3\}$
since $(a,b)=1$. Each new prime then gives one possible class
of $u$ and keeps the prime candidates units. The original six
forms are pairwise nonproportional by the same argument.

Use the Chinese remainder theorem on the combined conditions,
writing $u=u_0+Wt$. The six forms in $t$ are affine with
positive leading coefficients. All primes dividing $W$ have
been checked. Every remaining prime is at least seven, divides
neither slope nor a denominator and hence has at most six
forbidden classes. Dickson's conjecture now applies after any
finite selection of these additional conditions.

## 4. The drop, gain and real errors

For each slope and every offset $j=-s-1,\ldots,-2,1$
use additional primes from Section 3 to give the entry at
least $s+4$ distinct odd prime divisors. Thus $2^{s+3}$
divides the corresponding half-totients. The negative offsets
force $P_{n-2}=P_{v-2}=0\bmod2^s$. The two prime predecessors
give
$$
             \Delta P_{-1}\equiv-u/2\pmod{2^{s+1}} .
$$
The incoming equality doubles both differences exactly.
The assigned divisibility at offset one gives $M_1=s+2$.
Since $s>2m$ and $q$ is odd, (3) gives
$v_2(\Delta\varphi_2)=2m$, forcing $M_2=2m$.
At the next step the two terms $2\Delta P_2$ and
$\Delta a_3$ have valuation $2m$, and (3) gives $M_3=s+4$.

To obtain the last line of (1), fix a small $\lambda>0$ and
an integer $J\ge4$ with $2^{-J}<\lambda$. At both slopes
and all offsets $1,4,5,\ldots,J$ take enough additional primes
that the product of their $(1-1/p)$ is below $\lambda$.
This is possible by divergence of prime reciprocals, since
only finitely many primes have been excluded at any stage.
Then $|\Delta a_1|\ll\lambda n$ and
$|\Delta s_3|\ll(\lambda+2^{-J})n$ by geometric summation
for sufficiently large $u$. Exact recovery gives the same
bound at $1$, and the recurrence gives it at $0,-1$.
At $2$ we use
$$
              \Delta s_2=\tfrac12(\Delta s_3-\Delta\varphi_2),
              \qquad |\Delta\varphi_2|/n\ll 1/q+1/u .
$$
All constants in these inequalities are absolute.
Take $\lambda$ small, $q$ sufficiently large and finally
$u$ sufficiently large. The gap is $n/a$, proving (1).

There is a lower bound specific to this family. Since
$\Delta\varphi_2=4\Delta s_1-2\Delta s_2$ and (3) gives
$\Delta\varphi_2\ge u+q/2$, we have
$$
       \max(|\Delta s_1|,|\Delta s_2|)
          \ge (u+q/2)/6\gg\sqrt n .
$$
Thus the simultaneous relative result does not extend to
simultaneous absolute errors $o(\sqrt n)$ in this construction.

For each pair take $.39n\le K\le.41n$. Both positions are
legal through $K+4$ since $v/n\le23/22$. By the
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
there are $\gg n/\ln n$ such $K$ with $n-1-K$ prime $3\bmod4$
and $a_{v-1-K}$ even. For large $u$, the depth exceeds every
level, so the column labels agree with the prefixes at the
required precision.

## 5. A finite return without a conjecture

Take $q=5$, $u=6502551634656$. Then
$$
 n=143056135962432,\qquad v=149558687597088,\qquad
 K=57222454385272 .
$$
The six primalities, common totient $37030509711360$ and
prefix data can all be checked by trial division. The example
uses the identities in Section 2 directly. It need not satisfy
the auxiliary progressions used to prove infinitude.
The totient differences at offsets two and three are
$11704592942384$ and $-23409185884768$. Both prefixes two
steps earlier vanish modulo $32$. The residues of $\Delta P_j$
modulo $2048$ for $j=-1,0,1,2,3$ are
$-304,-608,-704,-744,-768$, giving levels **5, 6, 7, 4, 9**.
The current entries are $42916840788579,36892853493456$.
Here is a self-contained check.

~~~python
from functools import lru_cache
from math import isqrt

@lru_cache(None)
def phi(n):
    z = n
    for p in range(2, isqrt(n) + 1):
        if p*p > n:
            break
        if n % p == 0:
            z -= z // p
            while n % p == 0:
                n //= p
    return z - z // n if n > 1 else z

def P(w):
    return sum((phi(w-i)//2) << i for i in range(11))

n, v, K = 143056135962432, 149558687597088, 57222454385272
primes = [n-1, v-1, (n+2)//2, (n+3)//15, (v+2)//10, (v+3)//3]
assert all(phi(p) == p-1 for p in primes)
assert phi(n) == phi(v) == 37030509711360
assert [phi(n+j)-phi(v+j) for j in (2, 3)] == [11704592942384, -23409185884768]
assert P(n-2) % 32 == P(v-2) % 32 == 0
assert [(P(n+j)-P(v+j)) % 2048 for j in range(-1, 4)] == [
    d % 2048 for d in (-304, -608, -704, -744, -768)]
assert [phi(w-1-K)//2 for w in (n,v)] == [42916840788579, 36892853493456]
assert K+4+3 <= n-1-K < v-1-K <= 2*K+2
~~~
