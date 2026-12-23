# A local test using neighboring totients

All logarithms are base two. For $n\ge4$ put
$$
 \ell=\lceil\log n\rceil,\qquad s=\lceil\log\ell\rceil,\qquad
 m=\ell+s,\qquad D=2\ell+3s+2.
$$
Let $a_h=\varphi(h)/2$ for $h\ge3$. Form the $m$ integers
$$
 W_i=\sum_{j=1}^D 2^{D-j}a_{n+i+j}\qquad (0\le i<m).
$$
All that follows uses at most $D+m=(3+o(1))\log n$ neighboring
totients starting at $n+1$. We test ordinary subset sums of the
$W_i$ modulo $2^D$. A collision is a nonzero ternary relation,
with no condition on the current pairing.

**Theorem.** The following are equivalent.

1. $S=\sum_{h\ge1}2^{-h}\varphi(h)$ is irrational.
2. At unbounded $n$ all $2^m$ subsets give distinct residues.
3. At unbounded $n$ all the subsets are separated modulo $2^D$
   by at least $2^{D-m}/64$.
4. At unbounded $n$, the local integer $P$ below satisfies
   $r\ge2^D/32$, where
   $$
    M=2^{D+m},\quad P=\sum_{j=1}^{D+m}2^{D+m-j}a_{n+j},
    \qquad r=\min_{1\le u<2^m}|uP|_M .
   $$
   Here $|x|_M$ is distance to the nearest multiple of $M$.

The scale in statement 3 is within a factor 64 of the largest
possible minimum separation by averaging consecutive gaps around
the circle. Thus a near-optimal separation and merely having no
collisions are equivalent at the level of unbounded starts.
No assertion is made about how frequently such starts occur.

## 1. Rationality forces collisions

Suppose $S=p/(2^v q)$ in lowest terms with $q$ odd. Write
$t_h=\sum_{j\ge1}2^{-j}a_{h+j}$. As in
[the binary sum proof](../binary-sums.md),
$C_h=qt_h$ is integral at $h\ge\max(4,v+2)$. We have
$$
 qW_i=2^D C_{n+i}-C_{n+D+i},\qquad
 0\le C_{n+D+i}\le q(n+D+m+2)/2.
$$
For a uniformly random subset, the integer sum of the selected
$C_{n+D+i}$ has variance $O(q^2 n^2 m)$ at large $n$ by independence.
At least half the subsets therefore have such sums in an interval
of length $O(qn\sqrt m)$ by Chebyshev's inequality. Yet
$2^m\ge n\ell$, so $2^{m-1}/(qn\sqrt m)\to\infty$. Two of the
subsets have equal integer sums, giving equal residues for the
$W_i$ since $q$ is odd. Thus statement 2 implies statement 1.

## 2. A two-dimensional certificate

Modulo $M$, shifting $P$ by $i$ places gives
$$
 2^iP\equiv2^m W_i+R_i,\qquad
 0\le R_i\le 2^m(n+D+m)/2 .
$$
Indeed the earlier terms disappear and the remaining tail has
at most $m$ binary positions. For the difference $y_i$ of any
two distinct subsets, $U=\sum_i 2^i y_i$ satisfies
$1\le |U|<2^m$, by ordinary binary uniqueness. Thus
$$
 \left|\sum_i y_i W_i\right|_{2^D}
   \ge \frac{r}{2^m}-\frac{m(n+D+m)}2 .
 \tag{1}
$$
Here $mn=o(2^{D-m})$. This proves $4\Rightarrow3\Rightarrow2$.

The lattice of pairs $(u,w)$ with $w\equiv uP\bmod M$ has
basis $(0,M),(1,P\bmod M)$. The Euclidean algorithm on the
second coordinates, using signs to keep first coordinates
nonnegative, gives successive bases $(u,\pm a),(v,\mp b)$
with $a\ge b\ge0$. If $b>0$, the next first coordinate is
$u+\lfloor a/b\rfloor v$. Stop at $b=0$ or just before this
new first coordinate exceeds $2^m-1$. The minimum is then $b$.
In the second case the current vector and the next vector form
a basis, the latter with first coordinate above the bound. A
combination with first coordinate between 1 and the bound must
use the current vector and either skip the next or use opposite
signs. Thus the absolute second coordinate is at least $b$.
This certifies (1) without enumerating any subsets.

## 3. Irrationality forces good starts

Since $t_n\equiv2^{n-1}S\bmod1$ and
$t_n=P/M+t_{n+D+m}/M$, if statement 4 fails, at every sufficiently
large $n$ some $1\le u_n<2^m$ and integer $h_n$ satisfy
$$
 |u_n 2^{n-1}S-h_n|
 <2^{-m}/32+(n+D+m+2)2^{-D-1}\le2^{-m}/16.
$$
Here $n2^{m-D}=o(1)$. The integer
$2u_{n+1}h_n-u_n h_{n+1}$ has magnitude at most $9/16$,
because $m(n)\le m(n+1)\le m(n)+2$. Thus it vanishes. The
fractions $h_n/(2^{n-1}u_n)$ agree from some point on and
converge to $S$. This proves $1\Rightarrow4$.

## 4. Exact tests

Run from the repository root with standard Python.

~~~sh
python3 -B experiments/local.py --self-test
python3 -B experiments/local.py 1000000000000
~~~

The [script](local.py) sieves just the required interval using
primes up to its square root. The [output](local.txt) gives a
minimizer $u$, the exact minimum $r$, and the rounded-up
nonnegative lower bound in (1). A zero lower bound would be
inconclusive. The self-test compares the Euclidean minimum with
exhaustive search on small moduli, checks totients by counting
coprimes, and compares (1) with direct subset enumeration for
small starts.

All 11 sampled starts $10^2,\ldots,10^{12}$ gave positive lower
bounds. At $10^{12}$, just 146 consecutive totients certify that
the $2^{46}$ subsets are pairwise separated by at least
$6{,}511{,}703{,}337{,}514{,}044$ modulo $2^{100}$. These finite
tests leave the unboundedness requirement open. In particular
the sampled powers of ten have growing gaps, while the proof in
Section 3 uses consecutive starts.
