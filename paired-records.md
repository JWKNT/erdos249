# A six-column test with fourth-root precision

Let $S=\sum_{j\ge1}2^{-j}\varphi(j)$, $a_e=\varphi(e)/2$ for $e\ge3$,
and put
$$
 A_e(d)=\sum_{j=0}^{d-1}2^ja_{e-j}\pmod{2^d}.
$$
Record two sums of three labels each. The two rows have independent
pairs of auxiliary endpoints. At high precision one can recover
both pairs and a prime from the records. A collision at low
precision therefore splits in at least one row. Only the columns
from that row are needed.

For each large integer $X$ take
$$
 \begin{aligned}
  L&=\ln\ln X,\qquad k_*=2L-50\sqrt{L\ln L},\quad k=\lfloor k_*\rfloor,\\
  r&=\lceil\log_2(XL)\rceil,\qquad M=2^r,\\
  H&=\left\lceil L(X\ln X\,2^{-k_*})^{1/4}\right\rceil,\qquad
  D=r+H,\qquad b=2X+3+D.
 \end{aligned}
$$
Use endpoint intervals $I=[b,b+H-1]$ and $J=[2.4X,2.7X]$.
In particular,
$$
 D=X^{1/4}(\ln X)^{-(2\ln2-1)/4+o(1)}
        =o(X^{1/4}).
$$

**Theorem.** The series is irrational if and only if at unbounded
$X$ there are $r<m\le D$ and at most **six distinct** endpoints
in $I\cup J$, with balanced signs $y_e=\pm1$, such that
$$
             \sum_e y_e A_e(m)\equiv2^{m-1}\pmod{2^m}.       \tag{1}
$$
One can require at most four endpoints from $I$ and at most two
from $J$. At a common depth $K\in[.97X,X]$ on the original columns
$e-K$ one can require an odd current pairing. In fact, under
irrationality, at unbounded $X$ a positive proportion of these
depths admit $\gg H/\ln X$ disjoint solutions, with precision
allowed to depend on the solution.

This improves the $X^{1/3+o(1)}$ upper precision obtained with
three terms on each side by [counting masks](near-masks.md).
The tradeoff is that we also sample primes over a longer interval.
[Eight columns](eight-split.md) still give a much smaller upper
precision. Existence of a split without assuming irrationality
remains open.

## 1. Two records at the starting precision

Let $I_0,I_1$ be the first and second halves of $I$, respectively,
omitting the last index of each half. In each half keep only
endpoints $i$ with $2^k\mid A_i(r)$. In $J$ take the primes $p$ with
$p-1\in J$ and $2^k\mid A_{p-1}(r)$. There are $\gg H$ choices
in each half and $\gg X/\ln X$ primes.

Indeed it suffices at an endpoint $e$ to have $2^{k+1}\mid
\varphi(e-j)$ for $0\le j<k$. For $e=p-1$ apply the
[common divisor bound at prime centers](prime-collisions.md#1-a-common-divisor-on-a-short-block)
on $[2X,4X]$ and the prime number theorem. For the short intervals
use the [same argument as for singleton masks](near-masks.md)
with the length as scale. Each half has length $N\asymp H$
with $\ln\ln N=L-\ln4+o(1)$. Thus
$$
 k+1\le 2\ln\ln N-20\sqrt{2\ln\ln N\cdot\ln\ln\ln N}
$$
eventually. The integer sieve only counts residue classes in an
interval of length $N$. Its bound is uniform in the starting point
and excludes $o(H)$ endpoints.

For a prime $p$ and two-element subsets $F\subset I_0,G\subset I_1$
of retained endpoints, record the pair
$$
 \left(A_p(d)+\sum_{i\in F} A_i(d),\
       A_{p-1}(d)+\sum_{i\in G} A_i(d)\right)\pmod{2^d}.
                                                             \tag{2}
$$
At $d=r$ the second coordinate is divisible by $2^k$, giving at
most $M^2/2^k$ records. The number of triples $(p,F,G)$ is
$$
 \gg (X/\ln X) H^4\gg L^4 X^2 2^{-k_*}
                \gg L^2 M^2/2^k.
$$
Hence collisions exist, even after deleting any sufficiently
small fixed fraction of the available primes and of each half.

## 2. Recovering the choices at higher precision

Suppose $S$ irrational. At unbounded scales
$$
         \|u\,2^{2X+2}S\|\ge 1/(20\cdot2^H)
                            \qquad(1\le u<2^H).             \tag{3}
$$
Here $\|\cdot\|$ is distance to the nearest integer. This is
[the moving-denominator argument](eight-split.md#1-a-short-list-of-separated-labels):
the unrounded expression for $H$ has derivative $O(H/X)=o(1)$,
so successive values of $2^H$ differ by a factor of at most two.

Write $s_j=\sum_{\nu\ge1}2^{-\nu}a_{j+\nu}$. Then
$$
 A_i(D)\equiv2^D 2^{i-b}2^{2X+2}S-s_i\pmod{2^D}
         \quad(i\in I),\qquad 0<s_i\le(i+2)/2<2X .
$$
Subtract twice the second coordinate of (2) from the first.
Since $A_p(D)-2A_{p-1}(D)\equiv(p-1)/2$, the result is
$$
  2^D u(F,G)2^{2X+2}S+
           \frac{p-1}2-\sum_{i\in F}s_i+2\sum_{i\in G}s_i
                                             \pmod {2^D},
 \qquad
 u(F,G)=\sum_{i\in F}2^{i-b}-\sum_{i\in G}2^{i+1-b}.
$$
Different pairs $(F,G)$ give different $u$. In fact the positive
and negative terms use disjoint ranges of bit positions, all
between $0$ and $H-1$. Moving the negative terms across an
equality gives ordinary binary expansions. The same observation
bounds each absolute difference by $2^H-1$.

Thus for different pairs the first summands have distance
at least $M/20$ around the circle by (3). The remaining terms
have absolute value $<14X$, and $M/20>28X$ eventually.
Once $F,G$ coincide the prime is determined by $(p-1)/2$.
This proves injectivity at $D$.

Consequently **any** collision of (2) at $r$ differs in at
least one row at $D$. Use such a row at its first differing bit
$m$, canceling any common positions. This proves (1) with
at most six terms. Conversely if $S$ is rational with odd
denominator part $q$, all large $j$ have $qs_j$ integral.
Then $qA_e(m)\equiv-qs_e\bmod 2^m$. Equation (1) would force
$2^{m-1}\le 12qX$, impossible for large $X$.

## 3. Disjoint solutions and current parity

At a scale with (3), take a collision and keep one successful
row after cancellation. Remove just the auxiliary endpoints used
by this signed solution, and remove each prime $p$ if the solution
uses $p$ or $p-1$ in $J$. Different primes here have disjoint
pairs $\{p-1,p\}$ since they are odd. Repeat until a small
fixed fraction of some pool is lost, as allowed by Section 1.
The solutions are disjoint. Either we have $\gg H$ solutions
using some endpoint in $I$, or there are $\gg X/\ln X$
solutions using only $J$. Indeed if many primes are removed,
at most $2H$ of the removals can come from solutions meeting $I$.

For each integer $.97X\le K\le X$ all columns $n=e-K$ lie
in $[K+3,2K+2]$ and
$$
        W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j}
               \equiv A_e(m)\pmod {2^m}
$$
since $m\le D<K$. For each solution there are $\gg X/\ln X$
depths at which a specified column is prime congruent to three
modulo four and all others have even normalized totient, by the
[fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector).
This makes $\sum_e y_e a_{e-K}$ odd.

In the first case specify a column from $I$ in each of the
solutions meeting $I$. The count of successes at a depth $K$ has
average $\gg H/\ln X$ and maximum $O(H/\ln X)$ by the
[prime upper bound on an interval of length $H$](near-masks.md#many-odd-pairings-at-a-common-depth)
and disjointness, using $\ln H\sim(\ln X)/4$.

In the second case specify a column from $J$ in each solution
entirely in $J$. The count $N_K$ now has average $\gg X/(\ln X)^2$.
For each success some prime $p$ has $p-K$ or $p-1-K$ prime.
The [prime pair upper bound and second moment](seven.md#2-removing-the-coefficient-two)
give
$$
 \begin{aligned}
 N_K&\ll \frac{X}{(\ln X)^2}(G(K)+G(K+1))+X^{6/100},\\
 G(t)&=\prod_{\ell\mid t,\ \ell>2\ {\rm prime}}
                  (1-2/\ell)^{-1},\qquad
 \sum_{1\le t\le X+1}G(t)^2\ll X .
 \end{aligned}
$$
Each prime contributes at most once by disjointness. Hence the
mean square is $O(X^2/(\ln X)^4)$. In either case the second
moment inequality gives a positive proportion of depths attaining
at least half the average. This proves the last assertion.
