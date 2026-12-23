# A single prescribed residue with at most 23 signed columns

[The improved adjustment](eleven-test.md) reduces the bound below from 23
to 11 at the same modulus. The original construction here also
gives the eight-position result for height two.

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$ and $a_n=\varphi(n)/2$ for $n\ge3$.
Use the $K$ positions $I_K=[K+3,2K+2]\cap\mathbb Z$ and set
$$
 m=\lfloor 2\log_2 K\rfloor,\quad M=2^m,\quad
 W(n)=\sum_{r=1}^K2^{K-r}a_{n+r},\quad
 F_0(y)=\sum_{n\in I_K} y_n a_n.
$$
Only the last $m$ totients of each column matter here.
Let $D(K)$ be the minimum number of nonzero entries in a vector
$y\in\{-1,0,1\}^{I_K}$ with
$$
            F_0(y)\text{ odd},\qquad
            \sum_{n\in I_K}y_n W(n)\equiv M/2\pmod M .
            \tag{1}
$$
Use $+\infty$ if no vector exists.

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. $D(K)\le23$ at unbounded depths.
3. $\liminf_{K\to\infty}D(K)/K=0$.

If $S$ is rational with reduced denominator having odd part $q$, then
$$
                  D(K)\ \ge\ \frac{M}{q(3K+4)}
                  \ >\ \frac{K^2}{2q(3K+4)}
                  \tag{2}
$$
for all sufficiently large $K$. With peak coefficient **two** in
place of one, the equivalent bounded-support test needs only **eight**
positions. In both constructions exactly one selected position has
odd $a_n$, with coefficient of magnitude one.

The approximation step uses just two positions and both signs.
The transition from $O(K)$ error to an exact residue uses
$\varphi(2p)=\varphi(p)=p-1$, a three-prime theorem and the
[replacement of repeated columns](sparse.md#2-replacing-the-repeated-column-by-distinct-columns).
[Exact minima](experiments/halfway.md) are two or three at all 17
tested powers of two from 64 to 4,194,304. The proof requires
unbounded depths and makes no prediction restricted to powers of two.

## 1. Why the midpoint is special

Put $s_j=\sum_{r\ge1}2^{-r}a_{j+r}$. We have
$$
 W(n)=2^K s_n-s_{n+K},\qquad 0<s_j\le(j+2)/2 .
$$
Under rationality $q s_j$ is integral for large $j$, by subtracting
a finite prefix from $q2^{j-1}S$. Since $q$ is odd, multiplying
(1) by $q$ fixes the target $M/2$ modulo $M$. As $m\le K$,
this forces
$$
 M/2\le\left|\sum_n y_n q s_{n+K}\right|
       \le q (3K+4)\|y\|_1/2.
$$
This proves (2) and gives half its bound at peak two.

## 2. Two positions within $4.2K$ of the target

The [backward argument](folded-pair.md) sharpens the bound in this section to $0.99K$.

Assume $S$ irrational. Call a large integer $X$ admissible if
$\lfloor 2\log_2 K\rfloor$ is constant for all integers
$X\le K\le1.01X$. Write $m,M$ for the common values. Consecutive
admissible integers have ratio at most $1.02$ eventually. Indeed
the jumps are at $\lceil 2^{j/2}\rceil$, and a jump at $J$ excludes
only integers in $[J/1.01,J)$.

Consider integer endpoints $i\in[2.04X,2.97X]$, and write
$$
 x_i=\{2^{i-m-1}S\},\qquad
 d=\lfloor\log_2(0.4X)\rfloor,\qquad P=2^d .
$$
For unbounded admissible $X$ there are $i\ne j$ whose $x_i,x_j$
have **opposite first binary digits and identical next $d$ digits**.

To prove this, suppose the assertion fails for every large admissible
$X$. Use the $d$ digits following the first as a state. The preceding
digit is determined by the state throughout the window. Reading
from right to left therefore gives a deterministic sequence of at
most $P$ possible states. After $r$ initial states it cycles with
some period $p$, with $r+p\le P$. The first digits thus give a
$p$-periodic stretch of the binary expansion of $S$ from position
$\lceil2.04X\rceil-m$ to at least
$\lfloor2.97X\rfloor-m-P+p$, counting the first fractional bit as
position one.

Two consecutive such stretches, for $X,X'$, intersect in at least
$$
 (2.57-2.04\cdot1.02)X+\min(p,p')-O(\log X)>p+p'
$$
positions, since $\max(p,p')\le0.408X$. Their periodic extensions
agree everywhere. Indeed on $p$ consecutive positions in the overlap
the first extension agrees with its translate by $p'$. By
$p$-periodicity this holds everywhere, so both extensions now have
period $p'$ and agree on a full period. All the stretches together
would make $S$ eventually periodic in base two, a contradiction.

For one of the claimed pairs $i,j$,
$$
 |M(x_i-x_j)-M/2|_M\le M/(2P)<2.56X,\qquad
 |u|_M=\min_{k\in\mathbb Z}|u-kM|.
$$
Here $P>0.2X$ and $M\le X^2$. For **every** allowed $K$ the positions
$i-K,j-K$ lie in $I_K$. Keeping the last $m$ terms gives
$$
 W(i-K)\equiv 2^m s_{i-m}-s_i
          \equiv M x_i-s_i\pmod M .
$$
As $|s_i-s_j|\le(2.97X+2)/2$ we obtain
$$
 \left|W(i-K)-W(j-K)-M/2\right|_M\le 4.2K . \tag{3}
$$

We can choose $K$ so that the first current entry is odd and the
second even. As $K$ varies, $i-K$ runs through an interval of length
$0.01X+O(1)$ containing $\gg X/\ln X$ primes $u\equiv3\bmod4$.
Only $o(X/\ln X)$ of these have $a_{u+j-i}$ odd. Indeed, outside
$O(\sqrt X\ln X)$ prime powers or twice prime powers of exponent
at least two, this requires $u+j-i$ to be prime or twice a prime.
The [two-residue sieve](seven.md#1-prime-endpoints-with-even-current-entries)
costs $O(X(\ln\ln X)^2/(\ln X)^2)$ uniformly for
$0<|j-i|\le X$, by excluding $0,i-j$ at odd primes not dividing
$j-i$. This proves (3) with the required parity.

In particular **(3) with the specified parity at unbounded depths
is itself an equivalent test**. Under rationality multiplication
by $q$ would give $M/2\le q(4.2K+3K+4)$, impossible eventually.

## 3. Exact small adjustments

We show that **every integer** $|z|\le4.2K$ can be obtained modulo
$M$ with at most 21 signed columns having even current entries,
avoiding any two forbidden positions. At peak two, six columns
suffice. This statement holds unconditionally for all large $K$.

Use endpoints $e=p$ or $e=2p$ for odd primes $p$ with
$2.03K<e<2.97K$. Put $L_e=W(e-K-1)$ and $R_e=W(e-K)$. Then
$$
 R_e-2L_e\equiv a_e=(p-1)/2\pmod M. \tag{4}
$$
Discard pairs using a forbidden position or an odd current entry.
Also discard pairs overlapping another pair. This costs
$O(K(\ln\ln K)^2/(\ln K)^2)$ endpoints in all. For the parity
condition, apply the sieve of Section 2 to $p$ and $bp-t$ with
$b=1,2$ and $t=K,K+1$. An odd current entry again requires
a prime or twice a prime up to the prime-power exceptions.
The forbidden classes are $0,t/b$ at odd primes not dividing $t$.
Within each type the pairs were disjoint. Between types an overlap
requires $2p\pm1$ prime, covered by the same sieve.

Now remove disjoint blocks of endpoints as follows. Whenever two
distinct subsets of the remaining endpoints of the same size
$1,2$ or $3$ have equal sums of the $L_e$ modulo $M$, cancel their
intersection and remove their union as one block. At termination
the remaining $s$ endpoints satisfy $\binom s3\le M$, so only
$O(K^{2/3})$ are lost. For any member $e$ of a removed block write
its equality as
$$
 L_e+\sum_{f\in A}L_f\equiv\sum_{g\in B}L_g\pmod M,\qquad
 |A|+1=|B|\le3 .
$$
Consequently $R_e-L_e+\sum_{f\in A}L_f-\sum_{g\in B}L_g$
realizes (4) with at most seven distinct signed columns.
For peak two simply use (4) directly.

It remains to choose three endpoints in different blocks such that
$$
         z=\sum_{\nu=1}^3 \epsilon_\nu (p_\nu-1)/2,\qquad
         \epsilon_\nu\in\{-1,1\}.
         \tag{5}
$$
We may negate all signs, so take $0\le z\le4.2K$. The ranges of
$p/(2K)$ for $e=2p,p$ are respectively
$$
 A=(0.5075,0.7425),\qquad B=(1.015,1.485).
$$
The open intervals
$$
 A+A-B,\quad A+B-B,\quad B+B-B,\quad A+A+A,\quad
 A+A+B,\quad A+B+B,\quad B+B+B
$$
cover $[0,4.2]$. By compactness one can choose a type and sign
pattern keeping $z/K$ a fixed distance from both ends. The
$O(1/K)$ shifts due to the subtracted ones do not affect this.

Before discards there are $\gg K^2/(\ln K)^3$ representations
of this type. For precision, apply [Green and Tao, *Linear
equations in primes*, Corollary 1.7](https://arxiv.org/pdf/math/0606088#page=10)
to the three forms
$$
 u,\quad v,\quad
 \epsilon_3(N-\epsilon_1 u-\epsilon_2 v),\qquad
 N=2z+\sum_\nu\epsilon_\nu .
$$
They have no proportional linear parts, codimension one and
constant terms $O(K)$. The primality ranges give a convex region
of area $\gg K^2$ by the fixed margin. The local factor at 2 is
positive since $N$ is odd. At any odd prime $\ell$ there is
a nonzero solution in all coordinates since after fixing
$u\ne0$ at most two classes of $v$ are forbidden. The factor is
$1+O(\ell^{-2})$ uniformly by counting the three excluded lines
and their pairwise intersections. Their product is thus bounded
below uniformly. Prime powers in the weighted formulation cost
$O(K^{3/2}(\ln K)^4)$ in weighted count by fixing a prime power
and one further argument.

For one fixed excluded prime, the remaining two satisfy a signed
sum equation with right side $w=O(K)$. If $w\ne0$ the same
two-residue sieve gives $O(K(\ln\ln K)^2/(\ln K)^2)$ choices,
using the prime divisors of $|w|$. The exceptional case $w=0$
in each role concerns only one fixed prime and costs $O(K)$.
Thus the total loss is $o(K^2/(\ln K)^3)$. Two endpoints in
one block, including repetitions, also cost only $O(K)$ triples
since each block has at most six members and the third argument
is determined. This proves (5), and hence the adjustment claim.

Apply that claim to the signed residual in (3), forbidding the
two positions already used. The resulting witness has at most
$2+3\cdot7=23$ positions, or $2+3\cdot2=8$ at peak two.
The corrections leave the odd pairing intact, completing the proof.
