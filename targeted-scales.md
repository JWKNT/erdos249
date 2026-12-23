# A power gain for positive signs, with a Liouville alternative

Use $S,I_K,W_K,N_\epsilon$ and the labels $A_i$ at precision $d$ as in
[Growth with two or three positive positions](positive-growth.md),
with any fixed $t\ge1$ and any fixed signs there. We seek a
precision with a strictly smaller power of $K$. The argument
requires no assumption about the positioning of a particular
pair of primes from a Maynard tuple.

**Theorem.** For every fixed $R>2$ there are constants
$0<\eta<1/10$ and $C>1$ with the following property. For
each sufficiently large $Y$, one of the following holds.

* At a scale $Y\le X\le CY$, for $\gg X/(\ln\ln X)^2$
  depths $K\in[X,1.05X]$ one has
  $$
        N_\epsilon(K,m)\ge K^{1+\eta}
        \quad\text{for every}\quad
        d_\eta(K)\le m\le K,                               \tag{1}
  $$
  where
  $$
      h(X)=\lfloor X^{(1/2-\eta)/t}\rfloor,\quad
      d_\eta(X)=h(X)+\lceil\log_2(X\ln\ln X)\rceil.
  $$
* There is $Z\in[Y,CY]$ and an unreduced rational $p/q$ with
  $$
      q=2^{\lfloor2.2Z\rfloor-d_\eta(Z)-1}u,\quad
      1\le u<2^{h(Z)},\qquad
      |S-p/q|\le 2^{-2.2R Z+o(Z)}.                         \tag{2}
  $$

For two positions the [first outcome can require almost every depth](short-prime.md#3-two-positions-and-the-liouville-alternative)
in the specified interval.

In (2), $u$ can even be taken to be a sum of $O_{R,t}(1)$ signed
powers of two. Thus if $S$ is irrational with finite irrationality exponent,
then **some fixed power gain** holds at unbounded scales, by
taking $R$ greater than the exponent. If $S$ is irrational
and every power gain fails, $S$ must be Liouville, with
approximations of the special form (2) for each fixed $R$.
This does not rule out the latter possibility.

Independently of $S$, for some absolute $c>0,C_0>1$ and
**every** large $Y$ there is $X\in[Y,C_0Y]$ at which
$$
 \#\{A_i(d):2.4X\le i\le2.7X\}\ge X^{1/2+c}
              \qquad(4X\le2^d,\quad d\le X)              \tag{3}
$$
simultaneously. In particular under rationality the actual
tails there take this many distinct values. This is the single-label bound in
[Consecutive growth](consecutive-growth.md), and Section 1 shows how to
force one of a list of prescribed scales instead. We do not
obtain (3) for an arbitrarily prescribed $X$.

## 1. Prescribing the scales of all pair outcomes

Let $k$ be a sufficiently large fixed tuple length for two prime
hits in [Maynard's Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3),
with the theorem's interval exponent parameter $1/10$.
Suppose one is given integer scales
$$
          X_2>X_3>\cdots>X_k,\qquad
          100\le X_j/X_{j+1}\le A                           \tag{4}
$$
for a fixed $A\ge100$, with $X_k$ sufficiently large.
Then (3) holds at **at least one of these very scales**, with
$c>0$ depending only on $A$ and the fixed tuple length.
This suffices for the unconditional assertion (3) by taking
scales in a geometric progression with ratio 100.

Put $r_1=0$, $r_j=X_2/X_j$ for $2\le j\le k$.
There are positive integers $b_1<\cdots<b_k$ of size bounded
in terms of $k,A$ and an integer $H_0$ also bounded in these
terms with
$$
       b_j-b_i\mid b_i,\qquad
       |(b_j-b_i)/H_0-(r_j-r_i)|\le 0.001\qquad(i<j).
                                                                  \tag{5}
$$

Here is a construction giving the freedom in (5). Fix $P_0$
sufficiently large depending only on $k$, and let
$Q=\prod_{p\le P_0}p^{k+1}$ over primes.
Choose $H_0$ sufficiently large in terms of $k,A,Q$.
Pick integers $c_i$ independently and uniformly in
$[H_0 r_i,H_0(r_i+0.001)]$ in the classes
$c_i\equiv p^i\pmod{p^{k+1}}$ for all $p\le P_0$.
For each prime $p>P_0$, the probability that $p$ divides two
different pair differences is
$O_k((1/p+Q/H_0)^2)$, by conditioning on a shared index when
there is one. Only $p\le (1+A^k)H_0$ matter. The sum of the
bounds is $O_k(1/P_0)+o_{k,A,Q}(1)$ as $H_0\to\infty$, so
we can avoid every such event.

Now take $b_i=T+c_i$ with $T$ a positive multiple of $Q$.
The small primes in each difference $c_j-c_i$ have valuations
$i$ for $i<j$, so they divide $b_i$ to the required powers.
For each larger prime power exactly dividing a difference
impose $T\equiv-c_i$ modulo that prime power. These conditions
are compatible by construction and the Chinese remainder theorem
gives a bounded positive choice. This proves (5).

Put $F=\operatorname{lcm}(b_1,\ldots,b_k)$ and use the forms
$$
                P_i(v)=(F/b_i)v+1.
$$
These are admissible since $v=0$ avoids every prime. Take
$$
     V=2.5 H_0 X_2/F,\qquad V\le v\le1.01V.
$$
All coefficients are bounded in terms of $k,A$ and there are
only finitely many systems. Maynard's theorem applies uniformly
for sufficiently large $X_k$ and yields $\gg_{k,A} X_2/(\ln X_2)^k$
integers $v$ where at least two forms are prime. Pigeonhole
one pair $i<j$. For $g=b_j-b_i$ the two consecutive integers
$$
      n=(Fv+b_i)/g=(b_i/g)P_i(v),\qquad
      n+1=(Fv+b_j)/g=(b_j/g)P_j(v)
$$
lie, together with $n-1$, in $[2.4X_j,2.7X_j]$.
Indeed $g/H_0$ is between $0.989 r_j$ and $1.001 r_j$ by
(4)–(5), and $b_i/g$ is bounded. For large $v$ the primes
exceed all fixed cofactors, so
$$
           \varphi(n)=c v,\quad \varphi(n+1)=d v,
\qquad
 c=\varphi(b_i/g)F/b_i,\quad d=\varphi(b_j/g)F/b_j.
$$
Apply the [finite projection bound for consecutive integers](consecutive-growth.md#3-applying-the-projection-bound)
to $A_{n-1},A_n,A_{n+1}$ at any precision specified in (3).
The hypotheses there hold since $a_n$ is injective and
$a_{n+1}/a_n=d/c$ is fixed.
Each of the finitely many positive integer pairs $(c,d)$ gives
a strictly positive power gain over $1/2$ after absorbing the
fixed log losses. Taking the minimum proves the claim.

## 2. Moving the separation window

Fix $R>2$, set $A=1000R^2$ in Section 1 and denote its exponent
gain by $\kappa$, decreasing it to be less than $1/10$.
Take $\eta=\kappa/8$ and fix an integer $s\ge 8/\kappa$.
Call a scale $X$ separated if
$$
    \|u\,2^{\lfloor2.2X\rfloor-d_\eta(X)-1}S\|
                   \ge1/(100\cdot 2^{h(X)})
                \qquad(1\le u<2^{h(X)}).
$$
Here we only test $u$ expressible as a sum of at most $2st$ signed
powers of two with exponents in $[0,h(X))$.
If an interval of integer scales $[Z,RZ]$ has no separated
scale, the consecutive violations all give the same rational
approximation as in [the moving denominator argument](positive-growth.md#1-two-families-of-endpoints).
Indeed successive exponents of two in front of $S$ increase by
zero through three, and $2^{h(X)}$ grows by at most a factor
two per step. The adjacent determinant is an integer of
magnitude less than $(8\cdot2+1)/100<1$. The approximation
at the first scale has the denominator in (2), and the error
at the last scale is at most $2^{-2.2RZ+o(Z)}$. Thus (2)
holds.

Otherwise choose one separated integer in each of the $k-1$
intervals $[Z_i,RZ_i]$, where $Z_1=\lceil Y\rceil$ and
$Z_{i+1}=\lceil200R Z_i\rceil$. If any interval lacks such
a scale we have already proved (2). Order the chosen scales
decreasingly as in (4). Their ratios lie between 100 and $A$.
All lie in $[Y,CY]$ for some fixed $C=C(R)$. By Section 1 one
of the separated scales $X$ has at least $X^{1/2+\kappa}$
labels in its second interval at precision $d_\eta(X)$.

Apply [Section 2 of positive growth](positive-growth.md#2-many-distinct-labels-on-the-second-interval)
to this $X$, replacing the label-count threshold there by the
last bound. The same prime sampling and parity exclusions give
$\gg_t X/(\ln\ln X)^2$ depths with $\gg X^{1/2+\kappa}/\ln X$
distinct marked labels $A'$ and at least half the separated
positions even in each of the $t$ parts. Let $U$ be the signed
sumset of one such even label per part, with the prescribed signs.
For our fixed $s$, binary uniqueness and
the separation condition give $|sU|\gg_{s,t}h(X)^{ts}$ by
using $s$ distinct positions per part. The leading terms differ
by at least $2^{d_\eta(X)-h(X)}/100\gg X\ln\ln X$, while
all tails cost $O_{s,t}(X)$. Therefore
$$
     |A'+U|\ge |A'|^{1-1/s}|sU|^{1/s}
      \gg_{s,t} (X^{1/2+\kappa}/\ln X)^{1-1/s}
                        X^{1/2-\eta}
      \ge K^{1+\eta}
$$
for all sufficiently large $X$, by the same minimal growth
argument as there. Higher precisions preserve distinctness,
so (1) follows.

## 3. Frequency of the label bound

For every $\epsilon>0$ one can choose $c>0$ in (3) so the
set of scales satisfying (3) has lower logarithmic density
at least $1-\epsilon$. Indeed for any fixed $A>100$, by
Section 1 every sufficiently large $[Y,AY]$ contains fewer
than $k-1$ scales failing (3) that are pairwise separated
by factors of at least 100. Choose a maximal such separated
set. Its multiplicative factor-100 neighborhoods cover all
failures and have total harmonic weight at most
$2(k-2)\ln100+o(1)$. Partitioning into intervals of ratio $A$
gives upper logarithmic density of failures at most
$2(k-2)\ln100/\ln A$. The exponent $c$ depends on $A$.

The same argument applies to both other label bounds in
[Consecutive growth](consecutive-growth.md), using its
Section 4 after selecting the same pair of prime forms. Only
$n-2,n-1,n,n+1$ are used and all four lie in
$[2.4X_j,2.7X_j]$ with room to spare.
