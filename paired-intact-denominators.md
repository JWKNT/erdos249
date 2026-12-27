# The forced odd denominator beyond all observed proper divisors

Keep [the original odd pairing](paired-disjoint.md),
$h=2p_*\Pi$, $N\le r<2N$, $i=0,1$, $v=(2r-i)h$.
Take any start $t$ in the scan. Use
$$
  W=\Delta_G\Delta_h\Delta_v,\qquad
  K=2^{t+ih}(2^G-1)(2^h-1)(2^v-1),\qquad
  Y[f]=\sum_{j\ge1}2^{-j}W f(t+ih+j).
$$
In the notation of the original trial, $t=3n-3+j_0$ and
$h$ is the spacing in the argument of $V$. In this note $H$
will denote a cutoff on the proper divisor itself. In particular
$$
  Y[V]=D_\infty^t(2r)-D_\infty^t(i)
   \equiv A_{r,i}(t)-U_{r,i}(t)\equiv -KS\pmod1 ,
$$
by [the affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus a single actual row agrees with its true omitted phase at
frequency one exactly when this real number is integral.

Write $D(x)$ for the odd part of the reduced denominator of a
rational $x$. For finite $A\subset\{2,3,\ldots\}$ put
$$
 V_A(n)=\sum_{d\in A,\ d\mid n,\ d<n,\ (n/d,\Pi)=1}\varphi(d).
$$
Use $V$ for the full table, and subscripts $\le H,>H$ for cuts
in the **proper divisor**, retaining the full infinite series in $j$.

Here are two arithmetic facts about the original equality case.

* The exact cancellation $Y[V]\in\mathbb Z$ would imply
  $Y[V_{>H}]\in\mathbb Q$ with
  $$
    \log_2 D(Y[V_{>H}])=(c+o(1))\Pi H^2,\qquad .289321232651<c<.289321232653,     \tag{1}
  $$
  uniformly for $H\ge X^\epsilon$ with any fixed $\epsilon>0$.
  This holds separately for each row with exact equality. For
  $H=\lceil40X/m\rceil$ every actual finite list, including the
  reference, uses only $d\le H$. In this case the positive
  number on the left inside $D$ is exponentially small in $X$.
* Even allowing an arbitrary further finite set of proper divisors
  at any distances, retaining each at **all** its allowed multiples,
  the logarithm of the denominator in (1) is at least
  $(.117-o(1))\Pi H^2$ for the remaining sum. No such finite
  table can itself give equality, unconditionally. There is an exact divisibility
  test for arbitrary finite sets, without a required prefix.

Thus finite supports cannot realize the affine cancellation, even
with unlimited freedom beyond the observed lists. This is a
restriction on the true infinite tail under equality. The upper
bound needed to exclude the forced denominators for that tail
is missing.

## 1. An exact divisibility test

For all sufficiently large $X$,
$$
 D(Y[V_A])=1 \quad\Longleftrightarrow\quad
 \text{each }d\in A\text{ satisfies }d\Pi\mid G
                  \text{ or } d\Pi\mid h\text{ or } d\Pi\mid v.       \tag{2}
$$
When $\max A\le t+ih$, the left side is equivalent to
$Y[V_A]\in\mathbb Z$. The same test works with signs
$\pm1$ attached to the divisors. Requiring (2) for consecutive
rows at reference one and two distinct primes $p_*$ restricts
each $d$ to $d=2$ or $d\Pi\mid G$. Indeed
$\gcd(2r-1,2r+1)=1$ and $\gcd(2p_*,2p_*')=2$.

To see this, for $M_a=2^a-1$ sum first over the complementary
divisor. Removing the finite initial segments contributes
integers, so modulo one,
$$
  Y[V_A]\equiv K\sum_{a\in A}\varphi(a)
    \left(\sum_{b\mid\Pi}\frac{\mu(b)}{M_{ab}}-2^{-a}\right).       \tag{3}
$$
This proves sufficiency. For necessity take a divisibility-maximal
$d$ in $A$ with $d\Pi$ dividing none of the three shifts.
Failure persists on multiples, so $d$ is maximal also in $A$.
A prime $q$ of order exactly $d\Pi$ for the base two exists for
large $\Pi$ by [the elementary order bound](mobius.md#2-the-part-of-the-cyclotomic-value-with-exact-order).
Indeed the product of the exact-order prime powers in $M_n$
has logarithm to base two $\varphi(n)+O(\ln(2n))$.
Only $a=d,b=\Pi$ in (3) then has denominator divisible by $q$,
and $q\ge d\Pi+1$ divides neither $K$ nor $\varphi(d)$.
This proves (2).

## 2. Counting all the surviving orders at one maximal divisor

For any order $l$ put $d=l/(l,\Pi)$ and $e=(l,\Pi)$, so $l=de$.
Equivalently $e\mid\Pi$ and $e$ contains every prime of $\Pi$
dividing $d$. Call these $e$ admissible at $d$. Then
$$
 l\mid a\Pi\ \Longleftrightarrow\ d\mid a,\qquad
       \sum_{e\ \mathrm{admissible}}\varphi(de)=\Pi\varphi(d).   \tag{4}
$$
The sum follows prime by prime. At a prime $p\mid\Pi$ dividing
$d$, adjoining $p$ multiplies $\varphi(d)$ by $p$. At the other
primes the two choices have total factor $1+(p-1)=p$.

Suppose $d>P+1$ is maximal in $A$ and divides none of $G,h,v$.
For any prime $q$ of order $l=de$ one has $q>d$.
After multiplying the sum in (3) by $M_l$, its residue modulo
$q$ without $K$ equals
$$
     \varphi(d)\mu(e)\prod_{p\mid\Pi/e}(1-1/p).
$$
Indeed $a=d$ is forced and $M_l/M_{lc}\equiv1/c\pmod q$
for $c\mid\Pi/e$. The residue is a unit. All these primitive
prime powers survive and different $d,e$ use disjoint primes.
Thus each such $d$ contributes at least
$$
       \Pi\varphi(d)-O(\tau(\Pi)\ln(2d\Pi))
                        =(1-o(1))\Pi\varphi(d)                \tag{5}
$$
bits, uniformly even for arbitrarily large $d$, by
$\varphi(d)\gg\sqrt d$ and $\tau(\Pi)=\Pi^{o(1)}$.

Now let $A$ contain all $2\le a\le H$, for $H\ge X^\epsilon$.
In $H/2<a\le H$ omit divisors of the three shifts. The omitted
totient mass is at most $HX^{o(1)}=o(H^2)$. Assign each remaining
$a$ to one maximal multiple $d\in A$. It satisfies the hypotheses
of (5). The mass charged to any $d$ is at most
$$
 \varphi(d)\sum_{d/H\le k<2d/H}\frac1{\varphi(k)}
 \le C_0\varphi(d),\qquad
 C_0=\prod_p(1+1/(p(p-1)))=\frac{\zeta(2)\zeta(3)}{\zeta(6)}.
$$
Here $\varphi(a)\varphi(k)\le\varphi(ak)$, and expansion of
$k/\varphi(k)=\sum_{b\mid k}\mu^2(b)/\varphi(b)$ reduces
the sum to $\sum_{x\le j<2x}1/j\le1$ for $x>0$.
Since $\sum_{a\le H}\varphi(a)\sim3H^2/\pi^2$, we obtain
$$
 \log_2 D(Y[V_A])\ge
       (9/(4\pi^2 C_0)-o(1))\Pi H^2.                          \tag{6}
$$
The constant exceeds $.117$. With arbitrary nonzero integer
weights $c_d$ on $A$, (6) holds after adding
$\sum_{d\ \mathrm{maximal}}\log_2 |c_d|$ to the left, since
the prime powers counted at $d$ can lose only factors of $c_d$.

## 3. The asymptotic for a full prefix

Take $A=[2,H]\cap\mathbb Z$. Let the independent random variables
$Z_p$ over primes have the following laws.

|Value|Probability|
|---|---|
|$1-p$|$1/(p+1)$|
|$-(p-1)^2/p$|$(p-1)/(p+1)$|
|$(p-1)/p$|$1/(p+1)$|

With $A_k=\sum_{j\le k}\prod_{p\mid j}Z_p$, the constant is
$$
      c=\frac{3}{\pi^2}\sum_{k\ge1}
       (k^{-2}-(k+1)^{-2})\Pr(A_k\ne0).                       \tag{7}
$$

Fix $L$ and consider $H/(k+1)<d\le H/k$, $1\le k\le L$.
Omit divisors of $G,h,v$ at total cost $o(\Pi H^2)$ by (4).
For $l=de$ and a prime $q$ of order $l$, the only indices
$a$ contributing at $q$ are $a=dj$ with $1\le j\le k$.
Now $q>d>\max(P+1,L)$, and $e\mid jb$ is necessary.
Modulo $q^{v_q(M_l)}$ we have
$M_l/M_{djb}\equiv e/(jb)$ for those terms, by a geometric
sum. Thus the residue after multiplication by $M_l$ from
$a=dj$ in (3), omitting $K$, is
$$
 \frac{\varphi(dj)}{j}\mu(e)
        \prod_{p\mid\Pi/e}(1-1/p)\prod_{p\mid(j,e)}(1-p).
$$
Indeed $b$ must be a multiple of $e/(e,j)$ in the squarefree
sieve. Divide by the unit at $j=1$. Since $P\ge L$ eventually,
the quotient is $\prod_{p\mid j}Z_p$ with the three table
values taken respectively for
$p\mid d$, $p\nmid d$ and $p\mid e$, or $p\nmid de$.
For fixed $L$ the possible sums $A_k$ form a fixed finite
set of rationals. For large $X$ a nonzero one remains nonzero
modulo every such $q$. A zero removes the full prime power.
Consequently the logarithmic contribution from each $d,e$ is
$$
       \mathbf1_{A_k\ne0}\varphi(de)+O(\ln(2de)).
$$
The summed error is $O(H\tau(\Pi)\ln(2H\Pi))=o(\Pi H^2)$.

Under weights $\varphi(de)$, (4) first selects $d$ with weight
$\varphi(d)$, then selects $e$ by independent choices with
probability $(p-1)/p$ of including $p$ when $p\nmid d$.
For the finitely many primes $p\le L$, divisibility of $d$
is asymptotically independent with probabilities $1/(p+1)$.
For example expand $\varphi(d)=d\sum_{u\mid d}\mu(u)/u$.
For squarefree fixed $a$, restriction to $a\mid d$ gives
the main coefficient $\frac12\sum_{u\ge1}\mu(u)/(u\,[u,a])$
in the summatory function, where $[u,a]$ denotes lcm.
Relative to $a=1$ the Euler factors give exactly
$\prod_{p\mid a}1/(p+1)$. Subtract the interval endpoints
and use inclusion-exclusion. This proves the probabilities
in (7).

For $d\le H/(L+1)$, the primitive contributions before any extra
powers from the multipliers $j$ are bounded above by $\sum_{d\le H/(L+1)}\log_2 M_{d\Pi}\ll\Pi H^2/L^2$.
Indeed for a prime $q$ of order $l=de$, every relevant
$M_{djb}$ divides $M_{dj\Pi}$ and
$v_q(M_{dj\Pi})=v_q(M_{d\Pi})+v_q(j)$ by the binomial
valuation formula for odd primes. This last bound suffices
even when $q\mid\Pi$. Hence the excess over the displayed
sum is $O(H\log H)$, since only $q\le H$ can gain a power.
Let $L\to\infty$ after $X\to\infty$. This proves
$\log_2 D(Y[V_{\le H}])=(c+o(1))\Pi H^2$.

### Bounding the probability of cancellation

A simple denominator condition makes the tail of (7) small.
If $k/2<p\le k$, only the term $j=p$ involves $Z_p$.
The other summands have denominators prime to $p$. The second
and third states in the table both have reduced denominator
$p$, so a zero requires the first state at **every** such prime.
In particular
$$
 \Pr(A_k=0)\le\prod_{k/2<p\le k}(p+1)^{-1}.
$$
For $1\le k\le46$ enumerate the states at primes through $k/2$
and take those above $k/2$ in the forced state, including their
probabilities. The only nonzero probabilities are $1/3$ at
$k=2$ and $1/12$ at $k=4$. They subtract $2081/43200$ from
the unit sum of the weights inside (7).

For $47\le k\le50000$ the displayed product is at most
$1/(3\cdot10^9)$ by direct enumeration. For larger $k$ it is
at most $2/k$ by Bertrand's postulate. Thus the total additional
subtraction inside (7) is at most
$$
             \frac{1}{47^2\cdot3\cdot10^9}+\frac{2}{50000^3}.
$$
This gives the enclosure in (1). The [exact arithmetic check](experiments/paired_intact_denominators.py)
enumerates these finite cases. It also tests (2) independently of
(3) on 59,049 signed supports and shift choices by summing a full
period of the complementary divisor.

## 4. Returning to the exact lift

If the original comparison is exact then $Y[V]\in\mathbb Z$.
By subtraction $D(Y[V-V_A])=D(Y[V_A])$ for any finite $A$.
This proves (1) and (6) for the complementary infinite sums,
using only that single exact comparison. The same assertion
holds if the original lift has odd denominator one.

For $H=\lceil40X/m\rceil$ let $p_0$ be the least prime above
$P$. Every input through the finite cutoffs is below $3X$,
whereas the first nonzero term of $V_{>H}$ is at
$n_0=(H+1)p_0>4X$. In fact, putting $s=t+ih+G+h+v$,
$$
 Y[V_{>H}]=(1+o(1))\varphi(H+1)2^{s-n_0}>0.
$$
All omitted terms lie beyond the starts, so the multiplier
is exactly $K=(1+o(1))2^s$. For complementary divisor $p_0$
the rest of the geometric sum relative to its first term
costs $O((H+1)2^{-p_0}/\varphi(H+1))=o(1)$ by
$\varphi(u)\gg u/\log(2u)$, also immediate from
$u/\varphi(u)\le1+\log_2 u$ by ordering the distinct prime
factors. All larger complementary divisors cost
$O((H+1)2^{-H})$ relative to the same scale, by dropping
the coprimality condition.

The order of this remaining real number is fully consistent
with (1). The finite tables show why even identical observations
through every original cutoff can carry irreducible rational
errors far below those cutoffs. Infinite cancellation for $V$ itself remains open.
