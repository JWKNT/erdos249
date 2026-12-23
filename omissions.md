# Omitting prime factors in the two Möbius sums

For a finite set $E$ of primes, set $P_E=\prod_{p\in E}p$. For $|x|<1$
define
$$
 G_E(x)=\sum_{(d,P_E)=1}\frac{\mu(d)x^d}{(1-x^d)^2},
 \qquad
 A_E(x)=\sum_{(d,P_E)=1}\frac{\mu(d)x^{2d}}{(1-x^d)^2}.
$$
All sums over $d$ start at one. We omit multiples of the specified
primes **in the Möbius index**. At $E=\varnothing$ the two series are
$F(x)=\sum_{n\ge1}\varphi(n)x^n$ and $F(x)-x$ respectively, as in
[the finite Möbius sums](mobius.md).
Put $S=F(1/2)$ and
$$
 s_E^{(0)}=G_E(1/2),\qquad s_E^{(1)}=A_E(1/2)+1/2 .
$$
In particular $s_{\varnothing}^{(0)}=s_{\varnothing}^{(1)}=S$.
Use natural logarithms and write $\|t\|$ for distance to the nearest
integer.

## Results

**One omitted prime.** There are absolute constants $c,C>0$ such
that for either $i=0,1$, every sufficiently large prime $p$ and
all integers $1\le q\le \exp(c\,2^p)$,
$$
 \boxed{\displaystyle
 \left\|q(s_{\{p\}}^{(i)}-S)\right\|
     \ge \exp(-C p\,2^p).} \tag{1}
$$
For every fixed $0<\epsilon<1$, throughout the smaller range
$\log q\le2^{(1-\epsilon)p}$ the right side can be increased to
$(2^p q)^{-C_\epsilon}$ with $C_\epsilon$ independent of $p,q$.
In particular, if $S$ is rational of reduced denominator $Q$ and
$s_{\{p\}}^{(i)}$ is rational of reduced denominator $Q_p$, then
$$
 \operatorname{lcm}(Q,Q_p)>\exp(c\,2^p).
$$
A single family of rational omissions at unbounded primes with
$\log Q_p=o(2^p)$ would therefore prove irrationality. The choice of
$i$ may vary with $p$. More generally, one could use approximants
$t_p/q_p$ with $\log q_p=o(2^p)$ and
$-\log |s_{\{p\}}^{(i)}-t_p/q_p|$ growing faster than $p2^p$.
Indeed if $S$ were rational, use $q=Qq_p$ in (1).
In the smaller range it would suffice that the negative log error
grow faster than $p+\log q_p$, using $\epsilon/2$ in the estimate
to absorb the fixed factor $Q$.

**All subsets.** Let $E$ vary over finite sets of primes,
$r=|E|$, $P=P_E$, $B=2^{\sigma_1(P)}$ where
$\sigma_1(P)=\sum_{d\mid P}d=\prod_{p\in E}(p+1)$, and
$h=(r+1)\log(2r+2)$. If for one fixed $i$ all $s_J^{(i)}$,
$J\subseteq E$, are rational with reduced denominators $Q_J$,
then for all sufficiently large $P$,
$$
 \boxed{\displaystyle
 \log\operatorname{lcm}_{J\subseteq E}Q_J
      \gg \frac{B}{2^r h^3}.} \tag{2}
$$
The constant is absolute. A stronger sum and a simultaneous
approximation version appear in Section 4. In particular if $S$ is
rational with fixed denominator, (2) forces large denominators
somewhere among the **nonempty** subsets whenever all those values
are rational.

**The two normalizations together.** The differences
$s_{\{p\}}^{(0)}-s_{\{p\}}^{(1)}$ for all primes $p$ are algebraically
independent over $\overline{\mathbb Q}$. One can select one of the
two omitted values per prime, excluding at most one prime, so that
the selected values are jointly algebraically independent over
$\overline{\mathbb Q}(S)$. If $S$ is algebraic there is no need for
an exception. More generally, for every finite nonempty $E$ at
least one of the two $s_E^{(i)}$ is transcendental.

The claims about distances and algebraic independence are
unconditional. There is no proof here that either omitted value is
rational at even a single prime, or that the approximants required
above exist. In particular these results allow rational $S$.

## 1. Exact transfer to large integer bases

Write $w_E(n)=1$ if every prime factor of $n$ lies in $E$, and
$w_E(n)=0$ otherwise. In particular $w_E(1)=1$. The two coefficient
sequences of $G_E,A_E$ are
$$
 g_E(n)=n\prod_{\substack{p\mid n\\p\notin E}}(1-1/p),
 \qquad g_E(n)-w_E(n).
$$
Indeed the geometric expansions give respectively
$\sum_{d\mid n,(d,P_E)=1}\mu(d)n/d$ and the same sum with $n/d$
replaced by $n/d-1$. The difference equals $w_E(n)$ by the Euler
product. Both sequences are integers between zero and $n$. All
rearrangements are valid by absolute convergence.

Write $L_E$ for either $G_E$ throughout or $A_E$ throughout, and
$D_p L(x)=L(x^p)$. If $p\in E$, partition the terms for
$E\setminus\{p\}$ according to divisibility by $p$. The identity
$\mu(pd)=-\mu(d)$ for $p\nmid d$, together with $\mu(p^2d)=0$, gives
$$
 L_{E\setminus\{p\}}=(1-D_p)L_E.
$$
The operators commute. Thus for $H\subseteq E$ and
$d=P_H$ we have the inverse identity
$$
 L_E(2^{-d})=\sum_{J\subseteq H}(-1)^{|J|}
                      L_{E\setminus J}(1/2).
 \tag{3}
$$
It follows by expanding
$\prod_{p\in H}D_p=\prod_{p\in H}(1-(1-D_p))$.
For $H\ne\varnothing$ the right side is unchanged if we use the
corresponding $s_{E\setminus J}^{(i)}$ instead. For $H=\varnothing$
one must subtract $i/2$ from $s_E^{(i)}$.

In particular $s_{\{p\}}^{(i)}-S=L_{\{p\}}(2^{-p})$. The coefficient sequence for all $2^r$ different bases in (3) is
the **same** sequence with the entire set $E$ omitted. This lets us
use one block of shifted rows for all of them.

## 2. Uniform bounds for the shifted rows

For either coefficient sequence $u=g_E$ or $g_E-w_E$, let
$h=(r+1)\log(2r+2)$ as above. There is an integer $H_E\ge1$ with
$H_E\ll h^2$, with an absolute constant, such that for every
$k\ge1$ the matrix
$$
 (u(n+j))_{1\le j\le k,\ 0\le n\le H_E k}
 \tag{4}
$$
has rank $k$ over $\mathbb Q$. Also the row volume of any matrix
of this type with $k$ shifts and arguments at most $Y$ is at most
$$
 (C_0Y^{3/2}/\sqrt k)^k \tag{5}
$$
for an absolute $C_0$. Here rows may be restricted to any distinct
columns and the shifts may be arbitrary distinct integers, with all
arguments in $[1,Y]$.

### 2.1. Rank

We give the argument since the power-of-three parity test for the
ordinary totient need not survive an omission. Use the two elementary
facts about periodic sequences over finite fields from
[odd-characteristic interpolation, Section 1](odd-interpolation.md#1-removing-one-prime-factor).
Let $d(v)$ be the dimension spanned by all translates of a bi-infinite
periodic sequence $v$ and $h_p(n)=p-1+\mathbf1_{p\mid n}$.

* If $v(pn)=h_p(n)v(n)$ holds for $(p+1)d(v)$ consecutive integers,
  it holds everywhere. Indeed the difference has translate dimension
  at most $(p+1)d(v)$, and a recurrence propagates the zeros.
* If the identity holds everywhere and the characteristic exceeds
  $p$, then $h_p v$ is nonzero for $v\ne0$ and
  $d(h_pv)\le d(v)/(p-1)$. In brief, for a period $p^e M$ with $e\ge1$
  and $p\nmid M$, $v(p^e n)=p^{e-1}h_p(n)v(n)$. Thus $h_p v$ has
  period $M$. Multiplying it by $1/h_p$, a function of period $p$,
  multiplies the translate dimension by at least $p-1$, by the
  Chinese remainder theorem and differences of point indicators.

List the odd primes outside $E$ as $p_1<p_2<\dots$ and write
$D_0=1$, $D_j=\prod_{s=1}^j(p_s-1)$. We have
$$
 A_*:=\sup_{j\ge0}\frac{p_{j+1}(p_{j+1}+1)}{D_j}\ll h^2.
$$
Indeed $p_{j+1}$ is at most the $(r+j+2)$-nd prime, so is
$O((r+j+2)\log(r+j+2))$ by [the prime number theorem, DLMF
27.12.1](https://dlmf.nist.gov/27.12.E1). Also $D_j\ge j!$.
For example $(r+j+2)\log(r+j+2)\ll h(j+2)^2$ suffices. We may
take $H_E=\lceil 32 A_*\rceil$.

Suppose there is a dependence in (4) over a prime field of
characteristic larger than $2H_E k+2k$ and all $p_j$ through
the first $j$ with $D_j>2k$. Let $i,l$ be its first and last
nonzero shift, $1\le i\le l\le k$. It extends $u$ on
$[i,H_E k+l]$ to a periodic sequence $v$ with
$d(v)\le l-i$. For $l=i$ use the identically zero extension.
Otherwise the recurrence with nonzero end coefficients is invertible
on finitely many states.

We need a sequence satisfying the ordinary dilation laws at the
retained odd primes. For $u=g_E$ use $v$ itself. For $u=g_E-w_E$ use
$$
 v'(n)=
 \begin{cases}
 v(2n)-v(n),&2\in E,\\
 v(2n),&2\notin E .
 \end{cases}
$$
In the first case $g_E(2n)=2g_E(n)$ and $w_E(2n)=w_E(n)$, so $v'$
agrees with $g_E(n)$ on $[i,\lfloor H_E k/2\rfloor]$. In the second
case $g_E(2n)=h_2(n)g_E(n)$ and $w_E(2n)=0$, so $v'$ agrees with
$h_2(n)g_E(n)$ there. The decimation $v(2n)$ has translate dimension
at most $d(v)$ by restriction to even arguments.

Thus in every case there is a periodic sequence $v_0$ with
$d(v_0)\le 2k$, agreeing on $[i,Z]$, $Z=\lfloor H_E k/2\rfloor$,
with a function $f$ equal to $g_E$ or $h_2g_E$. It is nonzero by the
choice of characteristic. For every $p_j$ we have
$f(p_j n)=h_{p_j}(n)f(n)$. For $p=p_1$ the identity for $v_0$
holds on $[i,\lfloor Z/p\rfloor]$, containing at least
$2k(p+1)$ integers since $Z\ge 15p(p+1)k$. It propagates everywhere.
By descending induction we now have $v_0(n)=f(n)$ also for
$1\le n<i$, using $pn\le Z$ and the invertibility of $h_p(n)$.

After multiplying by the first $j$ functions $h_{p_s}$, the resulting
sequence has dimension at most $2k/D_j$ and agrees on $[1,Z]$
with $f$ times the same product. For $p=p_{j+1}$ every earlier
$h_{p_s}$ is unchanged by multiplying the argument by $p$.
We can propagate the new identity since
$Z\ge 2kp(p+1)/D_j$, and apply the dimension reduction again.
When $D_j>2k$ this is impossible for a nonzero sequence. This proves
rank in the chosen field and hence rational rank.

### 2.2. Row volume

Use [the finite mean-square proof](short-distance.md#1-finite-mean-square-approximation)
with the numerator $\mu(d)$ of the divisor coefficients replaced by
$\mu(d)\mathbf1_{(d,P_E)=1}$. The Möbius function in the **inversion**
of Ramanujan sums remains unchanged. More explicitly, for
$\alpha_d=\mu(d)\mathbf1_{(d,P_E)=1}$ and
$\beta_q=\sum_{q\mid d}\alpha_d/d^2$ summed over multiples $d$,
$|\beta_q|\le\zeta(2)/q^2$ and
$\sum_{d\mid q}\mu(q/d)\beta_q=\alpha_d/d^2$ summed over
multiples $q$. These and $|\alpha_d|\le1$ are all that proof needs.
For $1\le D\le\sqrt Y$ it yields
$$
 \sum_{n\le Y}\left|
 g_E(n)/n-\sum_{q\le D}\beta_q c_q(n)\right|^2\ll Y/D^2
$$
uniformly in $E$, with $c_q$ the Ramanujan sums. Multiplying by $n$
and also allowing the bounded subtraction $w_E(n)$ gives a sum of
squared errors $\ll Y^3/D^2$. The approximating matrix has rank at
most $2\sum_{q\le D}\varphi(q)\le D(D+1)$. On taking
$D=\lfloor\sqrt j/2\rfloor$ for $j\ge16$, the span of the first
$j$ left singular vectors has a subspace of dimension at least
$j/2$ annihilating the approximation. The Frobenius norm bound on the error gives
$s_j\ll\sqrt k Y^{3/2}/j$ for the $j$-th largest singular value,
as in [the determinant proof](determinants.md#1-singular-values-and-row-volume).
For smaller $j$ the trivial bound suffices. Multiplication and
$k!\ge(k/e)^k$ prove (5).

## 3. Simultaneous separation at several bases

Take either $L_E(x)=\sum_{m\ge1}u(m)x^m$ as above. Let
$\mathcal B$ be any nonempty finite set of $s$ distinct integer
bases $b\ge2$, with $B=\prod_{b\in\mathcal B} b$.
For arbitrary integers $q_b\ge1$ put $\delta_b=\|q_b L_E(1/b)\|$.
There are absolute constants $c_1,C_1,C_2>0$ such that whenever
$B\ge C_1(1+H_E)^3$,
$$
 \boxed{\displaystyle
 \sum_{b\in\mathcal B}\log\left(
 q_b+b^{C_2 B/\sqrt{H_E}}\delta_b\right)
 \ \ge\ c_1 B/H_E^{3/2}.} \tag{6}
$$

We include the details of the approximation step extending
[the exact rational argument](determinants.md#3-a-product-bound-with-an-absolute-constant).
Write $H=H_E$. For an integer $k\ge s$ put
$N=H(k+s)+s$. On columns $0\le n\le N$ use the $k$ rows
$u(n+j)$ for $1\le j\le k$ and the $s$ integer rows
$$
 z_b(n)=b^n t_b-q_b\sum_{m=1}^n u(m)b^{n-m},
$$
where $t_b$ is a nearest integer to $q_b L_E(1/b)$. These rows are
independent. In fact let $T$ denote forward shift and set
$Q(x)=\prod_{b\in\mathcal B}(x-b)$. We have
$(T-b)z_b(n)=-q_b u(n+1)$. Applying $Q(T)$ to any dependence
with coefficients $c_j$ and $v_b$ gives a relation on $u(n+1)$
with polynomial
$$
 Q(x)\sum_{j=1}^k c_j x^{j-1}
   -\sum_b v_b q_b Q(x)/(x-b).
$$
The relation holds through $N-s=H(k+s)$ and has degree $<k+s$.
By (4) this polynomial vanishes. Evaluation at each $b$ gives
$v_b=0$, then all $c_j=0$.

Choose a nonzero square minor of the $k+s$ rows. Its absolute
determinant is at least one. Subtract $q_b\sum_{j=1}^k b^{-j}u(n+j)$
from $z_b$. The absolute value of the remaining entry is at most
$$
 b^N\delta_b + q_b b^{-k}(N+k+2),
$$
since $0\le u(m)\le m$. Use (5) on the first $k$ rows, and the
Euclidean norms of the last $s$ rows after subtraction for the
remaining factors in the determinant. As $N+k\le4Hk$, this proves
for an absolute $C_3\ge1$
$$
 \sum_b\log(q_b+b^{N+k}\delta_b)
 \ge k\log\frac{B}{C_3 H^{3/2}k}
          -s\log\big(C_3 (Hk)^{3/2}\big).
 \tag{7}
$$
Take $k=\lfloor B/(2C_3 H^{3/2})\rfloor$. For $B\ge C_1(1+H)^3$
with $C_1$ sufficiently large, $k\gg B/H^{3/2}\gg\sqrt B$ and
$s\le\log_2 B\le k$. The last loss in (7) is $O((\log B)^2)=o(k)$
uniformly. The positive term is at least $k\log2$ and
$N+k\ll B/\sqrt H$. This proves (6).

## 4. Application to omissions

With $E=\{p\}$ and $\mathcal B=\{2^p\}$ we have $H_E\ll1$.
Use (3) to identify $\delta_b$ with the norm on the left of (1).
If $\log q\le c2^p$ for a sufficiently small absolute $c$, then
the other summand in the logarithm in (6) must be at least one.
This proves (1).

A choice of $k$ in (7) depending on $q$ gives the sharper statement
$$
 \left\|q(s_{\{p\}}^{(i)}-S)\right\|
 \ge \exp\left(-C_5\frac{p\,l}{\log(b/l)}\right),
 \qquad b=2^p,\quad l=\log(bq),\quad q\le\exp(cb)
$$
for a sufficiently small absolute $c$ and all sufficiently large $p$.
Indeed put $u=b/l$ and $k=\lceil 4l/\log u\rceil$.
We can ensure $u$ exceeds any prescribed absolute constant by
choosing $c$ small and then taking $p$ large.
Since $\log u\le l$ we have $k\le5l/\log u$, and
$$
 \log\frac b{C_3 H_E^{3/2} k}
 \ge \log\frac{u\log u}{5C_3 H_E^{3/2}}
 \ge \tfrac34\log u .
$$
Thus (7) gives $\log(q+b^{N+k}\delta_b)\ge 3l-O(\log l)\ge2l$.
In particular $\delta_b\ge b^{-N-k}$, proving the estimate since
$N+k\ll k$. If $\log q\le b^{1-\epsilon}$, then
$\log u\ge(\epsilon/2)\log b$ for large $p$, as needed.

For (2) use $\mathcal B=\{2^d:d\mid P\}$. Then its product $B$
is as stated there, $s=2^r$, and $B\ge C_1(1+H_E)^3$ for all
sufficiently large $P$, since $H_E\ll h^2$ and $r\le\log_2 P$.
If all subset values are rational, define for $H'\subseteq E$
$$
 q_{2^{P_{H'}}}=\operatorname{lcm}
   \big(2,\ Q_{E\setminus J}:J\subseteq H'\big).
$$
Then $\delta_b=0$ by (3), so (6) bounds the sum of logarithms of
these least common multiples below by $\gg B/h^3$.
Each is at most twice the overall least common multiple, proving
(2) after absorbing $2^r\log2$. Alternatively if $D_J$ denotes the
denominator of $L_J(1/2)$ itself, the same argument gives
$$
 \sum_{J\subseteq E}2^{|J|}\log D_J\gg B/h^3 .
$$
Indeed $D_J$ occurs for all $H'$ containing $E\setminus J$.

One simultaneous approximation form requires no rational values.
Given any even integer $q\ge2$ put
$\Delta=\max_{J\subseteq E}\|q s_J^{(i)}\|$. By (3),
$\delta_b\le 2^r\Delta$ for the common multiplier $q_b=q$.
Using $b\le2^P$ and $H_E\ll h^2$ in (6) gives absolute $c_4,C_4>0$
with
$$
 q+2^r\exp(C_4 P B)\Delta
      \ge \exp\left(c_4 B/(2^r h^3)\right)
$$
for all sufficiently large $P$. In these estimates the product
of bases matters. Using only the single largest base in (3)
would replace $2^{\sigma_1(P)}$ by $2^P$.

## 5. Separating the two normalizations

The coefficient identity from Section 1 gives
$$
 s_E^{(0)}-s_E^{(1)}
    =\sum_{\substack{m>1\\p\mid m\ \Rightarrow\ p\in E}} 2^{-m}.
 \tag{8}
$$
For nonempty finite $E$ this binary expansion has infinitely many
ones but at most $(1+\log_2 N)^r$ through position $N$, by counting
exponent tuples. Thus the number is irrational by failure of
eventual periodicity. The [binary digit theorem of Bailey, Borwein,
Crandall and Pomerance](https://www.davidhbailey.com/dhbpapers/algebraic.pdf)
gives $\gg_x N^{1/D}$ ones through position $N$ for every positive
algebraic irrational $x$ of degree $D$ and all sufficiently large
$N$. This proves transcendence of (8).

For $E=\{p\}$ the difference is $H_p(1/2)-1/2$ with
$H_p(x)=\sum_{j\ge0}x^{p^j}$. These $H_p$ are $p$-Mahler functions
over $\mathbb Q$ since
$$
 x^{p-1}(H_p(x)-H_p(x^p))=H_p(x^p)-H_p(x^{p^2}).
$$
They converge at $1/2$ and take irrational values there by the
digit argument. The primes are pairwise multiplicatively independent.
Thus [Adamczewski and Faverjon, Theorem 1.1(ii)](https://adamczewski.perso.math.cnrs.fr/MahlerFiniteAutomata_Final.pdf#page=4)
with ground field $\mathbb Q$ proves algebraic independence of the
$H_p(1/2)$, hence of all the differences in (8) for singletons.

Finally let $K=\overline{\mathbb Q}(S)$. A maximal subset of these
differences algebraically independent over $K$ omits at most one
prime. Otherwise two omitted differences would be algebraic over
$K$ and some finite number $m$ of retained differences, giving
transcendence degree at most $m+1$ over $\overline{\mathbb Q}$ for
$m+2$ independent numbers. If $S$ is algebraic the same reasoning
permits no omission.

For completeness, the two candidate values at each retained prime
have an independent selection over $K$. In any finite family of $t$
pairs, every $j$ of the pairs together have transcendence degree at
least $j$, since they contain their $j$ differences in the field
they generate. This condition suffices by induction. For $t=1$
choose a transcendental element. If a proper nonempty subfamily of
$j$ pairs has degree exactly $j$, make an independent choice there.
The whole subfamily is algebraic over the chosen elements, and
after adjoining it to $K$ the remaining pairs satisfy the same
condition by additivity of transcendence degree. Apply induction.
If there is no such subfamily, take any transcendental element
from the first pair and adjoin it to $K$. Every nonempty subfamily
of the remaining pairs had degree at least one more than its size
and loses at most one, so induction again applies. For a countable
sequence of pairs take independent selections on longer and longer
initial segments and successively pass to infinite subsequences
constant on each first segment. The resulting selection has every
finite part independent, as claimed.

The argument does not choose a specific normalization for any prime.
In particular it gives no algebraic independence assertion for the
unomitted number $S$ itself.
