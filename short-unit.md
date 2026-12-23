# An irrationality test on two positions a triple logarithm apart

Let $S=\sum_{n\ge1}2^{-n}\varphi(n)$ and put
$$
 a_n=\varphi(n)/2,\qquad s_n=\sum_{u\ge1}2^{-u}a_{n+u},\qquad
 A_m(n)=\sum_{u=0}^{m-1}2^u a_{n-u}\pmod{2^m}.
$$
Write $\|x\|$ for distance to an integer, $\ell=\lceil\log_2 X\rceil$
and $L=\ln\ln\ln X$.

**Theorem.** For any fixed positive integer $F$ the following are
equivalent.

1. $S$ is irrational.
2. For each integer $d\ge2$ there exist constants $C,B$ such
   that at unbounded integer scales $X$ some $e,f\in[2.4X,2.7X]$
   and $m$ satisfy
   $$
    \begin{gathered}
       0<|e-f|\le C L,\qquad F\mid e-f,\qquad
                         \ell-B\le m\le\ell-d,\\
       \frac{|s_e-s_f|}{2^m}\le 2^{-d-2},\qquad
       \left\|\frac{A_m(e)-A_m(f)}{2^m}-\frac12\right\|\le 2^{-d}.
                                                               \tag{1}
    \end{gathered}
   $$

One may replace $d$ in the upper bound on $m$ by any fixed $s\ge1$.
The width $B-s$ can be chosen as a function of $F,d$ alone.
For a version without these constants let $G(X)\to\infty$
arbitrarily slowly. It suffices and is necessary to find a sequence
with $0<|e-f|\le G(X)L$, $F\mid e-f$, $m\ge\ell-G(X)$ and
$\ell-m\to\infty$ on which both errors in (1) tend to zero.
This follows by diagonalization and the same rational lower bound.

As in the [unit pair test](unit-pairs.md), there are
$\gg X/\ln X$ choices of $K\in[X,1.05X]$ with $e-K$ prime
$3\bmod4$ and $a_{f-K}$ even by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
The current pairing with coefficients $+1,-1$ is odd, both
positions are legal, and $W_K(e-K),W_K(f-K)$ reduce to the
stated labels. The midpoints in (1) are approximate.

The [earlier criterion](unit-pairs.md) allows a saving of order
$\sqrt{\ln X}$ bits below $\ell$ at a gap up to $X^\eta$.
Here we reduce the gap by keeping the saving fixed for each
accuracy. The proof uses the freedom to make selected Euler
products arbitrarily small in a fixed pattern.

## 1. Setting finitely many normalized totients

Write $f(n)=\varphi(n)/n$ and
$$
                  V_n=\frac{2s_n}n
                     =\sum_{u\ge1}2^{-u} f(n+u)+O(1/X)
$$
for $n\asymp X$, since $\sum u2^{-u}=2$.

Fix integers $Q,J\ge1$, an accuracy $\lambda>0$ and a
set $E\subset[1,J]\cap\mathbb Z$. Suppose every prime through
$|E|$ divides $Q$. Prescribe $x_u\in[0,1]$ on $E$, zero on
the other shifts. Take any residue $a\bmod Q$ with
$(a+u,Q)=1$ on $E$. There is a constant $C_0$, uniform in
the prescribed real numbers and the residue, such that in
**every** interval of $\lceil C_0 L\rceil$ integers inside
$[2X,3X]$ there is an $n\equiv a\bmod Q$ with
$$
             |f(n+u)-x_u|<\lambda\qquad(1\le u\le J).          \tag{2}
$$

Set $n$ modulo all primes up to a large fixed $Y_0>J$ including
the prime factors of $Q$. At each new prime $p$ avoid the shifts
of $E$, possible since $|E|<p$.
Thus the products on $E$ still equal one.
Take $Y_0$ large enough that $1/Y_0<\lambda/4$.
Use successive primes beyond $Y_0$, assigning each to one shift
$u$ by $n\equiv-u$ until the product at that shift is within
$\lambda/3$ of its target. Each prime hits only its own shift.
At a crossing the change is at most $1/Y_0$, and for a zero
target stop once the product falls below $\lambda/3$.
The divergence of the prime reciprocal sum gives a finite
upper cutoff $Y$ independent of the targets, by allowing a
whole interval with product below $\lambda/4$ per shift.
Unused primes through $Y$ can avoid all $J$ shifts.

This leaves a class modulo $M=\mathrm{lcm}(Q,\prod_{p\le Y}p)$.
Among $N$ consecutive members of this progression in the
interval, the mean loss per shift from primes above $Y$ is
$$
   \frac1N\sum_n\sum_{\substack{p>Y\\p\mid n+u}}\frac1p
                           \ll \frac1Y+\frac{1+L}N .            \tag{3}
$$
Indeed each prime through $N$ hits at most $2N/p$ times since
$p\nmid M$ for $p>Y$. Each larger prime hits at most once and
divides a product of size at most $(4X)^N$. Primes above
$(N\ln(4X))^2$ have total cost $o(1)$ before division by $N$
by counting distinct prime factors. Smaller ones above $N$
contribute at most $L+O(1)$ by Mertens since $N=O(L)$ for fixed
$C_0$. This is the [short interval estimate](short-tail-windows.md#1-uniform-comparison-with-independent-residues)
within the progression. Choose $Y$ large in terms of $J,\lambda$,
then $C_0$ large compared with $M$ so the sum of the $J$ mean
losses is below $\lambda/2$. One member has total loss below
$\lambda/2$, proving (2).

## 2. What the absence of a pair implies

Take $d,F,s$ fixed. We set an integer $W>0$ below depending
only on $d,F$. Write
$$
    m_1=\ell-s,\qquad m_0=m_1-W,\qquad B=s+W,\qquad
    \tau=2^{-B-d-8}.
$$
Let $I$ be the interval of $3N$ digit indices beginning at
$\lfloor2.5X\rfloor$ with $N=\lceil C_1L\rceil$ for a sufficiently
large fixed $C_1$. Put $b_i=\lfloor2^i S\rfloor\bmod2$
and $P=F2^d$. Assume there is no pair satisfying (1)
with the modified precision range $m_0\le m\le m_1$,
using $e,f\in I+m$ and gap at most $3N$. Then for any such
$m$ and $i,i'\in I$ we have
$$
 \left.
 \begin{aligned}
   i&\equiv i'\pmod F,\\
   (b_{i+1},\ldots,b_{i+d})&=(b_{i'+1},\ldots,b_{i'+d}),\\
   |V_{i+m}-V_{i'+m}|&\le 4\tau
 \end{aligned}
 \right\}\quad\Longrightarrow\quad b_i=b_{i'}.                 \tag{4}
$$
Indeed $s_n=nV_n/2$, so the real tail difference is at most
$6X\tau+O(N)\le 2^{m-d-2}$ for large $X$. If the digits
disagreed, the next $d$ matching digits would give a difference
within $2^{-d-1}$ of a half modulo one for $2^{i-1}S$ and
$2^{i'-1}S$. The identity
$$
             A_m(i+m)/2^m\equiv 2^{i-1}S-s_{i+m}/2^m\pmod1
$$
then gives both bounds in (1), a contradiction.

On any interval $[j,j+R+P]$ inside $I$ where
$V_{i+m_1}\le\tau$ throughout, the digits on $[j,j+R]$
therefore coincide with a periodic sequence of period at most $P$.
Use the $P$ possible states
$(i\bmod F,b_{i+1},\ldots,b_{i+d})$. By (4) each state encountered
has a unique preceding digit and hence a unique predecessor
state. Reading from the right, after $P$ moves we are on a
cycle. This proves the assertion for any positive $R$.

## 3. A finite list of periodic possibilities

Assume the first $N$ digits of $I$ have no period at most $P$.
Fix $R$ sufficiently large as specified below. List all binary
sequences on the integers of period at most $P$ that agree with
the digits on some $[j,j+R]\subset I$ starting in the last
third of $I$. Include the phase in absolute coordinates.
There are at most $A=\sum_{p=1}^P2^p$ such sequences.

For each sequence $z^{(t)}$ on the list choose one occurrence.
Since the first third has no such period there is a last
disagreement $i_t$ before this occurrence, inside $I$. Then
$$
          b_{i_t}\ne z^{(t)}_{i_t},\qquad
          b_{i_t+u}=z^{(t)}_{i_t+u}\quad(1\le u\le d)           \tag{5}
$$
when $R\ge d$. The construction also allows an empty list.

We shall compare these disagreements to a new periodic interval,
using positions $j+h_t$ inside it. The targets must be small
enough for a single totient to supply them.

Take $Q$ divisible by $F$, all integers through $P$ and all
primes through $A$, with no other prime divisors.
Choose a positive integer $c_*$ divisible by $Q$ such that
$$
       f(c_*+u)\le 1/16\qquad (1\le u\le4).
$$
Use disjoint sets of primes larger than $\max(A,4)$ whose Euler
products are at most $1/16$, making $c_*+u$ divisible by the
corresponding product of primes. Let $M_*$ be $Q$ times all the
new primes. These inequalities hold for every positive integer
congruent to $c_*$ modulo $M_*$. For every $t$ choose
$m_0\le m_t<m_0+M_*$ with $i_t+m_t\equiv c_*\bmod M_*$.
Consequently
$$
  i_t+m_t\equiv0\bmod Q,\qquad v_t=V_{i_t+m_t}<1/4             \tag{6}
$$
by bounding the first four terms and their geometric remainder.

Order the entries so $v_1\ge v_2\ge\cdots\ge v_r$. Choose
nonnegative offsets $h_t$ in that order with
$$
     h_t\equiv i_t\pmod Q,\quad h_{t+1}-h_t\ge M_*+2,\qquad
     h_t+d\le R .
$$
This can always be done with
$R=(A+1)(M_*+Q+3)+d$, by taking the first available representative
at each step. Set $W=R+M_*+3$ as promised. These constants
depend on $d,F$ alone. The earlier sampling sites, relative to
$j+m_0$, are $D_t=h_t+m_t-m_0$.
They are nonnegative, strictly increasing and satisfy $D_t+1<W$.
We will choose $j\equiv0\bmod Q$. Then $j+h_t$ is in the same
phase as $i_t$ for every possible period and
$j+h_t+m_t+1\equiv1\bmod Q$.

## 4. Setting all the targets at once

Put $n=j+m_0$. At the shifts $D_t+1$ of $n$ prescribe
$$
 x_{D_t+1}=
 \begin{cases}
   2(v_t-2^{D_t-D_{t+1}}v_{t+1}),& t<r,\\
   2v_r,&t=r .
 \end{cases}                                                   \tag{7}
$$
These numbers lie in $[0,1/2]$ by the ordering and (6).
Prescribe zero at all other shifts through
$J=W+R+P+\lceil\log_2(16/\tau)\rceil$.
These real numbers have exactly the desired discounted sums.
In the sum beginning after $D_t$ the subtracted term cancels
the contribution from the next site, giving
$$
          \sum_{u>D_t}2^{D_t-u}x_u=v_t
$$
with $x_u=0$ beyond $J$. The sums beginning at or beyond $W$
are zero.

Apply (2) with accuracy $\tau/4$ to $n\equiv m_0\bmod Q$,
taking $j$ in the first half of the last third of $I$.
This is possible for $C_1$ sufficiently large, since the
prescriptions have at most $A$ exceptional shifts and all of
them satisfy the coprimality condition by (6). The constants
are uniform even though the targets depend on $X$. Taking
the maximum over the finitely many choices of $E$ fixes $C_1$
in advance. The geometric remainder and the $O(1/X)$
normalization error now give
$$
 |V_{j+h_t+m_t}-v_t|\le\tau,\qquad
 V_{j+u+m_1}\le\tau\quad(0\le u\le R+P).
$$

By Section 2 the digits on $[j,j+R]$ agree with a periodic
sequence of period at most $P$. This sequence must be on our list.
Take its index $t$. Then (5), the phase alignment and the bound
$h_t+d\le R$ give a disagreement at $i_t,j+h_t$ followed by
$d$ agreements. The corresponding comparison at $m_t$ contradicts
(4). Thus the absence of a pair forces a short period on the
first $N$ digits of $I$.

## 5. Closing the equivalence

If the first $N$ digits had period at most $P$ for every large
integer $X$, successive intervals would overlap in at least $2P$
digits, since the starting index changes by at most three.
The periodic extensions would therefore coincide by the
[overlap argument](prescribed-pair.md#2-walking-backward-from-any-endpoint).
This would give eventual periodicity and rational $S$. Hence
irrationality supplies unbounded scales of the type needed
in Section 3. Taking $C=4C_1$ proves (1).

Conversely, if $S$ is rational with odd denominator part $q$,
then $q s_n$ is integral at all sufficiently large $n$.
The identity in Section 2 implies that
$q(A_m(e)-A_m(f)+s_e-s_f)$ is an integer multiple of $2^m$.
At a pair in (1) its normalized distance to $q/2$ modulo one
is at most $q(2^{-d}+2^{-d-2})$. Since $q$ is odd this is
impossible for sufficiently large fixed $d$. This proves the
converse.
