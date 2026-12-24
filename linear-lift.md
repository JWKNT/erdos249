# Linear precision inside a sparse binary expansion

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$,
$W_i=2a_i+a_{i+1}$ and $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
Write $P,T,W,A$ for sums of $P_{i-1},T_i,W_i,a_i$ against
signed rows. Thus
$$
             P_{i-1}+T_i=2^{i-2}(S-3/4).
$$
For integer scales $X$, centers $i$ and depth $K$ write
$F_r(y)=\sum_i y_i a_{i-1-K+r}$. All rows constructed here are
balanced ternary rows, meaning distinct sites with unit signs
of total sum zero.

## 1. Consequences for the full series

The alternative in [lift gaps](lift-gaps.md) is
$$
 q(S-3/4)=B+\sum_j r_j2^{-n_j},
 \qquad n_{j+1}\ge (9/8)n_j-O(\log n_j),                      \tag{1}
$$
with $B$ an integer, $q$ a fixed odd positive integer and $r_j$
bounded odd integers of either sign. The $n_j$ are strictly
increasing positive integers. If the sum is infinite it is
irrational, since after multiplying by $2^{n_j}$ the nonzero
tail tends to zero. Below, (1) refers to the infinite case.

1. Under (1), on unbounded scales, at **every** entering level
   $2\le h\le\lfloor X/5\rfloor$ there are rows on
   $[2.4X,2.7X]$ of bounded support with
   $$
         W=0,\quad A=1,\quad 1+v_2(P)=h,\quad
         F_0=1,\quad 0<|T|\le 2^{-.02X}.                     \tag{2}
   $$
   Both signs are attainable, simultaneously in the sense of
   separate rows at a common depth. One can use a fraction
   $1-\rho$ of depths in $[X,1.03X]$ and prescribe
   $F_1=\cdots=F_D=0$ for any fixed $D$ and $0<\rho<1$.
   The bounds on support here can be taken independent of
   $q$ and the $r_j$ for sufficiently large scales.
   Section 3 gives a larger family with prescribed sparse masks.
2. In the one-bit lift problem on $[2.4X,2.7X]$, allow
   $M=2^m$ with $M/X\to\infty$ and $m\le X-1$.
   If two-row certificates of bounded support do not exist along
   any unbounded sequence, then either $S$ is rational or (1)
   holds with
   $$
                 \liminf_j n_{j+1}/n_j\ge 8/7 .              \tag{3}
   $$
   If (1) holds with the liminf strictly greater than $8/7$,
   every fixed-support system lifts eventually along every
   such sequence. The sufficiency in Section 5 is slightly
   sharper and works even for unrestricted $m$.
3. If instead one permits any fixed interval $[aX,bX]$ with
   $2<a<b<3$, the absence of such certificates throughout
   forces the liminf to be at least **two** in the irrational
   case. Conversely a liminf of at least two gives consistent lifts on
   every such fixed interval, by Section 5.

To recall the lift test, take the rows with $W=0$, $A=1$,
$M\mid P$ and ask whether the residues of $P_{i-1}$ modulo $M$
can be lifted to residues modulo $2M$ so that all these relations
remain zero. A two-row certificate consists of two such rows
with the same support and opposite values of $P/M\bmod 2$.
Any bit changes affect them identically. These certificates
alone prove irrationality when they exist at unbounded scales
as above. For rational $S$ with odd denominator part $q$, the
actual prefixes solve the system eventually, since
$q(P+T)\in2M\mathbb Z$ and $|qT|=O_q(X)=o(M)$ on bounded rows.

In particular, there is a dichotomy equivalent to irrationality
at bounded support. One can either find two-row certificates along a
sequence already at $M\le X^2$, $M/X\to\infty$, or obtain rows
as in (2) with $h=\lfloor X/5\rfloor$ at unbounded scales. Indeed the
absence of the first option gives (1) for irrational $S$ by
[lift gaps, §4](lift-gaps.md#4-one-exceptional-zone-per-proportional-interval).
Rationality precludes either option by the same divisibility.
This does not prove that either occurs for the totient series.

## 2. Corrections on an interval with few prefix residues

Put
$$
 C_j=B2^{n_j}+\sum_{l\le j}r_l2^{n_j-n_l},\qquad
 R_j=\sum_{l>j} r_l2^{-n_l}.
$$
Then $C_j$ is odd, $R_j=(r_{j+1}+o(1))2^{-n_{j+1}}$, and
$$
       q(P_{i-1}+T_i)=C_j2^{i-2-n_j}+2^{i-2}R_j.              \tag{4}
$$
Suppose a **fixed proportional** interval $J=[cX,dX]$ with
$2<c<d<3$ has
$$
        n_j+2+m\le i\le n_{j+1}-\epsilon X
                         \qquad(i\in J)                       \tag{5}
$$
for some fixed $\epsilon>0$. Then $qP_{i-1}\bmod M$ has an
integer representative of size $O_q(X)$ on $J$, by (4).
Consequently sums of any bounded number of prefix labels modulo
$M$ have $O_q(X)$ possible values, even for linear $m$.

We need this consequence of the multiplicative interpolation
in [strict midpoint, §§3–5](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts).
Fix $D\ge0$, $0<\rho<1$ and a fixed interval of depths
$[X,(1+\eta)X]$ with $0<\eta\le .03$. At a fraction at least
$1-\rho$ of those depths we may prescribe
$$
  P(y)\equiv-j_0\pmod M,\qquad A(y)=a_0,\quad
  \sum_i y_i a_{i+1}=a_1,\qquad F_r(y)=f_r\quad(0\le r\le D)
                                                                    \tag{6}
$$
with all requested integers of size at most $C X$, on a balanced
ternary row of bounded support in $J$. We can preclude any
sufficiently small fixed multiple of $X/\ln X$ sites. The depth
set is independent of the excluded sites and targets.

Here are details on adaptation of that proof.

* Use its balanced interpolation on the list
  $\{-K-1,\ldots,-K+D\}\cup\{0,1,2\}$, inside the middle
  half of $J$. In the [underlying projection](gap-lift.md#2-choosing-the-shifts-and-obtaining-integer-corrections)
  take the ratio $Nr/E$ of progression length times step
  to initial prime $E$ as small as needed in terms of $d-c$.
  Restrict the nominal parameter $Pl/e_0$ there to the middle
  quarter of $J$. The displayed formula for $M_x(l)$ in that
  proof differs from $Pl/e_0$ by $O(NrX/E)+O_P(1)$.
  All shifted arguments remain comparable to $X$, and the
  reduced prime progressions have fixed moduli and intervals
  of length $\gg X$. The bounded prime difference and residue
  corrections therefore apply, with constants depending on
  $J$ through $c,d$. Avoiding the finitely many bad classes of
  $K$ still costs at most a fraction $\rho$ on this fixed
  depth interval by choosing the primes sufficiently large.
* On a formal pulse $2[i]-[i+1]$ the prefix equals $-a_i$.
  For the underlying integer combination prescribe the shift-zero
  total $j_0$, then choose the next two totals recursively so
  twice one minus the next gives $a_0,a_1$. Start the negative
  shift list with total zero and proceed in the same way for the
  $f_r$. This gives boundedly many signed copies with multiplicity,
  and total mass zero.
* To remove multiplicities, label each site by the $D+1$ current
  values, the two increments and the prefix modulo $M$. Sums
  over any fixed $k$ sites take $O_{q,k,D}(X^{D+4})$ values by
  (5). The [replacement lemma](sparse-interpolation.md#1-a-replacement-lemma)
  with $k>D+4$ excludes $o(X/\ln X)$ bad sites even for a fixed
  blocking allowance sufficient for all the copies. Avoid bad
  and forbidden sites and their predecessors in the interpolation,
  and replace every signed copy on fresh sites. This proves (6).
  The size of $q$ affects only the required threshold on $X$.

By applying (6) successively with enlarged exclusions, targets
of size $O(lX)$ cost $O(l)$ sites whenever $1\le l\le c_0X/\ln X$
and $c_0$ is small enough. Indeed split each coordinate into $l$
pieces of size $O(X)$, using disjoint corrections.

## 3. Prescribing masks at one fifth of the scale

Under (1) take $X=\lfloor n_j/2.42\rfloor$, $m=\lfloor X/5\rfloor$.
Then
$$
 n_j=2.42X+O(1),\quad n_{j+1}\ge 2.7225 X-O(\log X),\quad
                  n_j-n_{j-1}>m
$$
eventually. In particular $C_j\equiv r_j\bmod M$.
The interval $J=[2.63X,2.66X]$ satisfies (5).

For any $0\le V<M$ having $l\le c_0 X/\ln X$ ones in binary,
we obtain a row on $[2.4X,2.7X]$ with $O(1+l)$ signs such that
$$
 \begin{gathered}
   qP(y)\equiv r_j V\pmod M,\qquad W(y)=0,\qquad A(y)=1,\\
   F_0(y)=1,\quad F_1(y)=\cdots=F_D(y)=0,\qquad
                        0<|T(y)|\le 2^{-.02X}.
 \end{gathered}                                                 \tag{7}
$$
Use the same depths as in Section 2 with $\eta=.03$.
In particular, every singleton mask $V=2^{h-1}$ with $h\ge2$ gives the
prescribed level in (2), with successive levels $h,1,h+2$
by the recurrence. All physical sites $i-1-K$ are legal
through these three steps.

Let $p$ denote the order of two modulo $q$, with $p=1$ if
$q=1$. Start with a balanced row $z$. For every one-bit
position $r$ of $V$, starting at zero, include $[n_j+2+r]$
and subtract a fresh $[v_r]$ with
$$
  2.67X\le v_r\le 2.68X,\qquad v_r\equiv n_j+2+r\pmod p.
$$
There are enough choices since $p$ is fixed. Also add
$\pm([w+p]-[w])$ with $w=\lfloor2.69X\rfloor$.
Then
$$
        U(z)=\sum_i z_i2^{i-2-n_j}
                  \equiv V\pmod M,\qquad q\mid U(z).
$$
The same $U$ is defined for any vector on these sites and $J$.
By (4) the integer
$$
                   j_0=P(z)-C_j U(z)/q
$$
has size $O((l+1)X)$, since the contribution of $R_j$ is
exponentially small. Use (6) to add a correction with prefix
$-j_0\bmod M$ and the required adjustments to the two increments
and current values. This gives the congruence and all exact
coordinates in (7).

For the result $y$, $qP(y)-C_j U(y)$ is a multiple of $M$
because the correction sites have exponent at least $m$.
It has size $O_q((l+1)X)$ by (4), hence vanishes. Thus
$$
                  qT(y)=R_j\sum_i y_i2^{i-2}.                 \tag{8}
$$
The binary sum has the sign at $w+p$ and size comparable to
$2^{w+p}$ since the other terms apart from $w$ are all at least
$.009X$ positions earlier. Consequently
$|T(y)|\asymp_{q,(r_j)}2^{w+p-n_{j+1}}$, proving the asserted
bound and either sign. In particular (2) gives exponentially
small **absolute** as well as normalized endpoint errors.

## 4. Using two successive digits

Let $2<a<b<3$, $I=[aX,bX]\cap\mathbb Z$, and write
$\omega=b-a$. Suppose (1) holds with
$$
             \sigma=\liminf n_{j+1}/n_j
                      <\frac{a}{a-\omega}.                     \tag{9}
$$
We obtain a two-row certificate on $I$ with $m$ proportional
to $X$ and both rows having nonzero absolute tail error
$\le2^{-cX}$ for some fixed $c>0$. Each row can have the
current prescriptions of (7), simultaneously at the same
depth. The support bound may depend on $a,b,\sigma,D,\rho$.

Take $j$ tending to infinity with $n_{j+1}/n_j\to\sigma$.
Choose constants
$$
 \frac a\sigma<\lambda<\min\left(a,\frac{\omega}{\sigma-1}\right),
 \qquad a-\lambda<\beta<\min(b-\lambda\sigma,\lambda(\sigma-1)).
$$
The choices exist by (9). Put $X=\lfloor n_j/\lambda\rfloor$,
$m=\lfloor\beta X\rfloor$, $u_l=n_l+2+m$. We have
$0<\beta<\omega<1$, and
$$
               aX<u_j<n_{j+1}<u_{j+1}<bX
$$
with all gaps proportional to $X$. Also
$n_{j+2}-n_{j+1}\ge(\sigma-1-o(1))n_{j+1}$,
so $n_{j+2}-u_{j+1}\gg X$. Take any fixed proportional
interval $J$ strictly between $u_j$ and $n_{j+1}$ with linear
margins, using their limits after division by $X$. Use
$0<\eta\le.03$ with $2(1+\eta)<a$ for the depths in (6).

For $l=j,j+1$ start with the disjoint rows
$$
             z_l=[u_l-1+p]-[u_l-1]
$$
where $p$ again denotes the order modulo $q$. By (4) with
index $l$,
$$
       (P+T)(z_l)=\frac{C_l(2^p-1)}q\cdot\frac M2
                           +O(2^{-cX}).
$$
The coefficient of $M/2$ is an odd integer. Thus $P(z_l)$
differs from an odd multiple of $M/2$ by an integer $j_l=O(X)$.
Apply (6) on disjoint fresh sites to give corrections with
prefix $-j_l\bmod M$. Set $W=0$ on both resulting rows $v_j,v_{j+1}$.
Use the other coordinates to give $A=F_0=1$ on $v_j$,
$A=F_0=0$ on $v_{j+1}$, and the remaining $F_r=0$ on both.

Each correction $y$ satisfies
$q(P+T)(y)\in M\mathbb Z+O(2^{-cX})$ by (4) and (5).
Hence $qT(v_l)\in M\mathbb Z+O(2^{-cX})$, and the multiple
of $M$ vanishes as $|T(v_l)|=O(X)$. Now
$v_j+v_{j+1}$ and $v_j-v_{j+1}$ are the desired rows. Their
prefixes differ by $M\bmod 2M$ and their supports coincide.
Their absolute tail errors are exponentially small, and cannot
be zero since $S$ is irrational and the signed binary sums in
(1) of [strict rank](strict-rank.md) do not vanish.
The row entering at level $m+1$ has levels $m+1,1,m+3$,
all visible and legal at the depths chosen.

For $a=2.4,b=2.7$ the threshold in (9) is $8/7$.
Combining with the preliminary alternative from lift gaps proves
(3). Taking $a$ arbitrarily close to two and $b$ to three gives
the threshold two in Section 1.

## 5. Why larger precision alone stops helping

Suppose $2\le a<b\le3$ and (1) holds with
$$
       n_{j+1}\ge \frac{a}{a-\omega}n_j+
               \frac{\omega}{a-\omega}\log_2 n_j+\eta_j,
                         \qquad \eta_j\to+\infty.               \tag{10}
$$
Here $\omega=b-a$. For $M/X\to\infty$, with **no upper bound
on $m$**, the system on $I$ lifts eventually at every fixed
support bound. In fact changing at most one bit suffices for
all ternary rows of the given size with $M\mid P(y)$, even
without balance or increment constraints. In particular (10)
holds when the liminf of the ratios strictly exceeds the threshold.
This leaves the additive boundary of the threshold open.

Write $A_0=\lceil aX\rceil$, $B_0=\lfloor bX\rfloor$. Fix a
support bound $C$. Let $j$ be the last index with
$$
              k=A_0-2-n_j\ge \log_2 X+C_0
$$
for a sufficiently large fixed $C_0=C_0(q,C)$. Then
$$
 n_{j+1}>A_0-2-\log_2 X-C_0,\qquad
                 n_{j+1}-n_j-\omega X\to+\infty.              \tag{11}
$$
Indeed if $n_j<(a-\omega)X/2$, the claim follows with linear
margin from the first inequality. Otherwise $n_j\asymp X$ and
(10) gives
$$
 n_{j+1}-n_j\ge(\omega/a)n_{j+1}+
                 (\omega/a)\log_2 n_j+((a-\omega)/a)\eta_j.
$$
The logarithms cancel to bounded error. Also
$n_{j+2}>B_0-\log_2 X-O(1)$, by (10) or (11) applied to the
next gap.

For any row $y$ as above, set
$J(y)=\sum_i y_i 2^{i-A_0}$. By (4),
$$
          qP(y)=2^k C_j J(y)+R_j\sum_i y_i2^{i-2}-qT(y).
                                                                    \tag{12}
$$
The last two terms together have absolute value strictly below
$2^k$. Indeed the first error is $O_C(2^{B_0-2-n_{j+1}})=o(2^k)$
by (11), with constants also depending on the bound on $r_l$.
The second is $O(qCX)$ and fits by choice of $C_0$.

If $m\ge k$, this remainder is a multiple of $2^k$, hence zero.
Since $C_j$ is odd, $2^{m-k}\mid J(y)$. No position strictly
below $A_0+m-k$ can occur in the row, since its lowest occupied
binary power gives the valuation exactly. Consequently
$P(y)/M\equiv y_{A_0+m-k}\bmod2$, with a missing site interpreted
as zero. Flip only this bit if it belongs to $I$.

If $m<k$, the first term in (12) is already a multiple of $2M$.
Set $u=n_{j+1}+2+m$, and change the bit at $u$ if present,
giving lifted values $h_i=P_{i-1}-M1_{i=u}$. Then
$$
              qh(y)/M\equiv
                r_{j+1}\sum_{i<u}y_i2^{i-u}+o(1)\pmod2 .
$$
Indeed the terms after $j+1$ are $O(X)$ before dividing by $M$,
as is $qT(y)$, and the exponent-zero term is canceled by the
change since $q,r_{j+1}$ are odd. The left side is integral.
Every subsequential limit of the signed sum on the right is
a sum of at most $C$ distinct negative binary powers with signs,
by passing to a further subsequence and dropping terms tending
to zero. It is dyadic of absolute value strictly below one.
Fixing $r_{j+1}$ on this subsequence, its odd multiple is integral
only when it is zero. Thus the left side cannot be odd along
any subsequence. This completes the lift in both cases.

The reasoning in this section uses the sparse expansion and the
size of the coefficients. Sections 3 and 4 also use the particular
integer interpolation available for the Euler totients. Without
a proof excluding the remaining sparse regimes or forcing one of
the stated certificates, irrationality is still open.
