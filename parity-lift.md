# One measured bit and no coverage condition

Here the real forward constraint pays for reducing the prefix precision
in [the bit test](strict-bit.md) to **parity** or in
[the rank test](strict-rank.md) to **zero bits**. There is no
hypothesis that every individual site participates in a short
relation. We prove uniform participation by a binary expansion
with a prescribed leading digit.

An error tolerance $2^{-t}$ costs $O(t)$ signs, even if $t$ grows
arbitrarily slowly. Allowing one doubled site reduces the support to
an absolute constant. The linear dependence on $t$ for distinct sites
is necessary in a model with the same carry recurrence, as shown in
Section 6. That example is not a totient sequence. We do not know
how to force failure of the tests for the true totients.

## 1. Tests

Put $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$W_i=2a_i+a_{i+1}$, $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$ and
$S=\sum_{i\ge1}2^{-i}\varphi(i)$. Thus
$$
 2T_i-T_{i+1}=a_i,\qquad P_{i-1}+T_i=2^{i-2}(S-3/4).
 \tag{1}
$$
Use the letters $W,A,P,T$ for pairing rows with $W_i,a_i,P_{i-1},T_i$.
Let $I=[2.4X,2.7X]\cap\mathbb Z$, $I'=[2.41X,2.69X]\cap\mathbb Z$.
Use integer scales $X$ and any positive integers $t=t(X)\to\infty$
with $t\le\log_2 X$. Write $\delta=2^{-t}$. In the tests use
$\widehat T_i$ truncated after $t+3\lceil\log_2 X\rceil$ terms.
On rows of norm $O(t)$ the total error in this truncation is
$O(t\delta/X^2)=o(\delta)$.

For a sufficiently large absolute $C$, take all balanced ternary
rows on $I$ with
$$
   \|y\|_1\le Ct,\qquad W(y)=0,\qquad A(y)=1,\qquad
                 |\widehat T(y)|\le\delta .
 \tag{2}
$$
Balance means that the coefficients sum to zero.

* **No prefix.** Over $\mathbb Q$ or over $\mathbb F_2$ take the kernel
  of the matrix of all rows (2). Measure the dimension after restricting
  its vectors to $I'$. In either field the dimension is always two
  or three for large $X$. It equals two at unbounded scales if and only
  if $S$ is irrational.
* **One bit.** Keep only rows (2) with $P(y)$ even, using
  $p_i=a_{i-1}\bmod 2\in\{0,1\}$. Ask for bits $z_i$ such that
  $$
           \sum_i y_i z_i=\frac{\sum_i y_i p_i}{2}\pmod2
                      \quad\text{for every retained row}.         \tag{3}
  $$
  Inconsistency at unbounded scales is equivalent to irrationality.
  At each inconsistent scale at least one retained row has
  $P(y)\equiv2\pmod4$. Its three levels are $2,1,4$ and its signed
  normalized endpoint errors are identical, of magnitude at most
  $(1+o(1))\delta/4$.

The first test measures the dimension of a **projection** of the kernel.
It can be computed
as the full nullity minus the nullity on columns outside $I'$.
The second test does not use actual second bits. It asks whether
there is any lift of the parity column annihilating the rows modulo
four. If no such lift exists the true bits must fail, giving the
stated residue. The three labels are $P,2P+1,4P$, and the
corresponding tails $T,2T-1,4T$ by (1) and $W=0$.
The two dimensions reach two and (3) fails simultaneously at
unbounded scales in the irrational case.

Both results also hold with $Ct$ replaced by $C$ if one allows
one coefficient of absolute value two on a row and the rest
in $\{0,1,-1\}$. For that version (3) need only guarantee a
witness with the same coefficient allowance. In both versions one
may impose an additional **exact current pairing of one** on all
rows at each of a positive proportion of depths simultaneously,
as specified in Section 5.

## 2. Corrections and their values on a solution

Use $M=1$ for the dimension tests and $M=2$ for the lift test.
Let $g$ be any annihilator of the tested rows, over the field of
the test or over $\mathbb Z/4\mathbb Z$ in the lift test. In the
last case also require $g_i\equiv P_{i-1}\pmod2$. We use the following
correction fact with $h=t$ in the distinct-site version and $h=1$
in the other version. Constants in $O(h)$ may be arbitrary fixed
constants, with an output constant chosen afterwards.

**Corrections.** Given integer targets
$$
       d=O(h),\qquad w,a,j=O(hX)
$$
one can find a ternary row $u$ of norm $O(h)$ on $I'$ with
$$
 \sum_i u_i=d,\quad W(u)=w,\quad A(u)=a,\quad
 P(u)\equiv-j\pmod4,\quad |T(u)-j|\le\delta/1000 .
 \tag{4}
$$
One can exclude any $O(h)$ sites beforehand.

For a mass-one piece first find a nonzero balanced ternary row $z$
of norm at most twelve on even sites of $I'$ such that
$W(z)=A(z)=0$, $4\mid P(z)$ and $|T(z)|\le\delta/(10^5(|d|+1))$.
Use sites with successors also in $I'$ and exclude forbidden sites
and their predecessors. Six-subset sums have $O(X^3(|d|+1)/\delta)$
records of $W,A,P\bmod4$ and the indicated tail bin, fewer than
the $\gg X^6$ subsets. Orient $z$ positively at a site $i$.
Then $2[i]-[i+1]-z$ is ternary, of mass one, with $T$ close to
$a_i$, $P\equiv-a_i\pmod4$, and the other targets $O(X)$.
Use $|d|$ disjoint pieces with the required sign, adjusting the
remaining targets by the actual integer coordinates and nominal
tail integers.

For the remaining mass-zero correction use
[integer correction, §3](sparse-precision.md#3-many-copies-of-one-correction)
with modulus four, error parameter $t+O(\log_2(h+2))$, and no
constraints on current positions (one may prescribe zeros at any
allowed depth). Prescribe the two increments as $a,w-2a$ for the
remaining targets and prescribe its integer tail target. Split into
$O(h)$ corrections on fresh sites so each target is $O(X)$.
The parameter called $k$ there is bounded since $t\le\log_2 X$,
and the exclusion allowance exceeds $O(h)$. The construction lies
in $[2.41X,2.59X]$. Take the error parameter large enough within
the indicated allowance that the sum of errors is $\le\delta/2000$.
This proves (4).

Here are two consequences, after increasing $C$ once by an absolute
factor for each use. These are the approximate versions of
[the unit-row argument](strict-rank.md#5-restriction-to-exact-unit-drops).

1. The functional $g$ kills every row of the allowed coefficient
   type and norm $O(h)$ satisfying balance, $W=0$, $M\mid P$ and
   $|T|\le\delta/4$, **regardless of $A$**. Indeed for two such
   rows of common $A=a$, append the same fresh correction of
   data $(0,0,1-a,0)$ in (4). Both resulting rows pass (2) and
   the $M$ test. Their $g$-values are therefore equal. Denote this
   common value by $v(a)$. Corrections $(0,0,a,0)$ provide
   representatives for every $|a|\le C_2 hX$ for any required
   fixed $C_2$. Adding disjoint representatives proves
   $v(a)+v(a')=v(a+a')$ inside the interval. Since $v(1)=0$,
   all these values vanish.
2. There are fixed scalars $u,v,w_0$ in the coefficient ring
   such that a row $y$ of the allowed type and norm $O(h)$ with
   $|T(y)-j|\le\delta/16$ and $P(y)\equiv-j\pmod M$ satisfies
   $$
               g(y)=u\sum_i y_i+v W(y)+w_0 j .                \tag{5}
   $$
   Here $j$ is an integer. Compare first with a disjoint
   representative (4) having the same mass, $W$ and nominal $j$
   and with arbitrary $A$, say zero. The difference vanishes
   by part 1. Disjoint representatives then prove additivity
   in this triple on the box of required arguments. Adding
   coordinate units proves (5). In the lift case the parities
   of $u,v,w_0$ are $0,0,1$ respectively by (4).

In these arguments disjoint representatives outside both original
supports can always be used. In particular one never needs to
subtract two rows both containing a doubled coefficient. The constants
can be fixed in reverse order. Start with the support bounds needed
in Sections 3–4, allow (4) for (5) and addition, then allow it for
part 1 and its additions, and last take $C$ to cover every appended
row. This uses only finitely many absolute enlargements.

## 3. A bounded relation through any interior site

We claim the recurrence
$$
   2g_i-g_{i+1}=u+v(2W_i-W_{i+1})+w_0 a_i                  \tag{6}
$$
whenever $i,i+1\in I$ and $i\ge\min I+t+10$.
With a doubled site allowed this is immediate from (5) on
$2[i]-[i+1]$.

For ternary rows put $r=t+9$. Consider
$\alpha=(P_{i-r-1}+T_{i-r})/M$. By the pigeonhole principle
there exists $1\le b\le2^r$ with $\|b\alpha\|\le 2^{-r}$.
Write $2^r-b$ in binary as $\sum_{j=0}^{r-1}c_j2^j$. The row
$$
                  z=[i]-\sum_{j=0}^{r-1}c_j[i-r+j]
$$
uses $i$ and avoids its successor. By (1),
$(P+T)(z)=M b\alpha$. Hence for some integer $j_0$ we have
$$
      P(z)\equiv-j_0\pmod M,\qquad
                   |T(z)-j_0|\le M 2^{-r}\le\delta/256 .
$$
Subtract a fresh (4) matching its mass, $W$ and nominal $j_0$,
also avoiding $i+1$. This yields a balanced ternary row $z'$
with $W=0$, $M\mid P$, $|T|\le\delta/64$, norm $O(t)$ and
coefficient one at $i$. Part 1 in Section 2 kills $z'$.
Apply (5) to the ternary row $2[i]-[i+1]-z'$ with nominal
tail $a_i$ to get (6). This is the only place where the
distinct-site proof uses a growing number of signs.

## 4. Consequences of the recurrence

In the lift case subtract $u+vW_i$ from $g_i$ and multiply by
$-w_0^{-1}$, a unit modulo four. The normalized column retains
the required low parity and kills the tested rows. By (6) it obeys
$2g'_i-g'_{i+1}=-a_i\pmod4$. Its difference from $P_{i-1}$
is even and disappears after a single doubling. Thus it equals
$P_{i-1}$ modulo four throughout $I'$.

For the dimension tests the restriction to $I'$ is in the span of
the constant and $W$ columns and the following extra columns.
Over $\mathbb F_2$ there is only $P_{i-1}\bmod2$, by (6).
Over $\mathbb Q$ the possible extra contribution is
$$
            -w_0 P_{i-1}+\beta 2^{i-\min I'}                \tag{7}
$$
for some $\beta$. There exists a nonzero balanced ternary row $y'$
on $[2.66X,2.68X]$ of bounded support, with $W=0$, $|T|\le\delta/8$.
Use four-subset sums with records of $W$ and the tail bin of this
width, of which there are $O(X^2/\delta)=O(X^3)$. This row is
annihilated for $M=1$ by Section 2. Since
$J(y')=\sum_i y_i'2^{i-\min I'}\ne0$, it imposes one genuine
linear condition on the two coefficients of (7). The first
two columns are independent over both fields, by (4) on $I'$
with unit mass and unit $W$ targets. This proves the dimension
bounds.

If $S$ is rational with odd denominator part $q$, then eventually
$qT_i$ is an integer and $q(P_{i-1}+T_i)\equiv0\pmod4$.
All rows (2) have $T(y)=0$ by $\delta\to0$. Thus $P_{i-1}\bmod4$
is a valid lift, and $qT_i$ supplies a third column in both
dimension tests. It is independent on $I'$ by (4) with mass and
$W$ zero and $j=1$, since that representative then has $T=1$
exactly and $q$ is odd.

Suppose instead $S$ is irrational. At the unbounded scales of
[sparse precision, §4](sparse-precision.md#4-two-small-signed-sums-under-irrationality)
there is a balanced ternary row $y$ of bounded support on
$[2.41X,2.65X]$ with
$$
        W(y)=0,\quad A(y)=1,\quad P(y)\equiv 2\pmod4,
               \qquad \delta/256\le |T(y)|\le\delta/16 .
$$
Use that result with $m=2$, accuracy $t+4$, integer tail target
zero and increments $1,-2$. This contradicts the normalized lift.
For (7) the same row and $y'$ give incompatible values of
$P/J$ unless both coefficients vanish. Indeed by (1) equality
would imply $T(y)J(y')=T(y')J(y)$, impossible since
$|J(y')|\ge2^{\lceil2.66X\rceil-\min I'}$ by divisibility,
whereas $|J(y)|\le2^{2.65X+1-\min I'}$.

To treat the binary dimension use an analogous row with **odd**
$P$ and $|T|\le\delta/8$. For clarity this only requires the
backward translation in the cited §4 with modulus two. In its
last interval choose two equal-size subsets of fixed cardinality
four whose $P+T$ sums differ by at most $\delta/64$ modulo two.
There are $\gg X^4$ subsets and $O(1/\delta)$ bins. Move their
nonzero difference backward one step at a time until the sum
is within $\delta/64$ of one modulo two. If this never happens
in $2U$ steps, at the initial interval the circular distance of
half the sum from an integer is $<2^{-2U}$, contradicting (6)
of the cited proof. Its denominator separation applies also
to modulus two since the nonzero signed binary multiplier has
size below $2^{U/2}$ before the factor $2^{\lfloor U/4\rfloor-1}$.
If the resulting sum is $1+e$ modulo two, correct the row by
(4) with nominal tail $-T+e$ (an integer), mass zero,
opposite $W$ and the required adjustment to $A=1$. This leaves
$P$ odd and $|T|\le\delta/8$ on $I'$. It eliminates the last
possible extra column over $\mathbb F_2$.

## 5. Prescribing the current pairing

At a depth $K\in[X,1.03X]$ the current coordinates are
$F_j(y)=\sum_i y_i a_{i-1-K+j}$. Fix any integer $D\ge0$ and
$0<\rho<1$. At every sufficiently large scale take the depth set
of [sparse precision](sparse-precision.md#1-result), of relative
size at least $1-\rho$. At each of these depths restrict (2) to
$$
                    F_0=1,\qquad F_1=\cdots=F_D=0.
$$
All three equivalences persist, with the two dimension thresholds
increased by $D+1$ and constants now depending on $D,\rho$. In the irrational direction the same
unbounded scales work at every allowed depth simultaneously.
Conversely, any inconsistency of (3), at **any** depth in this range, gives
a row with the prescribed pairing and actual levels $2,1,4$.
The sites $i-1-K$ are legal through all three depths, since
$i\in I$ and the truncated prefixes agree at those levels.

For details, in (4) prescribe also the $F_j$, each of size
$O_{D,\rho}(hX)$. The mass pieces contribute at most this much,
and the same integer correction handles the remaining targets.
In part 1 of Section 2 use the integer vector $(A,F_0,\dots,F_D)$
in place of $A$ alone, with target $v_*=(1,1,0,\dots,0)$.
The common functional value on each such tuple is additive on
the box as before, but initially we only know it vanishes on
$v_*$. To eliminate this freedom, **normalize** the column $g$ by
subtracting the resulting linear combination of the $A,F_j$
columns. This preserves annihilation of the tested rows.
In the lift case these coefficients are even since each coordinate
representative has even $P$ by (4), so it also preserves the
prescribed parity. The normalized column now satisfies all of
Sections 2–4, using the unrestricted rows in Section 2 part 1.
In particular, the witnesses there for killing extra columns can
be used after normalization. For the lift case inconsistency still
gives an actual retained witness by substituting the true bits.

For the dimension tests this normalization changes the **baseline
dimension**. In the restricted version replace two and three in
Section 1 by $D+3$ and $D+4$ respectively. Indeed an additional
$D+1$ independent columns are the linear forms on $(A,F_0,\dots,F_D)$
vanishing on $v_*$. Along with mass and $W$ they are independent
on $I'$ by (4) with these added coordinates. In the rational case
$qT$ is independent of all of them by a representative with
those coordinates, mass and $W$ zero and $j=1$. The normalized
columns give the matching upper bounds. This correction in the
dimension count does not change the one-bit equations.

## 6. A support obstruction from an isolated binary digit

The order $t$ in the distinct-site results cannot in general be
lowered using just (1), growth, and integrality. The following
sequence has an irrational sum. Nevertheless, for **all** large
scales and support at most $2t-2$, the binary lift is consistent
and both projected nullities are at least three, in the version
without current constraints.

For large $i$ set
$$
 u_i=2\lfloor i/12\rfloor+1_{3\mid i},\qquad
        a_i=2u_i-u_{i+1}+1_{i\in\mathcal B},
 \qquad \mathcal B=\{2^j:j\ge j_0\}
$$
with $j_0$ large. Use any positive integers initially. The entries
are $\asymp i$ and eventually between one and $i/2$.
Define $S=3/4+\sum_{i\ge3}2^{1-i}a_i$, so (1) still holds.
The first two terms of the formula for $a_i$ telescope to a
rational contribution. The remaining binary sum has infinitely
many ones with unbounded gaps, so $S$ is irrational.

Throughout $I$ the tails have the form
$$
 T_i=u_i+1_{i\le b}2^{i-1-b}+O(2^{-.2X})
$$
if there is an exceptional $b\in\mathcal B\cap[2.1X,3X]$,
and with that term omitted otherwise. There is at most one
such $b$. For a balanced ternary row with at most $2t-2$ signs,
the geometric term has absolute signed sum at most
$1-2^{1-t}$ because each sign occurs at most $t-1$ times and
the available powers start at $1/2$. Thus $|\widehat T(y)|\le\delta$
forces $\sum_i y_i u_i=0$, since the latter sum is integral.
The columns $1,W,u$ are independent over both fields on $I'$:
on three consecutive sites away from the exceptions and their
immediate neighbors, $W_i\equiv u_{i+2}\pmod2$, and the two
nonconstant columns are different coordinate vectors modulo two.

On $I$ for large $X$, the recurrence gives
$$
        P_{i-1}\equiv-u_i+1_{i=b+1}+2\cdot1_{i=b+2}\pmod4,
$$
again omitting both exceptional terms if absent. The column
$g_i=-u_i+1_{i=b+1}$ has the same low bit. Any retained row
with even $P$ has zero coefficient at $b+1$ when this site
is present, by ternarity and the vanishing of the $u$ sum.
So $g$ is a valid lift modulo four. This also proves consistency
if one restricts the rows further. The example does not preserve
the multiplicative laws of the totient function.

## 7. Trading forward accuracy for additional low bits

Let $M=2^m$ with $2\le M\le X^2$, $X^{-1}\le E\le X$,
$$
                t=\lceil\log_2(M/E)\rceil\to\infty .
$$
Use (2) with $E$ replacing $\delta$, truncating after
$4\lceil\log_2 X\rceil$ terms. Use $p_i=P_{i-1}\bmod M$,
retain the rows with $M\mid P(y)$ and replace the denominator
two on the right of (3) by $M$. Inconsistency at unbounded
scales is again equivalent to irrationality. The support price
is still $Ct$, or $C$ if allowing one doubled site. Section 5
still applies. Actual witnesses have the prescribed levels
$m+1,1,m+3$ and normalized endpoint errors at most
$(1+o(1))E/(2M)$.

Indeed in the correction argument use congruences modulo $2M$
in place of four. For the mass piece use eight-subset sums.
the number of records is $O(X^3 M (|d|+1)/E)=O(X^6\ln X)$.
The cited sparse correction still has bounded support per
$O(X)$ piece, since one may request error
$\min(1,E)/(C_3(h+1))$ for a sufficiently large fixed $C_3$
and $m=O(\ln X)$. Use $E$ in place of $\delta$ throughout.
The argument through any site uses $M2^{-r}\le E/512$. The lift
takes values modulo $2M$. The three coordinate corrections have
low residues $0,0,-1$ modulo $M$, so the normalization works, and
one doubling removes the difference. In Section 5 the coefficients
subtracted are multiples of $M$. Under rationality $qT(y)$ is a
multiple of $M$ of size $<M$ eventually, and under irrationality
use sparse precision at level $m+1$ and accuracy
$4+\max(0,\lceil-\log_2 E\rceil)$.

If $M/X\to\infty$, take $t=\lceil\log_2(M/X)\rceil$ and **drop
the forward test altogether**. Inconsistencies persist on adding
rows, and rationality still supplies the true lift since
$\|y\|_1 X/M\ll tX/M=o(1)$. This gives a one-condition test
from the low prefixes and increments alone, at the expense of
$O(\log(M/X))$ signs.

For the model of Section 6 put $g_i=P_{i-1}-M1_{i=b+1+m}\bmod 2M$,
omitting the exceptional term when absent. Choose the representative
$-u_i+1_{b<i\le b+m}2^{i-1-b}$. Its difference from $-T_i$ consists,
up to $O(2^{-.2X})$, of distinct consecutive powers of two no
greater than $M/2$. For a balanced ternary row on at most $2k$
sites their signed sum has magnitude at most $M(1-2^{-k})$.
If $k\le t-2$ then $M2^{-k}>2E$, so the sum of representatives
has magnitude $<M$ whenever $|\widehat T|\le E$. It vanishes
when $M\mid P$, proving lift consistency. In the prefix-only
version simply require $M2^{-k}>5kX$, since $|T(y)|\le4kX$.
This permits $k=(1-o(1))\log_2(M/X)$ as $M/X\to\infty$.
