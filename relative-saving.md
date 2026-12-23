# The relative saving from more columns detects irrationality

Use the [three-column setup](three-columns.md). Thus $d=P-1$ for
a prime $P\equiv3\bmod4$, $P\ge7$, and $H_h(d)$ is the least
peak coefficient of an integer vector on $d,\ldots,d+h-1$ with
odd current pairing and zero weighted sum at depth $d$. All
logarithms are base two. We ask only about the **ratio** of two
minima on the same problem. Neither minimum needs to be small
in absolute terms.

**Theorem.** For $S=\sum_{n\ge1}\varphi(n)2^{-n}$ the saving in
bits satisfies
$$
 \boxed{\displaystyle
 \limsup_{d\to\infty}\frac1d\log\frac{H_3(d)}{H_d(d)}
 \begin{cases}
 =0 & \text{if }S\text{ is rational},\\
 \ge (\sqrt{13}-3)/2 & \text{if }S\text{ is irrational}.
 \end{cases}}
 \tag{1}
$$
In particular a saving of $0.3d$ bits infinitely often is equivalent
to irrationality. [Using both parities](dual-saving.md) raises the constant to
about $0.32164$ and [tracking three intervals](successive-intervals.md)
raises it to $0.326$. The proof does not establish such savings for
unbounded $d$.

More generally suppose $3\le h(d)\le k(d)\le d$ and
$h(d)/d\to a$, $k(d)/d\to b$, with $0\le a<b\le1$. Put
$$
 A=(1-a)/2,\qquad B=(1-b)/2,\qquad D=A-B.
$$
In the irrational case the lower bound for the limsup with
$H_h/H_k$ is the unique $g_*\in(0,D)$ satisfying
$$
 (D-g_*)(2+a+g_*)=g_* (3+a)/2 .
 \tag{2}
$$
The left side decreases and the right side increases on $[0,D]$.
This gives $g_*> 2(b-a)/7$ since
$g_*/D=(2+a+g_*)/(2+a+g_*+(3+a)/2)>4/7$.
For algebraic irrational $S$ the limit would be $D$, by
[the algebraic exponent bound](three-columns.md#5-the-predicted-slope-and-its-hypotheses).
The rational case always has $H_h/H_k\ll_S d^{O(1)}$ by the
same note. Setting $a=0,b=1$ gives (1) from (2).

## 1. The two costs of one approximation

Put $x_d=2^{d-1}S$ and
$$
 R_j(d)=\min_{U,p\in\mathbb Z,\ p\ {\rm odd}}
     \max\{2^{-j}|U|,\ 2^d|U x_d-p|\}.
$$
By [the height comparison, equation (9)](three-columns.md#4-the-full-range-of-widths)
we have uniformly for $3\le j\le d$
$$
 \log H_j(d)=\max(0,\log R_j(d))+O(\log d).
 \tag{3}
$$
In particular the first cost decreases by a factor of two
per column. The second is independent of width. This can keep
a single approximation optimal while the height first decreases
and then levels off, as in the
[certified example at depth 1,030](experiments/three.md).

Assume throughout the rest of the proof that $S$ is irrational.
By [Section 5 of the three-column proof](three-columns.md#5-the-predicted-slope-and-its-hypotheses),
there are unbounded depths with $\log H_h(d)=Ad+o(d)$.
Separately there are unbounded depths $t$ with
$$
 \log H_k(t)=Bt+o(t).
 \tag{4}
$$
These need not be the same depths. To compare the heights
we will look backward from (4).

Suppose for a contradiction the limsup for $H_h/H_k$ is less
than $g_*$ and fix $g$ strictly between the two. At all large
depths
$$
 H_h(d)\le 2^{gd} H_k(d).
 \tag{5}
$$
In particular at the depths in (4),
$\log R_h(t)\le (B+g)t+o(t)$, where $B+g<A$.

## 2. A stretch with one fixed fraction

Fix $0<\epsilon<\min(A-g,D-g)/3$. Call a depth low when
$\log R_h(d)<(A-\epsilon)d$. For all large $t$ in (4) this
holds. There are unbounded depths that are not low, by (3)
and the assertion preceding (4). Let $s\le t$ start the final
consecutive stretch of low depths ending at $t$, using only the
permitted prime depths. Thus $s$ tends to infinity, and its
predecessor $s'$ is not low with $s-s'=o(s)$ by the
[prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html).
We have
$$
 \log R_h(s)=(A-\epsilon)s+o(s).
 \tag{6}
$$
Indeed any pair at $s$ transfers to $s'$ by multiplying $U$ by
$2^{s-s'}$ and keeping $p$. The first cost increases at most by
$2^{o(s)}$ since $h(s)-h(s')=o(s)$, and the second decreases.
This proves the lower bound for (6).

At each low depth take a minimizing pair $(U,p)$ with $U>0$.
The case $U=0$ would cost at least $2^d$. The pair is primitive,
since any common divisor would be odd and could be divided out.
Uniformly as $d$ tends to infinity in the stretch we have
$$
 U\le2^{((1+a)/2-\epsilon+o(1))d},\qquad
 |Ux_d-p|\le2^{-((1+a)/2+\epsilon)d}.
$$
At the next depth $d'=d+l$ in the stretch, $l=o(d)$ and the
corresponding pair $(U',p')$ satisfies
$$
 |2^l p U'-p'U|\le 2^l U'|Ux_d-p|+U|U'x_{d'}-p'|=o(1).
$$
Hence this integer vanishes. The fractions $p/(2^{d-1}U)$
are in lowest terms because $p$ is odd. Thus throughout $[s,t]$
the numerator $p$ and the denominator $Q=2^{d-1}U$ are constant.
In particular $|Ux_d-p|=|QS-p|$ is literally unchanged.

## 3. Two lower bounds at the final depth

At $s$, (3), (5) and (6) give
$$
 \log R_k(s)\ge(A-\epsilon-g)s+o(s).
$$
Here the coefficient is positive, so clipping in (3) has no
effect. Evaluate this wider problem at the pair minimizing the
narrower problem. Its first cost has logarithm at most
$(A-\epsilon-(b-a))s+o(s)$ by (6). Since $b-a>g$, it must be
the **second** cost that meets the preceding lower bound. Hence
$$
 \log(2^s |QS-p|)\ge (A-\epsilon-g)s+o(s).
$$
The same pair of numerator and denominator is optimal at $t$,
so
$$
 \log R_h(t)\ge (A-\epsilon-g)s+(t-s)+o(t).
 \tag{7}
$$
Independently, the first cost decreases from $s$ to $t$ by a
factor $2^{(1+a)(t-s)+o(t)}$, and the second only increases.
Consequently
$$
 \log R_h(t)\ge (A-\epsilon)s-(1+a)(t-s)+o(t).
 \tag{8}
$$

Take a subsequence with $(t-s)/t\to\delta\in[0,1]$. Compare
(7) and (8) with the upper bound $(B+g)t+o(t)$. Writing
$C=(1+a)/2$, this gives
$$
 D-g\le g+\epsilon-(C+g+\epsilon)\delta,\qquad
 D-g\le \epsilon+((3+a)/2-\epsilon)\delta.
$$
Eliminate $\delta$ and let $\epsilon\downarrow0$ to obtain
$$
 D-g\le g-\frac{(C+g)(D-g)}{(3+a)/2}.
$$
This says $(D-g)(2+a+g)\le g(3+a)/2$, contradicting $g<g_*$.
This finishes the proof.

## 4. A test using just one additional column

[Finite checks](experiments/steps.md) include four steps with both minima certified exactly.

Return to the **original** first column $K+3$ and depth $K$ as
in [the rounding theorem](one-unit.md), and denote the minimum
odd height at width $j$ by $M_j(K)$. Use all positive integer
depths, or any fixed increasing sequence with bounded gaps.

**Corollary.** The sum $S$ is irrational if and only if for
unbounded depths $K$ there is an integer $j$ with
$$
 \lceil K/2\rceil\le j<\lfloor3K/4\rfloor,\qquad
 \boxed{\quad 5M_j(K)\ge 6M_{j+1}(K).\quad}
 \tag{9}
$$
In the irrational case at least $K/200$ such indices occur
simultaneously at unbounded depths. One can require
$M_{j+1}(K)\ge 2^{K/1000}$ there. In the rational case the
ratio $M_j/M_{j+1}$ tends to one uniformly throughout this interval.
The test uses no given upper bound on the unknown heights.

First, for any fixed $0<a<b\le1$ the same lower bound (2) on
the limsup holds at $h=\lceil aK\rceil$, $k=\lfloor bK\rfloor$
with these original positions when $S$ is irrational. Indeed
use $x_K=2^{K+2}S$ in the definition of $R_j$. By
[the planar estimate (8)](one-unit.md#4-a-two-dimensional-rectangle-for-all-height-scales)
and the rounding bound there, (3) holds for $M_j$ uniformly on
this range. The two weights in the planar estimate differ from
$2^{-j}$ and $2^K$ by at most polynomial factors, which suffices.
The two separate sequences in Section 1 follow from
[the same-depth bounds (17)](one-unit.md#6-the-height-at-unbounded-depths-for-an-irrational-value).
In Section 2 the fixed denominator is now $Q=2^{K+2}U$.
The powers of two between successive depths and all remaining
estimates are unchanged. In particular the saving from $h$ to
$k$ is at least $0.073K$ bits infinitely often for $a=1/2,b=3/4$,
since (2) gives $g_*> (b-a)(2+a)/(7+3a)=5/68$.

Second, the loss in a single step is controlled when heights are
large. In the notation of [the rectangle estimate](one-unit.md#4-a-two-dimensional-rectangle-for-all-height-scales),
$D_{K,j}$ is nondecreasing in $j$ and
$D_{K,j+1}\le D_{K,j}+O(K)$, using a bounded minimizing slope
at $j$. It is uniformly comparable to $K^2$. Thus each of the
two costs at width $j$ is at most $2+O(1/K)$ times the corresponding
cost at width $j+1$, since $(2^{j+1}-1)/(2^j-1)=2+o(1/K)$.
The rounding and rectangle estimates imply
$$
 M_j\le(2+O((\ln K)/K))M_{j+1}+2 .
$$
The rational formula of [Section 4.3](one-unit.md#43-the-rational-case)
also gives $M_j/M_{j+1}=1+O_S((\ln K)/K)$ in that case.

At any depth with at least $0.073K$ bits of saving, ignore all
steps from the first with $M_{j+1}<2^{K/1000}$ onward. By
monotonicity and the preceding bound this discards at most
$K/1000+O(1)$ bits of saving. Each remaining step contributes
at most $1+o(1)$ bits, and those failing (9) contribute less
than $\log_2(6/5)$. If fewer than $K/200$ pass (9), then the
total saving is at most
$$
 K\left(\frac1{1000}+\frac1{200}+\frac14\log_2(6/5)+o(1)\right)
 <0.073K .
$$
This proves the corollary.
