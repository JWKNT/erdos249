# A forbidden range of single-column savings under rationality

Let $M_j$ be the odd minimum at start $B=K+3$ and depth $K$ in
[the one-unit theorem](one-unit.md). Write
$$
 a_n=\varphi(n)/2,\quad s_n=\sum_{r\ge1}2^{-r}a_{n+r},\qquad
 t_i=(u_i,v_i)=(s_{B+i},s_{B+i+K}),\qquad
 D_j=\min_{\lambda\in\mathbb R}\sum_{i<j}|v_i-\lambda u_i|.
$$
All sums over columns start at zero. Take $cK\le j\le CK$
with $0<c<C$ fixed.

**Theorem.** Suppose $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational
and $q$ is the odd part of its reduced denominator. Uniformly
for large $K$ (enlarge $C$ by one to include $j+1$),
$$
 -O_q(K^{-2})\le M_j-\frac{2^K}{qD_j}<2+O_q(K^{-2}).
 \tag{1}
$$
There is a constant $c_1>0$ depending only on $c,C$ such that
each step has one of the following two forms:
$$
 \begin{array}{lll}
 D_{j+1}=D_j &\implies& 0\le M_j-M_{j+1}\le 1,\\
 D_{j+1}>D_j &\implies& M_j-M_{j+1}\ge c_1\,2^K/(q^4 K^6).
 \end{array}
 \tag{2}
$$
All constants may depend on $c,C$. The first condition means
$v_j/u_j$ is a weighted median of the preceding ratios $v_i/u_i$
with weights $u_i$.

Thus for any fixed $0<w<1$, irrationality is equivalent to
unbounded $K$ admitting a step at $j=wK+O(1)$ with
$$
 2\le M_j-M_{j+1}\le 2^K/K^7.
$$
The irrational implication follows from
[the prescribed-scale theorem](target-step.md) with
$L_K=\lfloor w K\rfloor$. Conversely (2) forbids this entire
range under rationality. Establishing such steps for the totient
without a hypothesis remains open here.

## 1. The real optimum

In the notation of [the rounding theorem](one-unit.md), let
$R_*$ minimize $\|y\|_\infty$ over real vectors with integer binary
moment $U(y)=\sum_{i<j}2^i y_i=U$ and
$$
 \sum_{i<j}y_i t_i=(\tau,2^K\tau),\qquad
 \tau=2^{K+2}S U-p,\quad p\text{ odd}.
$$
Then $\lceil R_*\rceil\le M_j\le \lceil R_*\rceil+1$.
The [two-interval estimates](one-unit.md#41-approximating-the-real-program)
give $D_j\asymp K^2$, all minimizing slopes are bounded and
$|t_i|\ll K$. Moreover every prescribed pair $z$ can be realized
as $\sum y_i t_i=z$ by a real vector on the first $3cK/4$ positions
of norm $O(|z|/K^2)$. Use the two intervals from those estimates,
whose sum vectors have determinant of order $K^4$.

Under rationality, $2^{K+2}S=2m/q$ with $\gcd(m,q)=1$ for large
$K$. Thus $|\tau|\ge1/q$. Taking a minimizing slope in $D_j$
gives
$$
 R_*\ge \frac{|2^K-\lambda|}{qD_j}
       =\frac{2^K}{qD_j}+O(1/(qK^2)).
$$
For the reverse inequality use a real vector of norm at most one
with endpoint sum $(0,D_j)$. It exists by taking signs of
$v_i-\lambda u_i$ and filling any ties in $[-1,1]$ to make the
first sum zero, by the minimizing slope condition. Multiply it by
$2^K/(qD_j)$ and correct the first sum by $1/q$, keeping the
second fixed, at norm cost $O(1/(qK^2))$ by the two intervals.

It remains to adjust the real binary moment while preserving the
two sums. Add to the final coordinate vector $e_{j-1}$ a vector
on those same early intervals to cancel its two sums. This costs
norm $O(1/K)$, so the resulting vector has norm one and moment
$2^{j-1}+O(2^{3cK/4}/K)$. The permissible integers $U$ giving
$\tau=1/q$ are the single progression $2mU\equiv1\pmod q$,
since $p=(2mU-1)/q$ is automatically odd. Reaching its nearest
member costs norm $O(q2^{-j})$. This proves
$$
 R_* =\frac{2^K}{qD_j}
       +O(1/(qK^2)+q2^{-j}),
$$
and the one-unit theorem gives (1).

## 2. The gap between two different supports

For all large $n$, $q s_n$ is an integer since
$s_n\equiv 2^{n-1}S\pmod1$. Thus write
$U_i=q u_i$, $V_i=q v_i$ with positive integers $O(qK)$.
There is a minimizing slope of the form $V_r/U_r$ for $r<j$
because the objective is piecewise linear and coercive. Hence
$$
 qD_j=\frac{\sum_{i<j}|V_i U_r-V_r U_i|}{U_r}.
$$
If $qD_{j+1}$ differs, it exceeds $qD_j$ by at least
$c_2/(q^2K^2)$ by the denominator bounds and monotonicity.
As $qD_j,qD_{j+1}\ll qK^2$, taking reciprocals and using (1)
proves the second implication of (2). If $D_j=D_{j+1}$, (1)
bounds the integer drop by $2+o(1)$, proving the weaker bound of two. Section 3 reduces this to one.
Equality of the supports holds precisely when a minimizing slope
of the old objective makes the new summand vanish, as claimed.

## 3. Rounding when a small odd denominator is available

There is a sharper estimate that does not assume rationality.
Fix $0<\epsilon<1$ and write $\alpha=2^{K+1}S$. Suppose that
coprime integers $a,q$, with $q$ positive and odd, and a nonnegative integer $L$ satisfy
$$
 |\alpha-a/q|\le K2^{-K-j+L},\qquad
 m=\lceil\log_2 q\rceil,\quad m+L\le c_0K.
 \tag{3}
$$
For a sufficiently small constant $c_0=c_0(c,C)>0$ we have
$$
 \boxed{\displaystyle
 \lceil R_*\rceil\le M_j\le
 \left\lceil R_*+C_0\frac{K^\epsilon+m+L}{K}\right\rceil .}
 \tag{4}
$$
The constants are uniform over these fractions for all large $K$.
In this bound we allow the moment to change in passing from the
real to the integral solution.

In particular under rationality take $L=0$ and the exact fraction $\alpha=a/q$,
whose denominator is eventually fixed. The proof of Section 1 gives
$$
 -O_q(K^{-2})\le M_j-\frac{2^K}{qD_j}
 \le 1+O_{q,\epsilon}(K^{-1+\epsilon}).
 \tag{5}
$$
If $D_{j+1}=D_j$ the integer difference is at most $1+o(1)$,
giving (2). Also, for any fixed $0<\beta<1$ it would suffice for
irrationality to have unbounded depths at which some linear width
satisfies
$$
 M_j=\lceil R_*\rceil+1,\qquad
 \lceil R_*\rceil-R_*\ge K^{-\beta}.
 \tag{6}
$$
Indeed take $\epsilon<1-\beta$ in (4). The
[three certified examples](experiments/rounding.md) meet (6) with
$\beta=2/3$. Their recurrence is open.

### 3.1. A rational pair of coordinates

Let $\Delta=a/q-\alpha$. Replace $t_i$ by
$$
 t_i'=t_i+2^{i+1}\Delta(1,2^K).
$$
This preserves $2^K u_i-v_i$, and
$$
 b_i:=2t_i'-t_{i+1}'=2t_i-t_{i+1}
   =(a_{B+i+1},a_{B+i+K+1}).
$$
Here $a_n=\varphi(n)/2$ as above. The notation $a$ without a
subscript denotes the numerator in (3).
The total perturbation $\sum_{i<j-L}|t_i'-t_i|$ is $O(K)$ by (3).
In particular for $i<j-L$ we have $|t_i'|\ll K$. The two-interval determinant bound
of Section 1 implies
$$
 \min_{|\theta|=1}\sum_{i<j-L}|\theta\cdot t_i'|\gg K^2.
 \tag{7}
$$
Indeed at least one interval sum has projection of order $K^2$
in absolute value, even after the perturbation.

Take a minimizing real vector $y^*$ for $R_*$ with parameters
$U,p$. It satisfies
$$
 \sum_i y_i^*t_i'=z,\qquad
 z=\frac{2aU-pq}{q}(1,2^K).
$$
Each $t_i'$ belongs to the additive group
$$
 \mathcal L=\mathbb Z^2+\tfrac1q\mathbb Z(1,2^K),\qquad
 t_i'\equiv\frac{2^{i+1}a}{q}(1,2^K)\pmod{\mathbb Z^2},
$$
using the congruence for $s_n$ in Section 2. Moreover $q$ times
the first coordinate of $t_i'$ has parity $a_{B+i}$, since
$2^{B+i-1}S-s_{B+i}\equiv a_{B+i}\pmod2$. Thus **every**
integer vector attaining $z$ has odd current pairing and zero
weighted sum. Its moment need no longer be $U$.

### 3.2. Setting aside the corrections

Put $D=\lceil R_*+C_0(K^\epsilon+m+L)/K\rceil\ge1$.
First freeze the last $L$ digits, where the perturbation may be large.
For each of these choose two consecutive integers in $[-D,D]$
bracketing $y_i^*$, allowing equality at an endpoint. Their binary
moments in units of $2^{j-L}$ cover all integers between the two
extreme sums, by ordinary binary expansion. Choose the moment
nearest to that of the real suffix. This changes the sum of the
original $t_i$ by $O(KL)$ and the perturbation contribution by
at most $2^{j-L}|\Delta|\,|(1,2^K)|=O(K)$. All remaining steps
use only positions below $j-L$. Take $c_0<c/8$, keeping the two
early intervals and the bands below available.

Use [the sparse subset sums](ternary-hull.md#3-the-reserve-exists-for-most-moments)
with its parameter $a=\epsilon/2$. In particular there exists a
set $I$ of $O(K^{\epsilon/2})$ separated indices in the two interior
bands such that subset sums of the $b_i$, $i\in I$, contain all
integer points within $K\ln K$ of their half sum for large $K$.
This follows from (3) of that note by choosing any successful bit
string. We only use the resulting set of indices. Its bit conditions
play no role here. The pairs $i,i+1$ are disjoint from $[0,m)$ if
$c_0$ is small enough, since the bands start beyond $cK/4-O(1)$.

We also set aside a second disjoint collection $J$ of
$O_A(m+1)$ pairs outside the first $m$ places such that
$$
 \min_{|\theta|=1}\frac12\sum_{i\in J}|\theta\cdot b_i|
 \ge A K(m+1)
 \tag{8}
$$
for a sufficiently large fixed $A$. Indeed the two-interval
estimate proving (7) works for $b_i$ too, by the same summatory
totient formula. Consequently every unit direction has
$\gg K$ indices with absolute projection $\gg K$ since $|b_i|\ll K$.
Use a sufficiently fine fixed net of the circle and take
$\lceil C_1 A(m+1)\rceil$ such indices per net point, greedily
avoiding the first $m$ digits and all pairs already chosen in
either collection. This is possible for large $K$ by choosing
$c_0$ sufficiently small after $A,C_1$ are fixed. The projection
lower bound remains at least half as large on neighboring directions,
giving (8) with $C_1$ sufficiently large.

At each reserved pair take two possible integral digit pairs in
$[-D,D]^2$ differing by $(2,-1)$, both at bounded distance from
the corresponding digits of $y^*$. This is possible even at the
boundary by choosing two integers two apart in the first interval
and two adjacent integers in the second, near the respective real
digits. Temporarily use their midpoint. At each index below $m$
choose two consecutive allowed integers near the real digit and
temporarily use the smaller one.

These replacements change the total by $O(K(K^{\epsilon/2}+m+L))$.
The remaining free columns still satisfy (7) with a possibly smaller
constant since each removed column costs $O(K)$. The image of the
free cube of radius $D-R_*$ therefore contains a Euclidean ball of
radius $\gg (D-R_*)K^2$ by its support function. Taking $C_0$
large, adjust the free digits of $y^*$ by at most $D-R_*$ to make
the total exactly $z$ with the reserved choices as just specified.

Use an extreme point of the full free cube $[-D,D]$ in the free coordinates subject to this prescribed
two-coordinate sum. At most two free digits are away from their
bounds, since any three such columns are linearly dependent.
Round the free digits to integers at cost $O(K)$ in the sum.

### 3.3. Removing both errors

Take the first option at each pair, with the second option adding
$b_i$. The outstanding target now differs from $\frac12\sum_{i\in I\cup J} b_i$
by $O(K)$ and belongs to $\mathcal L$. The first $m$ positions can
add a representative of any coset of $\mathbb Z^2$ in $\mathcal L$.
Indeed switching a subset adds, modulo $\mathbb Z^2$,
$(2an/q)(1,2^K)$ for any $0\le n<2^m$, and $(2a,q)=1$.

Make the switches at the first $m$ places to reach the required
coset. The outstanding target is then an integer vector, within
$O(K(m+1))$ of the combined half sum. This implied constant
depends only on the column bound and is independent of $A$.
Hold the $I$ contribution at its midpoint. By (8) and separation,
fractional switches in $[0,1]$ on $J$ can absorb this entire error
for $A$ large enough. Round an extreme point for those switches,
again changing the result by only $O(K)$ since at most two are
fractional. The remaining integer target is within $O(K)$ of
$\frac12\sum_{i\in I} b_i$. The subset sums on $I$ attain it
exactly. This proves (4).
