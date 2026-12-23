# Prescribing the current pairing, including one

Use base-two logarithms except for $\ln$. Let
$x=\sum_{n\ge1}u_n2^{-n}$ be the full totient sum or a series
as in [the deletion argument](deleted-width.md#11-the-finite-converse),
with $1$ and any subset of the powers of a fixed odd prime deleted.
Put $B=K+3$ and
$$
 a_n=u_n/2\ (n\ge3),\quad s_n=\sum_{j\ge1}2^{-j}a_{n+j},
 \quad F_j(y)=\sum_n y_n a_{n+j},\quad
 W_{h,l}(y)=\sum_{j=h+1}^l 2^{l-j}F_j(y).
$$
For a partition $0=j_0<\dots<j_b=K$ require all the block sums
$W_{j_{i-1},j_i}$ to vanish. Allow all partitions from
[the width theorem](width-rate.md#1-which-widths-are-measured)
with fixed $0<\epsilon<1/2$. We may even include all partitions
whose cuts are covered by one arithmetic progression of length
$d(K)+1$ and at most $r(K)$ extra points, with $d,r$ and the fixed
parameters from [the compressed cube](compressed-cube.md).

Take $m_{\rm odd}(x,K)$ to be the least width on positions starting
at $B$ such that **every** allowed partition and **every** odd integer
$|t|\le K^{7/4}$ has a ternary witness with $F_0=t$. Each choice
can have its own witness. Define $m_{\rm even}$ using even targets.
Missing widths are infinite. Put
$$
 \delta_K=\exp(-\sqrt{\ln K}),\qquad
 L=L(K)=\lfloor K\delta_K/10\rfloor .
$$

* Every conclusion of [the width theorem](width-rate.md) and
  [the deleted-series width theorem](deleted-width.md) for odd
  pairings holds for $m_{\rm odd}$, including both limiting formulas.
  The same is true prescribing just $F_0=1$, or any single odd target
  in the range, possibly varying with $K$. For irrational $x$, along
  any increasing unbounded sequence with bounded gaps, at unbounded
  depths all these targets and partitions work on
  $[K+3,(2+\delta_K)K]$.
* For **every** such $x$, at **every** sufficiently large depth
  all even targets and partitions work on this same interval.
  Section 3 gives the separate limiting formulas for even targets.

## 1. A single finite construction

Fix $A\ge1$. Suppose integers $a,q$ satisfy
$$
 1\le q\le 2^{AK},\qquad \alpha=2^{K+1}x,\qquad
 |q\alpha-a|\le 2^{-K-2L}.
 \tag{1}
$$
For any $|t|\le K^{7/4}$ assume also
$$
 \operatorname{dist}(t/2,(a/q)\mathbb Z+\mathbb Z)\le 2^{-K}.
 \tag{2}
$$
This is automatic for even $t$. For odd $t$ it suffices that
the denominator of $a/q$ in lowest terms be even or exceed $2^K$.
We claim width
$$
 m\le n_0+2L+1,\qquad n_0=\lceil\log q\rceil
 \tag{3}
$$
for each of the specified partitions. The large-$K$ threshold is
uniform in the targets, the cuts, $a,q$ and the deletion pattern.

### 1.1. The extra shift

Use disjoint pairs $\{r,r+1\}$ inside
$[B+n_0+L,B+n_0+2L]$. For
$$
 v_r=(a_r,(a_{r+1+j_i})_{0\le i\le b}),\qquad k=b+2,
$$
we can choose the pairs so that for **any** signs $\sigma_r$ the
subset sums of $-\sigma_r v_r$ contain all integer vectors within
distance $K^{7/4}$ of their half sum.

Indeed apply [the cube proof](cube.md#61-size-of-the-cube-and-the-prime-progressions)
or [its compressed version](compressed-cube.md#2-using-the-labels-in-the-cube)
with $Y=K+1$, shifts $0,1+j_0,\ldots,1+j_b$, and $\epsilon/2$
in place of $\epsilon$. Translation preserves each progression,
$d(K+1)\ge d(K)$ eventually, and the extra point is absorbed by
the slack in the logarithmic bound. In either case $k=(\ln K)^{o(1)}$.
The possible arguments are between $K$ and $(A+6)K$, so for each
shift only $O_A(1)$ centers hit deleted powers. Removing those
$O_A(k)$ points leaves an interval of length $\gg_A L/k$ even
after leaving unit margins. Its endpoints divided by $Y$ stay in
a fixed compact subset of $(0,\infty)$, and the scaled length is
at least $\exp(-\tfrac32\sqrt{\ln Y})$ for large $K$.

The cube proofs work verbatim with this slightly smaller lower
bound on scaled length. Their slope and relative additive errors
are at most $\exp((-2+o(1))\sqrt{\ln Y})$, and the reciprocal
length factor $\exp(\tfrac32\sqrt{\ln Y})$ is still absorbed in
their $T^{O(1)}$ in the prime counts. All remaining estimates are
unchanged. Disjointness of their pairs $\{r-1,r\}$ implies that of
our $\{r,r+1\}$. The sampled vectors agree with the undeleted
ones. No such agreement is needed for the tails $s_n$.

### 1.2. Centering the targets

Write $t_n'=(s_{n+j_i})_{0\le i\le b}$. Initialize each pair at
$(\sigma_r,0)$, choosing signs with
$$
 \left|\sum_r \sigma_r (v_r,t_r')\right|
       \ll_A \sqrt k\,K^{3/2}.
 \tag{4}
$$
This follows from the second moment for independent fair signs,
since there are $O(K)$ vectors of norm $O_A(\sqrt k\,K)$.
In particular we balance the half sum itself.

Put $U=\sum_n2^{n-B}y_n$. With the high digits already fixed,
choose $0\le U_{\rm low}<q$ so that $Ua/q$ hits the grid point
in (2) modulo one. Encode the low part in the $n_0$ positions
starting at $B$ and one final carry, leaving other positions zero.
One can keep
$$
 \left|\sum_{n=B}^{B+n_0}y_n(a_n,t_n')\right|
   \ll_A\sqrt k\,K^{3/2}.
$$
Indeed scan the ordinary bits with incoming carry initially zero,
using digit zero when bit plus carry is even and a fair sign
otherwise. Pass half the difference onward and append the final
carry. The digits before that carry have conditional mean zero,
so the same second-moment bound holds. The carry costs only
$O_A(\sqrt k\,K)$. This also works for $q=1$ with zero low part.

The moment satisfies $|U|\le q2^{2L+2}$, whence by (1)–(2)
$$
 2^{K+2}Ux=h+\tau,\qquad h\equiv t\pmod2,\qquad |\tau|\ll 2^{-K}.
$$
Set
$$
 z_i=-\sum_n y_n s_{n+j_i}+2^{j_i}\tau,\qquad
 z_*=\frac{t-F_0(y)+z_0}{2}.
$$
By $a_n+s_n\equiv2^{n-1}x\bmod2$ at $n\ge4$, $z_0$ is an integer
congruent to $F_0(y)-h\bmod2$, so $z_*$ is integral as well.
The tail recurrence gives $z_i=2^{j_i}z_0+W_{0,j_i}(y)$.
By (4) and the low digit bound the vector $(z_*,(z_i)_i)$ is
within
$$
 |t|/2+O_A(\sqrt k\,K^{3/2})< K^{7/4}
$$
of $-\tfrac12\sum_r\sigma_r v_r$. In particular the full range
of $t$ fits, without needing a larger subset sum radius.

Use the subset realizing this vector, set $w_r=-\sigma_r$ on
its selected centers and zero elsewhere, and let $(Dw)_{n+1}=w_n$.
Then $F_0(w)=z_*$ and $F_{1+j_i}(w)=z_i$. Replacing $y$ by
$y'=y+2w-Dw$ switches selected pairs to $(-\sigma_r,\sigma_r)$,
preserves $U$, and gives
$$
 F_0(y')=F_0(y)+2z_*-z_0=t,\qquad
 W_{0,j_i}(y')=W_{0,j_i}(y)+2^{j_i}z_0-z_i=0 .
$$
Subtracting successive prefixes with the appropriate powers of
two gives all block equations. This proves (3).

## 2. Consequences for odd targets

First take any integer $M\ge K+3L$ with $M=O(K)$. Pigeonhole
gives a reduced $a/q$ with $1\le q\le 2^M$ and
$|q\alpha-a|<2^{-M}$. In Section 1 take its constant above $M/K$.
Unless there is an odd $1\le q\le2^K$ with
$\|q\alpha\|<2^{-M}$, where $\|\cdot\|$ is distance to the nearest
integer, the grid suffices for both parities. The width is at most
$M+2L+1$. Two choices of $M$ give the stated consequences.

* For fixed $A>1$, taking $M=\lceil AK\rceil$ gives exactly
  [the finite converse](deleted-width.md#11-the-finite-converse),
  and hence the same upper-limit proof with $\rho(x)$ and the same
  geometric-depth threshold $2R-1$ there.
* For $M=K+3L$, even targets always work in width $K+5L+1$.
  This ends at $2K+5L+3\le (2+\delta_K)K$. For irrational $x$
  the odd obstruction just described must be absent infinitely often
  along each bounded-gap sequence. Otherwise the consecutive
  determinants in [the geometric proof](deleted-width.md#12-consecutive-determinants)
  have size at most $2^{2(K'-K)-3L(K)}+2^{K-K'-3L(K')}$, hence
  vanish eventually and force $x$ rational.

For the lower limit take the reduced fractions $p/Q$ in
[the width theorem](width-rate.md#3-recovering-ternary-witnesses-with-arbitrary-cuts).
With $J=\log Q$, $T=\min(v_2(Q),-\log|Qx-p|)$, $T\le J\le3T$
and $T$ large, set
$$
 K=\lfloor T-3L(T)\rfloor,\qquad q=Q/2^{K+1},\qquad a=p .
$$
The modulus $q$ is even and $a$ coprime to it. Since $L$ is
eventually nondecreasing, (1) holds. Thus (3) gives width
$\le J-K+2L+1$, with $K/T\to1$. This proves the same upper bound
on the lower limit as before. All the lower bounds use only the
oddness of $F_0$ and the combined cancellation $W_{0,K}=0$.
Consequently the limiting formulas, the tests on geometric sequences
and the conclusions for deleted series all persist. In particular,
for any prescribed odd target in range, even with heights
$H_K\ge1$, $\log H_K=o(K)$, the same limiting formulas follow by
squeezing between the original $m_H$ and $m_{\rm odd}$.

The bounded-gap conclusion also holds on
$[\lceil aK\rceil,\lceil aK\rceil+K+5L]$ for any fixed $a>0$,
extending [the translated supports](cube.md#63-translating-the-witness-support).
Indeed replace $B$ by $B_K=\lceil aK\rceil$ in Section 1 and
$\alpha$ by $2^{B_K-2}x$, so that the congruence uses
$2^{B_K-1}Ux$. The indices are still comparable to $K$, with
constants now also depending on $a$. In the determinant bound
the exponent $2(K'-K)$ becomes $B_{K'}-B_K+K'-K$, still bounded.
The argument for even targets works there at every large depth.

## 3. Even targets at ternary height

For nonzero even targets the corresponding parameter is
$$
 \lambda_{\rm free}(x)=\limsup_{Q\to\infty}
       \frac{\min(v_2(Q),-\log\|Qx\|)}{\log Q},
$$
with $-\log0=+\infty$. There is **no coprimality condition** on
the approximating fraction. We have
$$
 \liminf_K\frac{m_{\rm even}(x,K)}K=\frac1{\lambda_{\rm free}(x)}-1,
 \qquad
 \limsup_K\frac{m_{\rm even}(x,K)}K=
 \begin{cases}1&x\text{ irrational},\\0&x\text{ rational}.\end{cases}
$$
These formulas hold also for any single prescribed nonzero even
target in range. For the target zero alone the zero vector suffices.

Indeed $\lambda_{\rm free}\ge1/2$ by ordinary pigeonhole applied to
$2^k x$ with multipliers through $2^k$, taking $Q$ to be $2^k$
times the multiplier. Thus fractions approaching its limsup have
$T\le J\le3T$ as above. Use the same construction with $p$ a nearest
integer to $Qx$, since the zero grid point always works. Conversely
a nonzero ternary witness of width $m=O(K)$ has $0<|U|<2^m$ since
its highest occupied bit outweighs all lower bits combined.
With $Q=2^{K+1}|U|$, the same
tail identity as in [the width lower bound](width-rate.md#2-a-witness-gives-a-denominator)
gives $\|Qx\|\ll K^2 2^{-K}$ by evenness of $F_0$. This proves the
lower bound on the lower limit.

Section 2 already bounds the upper limit by one. If it were smaller,
the witnesses would give $1\le |U_K|\le 2^{(1-\delta)K}$ at every
large depth for some fixed $\delta>0$. The consecutive cross-products
for $2^{K+1}|U_K|x$ and their nearest integers would be
$O(K^2 2^{-\delta K})$, hence zero eventually, forcing $x$ rational.
For rational $x$ use its fixed odd denominator part for $q$ in (1)
with zero error at every large depth. This gives width $O_x(1)+2L$.

## 4. Even targets at height two

Allowing digits of magnitude at most two gives width $2L+1=o(K)$
for every even target above, at every sufficiently large depth
and for every allowed partition. Use Section 1.1 with $n_0=0$ and
choose signs as in (4). The vector $(t/2,0,\ldots,0)$ lies within
$K^{7/4}$ of the half sum, so choose $w$ on the selected centers
as before with $F_0(w)=t/2$ and $F_{1+j_i}(w)=0$ for every $i$.
Now set $y=2w-Dw$ directly. The pairs are disjoint, giving height
at most two. The moment $U$ is zero, $F_0(y)=t$, and
$W_{0,j_i}(y)=2^{j_i}F_1(w)-F_{1+j_i}(w)=0$ at all cuts.
