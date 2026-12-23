# Shortening a witness while keeping its moment

Use [the one-unit theorem](one-unit.md). At depth $K$, start $B=K+3$,
write $a_n=\varphi(n)/2$, $s_n=\sum_{l\ge1}2^{-l}a_{n+l}$ and
$t_i=(s_{B+i},s_{B+i+K})$. Put $N_h=2^h-1$. At width $m$ take
a **real** vector $y^*$ of peak at most a positive integer $H$ with
$$
 \sum_{i<m}2^i y_i^*=U,\qquad
 \sum_{i<m}y_i^* t_i=(\tau,2^K\tau),\qquad
 \tau=2^{K+2}US-p
 \tag{1}
$$
for integers $U,p$ with $p$ odd. Any integer solution of (1) has odd
current pairing and zero weighted sum. In particular we can start
with any ternary witness and $H=1$.

**Theorem.** Fix $0<c<C$. Suppose $cK\le h\le m\le CK$,
$D\ge H+1$ integral and, for some integer $1\le l<h$,
$$
 D(m-h+l)\le K^{0.95},\qquad
 D N_h-|U|\ge (D+H)2^{h-l}.
 \tag{2}
$$
For all sufficiently large $K$ there is an **integer** solution with
the same $U,p$ at width $h$ and height at most $D$.

Thus whenever $D=\lceil |U|/N_h\rceil$ meets these conditions, it
is the **exact** minimum for this pair. The reverse bound follows
from the binary moment alone. In particular for a ternary witness
and fixed $s=m-h\ge1$ the formula works for $D\ge2$ outside a
relative distance $O_s(2^{-\lfloor\sqrt K\rfloor})$ from the
top of each height range, by taking $l=\lfloor\sqrt K\rfloor$.
This concerns the original projected pair. Another pair could
give a smaller overall height.

## 1. A terminal block and the exact corrections

Let $r=h-l$ and use the carry coordinates of
[Section 3 of the one-unit proof](one-unit.md#3-rounding-inside-a-fixed-binary-moment)
with $y^0=(U,0,\ldots,0)$. Thus
$$
 y_i^*=y_i^0+2c_i^*-c_{i-1}^*,\qquad
 c_{r-1}^*=\frac{\sum_{i<r}2^i y_i^*-U}{2^r}.
$$
Lock $c_{r-1}$ to the nearest integer. By (2),
$$
 |c_{r-1}^*|\le\frac{|U|+HN_r}{2^r}\le D N_l.
$$
We can therefore choose integer digits of magnitude at most $D$ at
$r,\ldots,h-1$ of moment $-c_{r-1}$ in units of $2^r$. For example,
write the absolute value as the sum of $D$ integers between zero and
$N_l$ and superpose their binary expansions with the common sign.
Set the digits at $h,\ldots,m-1$ to zero. Whatever legal prefix we
use with the lock, the full moment is then $U$. This terminal change
has endpoint error of norm
$$
 \left|\sum_{r\le i<m}(y_i-y_i^*)t_i\right|
 \ll K D(m-r)\le K^{1.95}\,O(1).
 \tag{3}
$$

We record why the prefix can correct this error **exactly**.
Apply [the directional lemma](one-unit.md#1-two-alternatives-for-a-direction)
at width $m$ to the original $y^*$ and cap $H$, since it has zero
weighted sum. Use the sparse reserved pairs of
[Section 2](one-unit.md#2-sparse-exact-corrections) in its two early
bands, which lie inside the prefix since $r\ge cK-K^{0.95}$.
Partition the prefix alone into the blocks of Section 3 there.
The final lock is exactly the nearest-integer lock already imposed.
All prefix digits in that construction have magnitude at most
$H+1\le D$.

In every unit direction the lemma supplies at least $K^{0.99}$
candidate positions or adjacent pairs. The deleted suffix, reserved
blocks, boundaries and termination steps discard only $O(K^{0.95})$
candidates. On the remaining free positions the same choices as in
[Section 3.2](one-unit.md#32-a-path-for-any-direction-on-the-free-blocks)
give total gain $\gg K^{1.99}/\ln^3 K$, while terminations and
reserved midpoints cost $O(K^{1.95})$. This still leaves a positive
projection after including (3). Separation therefore puts zero
in the convex hull of the total errors with the fixed terminal choice.

As in [Section 3.3](one-unit.md#33-matching-the-two-exact-coordinates),
at most two free blocks need be mixed. Rounding them costs
$O(K^{1.1})$. On taking the lower option in all reserved blocks
the full error is integral by the preserved moment and (1), and is
within $O(K^{1.1})$ of minus the reserved half sum. Their subset
sums cover this radius. Switching the selected pairs makes the
error zero. This proves the theorem.

## 2. The observed heights 4, 2, 1

Suppose a ternary witness has width $m$ and, for fixed
$0<\eta<1/4$,
$$
 3 N_{m-2}< |U|\le(1-\eta)N_m.
 \tag{4}
$$
At sufficiently large linear widths the exact heights **for its pair**
at $m-2,m-1,m$ are $4,2,1$ respectively. Indeed apply the theorem
twice with $l=\lfloor\sqrt K\rfloor$. Condition (4) supplies both
the capacity slack and the strict lower bounds. In particular, to
obtain these as the three global minima it remains only to rule out
other projected pairs at height three on $m-2$ columns or height
one on $m-1$ columns.

[Nine finite examples](experiments/folding.md) certify the three
global minima and use a common moment at every width. The finite
checks construct the shortened vectors directly. They do not need
the unspecified threshold in the theorem. Recurrence of such an
odd ternary witness at linear widths remains open.
