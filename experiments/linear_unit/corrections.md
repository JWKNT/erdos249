# Corrections preserving the exact pairing at larger moduli

At the same depths as the [full linear theorem](full.md), apart
from $o(X)$ exceptions, fix any integer $|r|\le K/2$. For every
power of two $M$ in the ranges below, there is a signed set of
distinct columns with
$$
                       F_0=0,\qquad W_K\equiv r\pmod M .
$$
In each case we can avoid any fixed bounded number of prescribed
positions. Take any fixed $0<\epsilon<1/2$.

| Modulus range | At most this many signed columns |
|---|---:|
| $M\le K^{3/2-\epsilon}$ | 36 |
| $M\le K^{2-\epsilon}$ | 60 |
| $M\le K^{3-\epsilon}$ | 84 |

Thus at the quadratic modulus a triple with $F_0=1$ within $K/2$
of the midpoint could be corrected to an exact hit using at most
87 columns in total. This requires the initial approximation at
a depth where the correction theorem holds. Finding those
approximations remains open.

## 1. Centering the interval

In [the mixed construction](full.md#4-the-mixed-sum) use
$Y_1+Y_2-Y_3$. The proof works unchanged with step $-H_3$
in place of $H_3$. The local argument uses only invertibility of
the indicated coefficients. Work with the integer on the right
of (2) there before reducing modulo $M$. The identity with $W_K$
is valid modulo every power of two up to $2^K$, covering all
the indicated ranges.

At the center of the first parameter interval $Lu=165X$, the
first contribution is $-15065\cdot165X/L+O(1)$, since the four
signed densities sum to zero. Its magnitude is at most $.016X$
for large $X$. For the two other copies the normalized center is
the same, $J_ix_i=427X$. Each of their corresponding positions
therefore differs by $O(1)$ between the copies. The densities
$\varphi(c)/c$ in the four slots are
$$
                      \rho_1,\quad \rho_2,\quad
                      4/15,\quad \rho_4/3
$$
with the respective products from [Section 2](full.md#2-choosing-the-steps).
They differ by at most $.001$ in each slot. Writing each term
of (2) as a signed half of
$(\varphi(c)/c)(K+n+1)-\varphi(c)$, and using $K+n+1<3.1X$,
bounds the difference of the two contributions by
$4\cdot.001\cdot3.1X/2+O(1)<.007X$.
All the additive constants here are fixed, possibly very large.

Thus the interval obtained for the integer weighted sum has
center of absolute value less than $.023X$ and radius $.506X$.
Taking its union with its negative covers $[-K/2,K/2]$ since
$K\le1.01X$. For each integer in this range we have
$\gg X^2/(\ln X)^{12}$ ordered triples of parameters before
replacing repetitions. Two parameters determine the third.

## 2. Four positions as a single object

In each copy write $Y_i=2A_i+R_i$ with the sign of the copy
absorbed. Here $A_i$ consists of all four signed left positions,
and $R_i$ all four signed right positions. Each object separately
has $F_0=0$ by the cofactor equalities. Its label is just
$W_K\bmod M$. For each type each physical index belongs to at
most four objects since the four position maps are injective.

For the first row of the table use the largest allowed power of
two, so $M\gg K$. Take $\beta=1/2+\epsilon/2$ and call a label
heavy within a type if it occurs more than $X^\beta$ times.
At most $O(X^{2(1-\beta)})$ parameters in one copy can have both
labels heavy. Indeed there are $O(X^{1-\beta})$ heavy labels per
type, and together the two labels specify the linear weighted sum
modulo $M$, determining the parameter up to $O(1)$ choices by
the fixed nonzero step. Excluding triples with such a parameter
costs $O(X^{2-\epsilon})$.

Use the [matching argument](README.md#2-replacing-doubled-columns-without-increasing-the-count)
on these larger objects. For two light types a sum lacking
sufficiently many disjoint eight-position representations occurs
at most $O(X^\beta)$ times. Indeed a bounded set of physical
positions meets every representation, and fixing one of these
and its role determines the first object and the other label.
The disjointness threshold may be any sufficiently large fixed
constant depending on the number of prescribed exclusions.
Thus poor sums for two types in different copies cost
$$
                      O(MX^\beta)=O(X^{2-\epsilon/2})
$$
triples. Collisions and prescribed exclusions cost $O(X)$.

Each copy now has a light occurrence. For each light $A_i$ we
must replace at least one of its two occurrences. If exactly
one copy has light $A_i$, match it to any light occurrence in
a different copy. If two do, match those two. If three do, match
one occurrence from the first to one in the second and the other
from the first to one in the third. Replace each matched pair of
objects by a fresh representation with the same sum, then replace
one occurrence of each heavy $A_i$ separately. This gives
$3\cdot3\cdot4=36$ distinct columns. Reduction yields all smaller
powers of two.

## 3. A wider modulus range

For $s=2,3$ take $M$ the largest power of two $\le K^{s-\epsilon}$.
Within each pool of left objects $A_i$, partition the parameters
into a bounded number of classes such that distinct objects in a
class have disjoint supports. Greedy coloring suffices since every
index occurs in at most four objects and each object has four
indices.

Apply the [replacement lemma](../../sparse-interpolation.md#1-a-replacement-lemma)
to the labels in each class. There are at most $M$ possible sums
of $s$ labels. Fix a sufficiently large constant blocking allowance
to avoid all original positions, prescribed exclusions and earlier
replacements. Each physical position blocks at most one object in
a class. At most
$$
                    O(M^{1/s})=O(X^{1-\epsilon/s})
$$
parameters per class fail to allow replacement of their object by
at most $2s-1$ other signed objects in the class despite the
blockers. Discarding triples involving those parameters costs
$O(X^{2-\epsilon/s})$ choices. As before discard any collisions or
exclusions among the original positions.

For a surviving triple keep $A_i$ and $R_i$ and expand only the
second copy of $A_i$, separately for each $i$. This uses at most
$3\cdot4(2+2s-1)$ distinct positions, giving 60 or 84 respectively.
Every signed object still has zero current pairing. This proves
the other two rows and reduction again gives smaller powers.
