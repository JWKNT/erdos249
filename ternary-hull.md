# Testing a proposed binary moment at height one

Use the notation of [the one-unit rounding bound](one-unit.md).
In particular $B=K+3$, $cK\le h\le CK$ for fixed $0<c<C$,
$t_i=(s_{B+i},s_{B+i+K})$ and $v_i=2t_i-t_{i+1}$.
Given $0\le U<2^{h-1}$ let
$$
 \mathcal C_U=\operatorname{conv}\left\{
       \sum_{i<h} y_i t_i:
       y_i\in\{-1,0,1\},\quad \sum_{i<h}2^iy_i=U
                      \right\}.
$$
For odd $p$ put
$$
 \tau=2^{K+2}US-p,\qquad w=(\tau,2^K\tau).
$$
An exact ternary witness with these parameters must satisfy
$w\in\mathcal C_U$. We give a converse up to a thin layer at the
boundary, under checkable conditions on $U$.

**Theorem.** Fix $0<\epsilon<1$. Except for a proportion
$O(\exp(-K^{c_\epsilon}))$ of the integers $0\le U<2^{h-1}$, with
$c_\epsilon>0$, both statements below hold for all large $K$.

* $\mathcal C_U$ contains a ball of radius $c'K^2$ about zero,
  where $c'>0$ depends only on $c,C$.
* For every odd integer $p$, if the ball of radius $K^{1+\epsilon}$
  about $w$ lies in $\mathcal C_U$, then $w$ is attained by a
  ternary vector of moment $U$ with $W(y)=0$ and $F_0(y)$ odd.

The theorem tests the actual directional boundary, extending
[the sufficient small-error condition](inside-width.md)
for a fixed number of equal blocks in the case of a single block.
The exceptional proportion here concerns all moments. It could
include all those meeting a required small phase error. Section 2
gives a deterministic sufficient condition for a specific moment.

## 1. Legal paths

Write $U=\sum_{i<h} b_i2^i$, $b_i\in\{0,1\}$, with $b_{h-1}=0$.
As in [the minimum width verifier](experiments/minwidth.md#4-testing-all-signed-expansions-at-once),
all ternary expansions with this moment are
$$
 c_{-1}=c_{h-1}=0,\qquad c_i\in\{c_{i-1},b_i\},
 \qquad y_i=b_i+c_{i-1}-2c_i .
 \tag{1}
$$
Indeed a prefix difference divided by $2^{i+1}$ gives the binary
carry, an integer strictly between $-1$ and $2$. The local rule
is precisely the condition on the digit. The endpoint vector is
$$
 \sum_{i<h}b_i t_i-\sum_{i<h-1}c_i v_i.
 \tag{2}
$$
Thus every path gives an element of $w+\mathbb Z^2$, by the
congruences of [the rounding proof](one-unit.md). For any given
direction, maximizing (2) is a two-state dynamic program. Keep
the best running value for each of the two possible outgoing
carries, taking the maximum over the allowed transitions in (1).

Let $R$ be the maximum length of a run of equal bits, including
the last bit. A prescribed legal portion of a path can be followed
after a change of its incoming carry by altering at most $R$
outgoing carries at the start of the portion. Indeed while the
actual and prescribed states disagree, keep the actual state
until the prescribed outgoing state equals the current bit.
At such a position that state can always be taken. Before then
the prescribed states are constant and the bits must all equal
their opposite. This also shows that a terminal requirement
$c_{h-1}=0$ is respected, since the last bit equals zero.

## 2. A deterministic reserve condition

Choose indices $\mathcal M\subseteq[1,h-3]$ with mutual
distances at least three and $b_{i-1}\ne b_i$ for every
$i\in\mathcal M$. Suppose the subset sums of $v_i$ over
$\mathcal M$ contain all integer points within
$$
 C_1 K(R+1)\ln K
 \tag{3}
$$
of their half sum, with $C_1$ sufficiently large depending only
on $c,C$. Then it suffices that the ball of radius
$$
 C_2 K(R+1)|\mathcal M|
 \tag{4}
$$
about $w$ be contained in $\mathcal C_U$, with $C_2$ sufficiently
large depending only on $c,C$.

To see this, require the locks $c_{i-1}=b_{i-1}$ and
$c_{i+1}=b_{i+1}$ at each selected triple. Then $c_i$ is free
and affects no subsequent carry. Temporarily set it to $1/2$,
meaning the midpoint of the two legal options. Let $\mathcal P$
be the resulting finite set of midpoint paths. Any original path
can be changed to one of these midpoint paths by setting the
triple states and following the original path in every intervening
portion using the repair in Section 1. The change of (2) has norm
at most (4) since each $|v_i|\ll_C K$. Hence in every unit
direction the support function of the midpoint paths falls short
of that of $\mathcal C_U$ by at most (4). By the ball hypothesis
and separation, their convex hull contains $w$.

Use the path-splitting argument of
[the internal correction proof](inside-width.md#3-height-two-with-few-exceptional-positions)
on the summands of (2). We give details to track the locks.
Start with the entire interval of outgoing carries and the
given convex combination of complete midpoint paths for $w$.
At each round bisect the intervals still requiring mixtures into
integer halves, leaving singletons intact. The old sum is still
possible by taking mixtures independently on the smaller intervals
of the restrictions of complete midpoint paths. Keep the previously
fixed portions and use a representation with the fewest positive
weights on all remaining intervals. There are at most two more
positive weights than remaining intervals, by a linear dependence
using the two coordinates of the sum and one normalization per
interval. Therefore at most two intervals still require mixtures.
Keep the single chosen path restrictions fixed on the others.

In $O(\ln K)$ rounds only singletons need be mixed. Round the
at most two remaining mixtures arbitrarily at cost $O_C(K)$.
There are $O(\ln K)$ pieces in total. Concatenate their outgoing
states, using the repair of Section 1 at each boundary. The
locks are unaffected. More explicitly, one may set every reserved
midpoint to the same binary choice in every complete path before
repair. A lock $c_j=b_j$ always admits either incoming state, so
by the first lock of a triple the repair has ended. The middle
choice, if a piece starts there, is shared by all the paths,
and the preceding lock has already been respected. Restore all
midpoints after repairing. The total cost in (2) is now at most
(3).

Replace all midpoint choices by zero. The resulting vector
minus $w$ is integral and within (3) of
$\tfrac12\sum_{i\in\mathcal M}v_i$. A subset of the $v_i$
attains this difference. Take carry one on just that subset
and zero on the others. By (2) the result equals $w$, proving
the deterministic assertion.

## 3. The reserve exists for most moments

Take $a=\epsilon/2$ and choose $U$ uniformly as in the theorem.
The bits below $h-1$ are independent and fair. We show except
with probability $O(\exp(-K^{c_\epsilon}))$ that
$$
 R\le K^{a/4},\qquad |\mathcal M|\ll_C K^a
$$
for some reserve satisfying (3). The first estimate follows
by a union bound over possible run starts. Under these estimates
(4) is at most $K^{1+\epsilon}$ for large $K$.

Use the set $\mathcal N$ of the two parity bands in
[Section 2 of the rounding proof](one-unit.md#2-sparse-exact-corrections)
and the corresponding $G,E$. We need
$$
 G\ge K^{3-o(1)}I,\qquad
 E(\xi)\le K^{1-a/2}\ \Longrightarrow\
 |\xi|\le K^{-1-a/4+o(1)}
 \quad(\xi\in[-1/2,1/2]^2).
 \tag{5}
$$
The higher cutoff follows exactly as in that proof, with
the good-value tolerance $K^{-a/4}(\ln K)^{C_3}$ in the
close-pair argument. Indeed the coordinate isolation has cost
a fixed logarithmic power. The close pairs give a rational
frequency vector of polylogarithmic denominator with error
$K^{-1-a/4+o(1)}$. Its accumulated error in each scalar product
is $K^{-a/4+o(1)}$, and a nonintegral coordinate still costs
$K^{1-o(1)}$ in energy at isolated primes.

Independently of the bits, select each index in $\mathcal N$
with probability $\pi=K^{-1+a}$. Retain a selected index $i$
only when it has no other selected index within distance eight
and $b_{i-1}\ne b_i$. Its retention probability is at least
$\pi/4$ for large $K$. Within each residue class modulo $19$
the retention indicators are independent. As in the thinning
proof there, for weights in $[0,1]$ of total $W$, their retained
sum is $\gg\pi W$ except with probability at most
$\exp(-c_4\pi W)$. Also $|\mathcal M|\ll_C K^a$ outside a set
of probability $O(\exp(-c_5 K^a))$, by the exponential moment
of the original independent selections.

For the retained energy and Gram matrix the same polynomial nets
give
$$
 G'\ge K^{2+a-o(1)}I,\qquad
 E'(\xi)\gg K^{a/2}\quad\text{if } E(\xi)>K^{1-a/2},
$$
except with probability $O(\exp(-K^{c_\epsilon}))$. Indeed the
threshold on the original net sums is now $K^{1-a/2}/2$,
while for the normalized Gram weights the sums are at least
$K^{1-o(1)}$. As the probability that a given $U$ has no
successful selection is at most the joint failure probability
after averaging over $U$, this supplies the asserted estimate
on the exceptional moments.

For a target at radius (3) the Bernoulli tilt in the cited proof
changes the probabilities by at most
$K^{1+o(1)} K^{-2-a}K^{1+a/4}=o(1)$. On $E'(\xi)\le\ln^2 K$
the full energy satisfies the hypothesis of (5). Thus every
scalar product is $O(K^{-a/4+o(1)})$ and the sum of absolute
cubes is at most $O(K^{-a/4+o(1)}\ln^2 K)=o(1)$, since the
retained energy is an ordinary sum of squares there. Outside
this region the Fourier product is exponentially small in
$\ln^2 K$. The same Fourier inversion now proves (3).

## 4. Size of the convex hull

For fixed bits, start at carry zero. Before the final digit use
independent fair coins to keep the previous carry or copy $b_i$
at each step, and set the final carry to zero. All the preterminal
digits have conditional mean zero given the past, since the
two choices give opposite digits. The last digit costs $O_C(K)$
in (2)'s endpoint vector.

Use disjoint triples centered at indices $1\le i<h-2$ in a
single class modulo three. If $b_{i-1}\ne b_i$ and the coins
at both neighboring positions instruct copying the bit, then
the center carry can be chosen either way without affecting
subsequent states. For a given direction $\theta$, choose the
center to maximize the contribution in (2) on all these
triples. Relative to the independent coin expectation, this
gains $|\theta\cdot v_i|/2$ on the indicated event, which
has probability $1/4$ for each eligible triple. Thus the
support function for any unit $\theta$ is at least
$$
 \frac18\sum_{\substack{i\ \mathrm{in\ the\ class}\\ b_{i-1}\ne b_i}}
         |\theta\cdot v_i|-O_C(K).
 \tag{6}
$$

Use the two intervals $I_1,I_2$ of
[Section 4.1 of the rounding proof](one-unit.md#41-approximating-the-real-program).
Their sums of $v_i$ have determinant $\gg_{c,C}K^4$ by the
same translated totient estimate. Hence for every unit vector
$\theta$, the sum of $|\theta\cdot v_i|$ on $1\le i<h-2$
is $\gg_{c,C}K^2$, since dropping a bounded number of endpoints
costs only $O_C(K)$. For uniform bits the eligible indicators
are independent within each residue class modulo three and
have mean $1/2$. Apply the bounded-weight exponential estimate
of Section 3 to the class carrying the most weight for each
$\theta$, after normalizing by $O_C(K)$. A polynomial net on
the unit circle extends the result to all directions, with
failure probability $O_{c,C}(e^{-c_6 K})$. Hence (6), maximizing
over the three classes, is $\gg_{c,C}K^2$ simultaneously for
all directions. This proves the ball assertion and the theorem.
