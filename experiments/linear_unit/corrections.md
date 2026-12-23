# Corrections preserving the exact pairing at larger moduli

**Update.** [Separating the pairs](forty.md) improves the quadratic
bound to 40.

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
| $M\le K^2/(\ln K)^{13}$ | 36 |
| $M\le K^{3-\epsilon}$ | 60 |

Thus at the quadratic modulus a triple with $F_0=1$ within $K/2$
of the midpoint could be corrected to an exact hit using at most
63 columns in total, or 43 with the update. This requires the initial approximation at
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

For bookkeeping, fix an integer $B$ larger than 100 times the
number of prescribed exclusions plus 10000. We always avoid all
original positions when inserting new representations. Each object
has four physical positions, and we use only a bounded number.
Thus at any stage fewer than $B$ positions are forbidden. Within
a fixed type each position lies in at most four objects.

Call a left label heavy if it occurs more than $10B$ times in its
pool. A heavy left object can always be replaced individually by
one fresh object. Other left labels are light. All multiplicity
constants below can depend on $B$ and the fixed progressions.

## 3. Keeping 36 columns up to a logarithmic loss

First take $M$ the largest power of two at most $K^2/(\ln K)^{13}$.
Thus $M\gg X$. Use the following two kinds of lists, in each
case indexed by a single good parameter in one of the three copies.

* One light left object $A_i$, using four positions.
* A full copy $Y_i=2A_i+R_i$ for which $A_i$ is heavy, using
  eight positions with repetitions on the left.

Both kinds have bounded label multiplicity. For the full copy
this follows from (5) of [the construction](full.md#2-choosing-the-steps)
since the step is nonzero and fixed. Any full copy used in a
new representation can have its extra occurrence of $A_i$
replaced separately at the end.

For any two kinds from different copies consider label sums on
disjoint physical supports. A sum is poor if it does not have
$10B$ representations with pairwise disjoint supports using
those two kinds. The number of ordered pairs of parameters giving
a poor sum is $O(M)$. In fact for each poor sum a maximal disjoint
family uses $O(B)$ positions meeting all representations.
Fixing one position and its role gives one parameter and thus
the label in the other role, of bounded multiplicity.

Of the $\gg X^2/(\ln X)^{12}$ triples in Section 1 discard those
with any such poor pair. Two parameters determine the third, so
this costs $O(M)=o(X^2/(\ln X)^{12})$ triples. Discard also the
$O(X)$ triples with collisions among the 24 original positions or
with prescribed exclusions. In fact two original positions from
different copies coincide at only $O(X)$ pairs of parameters by
injectivity. Each excluded position fixes one parameter and
leaves only $O(X)$ choices for the others.

In a surviving triple address the light left objects first.

* With none, only individual heavy replacements are needed.
* With one, match one occurrence with an entire different copy,
  which necessarily has a heavy left label.
* With two, match one occurrence from each.
* With three, match the first occurrence from copy one with an
  occurrence from copy two and the second with one from copy three.

For each match replace both lists by a fresh disjoint representation
of their sum. No new overlap is required because there are $10B$
disjoint choices. When a full copy is replaced, its replacement
still has a heavy left label by definition of the pool. Replace
one occurrence of every doubled heavy object separately, including
any new one. All changes preserve zero current pairing and the
weighted sum, at a total cost of 36 signed columns.

## 4. Sixty columns through the quadratic modulus and beyond

Now take $M$ the largest power of two at most $K^{3-\epsilon}$.
Call a light left object easy if, even after forbidding its own
support and any $B$ other positions, it can be expressed in the
label group as a signed sum of at most three fresh left objects
with disjoint supports. Otherwise call it hard. Fix one witnessing
forbidden set for each hard object, including its own support.

We give two replacement bounds.

**A single object.** All but $O(M^{1/3})$ parameters in each pool
permit replacing one occurrence of $A_i$ by at most five fresh
signed left objects despite the exclusions. Indeed partition the
pool into a bounded number of classes in which distinct objects
are disjoint. Greedy coloring suffices by the bounded incidence of
physical positions. In each class apply the
[replacement lemma](../../sparse-interpolation.md#1-a-replacement-lemma)
to its labels, with $s=3$, at most $M$ sums, and blocking allowance
$B$. Each forbidden position blocks at most one object of the class.
We can discard triples involving any exception at cost
$O(XM^{1/3})=o(X^2/(\ln X)^{12})$.

**A pair including a hard object.** Apart from a negligible set of
parameter triples, we can replace one occurrence each of a hard
left object and a light left object in a different copy by at most
four fresh signed left objects in total. This includes two hard
objects. We prove it in the next paragraphs.

Use the three pools of light left objects. For each choice of two
or three pools, allowing the same pool twice, call a sum poor if it
has fewer than $10B$ disjoint representations with one object per
role. Within every representation require disjoint supports. As in
Section 3, each poor pair sum has $O(1)$ representations. A hard
object $a$ and any light object $b$ missing its chosen forbidden
set necessarily have poor pair sum. Otherwise write that sum as
two fresh objects and subtract $b$. This is an expression for $a$
on at most three objects avoiding the chosen blockers, impossible.

For fixed roles there are only $O(M)$ triples $(a,b,c)$ of light
objects on disjoint supports for which all three pair sums and the
full sum are poor. For a fixed poor full sum, some bounded set of
positions meets every representation. Specifying one position and
role leaves a bounded choice for that object. The remaining pair
sum is then fixed and poor, hence has a bounded number of choices.

If a pool has fewer than $X^{1-\epsilon/2}$ hard objects, omit
parameter triples using those hard objects. This costs only
$O(X^{2-\epsilon/2})$ triples. Consider now a hard $a$ and a light
$b$ from different copies. Discard the $O(X)$ pairs where $b$
meets the chosen blockers of $a$. Try an auxiliary hard object
$c$ from the pool of $a$. Require $c$ to miss the chosen blockers
of $a$ and the support of $b$, and $b$ to miss the chosen blockers
of $c$. These conditions ensure that all three pair sums are poor.
Across all $(a,b,c)$ the exclusions on $c$ cost $O(X^2)$ choices,
since each forbidden set meets only $O(1)$ objects. A poor full
sum costs an additional $O(M)$ choices by the preceding count.

Whenever the full sum is not poor, choose $c$ avoiding the current
list of forbidden positions, then use a fresh representation of
$a+b+c$ avoiding those positions and $c$, and subtract $c$. This
replaces $a+b$ at the promised cost. To permit arbitrary current
exclusions, require more than $4B$ eligible choices of $c$. The
number of pairs $(a,b)$ failing this is
$$
              O\left(\frac{X^2+M}{X^{1-\epsilon/2}}\right)
                      =o(X^2/(\ln X)^{12}).
$$
Indeed each failing pair loses at least $X^{1-\epsilon/2}-4B$
choices in the preceding count. Since the original parameter pair
determines the third copy, this proves the pair bound for all
remaining triples.

Discard all exceptional triples just described, together with
collisions and prescribed exclusions as in Section 3. The initial
cost of a surviving triple is nine four-position objects counting
multiplicity. Heavy repetitions cost no extra objects, and an easy
repetition costs at most two extra. If there are no hard objects
the total extra cost is at most six. If there is exactly one hard
object and at most one easy object, use the single-object bound
for the hard one at an extra cost of four. If one is hard and
two easy, use the pair bound on the hard one and one easy one,
then handle the remaining easy one individually. If two are hard,
match them by the pair bound and handle the third individually.
With three hard objects use the pair bound twice, matching the
two occurrences of the first to one occurrence of each of the
other two. These joint replacements each cost only two extra
objects. Throughout, all new objects avoid the originals and
previous replacements. The final cost is at most
$4(9+6)=60$ signed columns.

In both modulus ranges the same representations also work after
reduction to smaller powers of two.
