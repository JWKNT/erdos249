# Distinct middle values for corrections on two positions

Write $L=\ln X$, $a_i=\varphi(i)/2$, $P_2=0$ and
$P_i=2P_{i-1}+a_i$ for $i\ge3$. Use the keys
$$
 x_i=(W_i,P_{i-1}\bmod M),\qquad W_i=2a_i+a_{i+1},
 \qquad 16X\le M\le X^2
$$
with $M$ dyadic. Extend $x,W,A,P$ linearly to combinations of
sites, with $A([i])=a_i$, $P([i])=P_{i-1}$. A strict row here
means a balanced ternary combination $y$ with $x(y)=0$, $A(y)\ne0$.
When $M/X\to\infty$ and the support is bounded, these are the
strict drops of [the short window argument](strict-window.md).
Our goal is to compare the prefixes at **two** given positions
by short corrections, retaining a nonzero middle increment.

## 1. Results

In any fixed proportional subinterval $J\subset[2.4X,2.7X]$
of positive length, take $s=10$. We may take $s=9$ if
$M=o(X^2/L^6)$. There is a set $\mathcal F$ of $\gg X^2$ low
keys, each represented by corrections $u$ with these properties.

* Each $u$ has exactly $s$ distinct sites in $J$, three with
  minus signs, and the signs are fixed by parity. For every key
  there are at least two choices with $A(u)$ differing by at
  least $4cX$, where $c>0$ depends only on $J$.
* Suppose $g_i$ in any abelian group annihilate the strict rows
  in $J$ of support at most $2s$ with $|A(y)|\ge cX$.
  Then $g(u)=\sum_i u_i g_i$
  is constant over the representations of each key.
  If the actual $g_i=P_{i-1}\bmod 2^D$ satisfy this hypothesis,
  the common value has
  the form $B_0+e\bmod 2^D$, with $B_0$ independent of the key
  and $|e|\le6X$.

Thus two positions $i,j$ outside $J$ with
$(x_i+\mathcal F)\cap(x_j+\mathcal F)\ne\varnothing$
give a strict row with $|A(y)|\ge cX$ on at most $2s+2$ sites, using both positions
if they are distinct. Unless there is a visible strict row of
at most this size with $|A(y)|\ge cX$ and $2^D\nmid P(y)$, they satisfy
$$
     \operatorname{dist}(P_{i-1}-P_{j-1},2^D\mathbb Z)\le12X. \tag{1}
$$
Indeed choose the two corrections to make the middle values
differ by at least $cX$ after adding the target sites. Subtract and cancel.
In any set of $N\ge C M/X$ distinct target sites outside $J$
in the original interval there are $\gg N^2 X/M$ such unordered
pairs. The graph joining intersecting translates has independence
number $O(M/X)$ by packing in $O(XM)$ possible keys. Apply Turán
with a sufficiently large $C$.

There are three consequences. In all three we can restrict the
strict rows to those with $|A(y)|\ge cX$ for an absolute $c>0$.

1. In [the short window criterion](strict-window.md#1-a-test-with-at-most-28-signs)
   **20 signs suffice**, with the same precision formulas and
   a possibly larger $C_*$. One can take any $H\to\infty$
   with $H=o(X/L^6)$.
2. For **any** dyadic $M\le X^2$ with $M/X\to\infty$, put
   $h=\lceil C_1\sqrt{M/X}\rceil$ and $D=\lceil\log_2 X\rceil+4h$,
   with $C_1$ sufficiently large absolute. A strict row on
   **at most 24 signs** with $2^D\nmid P(y)$ exists at unbounded
   integer scales if and only if $S=\sum_{n\ge1}2^{-n}\varphi(n)$
   is irrational. At quadratic precision this uses $O(\sqrt X)$
   bits, with normalized endpoint errors $O(1/X)$.
3. On the whole interval the binary kernel of the **strict** rows
   on at most $2s+2$ signs has dimension $O((M/X)L)$. This also
   bounds the number of free bits in a consistent
   [one-bit system](strict-bit.md#1-a-binary-certificate).

These statements allow auxiliary signs. They do not prove a
split on the two target sites alone or a one-bit obstruction
at the prescribed $M$.

## 2. A third coordinate in the Chen estimate

Use fixed disjoint families of primes from
[the triple estimate](chen-triples.md) in the interior of
$J/2$, with one common type and different ratios $f_d/d$,
where $f_d=\varphi(d)$. Write $N_0=X/L^2$. Each family can be
trimmed to size $\asymp N_0$. For triples $z=(p_1,p_2,p_3)$,
one from each of three families, put
$$
      F(z)=\sum_{p\in z}(\varphi(p),\varphi(p+1)),\qquad
      E(z)=\sum_{p\in z}\varphi(2p+1).
$$
The total ordered energy of $F$ is $O(N_0^6/X^2)$ by that
estimate. We claim
$$
 \#\{(z,z'):F(z)=F(z'),\ E(z)=E(z')\}=o(N_0^6/X^2).         \tag{2}
$$
Consequently for any function $e$ the number of triples with
$E(z)=e(F(z))$ is $o(N_0^3)$, by Cauchy–Schwarz and $O(X^2)$
possible $F$. This holds under arbitrary further restrictions.

Here are details of the refinement. Use the six indices of
[Sections 1–4 of the triple estimate](chen-triples.md#1-the-linear-systems),
in three consecutive pairs with signs $\epsilon_i=(-1)^{i+1}$,
and its notation $t_i,q_i,D,g,\Delta,\delta,\mathfrak S(D)$
locally. In particular $p_i=d_i t_i q_i-1$ and the prime
type uses $t_i=1$. The bad lattices there already cost
$o(X^4/L^{12})$. On good lattices use coordinates $y_i=t_i q_i/X$
inside a fixed ball. Up to fixed nonzero factors the two
equations have rows
$$
   (\epsilon_i d_i)_i,\qquad
   (\epsilon_i f_i(1-1/t_i))_i
$$
for semiprimes, with $1-1/t_i$ replaced by $1$ for the prime
type. These rows tend uniformly to two independent fixed rows.

We spell out two allowed refinements of the upper sieve there.
For any fixed cutoff $w$, use independently at each prime
$\ell\le w$ the uniform model on the reduction of the solution
coset modulo $\ell\Lambda$, conditioned at
$\ell>30$, $\ell\nmid D$ on all twelve prime exclusions being
avoided. At other primes use the unconditioned model.
For any restriction on these finite residues and a slab in
the scaled affine plane chosen separately for each residue class,
the upper bound is
$$
   \ll \frac{\mathfrak S(D)}{L^{12}\Delta}
       \mathbb E[\mathbf 1_{\rm restriction}
          \operatorname{vol}_4(\text{slab}\cap\text{ball})]
       +o_w(L^{-12}/\Delta).                                  \tag{3}
$$
The implied constant is independent of the fixed cutoff and
slabs. Indeed split into these residue classes first and apply
the same band majorant above $w$. The local survival factors up
to $w$ are restored on summing. In the lattice estimate (5) there
the boundary neighborhood bound stays uniform after intersection
with two half spaces, by bounding a ball layer and two flat
layers. The fixed extra modulus only changes the error constant.
The same proof allows one additional prime $w<\ell\le L$
for a single residue condition, using the whole ball. In that
case one can include this prime in the independent model and
omit it from the majorant, with error $O_w(X^{-\delta/3}/\Delta)$
even after summing over these primes. Indeed (5) costs an
extra factor at most $O_w(L)$ after summing over residue classes,
and the original summed error has exponent $-\delta/2$.

First restrict to $\mathfrak S(D)\le K_0$ for a large fixed
$K_0$. The cost of the complement relative to $X^4/L^{12}$ is
$o_{K_0\to\infty}(1)$ uniformly. Use (4) and (6) of that proof
with Hölder and the sixth moment of $\mathfrak S(D)$, which
follows there by the same single-minor argument for any fixed
moment. For the prime type $D$ is fixed.

Let
$$
 R_i(w)=\prod_{\ell\mid 2p_i+1,\ \ell\le w}(1-1/\ell).
$$
In the finite model each eligible $\ell>30$, $\ell\nmid D$
has probability $1/\ell+O(1/\ell^2)$ to hit $2p_i+1$.
Indeed its root in $q_i$ is distinct from the two excluded
roots, and any pair of coordinates is uniform before conditioning.
The probability of hitting both slots 1 and 2 is $O(1/\ell^2)$,
so exactly one is hit with probability $2/\ell+O(1/\ell^2)$.
All other primes have total reciprocal sum $O_{K_0}(1)$.
Thus $\mathbb E[-\log R_2(w)]\ll_{K_0}1$.

For any $\eta>0$ there is $\kappa>0$ such that, uniformly for
all sufficiently large fixed $w$ and these lattices,
$$
                  \Pr(|R_1(w)-R_2(w)|<\kappa)<\eta .          \tag{4}
$$
To see it first exclude $R_2(w)<c_0$ at cost $<\eta/2$
by choosing $c_0>0$ small. For a fixed large $w_0\le w$,
condition on all primes above $w_0$. The ratio contributed by
primes at most $w_0$ has atoms of mass at most
$\prod_{30<\ell\le w_0,\ \ell\nmid D}(1-c/\ell)$ for some
absolute $c>0$. Indeed distinct signed exponent lists in
$\prod ((\ell-1)/\ell)^{e_\ell}$ have different products by
looking at the largest differing prime. Use independence and
the probabilities just computed, skipping a fixed initial set
if necessary. This maximum tends uniformly to zero by Mertens
and the bound on skipped reciprocal mass. Choose $w_0$ giving
maximum $<\eta/2$. The finite list of possible log ratios has
positive minimum spacing. Taking $\kappa$ small enough, the
interval $|R_1(w)/R_2(w)-1|<\kappa/c_0$ can then meet at most
one translated log value. This proves (4).

We also need to discard large prime factors in the Euler products.
For each $i$, the total of
$\sum_{\ell>w,\ \ell\mid 2p_i+1}1/\ell$ over all collisions of $F$,
on the good lattices, is
$$
                (o_{w\to\infty}(1)+o_w(1))X^4/L^{12}.         \tag{5}
$$
For $\ell>L$ the inner sum is deterministically $O(1/\log L)$.
For $w<\ell\le L$ not dividing $D$, (3) with the additional
prime costs $O(1/\ell^2)$ relative to its main sieve bound
including the reciprocal weight. For $\ell\mid D$ use the
trivial loss $1/\ell$. Its tail tends to zero after averaging.
Indeed with the measure $\prod 1/t_i$ of Section 4 there,
the integral of $\sum_{w<\ell\le L,\ \ell\mid D}1/\ell$ is
$O(\sum_{\ell>w}1/(\ell\varphi(\ell)))$ for $w$ exceeding
the fixed exceptional primes. Fixing one factor in a cross
minor permits at most one residue of the other, and
Brun–Titchmarsh applies as in that section. The same bound
suffices with the weight $g\mathfrak S(D)$ after restricting
to bounded $g,\mathfrak S(D)$, and the discarded weighted
tail tends uniformly to zero by Hölder as above since
$\sum_{\ell\mid D}1/\ell\ll 1+\log\mathfrak S(D)$.
This proves (5).

Outside an arbitrarily small fraction on the scale $X^4/L^{12}$,
we may now impose $|R_1(w)-R_2(w)|\ge\kappa$ and replace each
actual Euler product by $R_i(w)$ to accuracy $\xi$, by (3)–(5).
Choose $K_0$, then $\eta,\kappa$, then $\xi$ small compared
with $\kappa$, and finally the fixed $w$ sufficiently large.
Equality of the $E$ sums forces
$$
             \left|\sum_i\epsilon_i d_i R_i(w)y_i\right|
                               \ll\xi+1/X.
$$
The norm of this form restricted to the direction plane is
$\gg\kappa$ for large $X$. In the limiting plane the direction
$(1,1,0,0,0,0)$ already gives this, since $d_1=d_2$.
Orthogonal projection onto the actual kernel changes that
direction by $o(1)$ uniformly. The slab therefore has volume
$O((\xi+1/X)/\kappa)$. Apply (3) and sum as in the triple
estimate. Since $\xi/\kappa$ can be arbitrarily small, this proves (2).
In fact replacing $E(z)=E(z')$ by $|E(z)-E(z')|\le\epsilon X$
adds only $O(\epsilon/\kappa)$ to the volume bound. Thus
$$
 \lim_{\epsilon\downarrow0}\limsup_{X\to\infty}
  N_0^{-3}\sup_e
  \#\{z:|E(z)-e(F(z))|\le\epsilon X\}=0
$$
by the same Cauchy–Schwarz argument, using tolerance $2\epsilon X$
on pairs.

## 3. Replacing three doubled starts

Use a sufficiently large fixed number of the families of Section 2,
trimmed to the same size $n\asymp N_0$. A start is $i=2p$.
For $z=(i,j,k)$ in three distinct families consider
$$
        U(z)=\sum_{v\in z}(2[v]-[v+1]).
$$
Its exact prefix sum is $-\sum_{v\in z}a_v$ and its $W$ sum is
$\sum_{v\in z}(4a_v-a_{v+2})$. As $a_{2p}=a_p$ and
$a_{2p+2}=2a_{p+1}$, the low key is equivalent to $F(z)$
of Section 2. There is no wrap ambiguity since $M\ge16X$.
Also $A(U(z))=2\sum_{v\in z}a_v-E(z)/2$. In particular for
any prescribed value of $A(U(z))$ per $F(z)$ only $o(n^3)$
triples attain it.

For a list $e$ of starts, one per specified family, write
$h(e)=\sum_{i\in e}x_i$ and $v(e)=\sum_{i\in e}a_i$.
A class consists of all lists on those families with one given
$h$. For each original triple we shall replace one or more lists
in its positive terms by other members of their respective classes.
A fourth distinct family can supply a helper $b$ in the case
$s=10$. Then the original expression is $U(z)+[b]$.
All replacements will be disjoint from the original list of
starts and from one another, so the resulting vector uses
nine sites, or ten with the helper.

We give the selection details because preserving distinct $A$
requires some control of the replacements in both directions.
All numerical thresholds below are absolute constants.

* If in three families at least half the starts have a singleton
  class of size at least $K_1=10^4$, take these triples, replacing
  one copy of each start separately. Here a singleton class means
  the class of a list of length one.
* Otherwise discard at most two families. From every remaining
  family choose starts in singleton classes smaller than $K_1$,
  retaining one per key. Trim them to a common size again,
  still $\asymp N_0$, and use $n$ for that new size. All later
  classes are formed after this trimming. Call a cross pair rich
  if its class has size at least $K_2=10^{10}$. In a pair class
  different pairs are disjoint by uniqueness of single keys.
* If at least $1/100$ of all cross pairs are rich, there are
  three families with at least $10^{-5}n^3$ triples $(i,j,k)$
  for which $(i,j)$ and $(j,k)$ are rich. Indeed choose the
  middle start randomly and take two independent starts outside
  its family. By Cauchy–Schwarz both pairs are rich with
  probability at least $10^{-4}$. Equal outside families cost
  at most the reciprocal of the number of remaining outside
  families, which we can take larger than $10^5$. Fix the
  three families by averaging. Replace the two lists
  $(i,j),(j,k)$, using **both copies** of $j$. When choosing a
  replacement for the second list, avoid the middle site chosen
  for the first. This forbids at most one member of its class.
* Otherwise call a triple rich if its class has at least
  $K_3=10^{16}$ members. If at least a tenth of all triples
  are rich, a proportion at least $.07$ are rich and contain
  no rich pair, by the union bound. Fix three families attaining
  this density. Replace one copy of the entire triple.
  Each original of this kind meets at most $3K_2$ members of
  its class, since fixing any one site leaves a pair in the
  class of the complementary pair. This case always applies
  here if $M=o(X^2/L^6)$, since there are only $O(XM)=o(n^3)$
  possible sums for each choice of three families.
* In the remaining case take ordered quadruples in distinct
  families, viewing their fourth coordinate as the helper.
  A proportion at least $.6$ contain no rich triple. For some
  fixed four families at least half of the quadruples have
  this property and lie in classes of size at least
  $K_4=10^{22}$, since the number of classes is $O(XM)=o(n^4)$.
  Such a quadruple meets at most $4K_3$ members of its class.
  Replace this whole list once.

Here and below we use the word original for a selected triple,
or quadruple in the last case. We describe a common trimming
rule for each list used in the construction. Its class size is
at least $K_r$ for list length $r$. Write $D_r=1,1,3K_2,4K_3$
respectively for the bounds on the number of members meeting
the list, including itself. In each such class order by $v$,
breaking ties arbitrarily. Exclude originals whose list is among
the first or last $4D_r+10$ members. Per list slot this costs
at most $(8D_r+20)/K_r$ of all possible originals on the
chosen families. In particular a positive proportion remains
in each case, including the two rich pair case. Every remaining
original admits replacements all with $v$ weakly increasing,
and also replacements all with $v$ weakly decreasing. The
bounds on intersections allow the disjoint choices above.

Group the originals by $F(z)$ and, if present, $b$. Discard
groups whose formal middle values have diameter less than $4cX$.
This costs at most $10^{-7}n^3$ triples for each fixed helper,
or $10^{-7}n^3$ total in its absence, by choosing $c$ small
enough. Indeed such groups prescribe $A(U(z))$ to accuracy
$4cX$ per $F(z)$, and Section 2 is uniform in that prescription
and over the fixed finite list of families. In each remaining
group the actual ternary corrections have middle values
separated by at least $4cX$ too. Apply the
downward choices to an original with smaller value and the
upward choices to one with larger value.

## 4. Transfer to the actual high labels

Suppose $g$ annihilates all strict rows in the interval on
$\le2s$ sites with $|A(y)|\ge cX$. For each remaining group, **every** legal
replacement of **every** remaining original in that group
gives the same $g$ sum. Indeed all corrections have the same
low key. The difference of two with middle values at distance
at least $cX$ is an allowed strict row because all signs are
fixed by parity. For two closer values at least one of the
two extremes is at distance at least $cX$ from both. Compare
both to this third correction.

We show that for many originals the common sum is exactly
$g(U(z))$, plus $g_b$ if using a helper. This step matters
since an individual replacement might have zero middle change,
and so need not itself be a strict row.

For each slot of a replaced list, mark the members of its
class that occur in this slot in at least one remaining
original. Exclude originals whose list is in a class with
at most $D_r$ marked members. This costs at most $D_r/K_r$
of all possible originals per slot. For any original still
under consideration and any replaced list $e$ in it,
there is another marked member $e'$ disjoint from $e$.
Choose a witnessing original for $e'$ from before this last
exclusion. It can use either $e$ or a third class member
$e''$ disjoint from both as its replacement, leaving all
other replacements unchanged. Indeed choose $e''$ first,
then choose the other replacements. In the two-pair case
the other replacement must avoid at most two specified extra
middle starts, besides its original one. The class size
bounds suffice. The first paragraph gives
$$
                    \sum_{i\in e}g_i=\sum_{i\in e''}g_i .
$$
We can use $e''$ in the original we started from, choosing
these third members successively and avoiding the already
used middle start in the two-pair case. Thus the original
formal sum is the common $g$ sum as claimed.

A positive proportion of originals survives. Fix one helper
with $\gg n^3$ surviving triples if applicable. Cauchy–Schwarz
and the energy bound for $F$ give $\gg X^2$ distinct keys.
For each such key keep all the corrections from its group
before the last exclusion, to retain middle diversity.
The actual prefix of the formal expression is a fixed
translate of an integer of magnitude at most $6X$.
If nine sites suffice where ten are allowed, pad every
correction by the same unused even site, also translating
the formal sum. The prime families can start in a smaller
fixed proportional interval leaving space for this.
This proves the assertions on $\mathcal F$.

## 5. The precision and dimension bounds

For the first consequence use $M=2^r$ with
$r=\lceil\log_2 X\rceil+\lfloor\log_2 H\rfloor-C_*$
as in [the short window test](strict-window.md).
Take $J\subset[2.5X,2.6X]$. Every target block of length
$\lfloor H/4\rfloor$ starting at an integer
$b\in[2.41X,2.44X]$ gives (1) under failure of the test,
since $C_*$ can make $CM/X<H/5$. The same determinant
argument in Sections 4–5 there applies, since $H=o(X)$.
The support cost is $2(9+1)=20$.

For the second consequence use a block of $h$ consecutive
sites starting at any such $b$. Add all two-element subsets
of this block to the correction list. There are
$\gg h^2 X^2$ choices and $O(XM)$ low keys, giving a collision
for $C_1$ large enough. It uses two different subsets by
retaining a single entry per correction key for this counting
step. Vary the representations after the collision to ensure
middle values separated by at least $cX$. Their difference is
a strict row of support at most $2(10+2)=24$. If all allowed
strict rows up to that size vanish at high
precision, the conclusion (1) holds with the difference of
two two-element prefix sums instead of the single difference.
Use
$$
       P_{i-1}+s_{i-1}=2^{i-2}(S-3/4),\qquad
       s_{i-1}=\sum_{j\ge0}a_{i+j}2^{-1-j}\le2X .
$$
Writing $j_b$ for the absolute difference of the two sums
of $2^u$ over offsets $0\le u<h$, we obtain
$$
  0<j_b<2^h,\qquad
  \|j_b 2^{b-2-D}(S-3/4)\|_{\mathbb R/\mathbb Z}
                       \le20X/2^D\ll2^{-4h}.
$$
The difference is nonzero by binary uniqueness. For nearest
integers $p_b$ the determinant
$2p_b j_{b+1}-p_{b+1} j_b$ has magnitude $O(2^{-3h})<1$,
so $3/4+p_b/(j_b 2^{b-2-D})$ is independent of $b$.
The first $b$ bounds its denominator by a divisor of
$2^{\lfloor2.42X\rfloor}j_b$, and the last bounds its error
from $S$ by $2^{-2.43X}$. Since $h=o(X)$, such rational
approximations at every large integer scale agree at consecutive
scales by the common denominator bound. Conversely for rational
$S$ with odd denominator part $q$, a successful strict row
forces its real tail sum to be a multiple of $M/q$, hence zero
eventually by the bounded support and $M/X\to\infty$. This
forces $2^D\mid P(y)$, a contradiction. As in the short window
test the [translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/L$ legal depths.

Finally apply [the binary edge count](strict-lifts.md#3-an-elementary-counting-bound)
to the correction list in one half of the interval, appending
the coordinate functionals of the binary kernel. By Section 4
the appended value is well defined for each correction key.
After translating by one site in the other half, any collision
still gives equal appended values since the representations
can be chosen to make the row strict. Thus the union of
translates by sites with independent functionals has size
$O(XM)$ and the list has size $\gg X^2$. The edge count bounds
the dimension from that half by $O((M/X)L)$. Reverse the two
halves and add. This proves the third consequence.

## 6. An unconditional estimate at quadratic precision

Fix $0<\varepsilon<1$. For every large integer $X$ and dyadic
$X^2/2\le M\le X^2$, there are $\gg X/L^2$ pairwise disjoint
strict rows on at most **22 signs** in $[2.4X,2.7X]$ with
$$
       |A(y)|\gg X,\qquad |T(y)|\le X^{-1+\varepsilon},
       \qquad T([i])=s_{i-1}.
$$
Here $W(y)=0$ and $M\mid P(y)$ are exact. Visibility is open.
In particular the normalized endpoint errors are
$O(X^{-3+\varepsilon})$. The middle increment is large in
ordinary absolute value.

To prove this, append the integer
$\lfloor T([i])/r\rfloor$ to every low key with
$r=X^{-1+\varepsilon}/22$. Run Section 3 with the resulting
keys. We can use the same $F,E$ as before, since for each
start $i$ one has $2T([i])-T([i+1])=a_i$. Thus for fixed
$F(z)$ the new coordinate of $U(z)$ lies in an interval of
length nine. In grouping by $F(z)$ and the helpers also
group by that coordinate, which costs at most ten choices.
Section 2 still gives a positive constant separation on the
scale $X$ between two middle values in each retained group.
Choose $c$ small enough for ten applications of the interval
estimate. The actual replacements preserve this separation
by the two directions in Section 3.

Here is the only change to the list selection. With the extra
coordinate, lists from a fixed number of families have
$O(XM\cdot X/r)=O(X^{5-\varepsilon})=o(n^5)$ possible sums.
Call a quadruple rich for classes of size at least $K_4$.
Choose the proportion thresholds as follows. Use $1/1000$
instead of $1/100$ for cross pairs, $1/100$ instead of
$1/10$ for triples, and $1/10$ for quadruples. In the dense
pair case take more than $10^7$ outside families to give
joint density at least $9\cdot10^{-7}$ by the same argument.
The two-pair trimming then costs at most $56/K_2$, and we
can require the middle-value discard to cost at most
$10^{-8}$ of all triples per choice of helpers. In the
triple and quadruple cases the union bounds now leave
proportions at least $.007$ and $.06$ respectively, using the
list construction for the first threshold reached. If fewer
than a tenth of quadruples are rich, at least half of the
ordered quintuples in distinct families contain no rich
quadruple. Among these all but $o(n^5)$ per fixed list of
families have class size at least $K_5=10^{28}$.
A retained quintuple meets at most $5K_4$ class members.
Use the first three starts for $U(z)$ and the last two as
helpers. Replace one copy of this entire list, with the same
two-sided trimming using $D_5=5K_4$. The resulting correction
has eleven sites.

Subtract two corrections of the same group with separated
middle values. All signs remain ternary on cancellation.
Equality of the bin sums implies $|T(y)|\le22r$. Deletions
of a sufficiently small fixed multiple of $N_0$ sites before
the construction have no effect on the proof. Simply discard
a prime if its start or successor was deleted, then trim to
a common size still $\asymp N_0$. Iterating with all earlier
supports deleted proves the disjoint count. The exact prefix
is nonzero for a nonzero ternary vector, since the positive
prefixes grow by more than a factor two at each step.
