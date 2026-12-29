# Simultaneous changes to every input in a terminal interval

The original comparison and an entire family of modified
comparisons have a common start. Every modified proper-divisor
sum has its own integer coefficient, chosen independently
at every address. We keep the original odd pairing,
true omission and frequency one.

## 1. Statement

Use [Late Deletions §1](paired-intact-late-deletions.md#1-statement)
with its notation, scan, legal strict gap $G$, legal step
primes $p$, two references, original actual angles $A_i$
and true omissions $U_i$. In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\qquad B=\ln m,\qquad P=m/10,\\
 h_0=2\prod_{q\le P}q,\qquad M=m^3,\qquad h=ph_0,\qquad
 N=\lfloor X^{.8}\rfloor,\qquad T=NMh_0,\\
 Y_j=X2^{-j},\quad c_j=\frac{\ln Y_j}B,\quad
 \rho=e^{-1/(8\ln 2)},\quad e(x)=\exp(2\pi\mathrm i x).
 \end{gathered}
$$
Here $q$ ranges over primes and the row $r$ is uniform
on $N\le r<2N$. Let $1<c_-<c_+<2$ be fixed and set
$v_-=1-1/c_-$. A local label is a pair $(v,j)$ with
$v\in\{0,1\}$ and $j$ a positive integer.

Take any set $\mathcal J$ of local labels with $c_j\ge c_-$
and any integer bounds $K_{v,j}\ge1$ satisfying
$$
              \sum_{(v,j)\in\mathcal J}\ln(K_{v,j}Y_j)=o(m).
                                                                  \tag{1}
$$
These inputs are inside the original short cutoff $L$.
Choose the bounds before choosing the step prime.
For any array of integers $k=(k_{u,v,j})$ put
$$
 \begin{aligned}
 |k_{u,v,j}|&\le K_{v,j},\qquad u=0,1,\quad (v,j)\in\mathcal J,\\
 n_{u,v,j}(r)&=t+2rh+uh+vG+j,\\
 R_k(t,r)&=\sum_{u,v,j}(-1)^{u+v} k_{u,v,j}2^{-j}
              V(n_{u,v,j}(r)).
 \end{aligned}
$$
Subtract $R_k$ from $A_i$. The new coefficient relative
to the original signed weight is $1-k_{u,v,j}$. Thus
$k_{u,v,j}=1$ deletes the entire proper-divisor input,
$2$ reverses it and $-1$ doubles it. Each choice is fixed
over the rows.

On local labels with $c_-\le c_j\le c_+$ outside $\mathcal J$,
also allow every prescription $F$ of Late Deletions, with its
signed removed turn $R_F$ and either convention for its finite
actions. Treat all labels in $\mathcal J$ as unavailable to
$F$. The associated gains and margins are
$$
 \begin{aligned}
 g_{i,F,k}^p(t)&=\Re\mathbb E_r[e(U_i)-e(A_i-R_F-R_k)],\\
 \delta(F,k)&=\begin{cases}
 .004& k_{u,v,j}\ne0\text{ at some }c_j\ge2,\\
 .008v_-& (F,k)\ne(0,0)\text{ otherwise},\\
 0& (F,k)=(0,0).
 \end{cases}
 \end{aligned}
$$

**Theorem.** In any interval $I$ of $\omega(T)$ consecutive
starts in the scan, all but $o(1)$ in proportion of the legal
primes have a start $t\in I$ satisfying simultaneously
$$
 \boxed{\displaystyle
       g_{i,F,k}^p(t)\ge\delta(F,k)
           \qquad (i=0,1,\ \text{all } F,k).}                  \tag{2}
$$
Keep the strict intact option under irrationality, and
on intervals $|I|\ge\varepsilon m T$ the quantitative
intact option with the exceptional-prime convention in
Late Deletions (1).

For example take all slots with
$$
       c_-B\le\ln Y_j\le W,\qquad |k_{u,v,j}|\le e^W,
                             \qquad W=o(\sqrt m).
$$
One may also include any bounded number with
$c_-B\le\ln Y_j=o(m)$ and $|k|\le e^{o(m)}$.
Every modified comparison here has a fixed positive
margin. The intact gains can still be zero.

### Conditional profile

Suppose that for a fixed positive proportion of legal
primes and at every start in $I$ there are $i,F,k$ with
$$
       \Re\mathbb E_r e(A_i-R_F-R_k)
                   \ge\rho-\delta(F,k)-o(1)
$$
uniformly. Set $u_F=\prod_{F(u,v,j)\ne0}1/c_j$ and
$$
 \begin{aligned}
  \theta_{u,v,j}&=2^{-j} n F_P(n)\mathbf1_{p\mid n}/p,
                         \quad n=n_{u,v,j}(N),\\
  W_k(t,p)&=\prod_{k_{u,v,j}\ne0}\left[
   \frac{B}{\ln(|k_{u,v,j}|Y_j)}
   e(-(-1)^{u+v} k_{u,v,j}\theta_{u,v,j})\right].
 \end{aligned}
$$
Here $F_P(n)=\prod_{q\mid n,\ q\le P}(1-1/q)$.
On every fixed strict concentric fraction of $I$, uniformly
for **every** legal prime, start and prescription, we have
$$
 \boxed{\displaystyle
    \mathbb E_r e(A_i-R_F-R_k)=
             u_F W_k(t,p)\mathbb E_r e(A_i)+o(1).}            \tag{3}
$$
The rotation in $W_k$ accounts for the step prime. We have
$|W_k|\le 1/c_-$ for $k\ne0$.

We first prove these conclusions with $\mathcal J$ restricted
to $c_j\ge2$. A product of a growing number of changed inputs
has mean tending to zero. In comparing two coefficient
assignments at one endpoint, a single differing label in
$\mathcal J$ then suffices to group the primes making similar
choices. Sections 6–8 cover the lower exponents.

## 2. Joint records on long progressions

Use all progressions in [Late Deletions §§2–5](paired-intact-late-deletions.md#2-late-prime-observations).
We refer to [Many](paired-intact-many.md) by name or with
the prefix M for its numbered equations. At a fixed
number of translated vertices retain reports through $m^4$
at the $O(B)$ omission and $F$ labels. For each $(v,j)\in\mathcal J$
add the reports through
$$
                     U_{v,j}=m^5 K_{v,j}Y_j .
$$
All labels have the same affine slope. Only primes above
$P$ need random reports on these progressions. Because
each exponent $c_j$ arises at most twice, (1) implies
$|\mathcal J|=o(\sqrt m)$ and $\sum\ln U_{v,j}=o(m)$.
All linear factors may be frozen on the whole progression,
as in Late Deletions §2. The total drift cost is
$X^{o(1)}T/X=o(1)$. Replace at each added label
$$
   k 2^{-j}V(n)
      = k 2^{-j} n_{\rm b}
                 \big(F_P(n)-F_{U_{v,j}}(n)\big)+o(1),
                                                                \tag{4}
$$
with errors still $o(1)$ **after summation**, since the
truncation cost per label is $O(m^{-4}+|k|2^{-j})$ and
$\max |k|2^{-j}=X^{-1+o(1)}$. For (4) one may take any
common base of the blocks as the frozen location for $n_{\rm b}$. In
particular no averaging over the initial residue is required.

The joint random report law is within $o(1)$ in total variation
of independent uniform residues at the reporting primes, using
the common residue for all tests at each prime. To check this
use [Late Variation §6](paired-intact-late-variation.md)
with $R=X^{.001}$ on every progression of at least $X^{.01}$
terms. The product $H$ of primes with a random hit has
$\mathbb E\ln H=O(B^2+\sum\ln U_{v,j})+o(1)=o(m)$ in
both laws by prime reciprocal summation and direct counting
(the rounding cost is $X^{o(1)-.01}$). Thus $H>R$ costs
$o(1)$. For each pattern with prescribed positive part
$H_0\le R$, majorize all remaining misses by the upper
square of Late Variation §3, using lengths $d\le R$ there.
Its expectation in the independent model, with the positive
prescription, is at most the exact pattern probability divided
by $1-\Pr(H>R)$. All random primes exceed $P$, and at each
the probability of a hit is at most $O(\sqrt m)/q=o(1)$.
A squarefree product $d$ costs at most
$(C\sqrt m)^{\omega(d)}\le d$ in absolute CRT coefficients
for all sufficiently large $m$, since each prime is $>P$.
The number of possible assignments of positive classes at
$H_0$ is likewise at most $H_0$. Summed CRT rounding therefore
costs $O(R^6 X^{-.01})=o(1)$. This proves the variation bound
by using the upper estimate on any event.

In the moving mean proof of Late Deletions (6)–(8), remove
the at most four named step primes from the reports on
the common long interval **before** conditioning on their
residues. Although their effect at a hit can be large,
the probability of any such hit at the specified vertices
is $O(\sqrt m/M)+o(1)=o(1)$ by counting. This replacement
works simultaneously for all prescriptions and residue
choices. Now the conditional law of all remaining reports
is the same up to $o(1)$ on every residue, by the preceding
proof. The centering at an unshared prime used there proves
(6) for the full family. On original remote row progressions
we never make this removal of the fixed prime $p$.

## 3. A joint law at selected vertices

On progressions of stride $2h_0$ there are no deterministic
prime hits above $P$. For an integer coefficient $a\ne0$
at a new label put $y=|a|Y_j$. Use the flag for presence
of a hit at $P<q\le y$ and the unit $e(a2^{-j}V(n))$.
Use only coefficients bounded by $C K_{v,j}$ for a fixed
$C$, allowing any fixed integral combinations of the
prescriptions. At $a=0$ the flag is inactive and the unit
one.

For any bounded number of lists of such coefficients, keep
the local product unit of each list and its inactivity flag
(no hit anywhere in that list). Include the differences of
each pair of lists. These data at translated vertices
satisfying Many (3) have a product limit across vertices,
independent of all the original observation data at those
vertices. This is along subsequences, as the parameters of
the lists vary. At a vertex the following rules hold.

* The probability of inactivity on any collection of lists
  is the product over labels of the limiting no-hit
  probabilities, interpreted as the limit of the products
  before passage to a subsequence. At each label take
  $B/\ln y$ with the **largest** $y$ from those lists,
  or one in the absence of any nonzero coefficient there.
  In particular simultaneous inactivity of two collections
  has probability at least the product of their inactivity
  probabilities.
* Conditional on all the flags, each inactive product is
  one and each active product is Haar. This holds in
  particular for every pairwise ratio, with the difference
  list as its flag. If two products are equal and one is
  active then both are active almost surely.

The following proof of the law also gives the same means on
the original remote progressions, excluding $p$ from the
random hit tests and adding the deterministic rotation of (3) for each coefficient with its own sign.
Only modulus bounds and the one-list mean are needed there.

### Boundedly many labels

For a bounded set of specified labels one may free their
random hits from one another and from all the other $O(B)$
label reports, **without retaining the other new labels**.
This is the freeing argument in Late Deletions §2, valid to
all these cutoffs because it removes primes dividing one
of $O(B)$ nonzero differences with the selected labels after
ignoring hits through $mB^4$, then separates disjoint classes at cost $O(B\sum_{q>P}q^{-2})$.
On the original rows exclude $p$ from the random hits.
Apply the first-hit argument of Late Variation §§5–6 with
weight one. For one label and any fixed product character
the resulting coefficient $a$ is an integral combination.
It can be zero. Otherwise a random miss through $y$ costs
$B/\ln y+o(1)$ and on this event the unit is one up to
$o(1)$ in mean, times the deterministic rotation if present.
For the mean error simply bound $y\sum_{q>y}q^{-2}=o(1)$
in the model. The same conclusion holds with any fixed
number of further inactivity requirements at this label.
Their only effect is to impose a lower cutoff on random
primes allowed to hit. On the event of some hit through $y$
the mean tends to zero even with these restrictions. For
clarity, use the interval
$$
           \big(\max(P,y^\eta),y^{1-\eta}\big]\setminus\{p\}
$$
for fixed small $\eta>0$. The probability of a hit through
$y$ with none here is $O(\eta)+o(1)$, with no need for a
relative error. Inserting the least hit in the interval
at a residual pattern adds $A/q$ to (4) with
$y/\ln y\ll |A|\ll y$ after dropping random primes above $y$.
The miss requirements only truncate the insertion interval.
The reciprocal estimate of [Carry Density Lemma 1](carry-density.md),
partial summation with $1/(q-1)$, and then $\eta\downarrow0$
give the assertion. In particular when a harmonic tests an
active flag, replacing $a$ by a fixed multiple does not
change that flag except with probability $o(1)$.

### Growing products

An inactivity requirement involving an unbounded number
of nonzero labels costs $o(1)$, by testing an arbitrary
fixed number of them and using $B/\ln y\le1/2$. Thus when
testing characters times a product of inactivity indicators
only bounded supports for those indicators need be
considered. Pass to a subsequence with all these counts
fixed or diverging. If after combining the characters the
number of nonzero coefficients on labels in $\mathcal J$ diverges, the
corresponding mean tends to zero, even against the indicators
and any bounded function of the omission and $F$ reports.

Indeed extract any fixed $J$ such labels outside the bounded
supports of the indicators. For each, free only the hits on
$$
                       y^{.82}<q\le y^{.92}.
$$
These primes are above $m^{1.64}$ since $c_j\ge2$. Primes
here dividing any nonzero difference of this label with
any other of the $O(\sqrt m)$ labels cost at most
$O(m^{3/2}/m^{1.64})=o(1)$ in reciprocal sum. At the
remaining primes separation from all other reports costs
$O_J(\sqrt m\sum_{q>P}q^{-2})=o(1)$. This suffices to
make the indicated hits independent of one another and of
the full remaining data. For the combined coefficient at
each extracted label truncate (4) instead at $ym^3$ or
at its existing cutoff if smaller, with deterministic
error $O(m^{-2})$ on actual rows and mean error $O(m^{-3})$
in the independent model by reciprocal squares. The coefficient
$A$ in the first-hit argument then has $y/\ln y\ll |A|\ll y$ uniformly even
when the original $K_{v,j}$ was much larger than $|a|$.
Conditional on all unfreed data the hit contribution
is $o(1)$ by the same reciprocal estimate. No hit on the
indicated interval has probability $.82/.92+o(1)$.
The joint modulus is thus at most $(.82/.92)^J+o(1)$.
Let $J$ tend to infinity.

These tests determine the stated joint laws by linear
combination of inactivity indicators and Fourier approximation.
In detail, if the final character support is bounded,
only those labels and the bounded inactivity supports remain,
so the bounded-label proof applies. A growing character
support at any one vertex forces the product moment to zero.
For a bounded support, formula (4) and the bounded-label proof
give the same limiting moments at every translate because
the random misses and the Haar factors are independent of
the frozen base. This proves the product assertion. To see
the conditional Haar rule directly, test each one list with
a fixed nonzero harmonic on its active event. For bounded
support, the miss through its own threshold at every label
is forced for a nonzero limiting contribution, and fixed
harmonics change the thresholds by a negligible probability.
For growing support the moments vanish unconditionally and
with any bounded inactivity requirements. Apply the same
rule to the difference list to obtain the assertion for ratios.

In particular on original rows we obtain the uniform estimate
$$
      \mathbb E_r e(U_i-R_F-R_k)=\rho u_F W_k(t,p)+o(1).
$$
This uses Late Deletions (5) for the original factors.
Bounded products give this formula directly. For growing products
both the product prediction and the actual mean vanish.

## 4. Clustering the coefficient choices

In Late Deletions §3 use any prime subset of $n=M^{1-o(1)}$
elements in a narrow bin, fixed block base and parity. At
each prime select a prescription with modulus at least
$r_0-o(1)$ for $r_0=.83097$. Write $L_p$ for the entire
new left list, including every integer coefficient at that
endpoint. Then
$$
       r_0^2\le \frac12+\frac12\Pr_{p,q}\{L_p=L_q\}+o(1),
                                                                  \tag{5}
$$
with independent uniform primes from this subset. This
holds also for the new right list.

To prove (5), use the argument for Late Deletions (9) with
the same dual coefficients, now estimating a **product**
of two factors after the second Cauchy. At difference
$d=q-p\ne0$ let $\mathcal P_d$ be the pairs indexed by the
first prime, $n_d=|\mathcal P_d|$, and
$a_p=1$ if $L_p=L_{p+d}$, $a_p=1/2$ otherwise. The inner
squared mean of Late Deletions (8) is at most
$$
                 \left(\sum_{p\in\mathcal P_d}a_p\right)^2
                          +O(n_d)+o(n_d^2).
$$
Indeed in a cross term at $p,p'$ the differing left lists
occur at $y-p$ and $y-p'$, distinct also from the remaining
vertices $y,y+d$. The separation test Many (3) holds except
for $O(n_d)$ pairs and at most a bounded number of exceptional
$d$ in total, as in Late Deletions §3. First remove the
exceptional differences, costing $O(1/n)$ in the outer
sum. For every nonexceptional cross term apply §3 above at
the four vertices, also allowing the omission and $F$ factors.
A nonzero new difference at either left vertex costs a
factor at most $1/2+o(1)$ by the first moment. The other
vertices have means of modulus at most one. Thus the bound
is $a_pa_{p'}+o(1)$, uniformly by the subsequence argument,
giving the display. Sum the square roots and divide by $n^2$
as in Late Deletions (9). This proves (5). Interchanging the
two endpoints proves the right version.

Consequently at least a $.37$ fraction of the prime subset
has a common new left list by averaging, as
$2r_0^2-1>.37$. Repeat on this part to make the new right list
common. Within the resulting subset apply the clustering
of Late Deletions §3 for $F$. In the Hamming estimate there the common
new left lists cancel at the left vertex, and likewise on the
right for the reversed argument. The remaining new factors
at other vertices do not affect the estimate by §3 here.
A fixed positive fraction is covered by $\exp(O(\sqrt B))$
joint choices, regardless of the sizes of the new menus.
As in Late Deletions, repeat until the uncovered fraction is
below $1/B$. All these subsets have size $M^{1-o(1)}$
whenever another step is required. Thus the number of
choices on the covered primes is still $\exp(O(\sqrt B))$.

## 5. Applying the joint projection estimates

At the two chosen extreme directions on each parity, combine
the prescriptions as in Late Deletions §4. Use activity
for the list $F$ **or** for the new list $k$ as the
additional activity. No-hit probabilities of collections
are positively correlated by §3 and the rules for the marks of $F$.
For each edge let $U$ be the probability of no additional
activity on either selector. If either new list is nonzero
then $1-U\ge1/2$. Otherwise the original threshold
$v_-$ applies for any nonempty additional list.
Consequently the loss in the lower bound for the normalized
projection remains at most $.0097(1-U)$, since
$.004/.83097<.0097/2$. The minimum threshold is at least
$\rho-.004>.83097$.

Conditional on the flags, including counts for $F$ as in
Late Deletions §4, two additional products agree or
have Haar ratio, using §3 and independence of the marks of $F$.
If they agree with nontrivial activity, at least one active
endpoint is common and the product on that endpoint is Haar.
Indeed at each endpoint their ratio is one or Haar, and the
endpoints are independent. An active product against the
identity has Haar law. The common activity therefore gives
the required limiting $C$ case of Late Deletions §4.
The remaining case $D'=1-U-C$ has Haar ratio. This
gives the two-direction bound (10) there and the same
covering arcs. The selectors are the two prescriptions
supplying the two extreme directions of each covering arc.
Use all definitions of Late Deletions §§4–7 with these
choices.

For precision in using these laws with types, freeze the
extra choices as in Late Deletions §5, shortening its window
to $O(B^{1/4})$ times. Equation (5) and clustering keep
the number of classes $M^{o(1)}$. At one vertex retain the eight local
aggregate products, the corresponding inactivity flags and
the difference flags for every pair of these lists. Store in
the initial type the common law of this compact observation
tuple on a vertex with stride $2h_0$, using one specified
parity of the translated block. One can also include in
the observation tuple the individual difference units
and the flags for whether each individual list is identically
zero. Along any converging subsequence of these laws, §3
gives that same limit on either parity and the product of
these limits for all fixed collections of separated
translates. The new observation is independent of the omission and $F$
observations in that law. Therefore the centered moment
argument of Many (7) applies with centering by the stored
law, uniformly by subsequences. With this addition every
assertion of Late Deletions §5 applies, including conditional
product given the types and coefficients and the squaring
of supports at consecutive ordinary times. As there no
independence from the vertex's own complete phase is used.

The simultaneous no-hit rule for the two incident edges
has probability at least $s=U_0U_1$ on their shared
requirements, as needed in Late Deletions (14). Indeed overlapping
new-label requirements use the larger of their two cutoffs
and this has no-hit probability at least their product.
The inactivity event is independent of the original omission,
both at one vertex and on the two incident edges. Thus the
consistent conditional draws at the double atom in Late
Deletions §6 are available. On common activity the selected
endpoint has the same Haar bound there, and on $D'$ the
normalized sum has the same bound from its Haar ratio.
These are all the probabilistic inputs to Late Deletions
(13)–(17), so the same estimates give vanishing of all
angles, diameters and activity probabilities. In particular
no initial selector with a nonempty list survives in the
limit. Equality in the projection then gives (M18) as in
Late Deletions §7.

On good classes in Late Deletions §8 the complete remote
unit can be replaced by its model in mean absolute error.
The last estimate of §3 gives (3) on these classes and
$|\mathbb E_r e(A_i-R_F-R_k)|\le\rho |u_F W_k|+o(1)$. A nonempty prescription is
therefore excluded in the conditional hypothesis on these
classes, since $\rho(1-|u_F W_k|)>\delta(F,k)$ with a fixed
positive gap for every such prescription. The argument
of Late Deletions §8 using Model (10) and the filling of
all classes now applies without change. This proves (3)
and the same modulus bound at every interior start.

If (2) fails on a fixed positive prime proportion, then
the conditional hypothesis holds there by Late Deletions
(5) with the empty prescription. Hence on the middle
half of $I$ every nonempty prescription satisfies (2)
uniformly by the modulus bound. Apply Late Deletions (1)
there to obtain the intact inequalities as well, a
contradiction. The argument also works with the strict
intact conclusions under irrationality. For the quantitative
version suppose failure with proposed constants tending
slowly to zero. Their factors are bounded as in Late
Deletions §8, so the same conditional hypothesis applies.
Use its quantitative conclusion on the middle half with
half the exceptional proportion and the corresponding
adjusted interval parameter, again a contradiction.

## 6. Extending through every fixed lower exponent above one

Now allow the lower labels $c_-\le c_j<2$ in $\mathcal J$.
We prove the rest of the theorem as stated in §1.

The issue is that a differing pair at one lower label may
have inner product above $r_0^2$, so (5) alone need not
give agreement. We will split the prime choices into classes
where the selected list is fixed except for labels whose
contribution to the averaged dual projection vanishes
whenever a specified hit occurs. On the complementary event
we can use a common representative. We prove the vanishing
before any later refinement of the classes.

### Arithmetic changes

The proof of §2 is unchanged. In §3 every nonzero coefficient
now has no-hit probability at most $1/c_-+o(1)$, enough
for the inactivity argument. The same joint law also permits
a bounded number of extra flag thresholds at any of the new
labels, counting hits up to any specified point within
the existing cutoff. This follows by including those thresholds
among the miss restrictions in the bounded-label proof.
For a growing character support, if there are unboundedly
many nonzero labels with $c_j\ge2$, use the same extraction
as before. Otherwise, after combining characters and
retaining the bounded flag supports, only $O(B)$ labels
remain since there are only $O(B)$ lower labels. To
extract $J$ from a growing lower support use
$$
             y^{1-2\eta}<q\le y^{1-\eta}
$$
for a fixed $\eta>0$ with $(1-2\eta)c_->1$. The collision
cost is $O(Bm/m^{(1-2\eta)c_-})=o(1)$, and the missed
probability per extracted label is at most
$(1-2\eta)/(1-\eta)+o(1)$. This proves all the required
law statements, including independence at distinct
translated vertices and the Haar test for any nonzero
difference conditional on the extra flags when that
difference has an active flag.

### First partitions

Cluster the lists with $c_j\ge2$ first as in §4. In (5)
use equality of these lists only. A discrepancy in this
part still has limiting cost at most $1/2$ per vertex
even in the presence of varying lower lists. Now work
within a subset with fixed lists on $c_j\ge2$.
The same argument gives, for the lower left list $L_p$,
$$
 r_0^2\le\Pr\{d_H(L_p,L_q)\le J_0\}+c_-^{-J_0}+o(1)
$$
for any fixed $J_0$, by using $a_p=c_-^{-J_0}$ when
there are more than $J_0$ differences. The right bound
is identical. Thus for $J_0$ large enough, within a fixed
positive fraction both lower lists are within this
distance of two common lists. The Hamming argument of
Late Deletions (9) for $F$ still works, by independence
in §3, so we can keep $F$ within a bounded distance as
well. Iterating as in §4 gives outside fraction $1/B$
a partition into $\exp(O(\sqrt B))$ classes with $F$ lists
fixed, and all new lists fixed except for
the values on at most $2J_0$ specified lower addresses.
Indeed there are $B^{O(J_0)}$ choices of their positions.
Split further by whether each of these varying values is
zero. This keeps all support patterns fixed.

On each remaining varying address use (5) with closeness
$|k_p-k_q|\le m^2$ in place of equality. Whenever this
fails, the coefficient difference has
$B/\ln(|k_p-k_q|Y_j)\le1/2$, as required in that argument.
Applying this in turn at the boundedly many positions
gives a fixed positive fraction on which each such list
of integers lies in an interval of length at most $2m^2$.
Repeat until a fraction at most $1/B$ of each class
remains uncovered. This costs at most $O(\ln B)$ classes
per earlier class. In these and all further partitions
one may discard sets too small for the arguments, by
dropping classes of size below $n/(B C)$ at each of
boundedly many stages with at most $C=M^{o(1)}$ classes,
where $n=M^{1-o(1)}$ is the original bin size. Each
such discard costs at most $1/B$ in probability.

## 7. Freezing a representative at a lower address

Fix one initial selector and parity. On a class as in §6,
we make the following replacements in its averaged
projection in (M6). In that identity the weights can be
arbitrary bounded functions of the selected prime, once
the initial base and bin are fixed. Use the common remote
interval on the right side of (M6).

Take $D_0=\lfloor B^{1/4}\rfloor$, $H=\lceil m^{3/D_0}\rceil$.
In turn at each varying position put its coefficients in
a common root interval of $H^{D_0}$ integers, enough by
§6. An interval of $H^\ell$ integers has $H$ consecutive
children of $H^{\ell-1}$ integers. Recurse on each child
containing at least $1/B$ of the parent's primes. At each
parent merge all other children into a single terminal
class. If this union has less than $B^{-1/2}$ of the
parent, discard it. Over all depths the total discarded
proportion is $O(D_0 B^{-1/2})=O(B^{-1/4})$. Singletons
at depth $D_0$ need no replacement. The resulting class
count per initial class at this address is at most
$(B+1)^{D_0+1}$.

For each merged class, put $R=H^{\ell-1}$, and add a flag
for a hit at this address in
$$
                           P<q\le RY_j .                       \tag{6}
$$
This fits the cutoff in §2 since $H^{D_0}\le m^{3+o(1)}$.
For independent uniform primes in this merged class
$$
                    \Pr(|k_p-k_q|<R)\le3B^{-1/2},              \tag{7}
$$
since this requires equal or neighboring children, each
of conditional size below $B^{-1/2}$. Pick any occurring
value $k'$ in the merged class as representative, so
$|k_p-k'|\le RH$. At that position replace the corresponding
unit by **zero** on the event (6), and by the unit of
$k'$ on the complement.

We verify the replacement for this one selector in the
averaged dual identity, with total error $o(1)$. Treat
the varying addresses successively. The previously treated
ones already have class-fixed representatives and flags.
First consider an inactive (6). Uniformly in $p$ the
previous and new unit agree there up to $o(1)$ in mean
absolute error on the common remote interval. Indeed,
additional hits up to $RHY_j$ cost
$$
             O(\ln H/B)+o(1)=o(1)
$$
by Mertens and direct counting. On their absence the
remaining turn for the coefficient difference costs
$o(1)$ in mean by reciprocal squares, or by §2. There is
no deterministic prime above $P$ on this interval.

For the contribution on the event (6), apply the same
two Cauchy estimates as in §4 on the merged class,
eliminating the left actual phase first if the address
is left, and the right one first otherwise. Keep the
indicator of (6) in the summand. All earlier replacements
are fixed on this class, so require only the additional
flags already allowed. In a nonexceptional cross term,
at a vertex with $|k_p-k_{p+d}|\ge R$, the presence of
(6) implies an active flag for the coefficient difference
at that label. Thus the mixed mean is $o(1)$ by §6.
This includes equalities at the cutoff. The remaining
pairs have probability $o(1)$ by (7). Equivalently use
$a_p=\mathbf1_{\{|k_p-k_{p+d}|<R\}}$ in §4 with an
additive $o(n_d^2)$ error. This proves that the average
on (6) is $o(1)$. The result used only the boundedness
of the dual weights and the coefficient classes on this
one selector. Sum with the original class probabilities.
No cancellation is needed on any subsequent refinement.

Repeat for each of the boundedly many positions and apply
the construction separately for the initial selectors
of both parities. The total number of classes per selector
is at most
$$
       \exp\big(O(\sqrt B+D_0\ln B)\big).
$$
Discarded probability per selector is $O(B^{-1/4})$.
Freeze all choices **after** the projection replacements,
using the common refinement at times $|k|\le B^{1/8}$.
The class count remains $M^{o(1)}$ and discarded probability
is $o(1)$. The evaluation of the original projection
average is unchanged by this refinement, since the prime
law is restored by probability-weighted averaging. In
particular (7) need not hold inside the ultimate classes.

## 8. The projection after replacement

Form the covering arcs from the **original** coefficients.
The two-direction bound there is unchanged by §§3,6.
For an edge in the averaged upper estimate use the two
replaced selectors, with the original dual factors and
the original covering half-angle $\vartheta$. This is
valid by §7 with the bounded weights of (11) in Late
Deletions (on missing arcs take zero). The lower estimate
and support assertion continue using the original arcs.
The new local tuples include the extra flags and the
representative products. Use the joint law of §§3,6,
with the limiting observation law itself included in
the initial type as in §5.

Index the three cases $U,C,D'$ from Late Deletions §4 by
counting a hit in (6) as additional activity for its
selector, whether or not the representative would be
active. Place **all** cases in which either selected
multiplier is zero into $D'$. With no zero multipliers
use the earlier rules. Thus $U$ requires no extra flags
as well as no ordinary additional activation. The lower
bound $s=U_0U_1$ for simultaneous inactivity still holds,
using the maximum of all the required local thresholds.
Whenever a new lower list is nonempty its representative
is nonempty by the zero split, so $1-U\ge v_-$. This
gives $\delta(F,k)\sec\vartheta\le .0097(1-U)$ whenever
the selector is nonempty, as before.

On the new part of $D'$ the upper bound for the modulus
of the normalized two-selector sum is
$\frac12\sec\vartheta\le(2/\pi)\sec\vartheta$ since at
least one summand is zero. The only further issue is the
lower estimate (13) of Late Deletions, which needs
$$
       D'\le\frac{\cos\vartheta-r_0}{\cos\vartheta-2/\pi}.
                                                                  \tag{8}
$$
Here the original two-direction inequality must involve
the **new** $D'$ or be replaced by a separate argument.
It is enough to verify (8) for the original block means
up to negligible error in expectation on the sampled
base, prime and parity. The following gives this stronger
form of the replacement.

In §7, use the dual weight at each prime maximizing the
real part of the difference between its original and
replaced **block** projection. The multiplicity proof of
(M6) applies with this choice for both terms, using the
same centered block and parity and bounded summands.
All class choices were made from the original selector
and are independent of the weights used to estimate the
difference. Thus §7 in fact shows that the average of the
absolute differences of the block means tends to zero.
Both original thresholds on the two directions therefore
hold for the replaced means up to negligible error in
probability. Apply the two-direction inequality directly
to the replaced summands on the common block average.
When both multipliers are nonzero the previous three cases
apply, and when a multiplier vanishes the half sum costs
at most $1/2$. The observation laws on a block mean use
the common interval by the same multiplicity estimate,
now at each individual prime, with $o(1)$ error uniform
because all summands are bounded. On that interval the
vertices are separated and have stride $2h_0$, so §§3,6
apply. This proves (8) in the limiting law, and $U+C>.53$ as needed.

The rest of §5 now applies unchanged. When the limiting
projection gives $\bar V=0$, both original additional
selectors are empty by the fixed support pattern and the
nonempty activity lower bound. Thus the equality and
model arguments operate with the original phases. The
row-class filling also uses the original coefficients
and (3), without any zero replacements. This proves
the extension.

## 9. A separate bound for each choice

We can also drop the common bounds $K_{v,j}$. Choose
any set of local labels $\mathcal J$ with $c_j\ge c_-$,
still disjoint from the labels permitted in $F$. Take any
function $A(X)=o(m)$ and allow **all** integer arrays with
$$
       \sum_{k_{u,v,j}\ne0}\ln(|k_{u,v,j}|Y_j)\le A(X).
                                                                  \tag{9}
$$
Then (2) and (3) still hold with the same quantifiers.
Thus even the positions of the nonzero coefficients may
vary freely within this bound.

Indeed the union of a bounded number of arrays satisfies
(1) after dropping the zero labels and taking as bounds the
largest absolute coefficients present. This suffices for
the tests of two prescriptions, the clustering, and all
fixed products of characters in §3 or §6. For the lower
labels there are still only $O(B)$ possible positions.
Each new representative in §7 changes at most a bounded
number of lower coefficients to values occurring in other
arrays. The enlarged list still has cost $o(m)$.
In the type argument all arithmetic observations needed
for the centered estimate (M7) are at a single time and
a bounded number of translates. Other times at neighboring
vertices occur only in arbitrary bounded arrays. Thus no
sum of costs over the entire growing time window is needed.

The remaining issue is the maximum in the moving means,
since a vector can depend on a residue modulo a step prime.
Consider an off-diagonal term of Late Deletions (8).
First remove the at most four named step primes from all
reports on the common interval. The probability that any
of them hits even one possible input at the specified
vertices is $O(m/M)+o(1)=o(1)$ by counting, using all
physical positions through $L$ and the $O(B)$ other
reports. This estimate precedes every residue selection.

Condition on the residues at the named primes, keeping
the given parity. Expand each of the at most four centered
factors as its chosen value minus the mean over an independent
dummy residue. For any realization of all these residues,
each individual term uses at most four arrays. Use (4) with
a frozen base independent of the residues and the joint
report estimate of §2 on the resulting progression. All
such progressions have at least $X^{.01}$ terms, and
the approximation errors are uniform in the chosen arrays.
Thus the normalized averages have error $o(1)$. In the model
we may use a single product of uniform residues over all
unnamed random primes, independent of the named and dummy
residues. Its marginal on each particular set of reports
is exactly the model required to evaluate that term.
The named residues are themselves jointly uniform up to
$o(1)$ in total variation by direct counting. Under these
product laws the centered factor at an unshared prime has
mean zero over its own named residue. This proves the
moving-mean estimate of §2 and finishes the extension.

As a consequence, for every fixed exceptional proportion
$\eta>0$, there are constants $\xi>0$ and $C>0$ for
which (2) holds outside at most that proportion of legal
primes whenever $|I|\ge CT$ and $X$ is sufficiently large,
using $A(X)=\xi\ln X$ in (9). This includes the strict
intact option under irrationality. Otherwise take $\xi=1/n$,
$C=n$ and arbitrarily large counterexamples on an increasing
sequence of scales. Their budgets are $o(m)$, contradicting
the preceding result. With the quantitative intact conclusion
on intervals $|I|\ge\varepsilon mT$ the same argument applies,
taking the proposed quantitative coefficient to be $1/n$ as
well. The constants may depend on $\eta$, the fixed parameters
of the prescriptions and, in this last version, $\varepsilon$.
