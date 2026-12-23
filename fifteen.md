# The midpoint test with fifteen signed columns

[The overlapping prime representations](thirteen.md) improve the
bound to thirteen without changing the modulus.

Use the notation of [the midpoint test](halfway.md), in
particular $m=\lfloor2\log_2 K\rfloor$, $M=2^m$ and $D(K)$ the
minimum support of a ternary vector with odd pairing and weighted
sum $M/2\bmod M$.

**Theorem.** In those equivalences one may replace $23$ by
$15$, with the same modulus and rational lower bound. The
construction still uses exactly one odd current entry.

It suffices to improve the [exact adjustment](halfway.md#3-exact-small-adjustments)
to thirteen signed columns for every integer $|z|\le4.2K$,
avoiding any two forbidden positions and using only even current
entries. The initial two positions then give the theorem. Below
all label identities are taken modulo $M$.

## 1. Single endpoints and sums of at most three labels

Use the original endpoint construction without change.
For $e=p$ or $2p$ with $p$ prime and $2.03K<e<2.97K$, put
$$
 L_e=W(e-K-1),\qquad R_e=W(e-K),\qquad R_e-2L_e\equiv a_e=(p-1)/2.
$$
As in that proof, discard forbidden pairs, those with an odd current entry and overlapping pairs
and then greedily extract disjoint blocks by equality of sums
of at most three labels on each side. Retain the endpoints
in the extracted blocks, each block having at most six members.
The total loss is $O(K(\ln\ln K)^2/(\ln K)^2)$ endpoints,
including $O(K^{2/3})$ leftovers. The two columns at each
retained endpoint are disjoint from all other such pairs.
Its own block realizes either sign of $a_e$ using at most
seven columns.

Call a list of $k\le3$ distinct retained endpoints with specified
signs **rich** if the sum of its signed $L$-labels has at least
100 pairwise endpoint-disjoint representations by distinct
retained endpoints with the same sequence of signs. Richness
depends on the signs, but is invariant under reversing them all.
For a singleton it just asks for at least 100 copies of its label.

For each fixed sign pattern there are $O(M)$ triples of distinct
endpoints with **no nonempty rich sublist**. Indeed for any
fixed sum of a list of size $k$ which is not rich, take a maximal
family of disjoint representations. Its union of at most $99k$
endpoints meets every representation. Specify one such endpoint
and its slot, leaving a prescribed sum for the other $k-1$ slots.
If the original list had no rich sublist, neither does the
remaining list. Starting at $k=1$ this bounds the count for each
sum by an absolute constant, proving the assertion.

A rich group of $k$ original endpoints can realize its signed
contribution at cost $3k$ columns. Write
$X_i=\epsilon_i L_{e_i}$ and $Y_i=\epsilon_i R_{e_i}$. Use
$\sum_i(Y_i-X_i)$ and subtract a fresh representation of
$\sum_i X_i$. This gives $\sum_i(Y_i-2X_i)$ as required.
We can always choose fresh representations avoiding the entire
blocks of the three original endpoints, the blocks of at most
three auxiliary endpoints used below, and all earlier fresh
representations. The forbidden set has at most $6\cdot6+9<100$
endpoints, and the representations are pairwise disjoint.

Say that two different endpoints are neighbors if their pair
is rich for at least one choice of signs. Let $\mathcal N$ be
the endpoints which are not rich singletons, and let
$\mathcal H\subseteq\mathcal N$ be those with at most 100
neighbors among all retained endpoints. Each endpoint outside
$\mathcal H$ costs at most five columns individually. Indeed
a rich singleton costs three. Otherwise choose a neighbor $f$
and a sign $\sigma$ for which $X_i+\sigma L_f$ is rich.
With a fresh representation indicated by square brackets, use
$$
        Y_i-X_i+\sigma L_f-[X_i+\sigma L_f].
$$
Choose all auxiliary neighbors before any fresh representations,
avoiding every original and previously chosen auxiliary block.
This is possible since there are more than 100 choices. The
representations in brackets will avoid all these blocks.

## 2. Choosing three original endpoints and one auxiliary

Keep the rich lists and neighbors defined on the full retained
set, even when some endpoints are now excluded as **original**
choices. Put $V=K/(\ln K)^3$.

* If $|\mathcal H|\ge V$, use $\mathcal T=\mathcal H$ as the
  auxiliary pool. Exclude as originals all endpoints with more
  than $|\mathcal T|/10$ neighbors in $\mathcal T$. There are
  at most 1000 such endpoints by summing degrees from $\mathcal T$.
* Otherwise exclude $\mathcal H$ as originals. If
  $|\mathcal N|\ge V$, use $\mathcal T=\mathcal N$.
  If $|\mathcal N|<V$, exclude all of $\mathcal N$ and no
  auxiliary pool is needed.

When there is a pool, call a signed ordered pair exceptional if
for more than $|\mathcal T|/10$ endpoints $f\in\mathcal T$
distinct from the pair, some choice of sign on $L_f$ makes the
extended triple have no nonempty rich sublist. Section 1 gives
$O(M/|\mathcal T|)=O(K(\ln K)^3)$ exceptional pairs, summing
over all signs.

Choose three original endpoints in distinct blocks giving
$$
           z=\sum_{i=1}^3\epsilon_i a_{e_i},
 \tag{1}
$$
with none of their three signed pairs exceptional.
This follows directly from the [three-prime count and discard estimates](halfway.md#3-exact-small-adjustments).
For clarity, after negating if needed take $0\le z\le4.2K$.
The linked argument fixes one of the finitely many role and sign
patterns and gives $\gg K^2/(\ln K)^3$ triples, retaining that
order after the first discards and the distinct-block restriction.
Removing $O(V+1)$ further individual endpoints costs
$O((V+1)K(\ln\ln K)^2/(\ln K)^2+K)$ triples by its two-prime
estimate. This includes the exceptional case of zero right side
for the remaining two primes, possible for at most one fixed
prime per role. Each exceptional signed pair costs at most a
constant number of triples since the remaining prime is determined,
so this loss too is $o(K^2/(\ln K)^3)$.

When needed choose **one** $f\in\mathcal T$ outside all three
original blocks such that for each pair $i,j$ and each sign
$\sigma$ the list with labels
$$
                 X_i,\quad X_j,\quad \sigma L_f
 \tag{2}
$$
has a nonempty rich sublist. In the case $\mathcal T=\mathcal H$
with $|\mathcal H|\ge V$, also require that $f$ be a neighbor
of none of the three originals. These requirements discard
at most $6|\mathcal T|/10+18$ choices by construction. Write
$L=L_f$. In every case using a pool, $f$ is not a rich singleton.

## 3. Realizing the adjustment

A rich pair in (1) always suffices, at cost $6+7=13$. Also two
rich singletons suffice at cost $3+3+7=13$. Suppose henceforth
neither situation occurs.

**Many endpoints with few neighbors.** If $|\mathcal H|\ge V$,
then for every pair of nonrich singletons among the originals,
both $X_i+X_j+L$ and $X_i+X_j-L$ are rich triples. Indeed the
proper nonempty sublists in (2) are all nonrich by the additional
neighbor condition. The pair can thus be realized at cost eight,
using
$$
         Y_i-X_i+Y_j-X_j+L-[X_i+X_j+L].
$$
Together with the seven-column bound on the third endpoint
this would already prove a seventeen-position midpoint test.
If one singleton is rich, the cost here is just $8+3=11$.

If all three singletons are nonrich, use instead
$$
 Y_1+Y_2+Y_3
 -[X_1+X_2+L]-[X_1+X_3-L]-[X_2+X_3+L]+L .
$$
This realizes $\sum_i(Y_i-2X_i)$ and costs $3+9+1=13$ columns.

**Few endpoints with few neighbors.** If $|\mathcal H|< V$,
every original costs at most five. A rich singleton therefore
suffices at cost $3+5+5=13$. Suppose all three singletons are
nonrich, so the auxiliary pool $\mathcal N$ was used.

If for some sign $\sigma$ two slots $i,j$ have neither
$X_i+\sigma L$ nor $X_j+\sigma L$ rich, the triple in (2)
is itself rich. The eight-column pair formula above, with $L$
replaced by $\sigma L$, applies. Otherwise at least two slots
have rich links to $+L$ and at least two to $-L$. Choose
distinct $i,j$ with $X_i+L$ and $X_j-L$ rich. Then
$$
          Y_i-X_i+Y_j-X_j-[X_i+L]-[X_j-L]
$$
also has cost eight. The last endpoint costs at most five.
All auxiliary and fresh choices can be made disjoint as in
Section 1, including any additional neighbor for this last
five-column correction.

In every case we have used at most thirteen distinct signed
columns with even current entries. Applying this to the residual
after the two-position approximation proves the theorem.

## 4. A smaller modulus allows thirteen positions

For a near-quadratic modulus set
$$
 m=\left\lfloor 2\log_2 K-4\log_2\ln K\right\rfloor,
 \quad M=2^m,\quad K\to\infty .
$$
With this change in (1) of [the original test](halfway.md), irrationality
is equivalent to unbounded depths admitting at most **thirteen** signed
positions. Under rationality the lower bound $M/(q(3K+4))$ still
applies, so $o(K/(\ln K)^4)$ positions would also suffice.

Indeed the two-position approximation still works. Its proof uses
$M\le X^2$, $m=O(\log X)$ and the availability of windows
$[X,1.01X]$ of constant $m$ with successive admissible $X$ in
ratio at most $1.02$. These hold because the expression inside
the floor is eventually increasing and increases by less than one
from $X$ to $1.1X$.

Use the same prime endpoints and signs as in the original adjustment.
Extract equal sums on subsets of size at most **two**. The leftover
$O(\sqrt M)=O(K/(\ln K)^2)$ endpoints fit in the original discard
bound, so any remaining endpoint has an individual correction
costing at most five columns. Of the
$\gg K^2/(\ln K)^3$ available triples, exclude any with a pair
having no nonempty rich sublist. There are $O(M)$ such triples
by the counting argument in Section 1 applied to pairs, because any two roles determine
the third. This leaves a triple where any two nonrich singletons
form a rich pair.

If all three singletons are nonrich, use their three signed $R$
columns and subtract disjoint alternatives for the three signed
pair sums of $L$. Each signed $L$ is thereby subtracted twice,
giving the correction in nine columns. With just two nonrich
singletons use the rich pair and the remaining rich singleton,
also costing nine. With at most one nonrich singleton the cost
is at most $5+3+3=11$. Including the initial two positions proves
the claim.
