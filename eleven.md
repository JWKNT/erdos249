# Nine columns for an adjustment with few repeated labels

The [eleven-column test](eleven-test.md) now follows without a label multiplicity assumption.

Use $a_n=\varphi(n)/2$ for $n\ge3$,
$M=2^{\lfloor 2\log_2 K\rfloor}$ and
$$
     W(n)=\sum_{j=1}^K2^{K-j}a_{n+j},\qquad K+3\le n\le2K+2 .
$$
All label identities below are in $\mathbb Z/M\mathbb Z$.
This gives a **conditional eleven-column midpoint test** and
an unconditional constraint on failure of a nine-column adjustment.

Use the disjoint endpoint pairs from
[the initial discards](halfway.md#3-exact-small-adjustments).
The endpoints are $e=p$ or $2p$, with $p$ prime and
$2.03K<e<2.97K$. The paired columns have even current entries,
avoid two prescribed positions, and have labels
$$
 L_e=W(e-K-1),\qquad R_e=W(e-K),\qquad
 R_e-2L_e=a_e\bmod M.                                    \tag{1}
$$
For a small absolute $\sigma>0$ set
$$
                  H=\exp(\sigma(\ln K)^{1/9}).
$$
Call an endpoint light on the left if its $L_e$ occurs at most
$H$ times among the retained left labels. Define light on the right
separately, by the multiplicity of its $R_e$ on the right.

**Proposition.** Fix any signs in the three roles and any integer
$z$. Consider ordered triples of distinct endpoints such that
$$
              \epsilon_1 a_e+\epsilon_2 a_f+\epsilon_3 a_g=z.
                                                               \tag{2}
$$
Count only triples with at least two endpoints light on the left
and at least two light on the right. The pairs of roles may differ.
If there is no representation of $z\bmod M$ by at most nine
distinct signed allowed columns, the count is $O(K^2/H)$.

In particular, suppose that on each side all but $o(K/\ln K)$
endpoints are light. Then **every** $|z|\le4.2K$ admits a
nine-column adjustment. Indeed for some signs (2) has
$\gg K^2/(\ln K)^3$ triples after the original discards by the
[three-prime estimate](halfway.md#3-exact-small-adjustments).
Discarding another $o(K/\ln K)$ endpoints on each side still leaves
that order of magnitude. To see this let $r(p)$ count completions
for one endpoint. The second moment bound
$$
                         \sum_p r(p)^2\ll K^3/(\ln K)^5        \tag{3}
$$
follows from [Green and Tao, Corollary 1.7](https://arxiv.org/pdf/math/0606088#page=10).
Take two copies of (2) sharing the specified prime. In signed
prime coordinates the five forms, up to signs, are
$p,u,N-p-u,v,N-p-v$ in three variables, with
$N=2z+\epsilon_1+\epsilon_2+\epsilon_3$. They have pairwise
nonproportional linear parts and codimension two. Use the
convex intersection of the role intervals for their prime ranges.
The coefficients are bounded, constants $O(K)$, and the local
factors at large primes are $1+O(\ell^{-2})$ by pairwise
independence. Each prime contribution in the weighted formula
has weight $\gg(\ln K)^5$. A bounded number of choices of roles
and types do not affect (3). Now apply Cauchy–Schwarz.
This argument also proves the needed endpoint discard estimate
if one uses the original three-prime estimate before any discards.

Thus an eleven-column solution follows under the lightness hypothesis
at any sufficiently large depth with the
[two-position approximation and parity](halfway.md#2-two-positions-within-42k-of-the-target).
An unconditional way to state the consequence is that if $S$ is
irrational but eleven columns do not suffice at unbounded depths,
then at the unbounded approximation depths there must be
$\gg K/\ln K$ endpoints on one side with multiplicity above $H$.
Indeed omitting fewer than a sufficiently small fixed multiple of
$K/\ln K$ still suffices by (3). These are necessary repetitions,
not a proof that they cannot occur.

## 1. A progression bound

For a sufficiently small absolute $\sigma$, every set of at least
$M/H^4$ residues has $\gg K^{7/2}/H^4$ ordered progressions
$s_1+s_2=2s_0$ of distinct residues. To see this use representatives
in $[0,M)$ embedded in $\mathbb Z/q\mathbb Z$ with $2M<q<4M$
prime. A modular progression of representatives modulo $q$
is then an integer progression. For $J=\lfloor K^{1/4}\rfloor$
consider random progressions $b+t v$ for $1\le t\le J$,
with $b$ uniform and $v$ uniform nonzero modulo $q$.
The expected density of marks is at least $1/(4H^4)$, so
$\gg H^{-4}$ of these progressions have marked density at
least $1/(8H^4)$. By
[Bloom and Sisask, Theorem 1](https://arxiv.org/pdf/2309.02353#page=1)
each such set of marks contains a nonconstant three-term
progression if $\sigma$ is small enough. Each resulting triple
of residues arises at most $J^2$ times, since specifying its
ordered endpoint indices determines $(b,v)$. This proves the count.

We will apply this as follows. Suppose each of a set of residues
is assigned a representative list of two or three physical
columns totaling that residue with prescribed signs. Assume
there are $O(K)$ physical columns and each occurs in $O(K)$
representative lists. If no residue $s$ in the set admits
$2s$ as the sum of two **disjoint** lists, the set has size
less than $M/H^4$. Otherwise the preceding bound gives
$\gg K^{7/2}/H^4$ progressions, but the lists at their two
outer terms must intersect. There are $O(K^3)$ overlapping
ordered pairs by the degree assumption and at most two possible
middle residues per pair, a contradiction.

## 2. Doubling the sums of two roles

Partition the triples according to which two roles are light on
each side, using a deterministic tie rule. It suffices to bound
one such family. Also partition the endpoints into three disjoint
role sets, keeping only triples respecting their assigned roles.
An independent uniform assignment keeps a fraction $1/27$ in
expectation, so choose one keeping at least this fraction.
All remaining counts need only lose a constant factor.

Use the notation
$$
                  x_e=-\epsilon_e L_e,\qquad r_e=\epsilon_e R_e
$$
with signs fixed by the roles, and similarly for $f,g$.
Set $X_t=x_e+x_f+x_g$ and $Y_t=r_e+r_f+r_g$ at
$t=(e,f,g)$. Then $z=2X_t+Y_t$. All left columns are disjoint
from all right columns. Any two endpoints of $t$ determine the
third, since the prime is determined and its two possible endpoint
types cannot both lie in the interval. Each endpoint consequently
occurs in $O(K)$ triples.

For two roles, say the first two, call a residue $s$ usable
if $2s$ can be realized by two pairs
$x_{e_1}+x_{f_1}$ and $x_{e_2}+x_{f_2}$, where
$e_1\ne e_2$ and $f_1\ne f_2$. Only the left columns in those
roles are used. By Section 1 there are fewer than $M/H^4$
unusable residues occurring as $s=x_e+x_f$ from the family,
using one pair per residue. If this pair of roles is light on
the left, each such unusable residue occurs in at most $H$
triples. Indeed any two pairs giving it must intersect.
A pairwise intersecting family of edges in a bipartite graph
is a star, since two edges sharing one endpoint have distinct
other endpoints in the same part. The value in the other role
is fixed on this star, so the multiplicity bound applies.

Starting with the two light left roles, discard the
$O(M/H^3)$ triples whose pair sum is unusable. Thereafter
each endpoint in the third role has its signed left value
occurring just once among endpoints of its role still in use.
Otherwise take the two copies and the two pairs realizing the
doubled sum, then add the three right columns $Y_t$. This is
a nine-column solution, contrary to the hypothesis. In the
surviving family each of the three roles now has left
multiplicity at most $H$. Repeating the preceding pair argument
on the other two role pairs discards $O(M/H^3)$ more triples.

Henceforth every pair of roles in each retained triple has
a usable sum. The realizing pairs can be chosen from the
earlier role sets. They still avoid the left columns of the
third role, and every right column.

## 3. Recombining equal sums of three roles

Apply Section 1 to the set of distinct values $X_t$ in the
remaining family, using one representative triple per value.
If two disjoint left lists gave $2X_t$, adding $Y_t$ would
solve the problem. Thus there are fewer than $M/H^4$ values.
All triples with a common value must intersect pairwise.

Any family of more than four such triples has a common endpoint.
Indeed, given two sharing $e$, they differ in the other two
roles by the uniqueness of completions. Every triple not using
$e$ must then take the second role from one and the third role
from the other. There are at most two of these. If even one
exists, at most two triples containing $e$ can meet it, again
by uniqueness of completions. This proves the assertion.

For each class of size $s>4$ write the triples as
$t_i=(e,f_i,g_i)$, relabeling the roles for that class and
choosing the name $f$ for a role light on the right. This is
possible because at least two roles were light there. The
$f_i$ are distinct, as are the $g_i$. Within this class both
$x_{f_i}+x_{g_i}$ and $r_{f_i}+r_{g_i}$ are constant, the
second by $Y_{t_i}=z-2X_{t_i}$. Consequently for $i\ne j$
and any $h\ne i$ in the same class,
$$
 \begin{aligned}
 z&=2x_e+2x_{f_i}+2x_{g_i}+r_e+r_{f_j}+r_{g_j}\\
  &=2x_e+x_{f_i}+x_{g_i}+x_{f_h}+x_{g_h}
                                +r_e+r_{f_j}+r_{g_j}.       \tag{4}
 \end{aligned}
$$

Consider the ordered list $(x_e,x_{g_i},r_{f_j})$. For each
fixed ordering of the roles use just the three corresponding
pools of signed physical columns from the retained family.
For a pair or triple call its sum rich if it has at least ten
pairwise column-disjoint representations using one column from
each indicated pool. Neither the list's sum nor any of its
three pair sums can be rich.

* A rich triple or a rich $x_e+x_{g_i}$ gives a fresh copy of
  those terms in the second line of (4). The only duplicate
  in that line was $x_e$.
* A rich $x_e+r_{f_j}$ gives a fresh pair in the first line of
  (4). Also realize $2x_{f_i}+2x_{g_i}$ by the usable pair
  sum, leaving $x_e,r_e,r_{g_j}$.
* A rich $x_{g_i}+r_{f_j}$ works in the first line with the
  usable sum $x_e+x_{f_i}$, leaving $x_{g_i},r_e,r_{g_j}$.

In the last two cases choose the four columns first. Fewer
than ten other physical columns need be avoided by any fresh
representation. In each case the result has nine distinct
columns.

There are $O(MH)$ ordered lists in these pools for which all
four sums are nonrich. For a fixed full sum, take a maximal
disjoint family of representations. Its at most 27 columns
meet all representations. Fix one of those columns in the list.
The remaining two entries have prescribed nonrich pair sum.
A second maximal family leaves at most 18 choices for another
column, after which the final signed value has at most $H$
choices of physical column by the pool multiplicity bounds.
Summing over the finitely many orderings does not change the
estimate.

The ordered choice of a class and $i,j$ in (4) is recovered
from $(e,g_i,f_j)$ and the role ordering by uniqueness of both
completions in (2). Thus $\sum_{s>4}s(s-1)\ll MH$, summing
over classes with their actual sizes. There are at most $M/H^4$
classes. Cauchy–Schwarz bounds their total size by
$O(M/H^{3/2})$ for the classes larger than four, with
$O(M/H^4)$ additional triples in smaller classes. Including
the earlier discards and the role partition proves the proposition.
