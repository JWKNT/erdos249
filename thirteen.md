# Thirteen signed columns at the original quadratic modulus

The [eleven-column test](eleven-test.md) now follows without a label multiplicity assumption.

Take $K+3\le n\le2K+2$ and write
$$
 a_n=\varphi(n)/2,\quad W(n)=\sum_{j=1}^K 2^{K-j}a_{n+j},
 \quad M=2^{\lfloor2\log_2 K\rfloor}.
$$
**Theorem.** The series $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is
irrational if and only if at unbounded $K$ some ternary vector
on these columns with at most **thirteen** nonzero entries satisfies
$$
       \sum_n y_n a_n\ \text{odd},\qquad
       \sum_n y_n W(n)\equiv M/2\pmod M.
$$
The construction uses exactly one odd current entry. The modulus
is the original one in [the fifteen-column proof](fifteen.md).

By [the initial two-column approximation and converse](halfway.md)
it suffices to realize **every** integer $|z|\le4.2K$ modulo $M$
with at most eleven signed columns, avoiding two prescribed
columns and using only even current entries. We prove this for
all large $K$. The proof uses replacements of individual labels
and a system of overlapping three-prime representations of $z$.

## 1. The labels and the spare two terms

Keep endpoints $e=p,2p$ with $p$ prime and $2.03K<e<2.97K$.
The [original sieve discards](halfway.md#3-exact-small-adjustments)
give disjoint column pairs, all allowed, with
$$
 L_e=W(e-K-1),\qquad R_e=W(e-K),\qquad
 R_e-2L_e\equiv a_e=(p-1)/2\pmod M.                 \tag{1}
$$
Only $O(K(\ln\ln K)^2/(\ln K)^2)$ endpoints are lost.
Use both label types. All label equalities below are modulo $M$.
Freeze this collection of physical columns throughout the proof,
including when we later restrict the choice of original endpoints.

We will have three signed originals $\epsilon_i a_{e_i}$ giving
$z$. Their expansion (1) has nine terms, with three duplicated
columns. Our allowance is two extra terms. Call an endpoint
**free** if its $L_e$ value occurs on at least 100 physical
columns of the collection. Then the duplicate may use a fresh
copy. In all other cases call the endpoint **constrained**.

Let $\mathcal A$ be the set of distinct label values, with one
physical representative fixed per value. The multiplicity of a
value counts all physical columns, including both types.
In each expansion of $\epsilon_i a_{e_i}$ designate one signed
term $x_i$ as follows.

* At a constrained endpoint designate $-\epsilon_i L_{e_i}$.
  Its other two terms can stay on their original columns.
* At a free endpoint designate either $-\epsilon_i L_{e_i}$
  or $\epsilon_i R_{e_i}$ whose underlying value has multiplicity
  at most $K^{3/5}$. Its two remaining terms are available,
  using a fresh copy if needed.

Exclude as originals all endpoints with no such choice. There
are $O(K^{4/5})$ of them. Indeed there are $O(K^{2/5})$ values
of higher multiplicity, and each ordered pair $(L_e,R_e)$
determines $p$ by (1), with at most two choices of $e$. Fix the
designations independently of sign. A prescribed signed value
$x_i$ comes from $O(K^{3/5})$ possible endpoints, or $O(1)$
if constrained.

It suffices to replace the three designated terms by their sum
using at most five distinct signed columns outside all original
pairs. The other six terms are then supplied as above. We also
allow a free designated term to stay on its original column when
the duplicate, if any, is placed on a fresh copy.

## 2. Counting unavailable triples

A signed pair or triple of labels is **rich** if its sum has 100
representations of the same length by signed members of
$\mathcal A$, all underlying values distinct within and across
these representations. The signs of the new terms are arbitrary.
Write $[u+v]$ or $[u+v+w]$ for a fresh such representation.
We can avoid any specified set of fewer than 100 values.
In particular avoid all values in the three original pairs, all
named auxiliaries and all previously selected fresh terms.
In the formulas below these exclusions use fewer than 30 values.
A free duplicate can finally be chosen avoiding every used column.

Call a signed triple with distinct underlying values **bad** if
neither it nor any of its signed subpairs is rich. There are
$O(M)$ ordered bad triples. In fact for any given sum of a
nonrich triple, a maximal family of disjoint representations
has a union of fewer than 300 values meeting every representation.
Fix the slot, value and sign of one such term. The remaining sum
is prescribed and its pair in a bad triple is nonrich. Apply
the same argument to that pair. Its last signed term has at
most two choices, proving the claim. Using distinct values in
$\mathcal A$ avoids losses from repeated labels.

For distinct original underlying values let $E_{ij}$ consist of
the underlying values $f$ for which at least one of
$(x_i,x_j,f),(x_i,x_j,-f)$ is bad, including also the underlying
values of $x_i,x_j$. In Sections 4 and 5 we impose
$$
                    |E_{ij}|\le K^{1/10}                    \tag{2}
$$
when both originals are constrained. The number of excluded
ordered constrained endpoint pairs is $O(K^{2-1/10})$ by the
bad-triple count and bounded multiplicities. The number of pairs
of arbitrary originals with coinciding designated underlying
values is $O(K^{1+3/5})$.

Call two distinct values neighbors if their pair is rich for at
least one choice of signs. A constrained endpoint with more than
100 neighbors of its $L_e$ value can supply its designated term
$x_i$ at cost three by
$$
                    [x_i+f]-f
$$
with an appropriate signed neighbor $f$. Let $\mathcal H$ be the
set of constrained $L_e$ values with at most 100 neighbors.

## 3. Many values with few neighbors

Suppose $|\mathcal H|\ge K^{19/20}$. Remove as originals those
endpoints whose designated value has more than
$|\mathcal H|/30$ neighbors in $\mathcal H$. There are at most
3000 such values by counting edges from $\mathcal H$, costing
$O(K^{3/5})$ endpoints. For every pair involving a constrained
endpoint use the following bound in place of (2)
$$
                  |E_{ij}|\le|\mathcal H|/30 .
$$
The number of excluded endpoint pairs is
$O(M K^{3/5}/|\mathcal H|)=O(K^{33/20})$, by Section 2.

Choose a prime triple of originals giving $z$, satisfying these
requirements and with distinct designated underlying values.
This is possible by [the original three-prime count](halfway.md#3-exact-small-adjustments).
There are $\gg K^2/(\ln K)^3$ triples after the original
discards. Each excluded endpoint costs $O(K)$ triples and each
excluded endpoint pair costs $O(1)$, as the third prime is
determined for fixed roles.

Choose one $f\in\mathcal H$ outside the six original values,
outside the exceptional sets for pairs involving a constrained
endpoint and nonadjacent to every designation. The union of
the excluded sets has size at most $6+6|\mathcal H|/30$.
For any pair $x_i,x_j$ involving a constrained endpoint either
the pair is rich or **both** $x_i+x_j\pm f$ are rich triples,
since neither other subpair is rich.

If all endpoints are free, use fresh copies directly.
For one or two constrained endpoints, cover them with one
pair, using a free partner if needed. Its sum costs two columns
if rich, otherwise four via $[x_i+x_j+f]-f$. The remaining free
term costs one. If all three are constrained, use the two pairs
$(1,2),(1,3)$. Their sum covers both copies of $x_1$ in
the full expansion, so omit its original copy from the other
six terms. Only five other terms remain. If both pairs are nonrich, use
$$
            [x_1+x_2+f]+[x_1+x_3-f].
$$
For just one nonrich pair use its four-column expression and
the rich pair directly in two columns. With two rich pairs
four columns suffice. In each case the total is at most eleven.

## 4. A supply of overlapping representations

Now suppose $|\mathcal H|<K^{19/20}$ and exclude its
$O(K^{19/20})$ endpoints as originals. Every remaining endpoint
supplies its designated term individually in at most three
columns. Call an ordered prime triple admissible if it gives
$z$ in the signed roles below, has no excluded endpoints, has
distinct designated underlying values, and satisfies (2) for
every pair of constrained endpoints.

We claim there is one admissible triple with the following
property for each choice of a role $r\in\{1,2,3\}$. There are
at least $K^{9/10}$ different replacement primes for that role
such that, keeping **either** of the other two originals, the
third role can be filled to make an admissible triple.
The two completions may be different.

Use signs $\epsilon_i$ and prime intervals from
[the three-prime construction](halfway.md#3-exact-small-adjustments).
The variables $P_i=\epsilon_i p_i$ satisfy
$$
             P_1+P_2+P_3=N,\qquad N=2z+\sum_i\epsilon_i .
$$
There is a convex planar region of area $\gg K^2$ where each
prime variable stays at distance $\gg K$ from either end of its
interval. Introduce three
independent integer variables $d_r$ of magnitude at most
$\delta K$ for a sufficiently small fixed $\delta>0$. Besides
the original three primes, require primality of all nine
positive forms
$$
           \epsilon_i(P_i+\sigma_{ir}d_r),
 \qquad \sigma_{rr}=1,\quad\sigma_{ir}=-1\ (i\ne r).
$$
This keeps each role in its interval. The replacement signed
prime is $P_r+d_r$, with either other role shifted by $-d_r$.

There are $\gg K^5/(\ln K)^{12}$ such configurations before
discards. Apply [Green and Tao, *Linear equations in primes*,
Corollary 1.7](https://arxiv.org/pdf/math/0606088#page=10)
to these twelve forms in $P_1,P_2,d_1,d_2,d_3$ on the indicated
convex region. The complexity is at most two. For each target,
group the other forms into the three classes by role $i$.
Neither other role spans the target linear part. In its own
role the three variations have different new coordinates, so
even the base is outside the span of its variations and each
variation is outside the span of the others and the base.
At every prime set all $d_r=0$ and take all $P_i$ nonzero
with sum $N$, possible also at 2 since $N$ is odd. The local
factors at large primes $p$ are $1+O(p^{-2})$ uniformly by
pairwise nonproportional linear parts. Proper prime powers
cost $O(K^{9/2}(\ln K)^{13})$ in weighted counts, by fixing
their value and four free coordinates.


For clarity the original sieve discards do not consume the
logarithmic margin in this count. Fix one form and write $r(p)$
for the number of configurations giving that prime. Then
$$
                  \sum_p r(p)^2\ll K^9/(\ln K)^{23}.
$$
Use two copies sharing just this form, taking its value as one
coordinate and retaining four free coordinates on each side.
This is an integral change since the shared form has a unit
coefficient. The resulting 23 forms still have complexity at
most two. For a nonshared target put the other copy into the
class containing the shared form. The two linear spans of the
full copies intersect only in the line of that form, so this
does not add the target to the class span. For the shared
target join corresponding classes of the two partitions.
Neither side can cancel a private coordinate of the other,
and neither class spans the shared line. Thus the same theorem
gives the upper bound on a box of side $O(K)$ restricted to
the prime ranges. The local product is uniformly bounded by
the same pairwise independence. Cauchy–Schwarz now shows that
any $o(K/\ln K)$ discarded primes at one slot remove
$o(K^5/(\ln K)^{12})$ configurations.

The excluded pairs in Section 2 cost
$O(K^{2-1/10}K^3)$ configurations, since any two different
forms have independent linear parts. Apply these bounds to
all the required slots and triples. Finally, for any one role
there are at most $O(K^2 K^{9/10}K^2)$ configurations based
on original triples admitting fewer than $K^{9/10}$ choices
of $d_r$. Summing over the three roles proves the claim.

## 5. Turning the extra prime choices into signed columns

Suppose no eleven-column adjustment exists. No admissible triple
can have two free endpoints, since their designated terms cost
one each and the third at most three. No admissible triple can
have a rich designated pair either, since this costs two plus
at most three for the remaining term. When lifting a single
term via a neighbor, choose the neighbor first, avoiding the
original values, then make the fresh representations disjoint.

Take the triple from Section 4. Relabel so the first two
endpoints are constrained. Write $x,y,u$ for the three
designations and $E=E_{12}$. From the replacements in role 3
we have $\gg K^{9/10-3/5}=K^{3/10}$ distinct signed designations
$f$. For each of them **neither $x+f$ nor $y+f$ is a rich pair**,
by the two admissible completions. Discard values underlying
the original columns and values in $E$. Hence $x+y+f$ is a
rich triple. Unless otherwise indicated we count columns
for the three designated terms only, with a budget of five.


If $u$ is free, use $[x+y+f]-f$ and the one free term. Thus
$u$ is constrained as well. We can discard at most $O(K^{1/10})$
additional values to avoid $E_{13},E_{23}$ by (2).

For each remaining $f$ we deduce the following consequences.

* $u-f$ cannot be a rich pair, since $[x+y+f]+[u-f]$ suffices.
* Both $x-f$ and $y-f$ must be rich pairs. If for example
  $x-f$ were nonrich, then $x+u-f$ would be a rich triple.
  Use $[x+y+f]+[x+u-f]$ and omit the other copy of $x$ from
  the six remaining terms, giving $6+5=11$ columns.
* The pair $u+f$ must be rich. Otherwise $x+u+f$ is a rich
  triple and $[x+u+f]+[y-f]$ suffices.

Take a fresh representation $u+f=g+h$ by two signed labels,
avoiding all original values and the underlying value of $f$.
We claim **both underlying values of $g,h$ belong to $E$**.
Suppose the value of $g$ does not. If $x+g$ is rich, use
$$
                   [x+g]+h+[y-f],
$$
whose sum is $x+y+u$. The same works with $x,y$ interchanged.
If neither pair is rich, $x+y+g$ must be a rich triple. Use
$$
                   [x+y+g]+h-f.
$$
These are five distinct signed columns, choosing the brackets
to avoid all explicit terms. This proves the claim for $g$
and by symmetry for $h$.

But $f=g+h-u$ now has at most $4|E|^2\le4K^{1/5}$ possible
values. This contradicts the $\gg K^{3/10}$ different choices
remaining. The eleven-column adjustment follows, completing the
thirteen-column test.

The argument supplies exact corrections of small residuals. It
does not produce the initial approximation at unbounded depths
without the irrationality hypothesis.
