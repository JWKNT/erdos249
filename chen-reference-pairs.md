# A common list of reference pairs for the middle levels

Use the [large groups](chen-middle-levels.md#1-statement). At one
depth, retain one positive center and **one** negative center in
each of $X^{1-o(1)}$ groups. All the other middle levels in those
groups can be reproduced by adjoining signed pairs from a single
list of $O(\ln X)$ references. With a slightly larger list of
$(\ln X)^{1+\epsilon}$ references, each reproduction uses only
$O_\epsilon(\ln X/\ln\ln X)$ references at fixed polynomial accuracy.

Under rationality, all the reproductions are exact, even when
constructed without the tail coordinate. This gives simultaneous
additive identities for the real tails on the selected groups.
The identities concern the original three steps. We do not know
how to force one to fail for the totients.

## 1. Precise statement

Write $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $W_i=2a_i+a_{i+1}$, and
$T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$. Use the following linear
coordinates on a unit vector $[i]$.
$$
       (N,A,W,P,T)([i])=(i,a_i,W_i,P_{i-1},T_i).
$$
Fix $C>0$, $0<\epsilon<1$ and $w>0$. At every sufficiently large
integer scale take the common depth $K$ and common level list
from the [middle-level theorem](chen-middle-levels.md#1-statement)
with $Q=2$ in one interval of its stated length
$H=\lfloor X\exp(-cL/\sqrt{B\ln B})\rfloor$. Keep the
positive center $i$ of each group and one negative partner $j$
for each listed middle level. Thus the list misses only
$O(\sqrt{B\ln B})$ levels through $\lfloor2B\rfloor$.
Write $r$ for the largest of the selected partners in that group.

There is a single list $\mathcal E$ of at most $L^{1+\epsilon}$
disjoint oriented pairs $[u]-[v]$ from these groups, both current
positions even in half-totient parity. The endpoints of each
reference pair belong to the same group, so the pair itself has
the strict drop and recovery there. Retain $X^{1-o(1)}$ groups
disjoint from all references. For each selected $j$ in each
retained group we can replace $e=[i]-[j]$ by
$$
       y=[i]-[r]+\sum_{f\in\mathcal E}\sigma_f f,\qquad
       \sigma_f\in\{0,1,-1\},\qquad
       \sum_f|\sigma_f|\ll_{C,\epsilon} L/B .                  \tag{1}
$$
At $j=r$ use the empty sum. In every case
$$
 \begin{gathered}
  (N(y),A(y),W(y))=(N(e),A(e),0),\qquad P(y)\equiv P(e)\pmod{2^d},
                         \quad d=\lceil2\log_2 X\rceil,\\
                      |T(y)-T(e)|\le X^{-C}.                   \tag{2}
 \end{gathered}
$$
All signs in a row are on distinct positions. At the same depth
$K$ only $i-1-K$ has odd half-totient. Each $y$ is a visible
strict return with precisely the requested middle level. Its
entering level agrees with that of $e$ whenever either is at most
$d$. The last two tail errors are reproduced within $2X^{-C}$
and $4X^{-C}$ respectively.

If $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational, eventually
**every** reproduction is exact on the tails, and its entering
level equals the original one. For $j\ne r$, the nonzero row
$z=y-e$ has odd current pairing at $\gg X/L^2$ other legal depths,
possibly different for different rows. This parity conclusion
is unconditional. At the original common depth $z$ is even.

## 2. Choosing the references

Keep one parity of centers across the groups by pigeonholing.
This is possible because the members of each group are congruent
modulo two. Process all edges $f=[r]-[j]$, $j\ne r$, in order of
increasing $r$, breaking ties arbitrarily. Attach the label
$$
          \left(N(f),A(f),P(f)\bmod 2^d,
                         \lfloor X^{C+2}T(f)\rfloor\right).
$$
The last entry can instead be formed from tails truncated after
$\lceil(C+5)\log_2 X\rceil$ terms, whose error per site is
$O(X^{-C-4})$ by $a_i\le i$. The only modular entry is the third.

Let $k=\lceil c_1L/B\rceil$ with $c_1$ a sufficiently large
constant depending on $C,\epsilon$. Starting with the empty list,
skip edges from groups already used by a reference. Otherwise
add the current edge if, after adding it, all subsets of at most
$k$ references have distinct label sums, including the empty sum.
For every rejected edge from a group never used by the list, a
collision on trying to add it expresses its label as a signed
sum of at most $2k-1$ earlier labels. Indeed, after cancellation
the new edge must occur on exactly one side.

The number of possible subset labels is
$$
       O((kX)^2\,2^d\, kX^{C+3})\le X^{C+8}
$$
for large $X$, using $T_i=O(X)$. If the list has size $m\ge k$,
then $(m/k)^k\le\binom{m}{k}\le X^{C+8}$.
Thus $m\le k\exp((C+8)L/k)\le L^{1+\epsilon}$ on taking
$c_1>2(C+8)/\epsilon$. This also bounds the number of groups
lost to references. Substituting each representation for
$[r]-[j]$ proves (1) and (2). Rounding and truncating cost at
most $O(kX^{-C-2})$ in total per substitution.

The representations are shared only through the common list.
No disjointness between different rows is asserted. The estimate
$O(L)$ in the introduction follows, for example, by taking
$k=\lceil L\rceil$, at the cost of $O(L)$ signs per row.

## 3. Visibility and parity

By (2), $1+v_2(P(y))$ and $1+v_2(P(e))$ are equal or both
exceed $d$. The middle increment is unchanged and its level is
at most $2B<d$, strictly below both entering levels. The three
prefix values on $y$ are $P,2P+A,4P$, with corresponding tails
$T,2T-A,4T$ because $W(y)=0$.

To check visibility even at a very high entering level, write
$b$ for the least integer in the interval and
$J(y)=\sum y_i2^{i-b}$. We have
$$
         P(y)+T(y)=2^{b-2}(S-3/4)J(y).                        \tag{3}
$$
For each $y$ the largest occupied center $u$ is $\max(i,r)$
from its own group, by the order of selection of the references.
Since all centers have the same parity,
$$
              \tfrac23 2^{u-b}\le |J(y)|\le\tfrac43 2^{u-b}.
$$
In particular $P(y)\ne0$ for large $X$. The original bounds on
$T(e)$ and (2) give
$$
           XL^{-w-4}/8\le |T(y)|\le XL^{-w}.                  \tag{4}
$$

For any two rows with $2^{\lceil4H\rceil}\mid P(y)$ the integer
$J(y')P(y)-J(y)P(y')$ is divisible by $2^{\lceil4H\rceil}$ and
has magnitude $O(X2^H)$ by (3)–(4), so is zero. All such rows
therefore share the same nonzero ratio $T(y)/J(y)$ if any exist.
Their largest centers lie in a span $O_w(B)$ by (4).
These centers are distinct across different groups. Deleting
the affected $O_w(B)$ groups ensures that every entering level
is at most $\lceil4H\rceil=o(X)$, proving visibility through
the exit. The usual position bounds follow from
$2.4X\le i\le2.7X$ and $X\le K\le1.03X$ at all sites.

For the difference $z=y-e$, consider the binary words of current
pairings over all legal depths in $[X,1.03X]$ as in
[parity packing](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace).
The reference words span a space of dimension at most
$L^{1+\epsilon}$. The quoted bound with $\eta=1-\epsilon$
shows that edges at distance at most $c_2/L^2$ from this space,
for some absolute $c_2>0$, have matching number $X^{o(1)}$.
Remove any group with such an edge $[r]-[j]$ for $j\ne r$.
This loses only $X^{o(1)}$ groups, since one such edge per
removed group is a matching. The pairing word of $z$ is the word
of $[r]-[j]$ plus an element of this space. Its weight is
$\gg X/L^2$ as asserted, regardless of the chosen representation.

## 4. What rationality would force

Suppose $S$ is rational with odd denominator part $q$. Then for all large $X$,
$q(P(z)+T(z))\in 2^{\lfloor2X\rfloor}\mathbb Z$ by (3).
Consequently $2^d\mid qT(z)$ by (2). Even without using the
tail coordinate in Section 2 we have
$|qT(z)|=O_{q,C,\epsilon}(kX)<2^d$. Thus
$$
        T(z)=0,\qquad 2^{\lfloor2X\rfloor}\mid P(z).
$$
The same argument on $e$ and the nonzero lower bound on $|T(e)|$
give $2^d\nmid P(e)$, so the entering levels agree. Since
$A(z)=W(z)=0$, the vanishing of $T(z)$ holds also at the next
two steps. In particular, after the original group selection,
one can omit the entire forward coordinate in constructing the
references and still get exact predictions under rationality.
For that version the unconditional approximation (2) on $T$ and
the visibility argument using (4) are not asserted.

The reference pairs involve at most $2L^{1+\epsilon}$ sites in
total. Under rationality, for each group the three tails at its
one negative center $r$ and these reference sites determine all
the other selected partners' three tails by integer linear
combinations, with the same coefficients at all three steps.
There are many more groups than reference sites. The resulting
equalities are linearly independent as rows for $j\ne r$,
because $[j]$ occurs in no other difference row. Nevertheless
the middle increment of the difference itself is zero. The
nonzero middle increments belong to $y$ and $e$ separately.
