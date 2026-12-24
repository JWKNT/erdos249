# Simultaneous lifting of the replacement relations

Use the notation of [the eight-position test](strict-replacements.md). Keep its
$\alpha,\beta,h,H$ and the interval $[2.4X-1,2.7X]$.
An admissible return of size at most $s$ means a nonzero balanced
ternary vector as in (2) there, allowing support size up to $s$.
It is visible if $2^H\nmid P(y)$. Define local keys
$$
 x_i=\left(W_i,\ P_{i-1}\bmod 2^h,\quad
      \left\lfloor r^{-1}\sum_{j=1}^{F}2^{-j}a_{i-1+j}\right\rfloor
      \right),\qquad F=\lceil 4\log_2 X\rceil .
$$
Here $r=X^{1-\beta}/(16k)$ with a fixed $k\ge3$. The
omitted real tail has size $O(X^{-3})$. Thus any relation $w$
coming from equality of two key sums of equal length at most $k$
has
$$
 W(w)=0,\quad 2^h\mid P(w),\quad |T(w)|\le X^{1-\beta}/8.
$$
In these statements sums use different indices on each side,
and shared indices may cancel. The keys are local irrespective
of the length of the prefix.

## 1. Eight signs and the double fibers

Use $k=3$ and the same set $I$ of earlier indices in one parity
class as in [the replacement proof](strict-replacements.md#2-removing-the-repeated-coefficients).
For every fixed $\tau>0$ with $3\tau+\alpha+\beta<\lambda$,
a procedure using only the keys and the triples
$(a_i,a_{i+1},a_{i+2})$ selects fewer than $X^{1-\tau}$ free
indices of $I$. If no return of size at most eight is visible,
the high residues
$$
                   P_{i-1}\bmod 2^H\quad(i\in I)
$$
are integer linear combinations of the residues at the free
indices. The combinations are determined by the same local data.
This conclusion concerns the dimension of the lift. The
arithmetic input for selecting $I$ can itself be expensive.

Indeed, in any remaining subset of size at least $X^{1-\tau}$ the
replacement argument gives either a relation $w=e_i-e_j$ at
equal keys, or a ternary relation $w$ as in its equation (4).
Its proof uses only the range of three-term sums, which is still
$O(X^{2+\alpha+\beta})$. The resulting admissible vector has
$P(y)=P(w)$ or $P(y)=-P(w)$, since the repeated-coefficient vector
in its equation (3) has prefix sum zero. With no visibility
this forces
$$
                        P(w)\equiv0\pmod{2^H}.                \tag{1}
$$
Remove one index of nonzero coefficient in $w$ and record its
expression in terms of the others. The coefficient is $\pm1$,
so reversing all removals proves the assertion without any
loss of precision or division by an even number. The rows of
the recorded relations have a triangular minor of determinant
$\pm1$.

## 2. Arbitrary indices with more signs

Now let $J$ be any set of indices in the full interval. For any
fixed $k\ge3$, if no return of size at most $2k+8$ is visible,
the number of free indices needed on $J$ is at most
$$
                     O_k(X^{(2+\alpha+\beta)/k}).              \tag{2}
$$
The local keys on $J$ suffice to choose the free indices and
expressions. They do not need to reveal a separate strict return.

First, **every** collision of distinct $k$-element subset sums of
keys gives (1). If $A(w)\ne0$, this follows directly, since
$|A(w)|=O_k(X)<2^h$. If $A(w)=0$, choose a disjoint strict
vector $v$ furnished by the eight-position proof. There are
$X^{1-o(1)}$ disjoint choices before excluding those meeting
$w$, and the proof gives $|T(v)|\le3X^{1-\beta}/4$.
Both $v$ and $v+w$ are admissible, the latter having
$A(v+w)=A(v)$. The absence of visibility for both gives (1)
by subtraction. Conversely, if (1) fails, this argument yields
a visible strict return. The auxiliary vector can require
information outside $J$.

Scan the local keys in any order, maintaining a list of free
indices with no two distinct $k$-element subsets of equal key
sum. On adding an index, if equality first becomes possible
the new index occurs on only one side and (1) gives its
expression in the earlier free indices. In that case omit it
from the list. If the final list has size $N$ then
$$
                  \binom Nk\ll_k X^{2+\alpha+\beta}.
$$
This is (2), again with a unit triangular minor. In particular
$k=3$ costs at most fourteen signs and gives exponent
$(2+\alpha+\beta)/3$ on the entire interval.

These bounds give simultaneous high-precision predictions
conditional on the absence of a visible strict return.
They do not exclude that absence. For rational $S$ the exact
zero tail errors supply a compatible lift of every key
relation for all sufficiently large scales.
