# A three-color consequence of nine-column failure

Use the notation and $H=\exp(\sigma(\ln K)^{1/9})$ of
[the nine-column adjustment](eleven.md), and allow an arbitrary bounded
number of forbidden columns. We may first restrict the physical column pool
to any interval, using only endpoints whose two columns lie in
it. Current parity is left to the final choice of depth. Fix any one integer target $z$. Suppose no sum of at most
nine signed, distinct, allowed columns has label $z$ modulo $M$.

Take endpoints $e$ in the window whose two columns $e-K-1,e-K$
are allowed. Write $L_e,R_e$ for their labels and use
$R_e-2L_e=a_e$ modulo $M$. We can use any endpoint family of
bounded multiplicity per **integer** $a_e$, for example any fixed
finite collection $e=bp$ with $p$ prime and $b$ fixed, since
$a_{bp}=\varphi(b)(p-1)/2$ for large $K$. Count label
multiplicities among **all allowed physical columns**, calling a
label heavy when its multiplicity exceeds $H$. Assign one of three
colors to each endpoint.

* $C$ means $L_e$ is heavy.
* $D$ means neither $L_e$ nor $R_e$ is heavy.
* $E$ means $L_e$ is light and $R_e$ is heavy.

**Proposition.** Outside $O(K^2/H)$ exceptional ordered triples
in this family with any of the eight sign patterns, all triangles
$$
                \epsilon_e a_e+\epsilon_f a_f+\epsilon_g a_g=z
                                                               \tag{1}
$$
have colors $CCD,DEE$ or $EEE$ up to permutation. In particular,
two $D$ vertices cannot be adjacent, nor can $C$ and $E$.
A triangle through $C$ must contain another $C$ and a $D$.

It suffices to prove this for disjoint column pools, and with
the map from each role to its integer $a_e$ injective. To see this,
first discard triples where two of the six columns coincide. There
are $O(K)$ since two endpoints differ by at most one, and their
integer values determine the third up to bounded multiplicity.
Partition each role into a bounded number of parts injective on the
values. For a given choice of parts and a given set of exceptional
triples, color allowed columns independently with six colors, retaining
the triples respecting the six roles in order. Some coloring keeps
at least a fraction $6^{-6}$. The disjoint pools for this coloring
suffice. Any bounded number of copies of heavy labels needed later
can be chosen greedily on fresh columns after all ordinary columns
are fixed, irrespective of this coloring.

Write $x_e=-\epsilon_e L_e$ and $r_e=\epsilon_e R_e$, and use the
analogous notation in the other roles. Three $C$ vertices would
immediately give a solution by (1), choosing two fresh copies of
each left label. For exactly one $C$, the other two roles are light
on the left. By the pair argument of [Section 2](eleven.md#2-doubling-the-sums-of-two-roles),
outside $O(M/H^3)$ triples their doubled sum can be realized in
four distinct left columns. Add all three right columns and the two
fresh left copies for $C$, again a solution.

With no $C$, if at least two vertices are $D$, the
[proposition there](eleven.md) bounds the count by $O(K^2/H)$.
Its proof uses only the disjoint pools, the indicated lightness
assumptions and uniqueness of the third endpoint given two
in (1). There is no condition on the distribution of the
endpoint values.

It remains to exclude $CCE$. Let $g$ be the $E$ role and $e,f$
the $C$ roles. Group $g$ by the residue $R_g$ modulo $M$. In one
class consider the sets
$$
    B_g=\{x_g+\epsilon_e a_e\pmod M : (e,f,g)
                                      \text{ occurs in (1)}\}.
$$
Each triple for a fixed $g$ gives a distinct element, because the
integer values $a_e$ have size $O(K)$ and determine the completion
uniquely. For distinct $g,g'$ the sets $B_g,B_{g'}$ are disjoint.
Indeed if $x_g+\epsilon_e a_e=x_{g'}+\epsilon_e a_{e'}$,
substitution gives
$$
              z=r_g+x_g+x_{g'}+\epsilon_e a_{e'}+
                                      \epsilon_f a_f .
$$
The first three columns are distinct. The last two terms can each
be realized with one unused right column and two fresh copies of
a heavy left label. This gives nine columns, a contradiction.
But $2x_g=\epsilon_g a_g-r_g$, so the doubles of all elements of all
these sets in this class lie in an interval of $O(K)$ residues
translated by $-r_g$. Doubling has kernel of size two. Hence each
class accounts for only $O(K)$ triples. There are $O(K/H)$ heavy
labels in total, proving the proposition.

## Finite configurations

A useful way to force a designated endpoint $a$ to be outside $C$
is to take two triangles $abc,ade$ and to complete each of the
four cross pairs $bd,be,cd,ce$ to a triangle. The first two
triangles would each supply one $D$ if $a$ were $C$, and those
two $D$ vertices would be adjacent.

Another way takes five independent vertices $X_i$ with all ten
pairs completed to triangles $X_i X_j Y_{ij}$. For **each**
four-element subset of the indices, select a pairing and complete
its two $Y$ vertices to a triangle. If one $X_i$ belongs to $C$
then at least four belong to $C$, since there can be no $E$ and
at most one $D$ among the five. The pairing selected on four
$C$ vertices then gives two adjacent $D$ vertices.

These conclusions use the hypothesis that every triangle in the
specified configuration avoids the exceptional triples. In a system
of bounded-coefficient affine prime forms in $m$ variables in a box
of side $O(K)$, suppose each triangle has two endpoint forms
with linearly independent linear parts. Fixing an exceptional
triple costs two dimensions, hence there are $O(K^m/H)$ bad
configurations. This loss is negligible compared to
$K^m/(\ln K)^A$ for any fixed $A$.

[Five primes and their pair sums](seed.md) use just two extra
triangles involving differences of the $Y$ values to force a
whole interval with few $C$ vertices. [Propagation](propagate.md)
then covers the four prime types used in the
[quantitative estimate](bootstrap.md).
