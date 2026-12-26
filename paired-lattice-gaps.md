# Prescribed cuts and the cost of missing coordinates

In the [integer interpolation theorem](paired-lattice-polynomial.md)
one can require exact equality on all but $O_\epsilon(\ln n)$
coordinates. **Any** prescribed set of at most
$c_\epsilon n/\ln n$ coordinates can be included among the
exact ones, with no spacing restriction. Every coordinate
can still be prescribed modulo any integer up to
$\exp((1-\theta)\epsilon n)$ for fixed $0<\theta<1/4$ and suitably
adjusted constants. The exceptional set can even be chosen
to have small total cost for arbitrary nonnegative costs on
the coordinates.

On the original paired comparisons this gives all the exact
cuts of the [absolute-tail construction](paired-absolute-tail.md),
with $O_\eta(\ln m)$ possible exceptions to exactness among
**all** other prefixes. The integer weights still combine whole
trials with their original two positions, signs and odd pairing.

There is also a lower bound on the number of exceptions for
**any** method of integer interpolation on the actual sequences.
It uses a determinant with the exact coordinates eliminated.
If rationality holds, interpolating every unit vector outside
$h$ fixed exceptions at cost $e^{\kappa n}$ requires
$$
                         (h+1)\kappa\ge\ln 2-o(1).
$$
The unconditional version adds up all independent approximate
integer rows, charging more for the more accurate ones. The
upper and lower bounds still allow a binary pole.

## 1. Lifting through a primitive polynomial

Write $E$ for forward shift. Throughout $P\in\mathbb Z[x]$ is primitive, $P(0)\ne0$,
$r=\deg P\le A\ln n$, $\ln M(P)\le A\ln n$, and $\kappa>0$
is fixed. $M$ denotes Mahler measure. We seek an exceptional set
$\mathcal H\subset[0,n-1]$ fixed before seeing any polynomially
bounded integral target $z$, such that for each such $z$ there
is an integral $w$ of length $n+r$ with
$$
       \|w\|_\infty\le e^{\kappa n},\qquad
       P(E)w=z\quad\text{off }\mathcal H.                        \tag{1}
$$
Give the $n$ coordinates any prescribed nonnegative costs $c_j$.
For a primitive irreducible factor $Q$ let
$\lambda_Q=\ln M(Q)/\deg Q$. Count factors with multiplicity. Put
$$
 k=\kappa-n^{-1/2},\quad
 L=\sum_{\lambda_Q>k}\ln M(Q),\quad
 W=\sup_{t>k}t\sum_{\lambda_Q\ge t}\deg Q\le L .
$$
If $L=0$, take $\mathcal H=\varnothing$. Otherwise for any fixed
$0<\delta<1$ and any prescribed set $S$ with
$$
                      |S|\le(1-\delta)\frac{\kappa n}{W}        \tag{2}
$$
we can ensure
$$
 \begin{gathered}
 \mathcal H\cap S=\varnothing,\qquad
 |\mathcal H|\ll_\delta L/\kappa,\qquad
 \sum_{j\in\mathcal H}c_j\ll_\delta
                    \frac{L}{\kappa n}\sum_{j<n}c_j .           \tag{3}
 \end{gathered}
$$
In addition both ends are exact for $\gg_{A,\kappa,\delta} n/\ln n$
positions. The weighted assertion has a sharper constant for a
second construction in Section 4.

## 2. The exact exponential height for a run

Let $D$ be a product of factors of $P$ with $\lambda_Q\le H$.
On $s$ consecutive equations, $s+\deg D\le n+r$, one can solve
$D(E)u=z$ integrally with
$$
 \|u\|_\infty\le (2n)^{\deg D}\|z\|_\infty+
                         \exp(sH+O_A((\ln n)^2)),              \tag{4}
$$
using $H\le O_A(\ln n)$. Over the reals the first
summand alone suffices. Divide first by the leading coefficient
and solve one first-order equation for each root. For modulus
at most one use forward substitution with zero initial value,
and otherwise use backward substitution with zero final value.
Take real parts. An integral solution without the bound exists
by primitivity as in [the basic lift](paired-lattice-polynomial.md#4-arbitrary-targets-outside-short-intervals).

To pass between the two solutions, construct an integral basis
over the reals for the kernel with small entries. Set $N=s+\deg D$.

For each irreducible factor $Q$ of $D$ of degree $a$, write $T$ for the matrix of $N$ equations
$Q(E)v=0$ on $N+a$ inputs. Its integral kernel has
covolume $\sqrt{\det TT^{\mathsf T}}$. Indeed $T$ is onto over
$\mathbb Z$ by primitivity and reduction modulo every prime.
Extend a basis of the integral kernel by integral preimages of
the coordinate vectors. They form a unimodular basis. Projection
of the latter vectors on the orthogonal complement of the kernel
has volume $1/\sqrt{\det TT^{\mathsf T}}$, giving the claim.

The row volume satisfies
$$
       M(Q)^N\le \sqrt{\det TT^{\mathsf T}}
                    \le M(Q)^N(3n)^{O(a^2)} .                  \tag{5}
$$
For the lower bound, orthogonalizing the translates $x^jQ$
gives distances at least $M(Q)$, since $Q$ times a monic
polynomial has coefficient Euclidean norm at least its Mahler
measure, by Jensen and Parseval. This lower bound also holds
for **any subset** of rows, with its cardinality replacing $N$.

For the upper bound factor the map over $\mathbb C$ into its
leading scalar and the successive first-order maps $E-\alpha$.
In the $N$th exterior power of such a map from dimension $N+j$
to $N+j-1$, every entry has magnitude at most
$\max(1,|\alpha|)^N$. Indeed an $N$-minor of a bidiagonal matrix
has at most one nonzero permutation, by preservation of order.
There are at most $(3n)^{2j}$ entries, giving operator norm
at most $(3n)^j\max(1,|\alpha|)^N$. Multiply for $1\le j\le a$
and include the leading coefficient to power $N$. This proves (5).

A ball in the $a$-dimensional kernel of radius twice $\sqrt a$
times the covolume to power $1/a$ has volume exceeding the
covolume, by inscribing a cube. Two points coincide modulo the
lattice, by integrating over a fundamental domain. Their nonzero
difference gives an integral $v$ of height at most
$\exp(N\lambda_Q+O(a\ln n))$. Extend over the rationals by the recurrence
in both directions. Its translates $v,Ev,\ldots,E^{a-1}v$
are independent over $\mathbb Q$ since its minimal polynomial
is $Q$.

If $Q$ occurs to power $l$, take these $a$ sequences multiplied
by $j^i$ at index $j$ for $0\le i<l$. The resulting sequences
are killed by $Q(E)^l$ and remain independent. Indeed applying
$Q(E)^i$ to $j^i v_j$ gives $i!(EQ'(E))^i v$, since each
application decreases the degree of the index polynomial by one,
with leading operator the previous degree times $EQ'(E)$.
That operator is invertible on $\ker Q(E)$. Independence follows
by taking the largest power $i$ first. Different irreducibles
give a direct sum by coprimality. Restriction to $N\ge\deg D$
consecutive indices preserves independence by the recurrence
with nonzero ends. The restricted sequences are integral,
have height at most $\exp(sH+O((\ln n)^2))$, and span the
real kernel by rational rank. Express the difference between
the real and the integral solutions in this basis, then round
its coefficients. The extra polynomial factors,
the replacement of $N$ by $s$ and the rounding cost fit (4).

## 3. Protecting the sparse set

Take $\rho=1+\delta/8$. Group the active factors $\lambda_Q>k$
in geometric ranges $H_i/\rho<\lambda_Q\le H_i$ with decreasing
endpoints of ratio $\rho$, skipping empty ranges. Put the factors
with $\lambda_Q\le k$ last as one block requiring no gaps. For
the active blocks write $D_i$ for their products, $e_i$ for
their degrees, $b_i=\sum_{j\le i}e_j$ and $b_0=0$.
Absorb any leading sign in the target. Starting with $z_0=z$,
solve $D_i(E)z_i=z_{i-1}$ successively, allowing gaps in
$[0,n+b_{i-1}-1]$. The final error is a sum of the errors at
each stage acted on by $\prod_{j<i}D_j(E)$, so errors from a gap
spread to the left by at most $b_{i-1}$ places. Then
$$
 H_i b_i\le \rho W,\qquad
 \sum_i H_i b_i\le\frac{\rho^2}{\rho-1}L.                      \tag{6}
$$
The first estimate follows by using the smallest active height
so far as the threshold in $W$. For the second, sum the
geometric series of $H_i$ charged to each degree.

At stage $i$ put $T_i=\lfloor kn/H_i\rfloor$. For a random
uniform residue $\omega_i\bmod T_i$ omit all gaps starting at
$$
                g\in b_{i-1}+\omega_i+T_i\mathbb Z
$$
of length $e_i$, intersected with $[0,n+b_{i-1}-1]$.
The possible exceptional positions in $[0,n-1]$ are covered by
the intervals of length $b_i$ starting at $\omega_i+T_i\mathbb Z$.
Thus a prescribed position is hit with probability $b_i/T_i$.
Add the first and last $\lfloor c n/\ln n\rfloor$ positions to
$S$, with $c$ small depending on $A,\delta,\kappa$, calling the
new set $S'$. Equations (2) and (6) imply that the probability
of hitting $S'$ at this stage is at most $1-\delta/2$, since
$W\le A\ln n$ and all $T_i\gg n/\ln n$. Condition each stage
separately to avoid $S'$. The conditional hit probability at
any position is at most $2b_i/(\delta T_i)$. Hence the expected
cost of the union satisfies (3), by (6), and some choice attains
this bound. Its cardinality always obeys (3) since there are
$\le n/T_i+2$ intervals at stage $i$. For clustered or periodic
$S'$ the actual number of forbidden residues is
$|(S'-[0,b_i-1])\bmod T_i|$, which can be much smaller than
$|S'|b_i$.

Solve on the remaining runs by (4). At each stage these have
length at most $T_i$, and input intervals of successive runs
are disjoint because each full gap has length $e_i$. Variables
left unused can be set to zero. The final low block uses at
most $n+r$ equations. Thus every additive rounding cost has
logarithm at most $kn+O_A((\ln n)^2)$, and the product of all
multiplicative costs is at most $(2n)^r$. This proves (1) with
room since $\kappa n-kn=\sqrt n$. This proof also permits
$z$ of magnitude $e^{kn}$.

## 4. Sharper weighted cost via nested placements

Without a protected set one can place the holes so that
$$
        \sum_{j\in\mathcal H}c_j
            \le(1+o(1))\frac{L}{\kappa n\ln2}\sum_{j<n}c_j .    \tag{7}
$$
Moreover this is a pointwise upper bound on the hit probabilities,
before choosing the best placement. For any protected $S'$ of
size at most $(1-\delta)\kappa n\ln2/L$ the same bound holds
with an extra factor $2/\delta$, by conditioning once. Both
estimates retain $|\mathcal H|\ll L/\kappa$.

Use decreasing dyadic levels $H_i=2^{j_i+\xi}$ with a common
shift $\xi\in[0,1)$. Choose it so that
$\sum_i H_i e_i\le L/\ln2$. Indeed averaging over $\xi$ gives
this bound with equality since the mean upward rounding ratio
is $\int_0^1 2^u\,du=1/\ln2$. Put
$$
 T_1=\lfloor kn/H_1\rfloor,\qquad T_i=T_1 H_1/H_i .
$$
These periods are integers, successive periods are multiples
of earlier ones and $T_i\le kn/H_i$. Now use one uniform
$\omega$ modulo the largest period throughout. The expanded
interval at $v\in\omega+T_i\mathbb Z$ is $[v,v+b_i-1]$.
Its first $b_{i-1}$ positions are already covered by the
previous level's intervals on the integer line. Therefore the
probability of a hit at any fixed coordinate is at most
$$
                  \sum_i e_i/T_i
                 \le(1+o(1))L/(\kappa n\ln2).
$$
Here the possible exceptional sets are intersected with the
output interval **after** taking this union. The construction
is valid also for truncated end gaps since the uncovered runs
at the ends still have length at most $T_i$. This proves (7).
For a single active height, or active heights differing by
powers of two, take the actual heights as levels and replace
$1/\ln2$ by one.

## 5. Necessary losses in the polynomial construction

If one set of $t$ holes works for all unit targets in (1),
then necessarily
$$
       t\ \ge\ \sum_{Q\mid P}
                \left(\frac{\ln M(Q)}{\kappa}-\deg Q\right)_+
                           -o(1),                             \tag{8}
$$
counting multiplicity. It suffices to consider $t=O(\ln n)$.
Take for $D$ the product of the factors with $\lambda_Q>\kappa$,
of degree $d$. Apply $(P/D)(E)$ to each lifting vector. This
gives lifts for $D$ of height at most $e^{\kappa n}n^{O_A(1)}$.
Write $T$ for the $n-t$ retained rows of $D(E)$ on $n+d$ inputs,
and let $B$ be the integral matrix of the unit lifts there.
Since $TB=1$, the columns of $1-BT$ span the kernel and are
integral with the same height bound up to polynomial factors.
Choose $d+t$ independent ones. Their volume bounds the kernel
covolume from above, so (5) gives
$$
 (n-t)\ln M(D)\le(d+t)(\kappa n+O_A(\ln n)).
$$
This proves (8). It also proves the necessity of the exponential
rate $\max_Q\lambda_Q$ for lifting every unit with no holes,
up to $O_A((\ln n)^2/n)$ in the rate. Section 2 attains that rate.

Both the worst-case cardinality in (2) and the order of the
hole count are sharp. Take $P=x-B_n$ with $B_n=\lfloor n^a\rfloor$
for fixed $a>0$. Here $W=L=\ln B_n$. Make $S$ the first
$\lfloor\kappa n/\ln B_n\rfloor+2$ coordinates, with target one
at zero and zero thereafter. Then $w_1=B_n w_0+1$ is nonzero,
and the remaining homogeneous equations force a last magnitude
greater than $e^{\kappa n}$. Thus (2) is tight up to arbitrary
fixed relative slack. For uniform costs and no protected set,
(8) and the single-height version of (7) give asymptotic hole
count $\ln B_n/\kappa$. These lower bounds concern the polynomial
lift. They need not hold for other representations by the
original arithmetic columns.

## 6. Prescribed prefixes and individual slots

In [the common polynomial argument](paired-lattice-polynomial.md)
Section 4 lift modulo $q$ first as there, then apply (1) to the
divided target with $\kappa=\theta\epsilon/4$ for the larger
moduli. In Section 6 use $n=L_{\rm cut}+1$, where $L_{\rm cut}$
is the original final cut, and take the union over the fixed
finite mesh of exponents. For each mesh point protect all
required prefix indices and both $j-1,j$ for each required exact
slot $F_j=0$. Thus **all** prescribed cuts and initial zeros in
[the absolute-tail theorem](paired-absolute-tail.md#1-statement)
are retained for a sufficiently small constant depending on
$\eta,\delta$, without any extra spacing assumption. The union
has $O_{\eta,\delta}(\ln m)$ positions, and the original modulus,
cost and valuation conclusions remain unchanged.

One can simultaneously charge nonnegative penalties $a_j$ for
inexact prefixes $W_j$ and $b_j$ for inexact slots $F_j$. In
(3) use $c_j=a_j+b_j+b_{j+1}$ with missing weights zero. The
total penalty of the possible exceptions is
$O_{\eta,\delta}((\ln m)/m)$ times the sum of the prescribed
penalties. The exceptional indices depend on the prescribed set
and costs, independently of the actual targets and the initial
start.

## 7. Many pairwise disjoint exceptional sets

There is also a simultaneous construction. Use the active heights
and dyadic periods of Section 4, assuming $L>0$. For every fixed
$0<\tau<1$ we can construct
$$
                D=\left\lfloor(1-\tau)
                    \frac{\kappa n\ln2}{2L}\right\rfloor
$$
**pairwise disjoint** possible exceptional sets, each supporting
(1) for all targets. In particular every coordinate is exact in
all but at most one of the constructions. Since at most $|S|$
of them can meet $S$, any $|S|<D$ leaves at least $D-|S|$ choices.
Some surviving set has cost at most $\sum c_j/(D-|S|)$.
Taking $S$ to include the two end runs and the desired sparse
positions gives another proof of the original application.

Indeed put $q_i=T_i/T_1$. Inside $[0,T_1-1]$ reserve disjoint
intervals of lengths $b_i\lceil D/q_i\rceil$, one per active
level $i$. They fit because
$$
 \frac1{T_1}\sum_i b_i\lceil D/q_i\rceil
    \le D\sum_i b_i/T_i+\sum_i b_i/T_1
    \le (1+o(1))D\,\frac{2L}{\kappa n\ln2}+o(1)<1.
$$
Here $\sum_i H_i b_i\le 2\sum_i H_i e_i\le 2L/\ln2$,
and $T_1\gg n/\ln n$. Repeat the reservations every $T_1$
positions. In a complete period of length $T_i$ the level-$i$
reservation contains $q_i\lceil D/q_i\rceil$ disjoint blocks
of length $b_i$. Assign one block to each of the $D$ constructions.
Its starting point modulo $T_i$ is the phase $\omega_i$ of
Section 3 for that construction. The entire possible expanded
gap lies in the assigned block, including in all translates by
$T_i$. Within a level the blocks are disjoint, and across levels
even the reservations are disjoint. This proves the claim.

For a fixed finite mesh in Section 6, apply the same construction
to the product of its primitive polynomials, with the smallest
available positive lifting exponent reduced by a fixed factor.
A lift by the product gives a lift by any one factor after
applying the complementary factors to its input. The latter
operation costs only a polynomial multiplier. Use this first on
the divided target after the residue lift for the individual
polynomial. Thus the same $\gg_{\eta,\delta}m/\ln m$ disjoint
sets work across the mesh. If disjointness is also required for
the union of bad prefixes and bad slots, reserve blocks of length
$b_i+1$ for the extra successor. Replacing $D$ by $\lfloor D/2\rfloor$
suffices since $b_i+1\le2b_i$.


## 8. A lower bound directly on interpolation of the actual sequences

Let $g$ be one of the sequences in
[the common polynomial theorem](paired-lattice-polynomial.md#5-the-actual-sequences-and-the-binary-root)
on the stated interval $I$. The following determinant calculation
only needs polynomial size bounds on $|I|$ and on the entries,
together with real full rank of the ordinary rows
$$
                G_j=(g(t+j))_{t\in I},\qquad 0\le j<n .
$$
Suppose there is a fixed set of $h$ exceptional coordinates
such that **each unit vector on the other coordinates** is
realized there by an integer combination of the columns of $G$
of cost at most $e^{\kappa n}$. No bound is imposed on the
exceptional coordinates themselves.

For $a\ge0$ let $d(a)$ be the dimension, modulo the span of
the $G_j$, of the real span of all integer rows $u$ on $I$
satisfying
$$
              \operatorname{dist}_\infty(u,\operatorname{span}G)
                                    \le e^{-an}.
$$
The coefficients in these approximations need no size bound.
For any integer $D\ge1$ we have
$$
 \boxed{\displaystyle
      n\int_\kappa^\infty\min(D,d(a))\,da
           \le h\kappa n+O((h+D)\ln n).}                       \tag{9}
$$
The constant depends only on the polynomial size bounds. For
instance when $h=O(\ln n)$, taking $D$ a sufficiently large
fixed multiple of $\ln n$ gives
$$
                  h\ge\kappa^{-1}\int_\kappa^\infty d(a)\,da
                                     -O((\ln n)^2/n).           \tag{10}
$$
For (10) we justify below why there are only $O_\kappa(\ln n)$
independent rows at $a=\kappa$.

To prove (9), choose independent integer rows modulo the span
of $G$ in decreasing order of their accuracy exponents $a_i\ge
\kappa$, stopping at $D$ or when there is no further independent
row. This can be done greedily since the span is rational, so
projection onto its orthogonal complement takes the integer
lattice to a discrete set. More explicitly the projection
matrix is rational, and only finitely many projected points
can have distance at most one in the quotient norm. If $l$
rows are chosen, then
$$
        \sum_{i=1}^l(a_i-\kappa)
                    =\int_\kappa^\infty\min(D,d(a))\,da .
$$
The $n+l$ rows are independent. In their matrix take the
$n-h$ integer combinations of columns realizing the prescribed
units. These columns are independent on the specified coordinates,
so we can extend them to a square matrix of full rank with
$h+l$ individual columns. Its determinant is a nonzero integer.

In the last $l$ rows subtract the real approximations using
the first $n$ rows. Row $i$ of this last block now has entries
bounded by $e^{(\kappa-a_i)n}$. Each exceptional row has entries
of size at most $n^{O(1)}e^{\kappa n}$. The remaining $n-h$
rows consist of the identity and $h+l$ columns of polynomial
size. Their row volume is at most $n^{O(h+l)}$ since their
Gram matrix is the identity plus a matrix of rank at most
$h+l$ and polynomial norm. Bounding the full volume by this
volume times the other row norms gives
$$
     1\le \exp\left(
        h\kappa n-n\sum_{i=1}^l(a_i-\kappa)+O((h+l)\ln n)\right).
$$
This proves (9). Without using interpolation we can instead
take all columns individual, on all independent rows through
accuracy $\kappa$. The first $n$ rows then cost $n^{O(n)}$
and each extra row costs $n^{O(1)}e^{-\kappa n}$. This gives
$d(\kappa)=O_\kappa(\ln n)$, proving (10).

### Prescribed residues at the exceptional coordinates

Suppose in addition one can realize every residue class modulo
a lattice $\Gamma\subseteq\mathbb Z^h$ of index $D_0$ at the
exceptional coordinates, with zero on the exact coordinates,
at the same cost. Then **add $\ln D_0$ on the left of (9)**.
In particular for a common modulus $q$ this adds $h\ln q$.

Indeed let $G_0,G_1$ be the exact and exceptional rows of $G$.
Write $Y$ for the matrix of unit lifts, $G_0 Y=1$. The vectors
$x_t=e_t-YG_0e_t$ for standard basis vectors $e_t$ span the
real kernel of $G_0$. Put $b_t=G_1x_t\bmod\Gamma$, and for
each class $c$ let $w_c$ be a lift with $G_0w_c=0$. Then
$$
                     x_{t,c}=x_t+w_c-w_{c+b_t}
$$
are integral, have cost at most $e^{\kappa n}n^{O(1)}$, and
satisfy $G_0x_{t,c}=0$, $G_1x_{t,c}\in\Gamma$. They still
span the kernel since their sum over $c$ equals $D_0x_t$.
By full rank we can take $h+l$ independent images on the
remaining $h+l$ rows of the enlarged matrix. The determinant
of these images is a nonzero multiple of $D_0$ by expansion
on the $h$ exceptional rows. Subtraction of the approximations
gives the same upper bound as before, proving the claim.
For a common modulus it suffices even to lift all individual
binary place values in the exceptional coordinates if $\ln q$
is polynomially bounded, at the expense of a polynomial factor
in the cost.

### Consequence for the binary tail

For rational $S$ a fixed positive integer $q$ makes
$$
                     u(t)=q\sum_{j\ge0}2^{-j}g(t+j)
$$
integral throughout. For the stated sequences one may use
twice the denominator of $S$ by clearing prefixes and
taking the indicated integer differences. The distance in
(9) for this row is at most $2^{-n}n^{O(1)}$ by linear
growth. The row is independent modulo the $G_j$. Indeed,
otherwise $u=B(E)g$ with $\deg B<n$ and applying $2-E$
would give
$$
                     ((2-E)B(E)-2q)g=0
$$
on $I$ shortened by one point at the right. This contradicts
the rank of the first $n+1$ shifts there, since the polynomial
has value $-2q$ at two. Thus using $D=1$ gives
$$
             (h+1)(\kappa+O((\ln n)/n))\ge\ln2.                \tag{11}
$$
If we also prescribe a common residue modulus $q_0$, the
stronger requirement is
$$
       (h+1)(\kappa+O((\ln n)/n))\ge\ln2+(h/n)\ln q_0.
$$
For fixed $\kappa$ the necessary count in (11) is bounded,
consistent with the logarithmic upper bound in Section 6.

More generally, suppose integer interpolation at cost $e^{\kappa n}$
can be done with a bounded number $h$ of exceptional coordinates.
Then for every fixed $\epsilon>0$, the number of independent
additional rows at accuracy $e^{-(\kappa+\epsilon)n}$ is at
most $\kappa h/\epsilon+o(1)$ by (10). Conversely every such
family of independent rows gives a lower bound on the necessary
number of exceptional coordinates, unconditionally.

### Combining poles at several accuracies

For example, use a [reduced identity](paired-lattice-polynomial.md#2-the-rational-function-of-an-approximate-integer-row)
at width $n'=n-\lceil(\ln n)^2\rceil$ on a slightly enlarged
interval of starts with at least $(\ln n)^2$ extra points on
the right. Suppose its integer row $u$ satisfies
$$
       R(E)u=A(E)g,\qquad
       \|u-B(E)g\|_\infty\le n^{O(1)} e^{-a n'},
       \qquad \deg B<n',\quad \deg R=r=O(\ln n)
$$
with coprime $A,R$ and $\deg A<n'+r$. Use the relation on $I$
shortened by at most $\lfloor s/2\rfloor$ places, in the
notation of [the rank hypothesis](paired-lattice-polynomial.md#1-a-lemma-on-a-finite-sequence).
The translated rows $E^i u$ for $0\le i<r$ restricted to $I$
are independent modulo the span of $G$. If
$V(E)u=W(E)g$ there with $\deg V<r,\deg W<n$, applying
$R(E)$ gives $(VA-WR)(E)g=0$ on $I$ shortened by $s$.
Hence $R$ divides $V$ by rank and coprimality. This forces
$V=0$. The additional rows have accuracy exponents at least
$a-O_a((\ln n)^2/n)$.

One may use a fixed number of such witnesses at descending
fixed exponents $a_1>\cdots>a_k>\kappa$. If $r_i$ is the
degree of the least common multiple of the first $i$ reduced
denominators, $r_0=0$, then
$$
                h\ge\sum_{i=1}^k (r_i-r_{i-1})(a_i/\kappa-1)
                                                          -o(1). \tag{12}
$$
Indeed the polar parts of the rational functions
$x^j A_i/R_i$, $0\le j<\deg R_i$, span the space of proper
fractions with denominator dividing $R_i$, by invertibility
modulo $R_i$. For several denominators their spaces add to
the corresponding space for the least common multiple, by
partial fractions. A dependence modulo $G$ would imply the
same dependence of these polar parts by applying the product
of the denominators and using rank as above. Thus (10) gives
(12) for $h=O(\ln n)$, which suffices since the right side is
$O(\ln n)$. This argument counts poles only at the accuracy
actually attained by the witnesses. It gives no reason for a
factor at two to occur with multiplicity greater than one.
