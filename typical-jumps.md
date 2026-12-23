# Necessary jumps at almost every depth in logarithmic density

Take **one fixed** $A>1$ and, for every large integer $t$, put
$$
 N_t=\lfloor t^A\rfloor,\qquad I_t=[t+3,N_t]\cap\mathbb Z,\qquad
 a_n=\varphi(n)/2 .
$$
Let $A_t$ have rows $(a_{n+j})_{n\in I_t}$ for $0\le j\le t$, and let
$L_t=\ker A_t\cap\mathbb Z^{I_t}$ have dimension $D_t=|I_t|-t-1$.
As in [the minima argument](minima.md), write $L_i(t),H_i(t)$ for
the least heights needed for $i$ independent vectors over the reals and
modulo two respectively. Height means maximum absolute coefficient.
In the original odd-witness problem this is depth $K=t+1$ on columns
$n-1$ for $n\in I_t$, with current pairing against $a_{n-1}$. The first such column is $K+1$, which is sufficient for the interpolation and carry arguments.
All logarithms below are natural.

**Theorem.** There is a set $\mathcal E$ of logarithmic density zero
such that if $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational, then at
every sufficiently large $t\notin\mathcal E$ there is an index
$2\le i\le D_t$ with $D_t-i=O_A(\log t)$ and
$$
 \min\left\{\log\frac{L_i(t)}{L_{i-1}(t)},
              \log\frac{H_i(t)}{H_{i-1}(t)}\right\}
 \gg_A \frac{t\sqrt{\log\log t}}{\log t}.
 \tag{1}
$$
In fact, for $\beta=(1+A)/2$ and every sufficiently large real $X$,
$$
 \sum_{X\le t\le X^\beta,\ t\in\mathcal E} \frac1t
 \ll_A (\log\log X)^{3/2}.
 \tag{2}
$$
The exceptional set can be chosen without assuming rationality.

This improves the [selected-depth result](slope-jump.md). In particular the
right endpoint now **increases** with the depth. A way to prove
irrationality would be to bound all adjacent ratios by
$\exp(O_A(t/\log t))$ at depths in a set of positive upper logarithmic
density. This criterion leaves open the actual size of the ratios.

## 1. Local consequences of a factor

Use the [dual structure theorem](dual_structure.md#9-shorter-intervals-and-quantitative-bounds)
at depth $t$ on $I_t$. For $0.1\le\lambda\le1$, let $Q_t(\lambda)$
be the primitive least common multiple of reduced denominators of all pairs
$$
 \deg P\le t,\quad \|P\|_\infty\le1/2,\quad b\in\mathbb Z^{I_t},\qquad
 \|P(E)a-b\|_\infty\le e^{-\lambda t}.
$$
Here $E$ is forward shift and the polynomial norm is the largest absolute
coefficient. We use the following consequences, uniformly in $\lambda$.

* $\deg Q_t(0.1)+\log M(Q_t(0.1))\ll\log t$, where $M$ denotes Mahler measure. For every irreducible $R\mid Q_t(\lambda)$,
  $\sigma(R):=(\log M(R))/\deg R\ge\lambda-O(1/\log t)$.
* Each pair has an exact relation $Q(E)b=U(E)a$ through $N_t-\deg Q$, with $Q$ the primitive reduced denominator, $U$ integral and coprime to $Q$ over $\mathbb Q[x]$, $\deg U\le t+\deg Q$, and $\|Q\|_1+\|U\|_1\le t^{O(1)}$. The rational function $U/Q$ is unique among such relations with degrees $O(\log t)$ and $t+O(\log t)$, even without size bounds.
* The dimension of the span of these $b$ modulo the real row space of $A_t$ is at most $\deg Q_t(\lambda)$.

The uniform estimates follow from the proof at tolerance $e^{-0.1t}$,
using each pair's actual error in the final coefficient recovery and
resultant estimates. For $A>5$ apply the theorem on the prefix through
$t^4$. The exact relation extends to the full interval by integrality,
since its discrepancy is at most $t^{O_A(1)}e^{-0.1t+o(t)}$ using the
coefficient bound on $QP-U$. The dimension argument of Section 7 there
then applies on the longer interval. Uniqueness follows on any of these
intervals by cross multiplication and full row rank for $t+O(\log t)$
shifts. The same reasoning identifies a sum of classes with the sum of
their rational functions modulo polynomials when the least common
multiple has degree $O(\log t)$, as in [Section 1 of the selected-depth
proof](slope-jump.md#1-integer-rows-and-their-denominators).

Fix a block $X\le s\le X^\beta$. Suppose $F=R^m$ divides $Q_s(0.1)$,
where $R$ is primitive irreducible and $m\ge1$. Put $d=\deg F$.
A pair at $s$ realizes at least this multiplicity in its reduced
denominator $Q$. There is a rational sequence $z^{(s)}$ on
$$
 J_s=[s+3,N_s-\deg Q]
$$
with $F(E)z^{(s)}=a$ wherever all indices are present, and an integer
$D_s'>0$ such that
$$
 D_s' z^{(s)}\text{ is integral},\qquad
 D_s'+\|D_s'z^{(s)}\|_\infty\le \exp(C_A s\log X).
 \tag{3}
$$
Indeed set $b_0=(Q/F)(E)b$, so $F(E)b_0=U(E)a$.
Take $G,V\in\mathbb Z[x]$ with $FG+UV=D_s'$, $\deg V<d$ and
$\deg G<\deg U$ when $U$ is nonconstant. The Sylvester matrix is
nonsingular and has order $O(s)$ and entries polynomial in $X$, so
the determinant and adjugate give the indicated height bound by Hadamard.
For constant $U$ take $G=0$ and $V=\operatorname{sgn}U$. Use
$z^{(s)}=(G(E)a+V(E)b_0)/D_s'$. All entries used exist since $b_0$
is available through $N_s-\deg Q+d$.

## 2. Two occurrences control the interval between them

Suppose the same power $F$ occurs at $s$ and $u$ in the block, and
$$
 s\le t/L,\qquad u\ge Lt,\qquad
 L=(\log X)^{p},\quad p=4+4/(A-1).
 \tag{4}
$$
On the overlap of $J_s$ and $J_u$, the two rational sequences just
constructed agree. Indeed multiply their difference by $D_s'D_u'$.
This is an integral solution of the homogeneous recurrence $F$ on an
interval of length $\gg X^A$. If nonzero its minimal polynomial divides
$F$ and is a positive power of $R$ with rate $\sigma(R)\ge0.09$.
The [growth lemma in Section 7](dual_structure.md#7-dimension-of-the-integer-approximating-rows)
then gives logarithmic height $\gg X^A$, contradicting the bound
$O_A(X^\beta\log X)$ from (3). Join the sequences into $z$ on
$[s+3,U]$, $U=\max J_u$. Their overlap is longer than $d$, so
$F(E)z=a$ on the joined interval wherever defined.

**Integrality with the earlier denominator.** The sequence $w=D_s'z$
is integral through $N_t+t$. To see this, put $H=D_u'w$. It is integral
on the whole joined interval and divisible by $D_u'$ on $J_s$. For
a prime power $l^e\parallel D_u'$ choose the largest index $h$ for
which $l\nmid F_h$, using primitivity. By induction $l^j$ divides $H$
through $U-j(d-h)$ for $0\le j\le e$. For the induction step propagate
forward from $J_s$ with the equation $F(E)H=D_s'D_u'a$. To recover
$H_n$ use the equation at $n-h$. Terms before $H_n$ are already divisible
by $l^j$, and later terms have coefficients divisible by $l$ and entries
divisible by $l^{j-1}$ by the preceding induction step. The pivot $F_h$
is invertible modulo $l^j$. The total loss at the right is at most
$d\log_2 D_u'=O_A(u\log^2 X)$, much smaller than $U-N_t-t$ by (4).

**Real size in the interior.** We claim
$$
 \log(1+\|w\|_{\ell^\infty[t+3,N_t+t]})
 \ll_A s\log X+u\log X\,(t/u)^A+\log^2 X
 \ll_A t/(\log X)^2 .
 \tag{5}
$$
Extend $w$ by zero outside $[s+3,U]$ and give sequences the weighted
maximum norm $\|v\|_\theta=\sup_n e^{-\theta n}|v_n|$ with
$\theta=C'_A u\log X/U$. For $C'_A$ large enough,
$$
 \|F(E)w\|_\theta\le \exp(O_A(s\log X)).
$$
In the interior use $F(E)w=D_s'a$. At the left boundary use (3) at
$s$. At the right boundary the weight absorbs the bound
$\exp(O_A(u\log X))$ from (3) at $u$ and the earlier denominator.
Here $\|F\|_1\le2^d M(F)=X^{O(1)}$.

For a sequence supported in an interval of at most $M$ integers,
$\|v\|_\theta\le(M+1)\|(E-\alpha)v\|_\theta$ for any complex
$\alpha$. Conjugating by the weight reduces this to the unweighted
estimate for $E-\alpha e^{-\theta}$ with a harmless factor $e^{-\theta}$.
Sum the first-order recurrence from the left for a root of modulus at
most one and from the right otherwise. Applying this estimate to all
$d$ linear factors costs at most $(U+2d+2)^d=\exp(O_A(\log^2 X))$,
since the absolute leading coefficient is at least one.
Removing the weight only through $N_t+t$ proves (5).

## 3. Transferring independent directions

We recall the [polynomial approximation lemma](slope-jump.md#2-a-polynomial-approximation-lemma).
For $F=R^m$, $d+\log M(F)=O_A(\log X)$ and $2d\le\Delta\le X^{O_A(1)}$,
there are $v\in\mathbb Z[x]$, $V,W\in\mathbb R[x]$ with
$$
 v-V=FW,\quad R\nmid v,\quad
 \deg v,\deg V\le\Delta,\quad \deg W\le\Delta-d,\qquad
 \|V\|_1\le e^{-\sigma(R)\Delta+O_A(\log^2 X)}.
$$
The proof there uses the upper bound on $\Delta$ only through
$\log(\Delta+1)=O_A(\log X)$.

Apply this with $\Delta=t-d$ to the integral sequence $w$ of Section 2.
The rows $E^i v(E)w$, $0\le i<d$, on $I_t$ differ from
$D_s'E^i W(E)a$ by $E^iV(E)w$. They have maximum norm error at most
$$
 \exp(-\sigma(R)t+O_A(t/(\log X)^2))
 \tag{6}
$$
by (5) and $d\sigma(R)=\log M(F)$. Their rational functions are
$D_s' x^i v/F$. Indeed apply $F(E)$ to the rows. Their denominators
remain $F$ after reducing the approximating coefficients modulo
integers, since $R\nmid xv$. For $\sigma(R)\ge0.3$ they therefore
occur at tolerance $e^{-0.1t}$. These $d$ classes are independent
modulo the row space since $v$ is coprime to $F$ and the monomials of
degree below $d$ are independent modulo $F$. Classes transferred for
distinct irreducibles give a direct sum by clearing denominators and
reducing modulo each power separately.

**Counting the available powers.** The least common multiple $Q_*$ of
all $Q_s(0.1)$ in the block satisfies
$$
 \deg Q_*+\log M(Q_*)\ll_A\log X .
 \tag{7}
$$
For this step only, use a single occurrence (3) for each maximal power
and transfer to the common depth $T=\lceil X^\beta(\log X)^4\rceil$
on the interval $[T+3,H_*]$, $H_*=\lceil T(\log T)^3\rceil$.
We have $H_*+T<X^A-O(\log X)$ for large $X$, so the necessary indices
are available in every $J_s$. Use $w=D_s'z^{(s)}$ and $\Delta=T-d$
in the preceding construction. The error is now
$\exp(-\sigma(R)T+O_A(X^\beta\log X))\le e^{-0.05T}$ by (3).
All powers divide the single common denominator at this depth and
tolerance, by [the short dual theorem](dual_structure.md#9-shorter-intervals-and-quantitative-bounds).
This proves (7). In particular the count includes multiplicities.

## 4. Few powers are missing at most depths

Call $R^j$, $1\le j\le v_R(Q_*)$, a layer of weight $\deg R$, where
$v_R$ denotes multiplicity. For each layer take its first and last
occurrences at tolerance $e^{-0.1s}$ in the block, say $s_0,u_0$.
If a layer occurs at $t$ but fails (4) with these endpoints, then
$$
 t\in[s_0,Ls_0]\ \cup\ [u_0/L,u_0].
$$
These two intervals cost $O_A(\log\log X)$ in the sum of $1/t$.
By (7), the sum over $t$ of the total weight of such layers divided
by $t$ is $O_A(\log X\log\log X)$. Thus outside a subset of the
block of harmonic mass $O_A((\log\log X)^{3/2})$, at most
$$
 E_0=\log X/\sqrt{\log\log X}
 \tag{8}
$$
weight is missing the two endpoints at any given $t$.

The total number of distinct irreducibles in $Q_*$ is also $O_A(E_0)$.
Indeed degrees or log Mahler measures exceeding $h=c\sqrt{\log\log X}$
give $O_A(\log X/h)$ factors by (7). The other factors have degree at
most $h$ and coefficients bounded by $2^h e^h$, so there are at most
$\exp(O(h^2))\le\sqrt{\log X}$ possibilities for small fixed $c>0$.

## 5. The jump

Fix a depth outside the exceptional subset from Section 4. For each
$R$ of rate at least $0.3$ take the highest power occurring at $t$
for which (4) holds, omitting $R$ if there is none. Every lower power
then has the required endpoints too. Let $W_R$ be the transferred
space of Section 3 for this highest power and $W_0=\bigoplus_R W_R$.

In the real kernel of $A_t$ identify row classes with orthogonal
projections. Its dual lattice $L_t^*$ is the projection of the integer
lattice, as in [the transference argument](dual_structure.md#2-why-a-parity-phase-matters).
Write $Z(\lambda)$ for the span of dual vectors of Euclidean length
at most $e^{-\lambda t}$. For $0.4\le\lambda\le0.6$ such vectors
come from phases at that tolerance, so $\dim Z(\lambda)\le\deg Q_t(\lambda)$.

Remove closed intervals of radius $C_A/\log X$ about the rates of the
chosen factors from $[0.4,0.6]$, with $C_A$ large enough for Section 1
and (6). The total removed length is $o(1)$. On the remaining set
$$
 Z(\lambda)\cap W_0=\bigoplus_{\sigma(R)>\lambda}W_R,\qquad
 \dim((Z(\lambda)+W_0)/W_0)\le E_0 .
$$
Indeed the faster factors give all their transferred directions by
(6), even after the factor $\sqrt{|I_t|}$ for the Euclidean norm.
The slower ones are absent from $Q_t(\lambda)$ by Section 1. Clearing
denominators excludes any component in those directions. The dimension
bound follows by subtracting the transferred dimensions from the upper
bound $\deg Q_t(\lambda)$, since every remaining layer in this last
degree has rate at least $0.3$ and is counted in (8).

The quotient spaces form a decreasing chain across all remaining
intervals. Their dimensions can drop at most $E_0$ times. With at most
$O_A(E_0)$ removed intervals, we obtain an open interval
$(\alpha,\gamma)\subset[0.4,0.6]$ of length $\gg_A1/E_0$ on which
$\dim Z(\lambda)$ is constant. This gap in the dual minima is
unconditional.

Under rationality the projection of $(qT_{n-1})_{n\in I_t}$ is nonzero
by [integer interpolation](interpolation.md#5-linear-support-and-uniform-cost)
and the odd pairing, where $q$ is the odd denominator part of $S$ and
$T_m=\sum_{j\ge1}2^{-j}\varphi(m+j)$. The row is integral for all
large $t$ and its projection has norm $O_A(q2^{-t}t^{O_A(1)})$
by cancelling the first $t+1$ shifts. Thus a dual minimum lies below
$e^{-0.6t}$, while all but $O_A(\log t)$ lie above $e^{-0.4t}$.
The [Euclidean transference and height comparison](slope-jump.md#6-rationality-puts-minima-on-both-sides)
now give adjacent ratios for both primal height sequences with log at
least $(\gamma-\alpha)t-O_A(\log t)$ at the same index among the last
$O_A(\log t)$. This proves (1).

Finally define $\mathcal E$ by failure of the unconditional dual gap
just proved, with a sufficiently small fixed constant depending on $A$
and with $t$ in place of $X$ in its length bound. Since $\log X$ and
$\log t$ are comparable throughout the block, this gives (2) for one
set independent of the block. Summing (2) over successive blocks with
endpoints $X_{j+1}=X_j^\beta$ gives harmonic mass
$O_A((\log\log Y)^{5/2})=o(\log Y)$ through $Y$, as required.
