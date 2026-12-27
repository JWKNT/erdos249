# Local arithmetic separation of two possible ties

Keep the [original two references and all $N$ rows](paired-intact-point.md),
with their original signs and odd pairing. The reference length is $m$.
Allow either remote cutoff $L,m$ independently in each comparison.
Write $B=2^h$ for this note only, $R=2N-1$,
$M=2^m$ and
$$
 w=e\big(2^t(2^G-1)(B-1)^2 S\big),\qquad
 a_r=\frac{B^{2r}-1}{B-1},\quad b_r=a_r-1,\qquad e(x)=\exp(2\pi i x).
$$
Then the true omitted row phases in multiplicative notation are
$e(A_{r,0}(t))w^{a_r}$ and $e(A_{r,1}(t))w^{b_r}$, by
[the exact cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Write $g_i=C_i^o-C_i$. Take any two starts $t,t+s$ in the scan with $s\ge0$,
**including the same start**. For all sufficiently large scales,
two ties $g_0(t)=g_1(t+s)=0$ at this single scale force rationality
of $S$. This specializes the [two-equation elimination](paired-intact-ties.md)
to opposite references and quantifies a defect at the earlier start.

More quantitatively put
$$
       D=2a_R+2^{s+1}b_R,\qquad
       \gamma=(4N)^{-(M/2+2)D}.
$$
For every sufficiently large scale, uniformly over choices of the
gap, step and starts,
$$
  \max\{|g_0(t)|,|g_1(t+s)|\}
       \ \ge\ \gamma\max_{N\le r<2N}|1-w^{b_r}|.                 \tag{1}
$$
The right side compares the actual reference-one row with its own
omission at the **earlier** time $t$. One can replace the last maximum
by $|1-w^B|$. The prefactor is very small. The proof does not force a
nonzero phase difference. Section 4 gives explicit finite hypotheses
and a version without the asymptotic input.

## 1. The tie polynomials

Set $\zeta_r=e(A_{r,0}(t))$, $\eta_r=e(A_{r,1}(t+s))$. These are
$M$th roots of unity, with $M\mid B$ at large scales. Take
$$
 F(T)=\overline{\zeta_R}T^{a_R}
 \sum_r\{\zeta_r(T^{a_r}-1)+\overline{\zeta_r}(T^{-a_r}-1)\}
$$
and $G(T)$ defined by using $\eta_r$ in place of $\zeta_r$ and
$2^sb_r$ in place of $a_r$ throughout. Both polynomials are monic
over the integers of $K=\mathbb Q(e(1/M))$, have unit constant
coefficient and have coefficient $\ell^1$ norm at most $4N$ in
every embedding. In particular
$$
               |F(w)|=2N|g_0(t)|,\quad |G(w)|=2N|g_1(t+s)|.
$$

Every common root $\alpha$ is an algebraic unit. It must be torsion by
[the two-equation elimination](paired-intact-ties.md#2-eliminating-the-largest-row),
taking a $2^t(2^G-1)(B-1)^2$-th root of $\alpha$ in that argument.
The trials have different references, so the exceptional
coincidence in that theorem is impossible. This uses only
$m\ge128$ and the parameter ranges from the original trial.

## 2. The common torsion roots

For this section assume the two finite inequalities
$$
             C_0(t), C_1(t+s)>3/4+1/(4N).                       \tag{2}
$$
Write the order of a common root as $2^v q$ with $q$ odd. If $v>m$,
averaging the first tie over the automorphisms fixing $K$ and the
$q$th roots of unity gives zero on the rotated side, since each $a_r$
is odd. This contradicts (2). Now average over the automorphisms
fixing the dyadic roots of unity. A term with power $l$ gets a
multiplier
$$
                    \frac{\mu(q/(q,l))}{\varphi(q/(q,l))}
$$
from its odd part by the Ramanujan sum. The absolute value is
at most $1/2$ unless $q\mid l$. Thus a proportion strictly
greater than $1/2+1/(2N)$ of the rows have $q\mid a_r$,
and the same bound applies to $q\mid b_r$ since $2^s$ is a unit
modulo $q$.

In either case there are two consecutive such rows. Since
$a_{r+1}-a_r=b_{r+1}-b_r=B^{2r}(B+1)$, it follows that
$q\mid B+1$. But $b_r\equiv-1\pmod{B+1}$, so $q=1$.
Hence $\alpha^M=1$. All $a_r\equiv1\pmod M$ and $B\mid b_r$.
With $Z=N^{-1}\sum_r\zeta_r\ne0$ the first tie now reads
$\Re(\alpha Z)=\Re Z$. Consequently the distinct common roots
are precisely
$$
         1,\qquad \overline Z/Z\quad
         \text{if different from one and an $M$th root of unity}. \tag{3}
$$
Every common root kills $B$ and all $b_r$ as exponents.

## 3. Multiplicity and quantitative elimination

Suppose a common root is multiple in $F$. Taking the angle derivative
at it gives
$$
               \sum_r a_r\,\Im(\alpha\zeta_r)=0 .
$$
Every nonzero imaginary part here has magnitude at least $4/M$
by the spacing of dyadic roots, while
$\sum_{j<r} a_j<a_r/(B^2-1)$. Descending from the largest nonzero
term gives a contradiction. Thus all $\alpha\zeta_r$ are real signs.
Then $\alpha Z$ is real and positive by (2), and equality of its
real part with that of $Z$ forces $\alpha=1$. Its second angle
derivative before multiplication by the monomial is nonzero,
since $a_R^2>\sum_{r<R}a_r^2$. Therefore the monic gcd $H$ over
$K$ has the form
$$
               T-1,\quad (T-1)^2,\quad
               (T-1)(T-\overline Z/Z)
$$
with the last two cases disjoint. In particular $k=\deg H\le2$.

Put $d=\deg F,\ l=\deg G,\ J=d+l-2k$. Use the linear combinations
$UF+VG$ with $\deg U<l-k,\ \deg V<d-k$. Their $J$ coefficients
at degrees $k,\ldots,d+l-k-1$ determine $U,V$ uniquely. Indeed
if they vanish the polynomial has degree less than $k$ and is
divisible by $H$, hence is zero. Coprimality after division by
$H$ and the degree bounds give $U=V=0$.
Let $\Delta$ be the corresponding nonzero determinant. By Cramer's
rule with right hand side the unit vector at degree $k$, after
clearing $\Delta$ there are integral $U,V$ over $K$ with
$$
                       UF+VG=\Delta H.
$$
Each matrix column is a truncated coefficient vector of a monomial
shift of $F$ or $G$. Hadamard's bound gives
$|\sigma(\Delta)|\le(4N)^J$ for every embedding and bounds
each coefficient of $U,V$ by $(4N)^{J-1}$. The integral norm
is nonzero, so $|\Delta|\ge(4N)^{-J(M/2-1)}$. On $|w|=1$ this gives
$$
      \max(|g_0(t)|,|g_1(t+s)|)
              \ge \frac{|H(w)|}{2NJ(4N)^{JM/2}}.              \tag{4}
$$

## 4. The relative margin

Put $T_*=\max\big(|1-w^B|,\max_r |1-w^{b_r}|\big)$.
If $H$ is linear then $|H(w)|\ge T_*/a_R$ by telescoping.
If it has two distinct roots their separation is at least $4/M$,
and the same telescoping at the closer root gives
$|H(w)|\ge2T_*/(M a_R)$. For a double root, always
$|H(w)|\ge T_*^2/a_R^2$. With only (2) and the finite size
assumptions, (4) therefore implies (1) with $T_*^2$ replacing
the final maximum.

To get a linear bound at either length we only need one
omitted row a distance at least $m^{-2}/2$ from
$\tfrac12\mathbb Z$. This holds at every sufficiently large
scale by [the opposite-column construction](paired-intact-sign.md#1-escaping-the-half-integer-grid).
That construction of the remote tails uses no retention or
model assumption. The reference cancels between the two rows,
so their omitted angles differ by more than $2m^{-2}$ and
by $o(1)$ in absolute value.

In the double-root case all $\zeta_r$ are real signs. Hence
at the selected row $|1-w^{a_r}|\ge 2m^{-2}$ by the chord
bound. It follows that
$$
    |H(w)|=|w-1|^2\ge \frac{2T_*}{m^2a_R^2}.
$$
Together these cases give $|H(w)|\ge T_*/(M a_R^2)$. In (4)
this proves (1) with $T_*$ on the right since $J\le D$ and
$2N D M a_R^2\le(4N)^{2D}$ for $m\ge128$ in these trials.

Both omitted means are at least $\rho-o(1)$ by the
[omitted law](paired-poisson.md#1-statements) at length $L$
and the uniform tail bound at $m$, where $\rho=.834988\ldots$.
Thus if (2) fails the left side of (1) already exceeds $.07$
eventually. This finishes the unconditional assertion.

The factor $T_*$ cannot be removed by this polynomial argument.
The two polynomials always vanish at one, the value forced by any
fixed rational $S$ on all sufficiently large scales by divisibility
of $2^G-1$ by its odd denominator part. The local lower bound gives
no independent lower bound on the distance to this common root.
