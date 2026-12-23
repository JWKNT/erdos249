# Larger necessary gaps at selected depths

This note compares the integer kernels at several depths using the
[common-denominator theorem](dual_structure.md). The result strengthens the
size of the necessary jump in [the minima argument](minima.md) on a
different family of supports. It does not settle Erdős #249.

All logarithms are natural. Take a large integer $X$, put
$T=\lfloor X\exp(\sqrt{\log X})\rfloor$, and for $X\le t\le T$ put

$$
 N_t=T^4+T-t,\qquad I_t=[t+5,N_t]\cap\mathbb Z,\qquad a_n=\varphi(n)/2.
$$

Let $A_t$ have the $t+1$ rows $(a_{n+j})_{n\in I_t}$ for $0\le j\le t$.
After replacing $n$ by the original column index $n-1$, these are exactly
the future shifts $1,\ldots,K$ at depth $K=t+1$ on **all** columns
$K+3,\ldots,N_t-1$. There are $K^{4+o(1)}$ columns. The left endpoint
increases with depth and the right endpoint decreases, so extra forward
shifts at a later depth are available on the previous interval.

Let $L_t=\ker A_t\cap\mathbb Z^{I_t}$ and
$D_t=|I_t|-t-1$. Full row rank follows from
[integer interpolation](interpolation.md). Write $L_i(t)$ for the
ordinary successive minima of $L_t$ in the maximum norm and $H_i(t)$ for
the corresponding minima requiring independence modulo two, as defined in
[minima.md](minima.md).

**Theorem.** For each sufficiently large $X$ there is some $t\in[X,T]$
such that, if $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational, then for
some $2\le i\le D_t$,

$$
 \min\left\{\log\frac{L_i(t)}{L_{i-1}(t)},
             \log\frac{H_i(t)}{H_{i-1}(t)}\right\}
 \gg \frac{t\sqrt{\log\log t}}{\log t}.
 \tag{1}
$$

Here and below "sufficiently large" under rationality can depend on the
denominator of $S$. The index is among the final $O(\log t)$ minima.
A proof of a uniform $O(K/\log K)$ bound for the logarithms of adjacent
ratios on these particular intervals would therefore prove irrationality.
The theorem makes no such assertion about the $3K$-column selections in
[minima.md](minima.md).

The unconditional statement behind (1) is a gap in the exponential rates
of the dual minima, proved in Section 5. Rationality ensures the gap has
minima on both sides.

## 1. Integer rows and their denominators

For $\lambda\in[0.1,1]$, consider integer rows $b$ on $I_t$ with

$$
 \|P(E)a-b\|_\infty\le e^{-\lambda t},\qquad
 P\in\mathbb R[x],\quad\deg P\le t,\quad \|P\|_\infty\le1/2.
 \tag{2}
$$

Here $E$ denotes forward shift and the norm of a polynomial is the largest
absolute coefficient. Subtracting an integral polynomial from $P$ and
the corresponding combination of the $A_t$ rows from $b$ permits the
coefficient normalization without changing the error or the class of
$b$ modulo the real row space of $A_t$.

We use the following consequences of [dual_structure.md](dual_structure.md),
with $M$ denoting Mahler measure. The common denominator $Q_t(\lambda)$
is the primitive least common multiple of the reduced denominators in
(2), with positive leading coefficient. We have, uniformly,

$$
 \deg Q_t(\lambda)+\log M(Q_t(\lambda))=O(\log X).
 \tag{3}
$$

Each pair has an exact relation

$$
 Q(E)b=U(E)a,\qquad
 Q,U\in\mathbb Z[x],\quad (Q,U)_{\mathbb Q[x]}=1,\quad
 \deg U\le t+\deg Q,\quad Q\mid Q_t(\lambda)
 \tag{4}
$$

through $N_t-\deg Q$, with $Q$ primitive. The classes of these rows
span dimension at most $\deg Q_t(\lambda)$. By definition the common
denominator at larger $\lambda$ divides that at smaller $\lambda$.
For each nonconstant primitive irreducible factor $R$ of $Q_t(\lambda)$,
define its rate by

$$
 \sigma(R)=\frac{\log M(R)}{\deg R}.
$$

There is an absolute $C_0$ such that

$$
 \sigma(R)\ge\lambda-C_0/\log X.
 \tag{5}
$$

**Uniformity and endpoints.** Here are details of the small changes in
applying that theorem. Throughout this block
$t^4\le N_t\le t^{4+o(1)}$ and $\log t\sim\log X$. The progression means
in its Section 3 can use $[N_t/2,3N_t/4]$ unchanged. The extra two indices
at the left endpoint cost only an additive two in the starting point of
the interpolation theorem. Every short interval there, in particular the
one for $t+\lceil t\log t\rceil+O((\log t)^2)$ shifts in Section 5,
still has endpoint $t^{1+o(1)}$. In Section 4 the rounding error
$(t+h+1)t^{-9}(N_t+t+h)$ tends to zero with $h=\lceil(\log t)^2\rceil$.
The growth argument of Section 7 still has $|I_t|\gg t^4$ terms.
Thus its bounds on denominators and dimensions apply to these intervals.
For uniformity in $\lambda$, its bounds (3) here follow already from
applying the theorem at $0.1$ to all such pairs. Its dimension proof for
each subfamily works with its own least common multiple, obtained by
the same combination of pairs as in Section 6 of that theorem.

For the precision in (5), Section 4 there gives an initial multiplier
of norm $\exp(O(t/\log t))$ independently of $\lambda$. After recovering
real coefficients and dividing out the common polynomial, the further
loss is at most $(t+h+1)^{O(h)}$. Thus each reduced pair satisfies
$\|QP-U\|_\infty\le\exp(-\lambda t+O(t/\log t))$. For an $R$ in (5)
take a pair whose denominator contains it. With $d=\deg Q$, its nonzero
integer resultant satisfies

$$
 1\le|\operatorname{Res}(R,U)|
 \le M(R)^{t+d}
    \left((t+d+1)\|QP-U\|_\infty\right)^{\deg R}.
$$

This follows by evaluating at all roots of $R$, as in Section 5 there.
Since $d=O(\log X)$, it gives (5).

**Uniqueness for exact relations.** Any other reduced relation of the
form (4) with denominator degree $O(\log X)$ for the same $b$ gives the
same rational function $U/Q$. Indeed cross multiplication gives a
zero polynomial combination of the $a$ rows, through
$N_t-O(\log X)$, of degree at most $t+O(\log X)$. Interpolation gives
the polynomial identity. This argument also works for an arbitrary
finite sum of relations when their denominators have least common
multiple of degree $O(\log X)$. In particular, if the sum is in the
real row space of $A_t$, the corresponding sum of rational functions
is a polynomial. One clears the common denominator and uses real
row independence. These statements require no height bound on the
numerators.

## 2. A polynomial approximation lemma

Let $R$ be primitive irreducible of degree $r\ge1$, and let $m\ge1$,
$d=mr$, with $d+\log M(R^m)=O(\log X)$. Let $\Delta\ge 2d$ be an
integer. There exist $v\in\mathbb Z[x]$, $V,W\in\mathbb R[x]$ with

$$
 \deg v,\deg V\le\Delta,\quad v-V=R^m W,\quad R\nmid v,\qquad
 \|V\|_1\le \exp(-\sigma(R)\Delta+O((\log X)^2)).
 \tag{6}
$$

In this statement we need $\Delta\le T$, and assume this upper bound.
The norm $\|\cdot\|_1$ is the sum of absolute coefficients.

**Proof.** Set $D=\Delta-d$. In coefficient space of degree at most
$D$, project $\mathbb Z^{D+1}$ orthogonally to the complement of
the real multiples of $R$. This projected lattice has rank $r$ and
covolume at most $M(R)^{-(D+1-r)}$. Indeed the coefficient vectors of
$R,xR,\ldots,x^{D-r}R$ generate a saturated sublattice by primitivity
and Gauss's lemma. Extend it to a unimodular basis and project the
remaining vectors. The two volumes multiply to one. Each orthogonal
residual in the first list is $R$ times a monic polynomial, so has
Euclidean norm at least $M(R)$ by the coefficient norm inequality
in [dual_structure.md, Section 5](dual_structure.md).

By the elementary lattice volume principle there is a nonzero projected
vector $V_0$ of Euclidean norm at most
$2\sqrt r\exp(-\sigma(R)(D+1-r))$. For example, in orthonormal coordinates
a cube of side twice the $r$-th root of the covolume has two distinct
points equal modulo the lattice, by averaging over a fundamental domain.
Let $v_0$ be an integral preimage. Then $R\nmid v_0$ and
$v_0-V_0$ is divisible by $R$ over the reals.

The classes of $v_0,xv_0,\ldots,x^{r-1}v_0$ are a basis modulo $R$
over the reals. Indeed $v_0$ has an inverse modulo $R$ over $\mathbb Q$
by irreducibility. Consequently any real polynomial $Z$ of degree at
most $D'$ with $D'\ge D+r-1$ admits an integral $u$ and real $H$, both
of degree at most $D'$, with

$$
 Z+u-H\equiv0\pmod R,\qquad \|H\|_1\le r\|V_0\|_1.
$$

Expand its class in that basis, subtract the nearest integers times
the basis polynomials, and use the translates of $V_0$ for the remaining
coefficients.

Start with $(v,V)=(v_0,V_0)$. If $v-V=R^i W_i$ for $1\le i<m$, use
the preceding rounding with $Z=W_i$, $D'=\Delta-ir\ge D+r$.
Replace $(v,V)$ by $(v+R^i u,V+R^i H)$. The degree bound is preserved,
the class of $v$ modulo $R$ is unchanged, and the difference is now
divisible by $R^{i+1}$. This constructs (6), since
$\|V_0\|_1\le\sqrt{D+1}\|V_0\|_2$,
$\|R^i\|_1\le 2^{ir}M(R)^i$ and
$\sigma(R)(d+r)=O((\log X)^2)$. The size of $v$ is immaterial.

## 3. Transferring a denominator to a later depth

Take $X\le s<t\le T$ with $t/s\ge 100\log X$. Suppose $R^m$ is the
exact power of an irreducible $R$ dividing $Q_s(0.1)$ and
$\sigma(R)\ge0.3$. Put $d=m\deg R$. Then at depth $t$ there are $d$
independent classes of integer rows modulo the row space of $A_t$,
all admitting (4) with denominator $R^m$. Each has distance in the
maximum norm from the row space at most

$$
 \exp\left(-t\left(\min(1,\sigma(R))-\frac{C_1}{\log X}\right)\right)
 \tag{7}
$$

for an absolute $C_1$. In particular $R^m\mid Q_t(0.1)$.

To prove this, take a pair in (2) at depth $s$ whose reduced denominator
$Q$ contains $R^m$. Apply $J(E)$ to both the integer row and the real
approximation, where $J=Q/R^m$, $\ell=\deg J$. The resulting row $b_0$
and polynomial $P_0=JP$ satisfy

$$
 R^m(E)b_0=U(E)a,\quad \|b_0-P_0(E)a\|_\infty\le\|J\|_1 e^{-0.1s}.
$$

Here the row and error are defined from $s+5$ through $N_s-\ell$,
and its relation holds through $N_s-\ell-d$.
Also $\deg P_0\le s+\ell$, $\deg U\le s+\ell+d$, $R\nmid U$,
and $\|J\|_1\le 2^\ell M(Q)=X^{O(1)}$.

Apply (6) with $\Delta=t-s-\ell-d$, which exceeds $2d$ for large $X$.
Define

$$
 b'=v(E)b_0,\qquad P'=V P_0+W U.
$$

The polynomial $P'$ has degree at most $t-d$, using
$\deg W\le\Delta-d$. The row $b'$ is integral, and the identity
$v-V=R^m W$ gives

$$
 b'-P'(E)a=V(E)(b_0-P_0(E)a),\qquad
 R^m(E)b'=(vU)(E)a.
$$

The first equality holds through $N_s-\ell-\Delta=N_t+d$ and the
second through $N_t$. Take the translates $E^i b'$ for $0\le i<d$,
restricted to $I_t$. All the translated exact relations hold through
$N_t-d$, and the real approximating polynomials have degree at most $t$.
The error has logarithm at most

$$
 -0.1s-\sigma(R)(t-s)+O((\log X)^2)
 \le -t\min(1,\sigma(R))+s+O((\log X)^2),
$$

giving (7). Reducing the approximating coefficients modulo integers
only subtracts polynomial classes from the rational functions. Thus
the denominator stays $R^m$ by $R\nmid vU$ and the uniqueness in
Section 1, using also $R(0)\ne0$ from the common-denominator theorem.
This proves the divisibility assertion.

For independence, the corresponding functions modulo polynomials are

$$
 x^i vU/R^m,\qquad 0\le i<d.
$$

No nonzero real polynomial of degree below $d$ times $vU$ can be
divisible by $R^m$, by coprimality. Hence the $d$ classes are independent
by Section 1. The same reasoning works simultaneously across all
transferred factors, since their powers are pairwise coprime and the
sum of their degrees is $O(\log X)$. Moreover, a sum of these classes
that lies in the span of classes whose denominators all omit $R$
has zero component in the displayed $d$-dimensional space for $R$.
Indeed one clears the common denominator and reduces modulo $R^m$.
For this last assertion the new denominators are assumed to divide
$Q_t(0.1)$, so the common degree bound holds.

## 4. A depth with few new factors

Let $s_0=X$, $s_{j+1}=\lceil 100(\log X)s_j\rceil$ and stop before
exceeding $T$. There are $\gg\sqrt{\log X}/\log\log X$ steps. At each
depth count the total degree, **including multiplicities**, of the
factors $R$ of $Q_{s_j}(0.1)$ with $\sigma(R)\ge0.3$. Section 3 makes
this count nondecreasing, while (3) bounds it by $O(\log X)$.
There are consecutive depths $s,t$ for which the additional degree
is at most

$$
 E_0=O(\sqrt{\log X}\log\log X).
 \tag{8}
$$

Call the relevant powers at $s$ the inherited powers. At $t$ let
$W_R$ denote the transferred space of dimension $m\deg R$ for each
inherited power $R^m$, and $W=\bigoplus_R W_R$.

The number of distinct inherited factors is

$$
 O\left(\frac{\log X}{\sqrt{\log\log X}}\right).
 \tag{9}
$$

Indeed put $H=c\sqrt{\log\log X}$, with $c>0$ an absolute small constant.
Factors of degree or log Mahler measure exceeding $H$ account for
$O(\log X/H)$ distinct factors by (3) and multiplicativity. All others
are primitive integer polynomials of degree at most $H$ with coefficients
bounded by $2^H e^H$. There are at most $\exp(O(H^2))$ such polynomials,
at most $(\log X)^{1/2}$ on choosing $c$ sufficiently small.

## 5. A gap in the dual minima

Work in the Euclidean space $\ker_{\mathbb R} A_t$, identifying classes
of rows modulo the real row space with their orthogonal projections.
The dual lattice $L_t^*$ is the projection of $\mathbb Z^{I_t}$, since
integer functionals on the saturated kernel extend to the full integer
lattice. Write $Z(\lambda)$ for the real span of dual lattice vectors
of Euclidean length at most $e^{-\lambda t}$. These spaces decrease
as $\lambda$ increases.

For $\lambda\in[0.4,0.6]$ each vector counted by $Z(\lambda)$ has
an integral preimage satisfying (2), after reducing the real coefficients.
Conversely, if the maximum norm error in (2) is at most
$e^{-\lambda t}/\sqrt{|I_t|}$, the projected length is at most
$e^{-\lambda t}$. Thus

$$
 \dim Z(\lambda)\le\deg Q_t(\lambda).
$$

Remove from $[0.4,0.6]$ the closed intervals of radius $C_2/\log X$
about the rates of all inherited factors, for $C_2>C_0+C_1+2$.
By (9) the total length removed is $o(1)$. On the remaining set,

$$
 Z(\lambda)\cap W=\bigoplus_{\sigma(R)>\lambda}W_R,\qquad
 \dim\big((Z(\lambda)+W)/W\big)\le E_0.
 \tag{10}
$$

For the inclusion from right to left in the equality, (7) absorbs even
the factor $\sqrt{|I_t|}=X^{O(1)}$ by the margin in the removed intervals.
In the other direction, (5) ensures that every inherited $R$ of rate
less than $\lambda$ is absent from $Q_t(\lambda)$. The last independence
assertion of Section 3 therefore excludes every such component.
Finally all factors of $Q_t(\lambda)$ have rate at least $0.3$ by (5).
Its degree is bounded by the degree of the inherited powers on the
right of (10) plus $E_0$, including any increases of multiplicity. This
proves the dimension bound.

The images $(Z(\lambda)+W)/W$ form a decreasing chain even across
the removed intervals. On the remaining set their dimensions are
nonnegative integers bounded by $E_0$, so at most $E_0$ further cuts
are needed to make the dimension constant on each remaining open
piece. The intersection dimension in (10) is already constant on
each such piece. By (8) and (9), some open interval
$(\alpha,\beta)\subset[0.4,0.6]$ therefore satisfies

$$
 \beta-\alpha\gg\frac{\sqrt{\log\log X}}{\log X},\qquad
 \dim Z(\lambda)\text{ is constant for }\alpha<\lambda<\beta.
 \tag{11}
$$

Equivalently no Euclidean successive minimum of $L_t^*$ lies strictly
between $e^{-\beta t}$ and $e^{-\alpha t}$. This is unconditional.

## 6. Rationality puts minima on both sides

Suppose $S$ rational, with odd denominator part $q$. The final argument
of [minima.md](minima.md) gives a lower bound on the last Euclidean
minimum of $L_t$. Indeed $q\sum_{n\in I_t}y_nT_{n-1}$ is integral on
$L_t$ for large $X$, where $T_u=\sum_{j\ge1}2^{-j}\varphi(u+j)$.
It is a nonzero functional there by the odd vector supplied by
[integer interpolation](interpolation.md) on the original columns
$n-1$. The future cancellations give

$$
 \left|q\sum_{n\in I_t} y_nT_{n-1}\right|
 \le q\,2^{-(t+1)}(N_t+t+2)\sqrt{|I_t|}\,\|y\|_2 .
$$

Thus the last Euclidean minimum is at least
$2^{t+1}/(qX^{O(1)})$. Denote the Euclidean minima of $L_t,L_t^*$
respectively by $\rho_i,\rho_i^*$. We use
[Banaszczyk's transference theorem, stated here as Theorem 3.2.1](https://cs.nyu.edu/media/publications/bennett_huxley.pdf#page=98),

$$
 1\le \rho_i\rho^*_{D_t+1-i}\le D_t .
$$

In particular $\rho_1^*<e^{-0.6t}$ for sufficiently large $X$, since
$\log 2>0.6$. The rank bound $\dim Z(0.4)=O(\log X)<D_t$ gives a dual
minimum larger than $e^{-0.4t}$. Choose $j$ as the number of dual minima
at most $e^{-\beta t}$. Then $1\le j=O(\log X)$ and
$\rho^*_{j+1}/\rho^*_j\ge e^{(\beta-\alpha)t}$. Transference now gives

$$
 \frac{\rho_{D_t+1-j}}{\rho_{D_t-j}}
 \ge\frac{\rho^*_{j+1}}{D_t\rho^*_j}.
$$

Changing to the maximum norm costs at most a factor $\sqrt{|I_t|}$
in that ratio. Changing to mod-two independence costs at most a further
factor $D_t$ by $L_i(t)\le H_i(t)\le i L_i(t)$ in
[minima.md](minima.md). The total logarithmic loss $O(\log X)$
is negligible in (11). This proves (1).
