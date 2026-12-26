# A bound at the original length on all but boundedly many rows

Use the [original test](paired-disjoint.md#1-the-statistic) with
both progression differences. Keep every slot in the signed
comparison, the strict pair, its signs and original odd pairing.
At **every** sufficiently large scale, for **every** legal gap
and auxiliary prime, the actual ordinary first harmonic averaged
over starts has modulus below $.884$ except on a bounded number
of rows. The omitted harmonic tends to $.83498887\ldots$.
There is no strict separation from the rational prediction yet.

## 1. The bound

Write $h=3H$, $e(u)=\exp(2\pi i u)$, $I$ for the consecutive
interval of starts $t=3n-3+j$, and
$$
 D_k(t)=\sum_{s=1}^k 2^{-s}
       \sum_{u,v=0,1}(-1)^{u+v}V(t+uh+vG+s),\qquad
 Y_r(t)=D_L(t+2rh)-D_m(t+ih).
$$
Take either reference $i=0,1$. Let $t$ range over $I$, or fix
any one class modulo $h$ inside $I$. The same assertions hold
with $I$ restricted to any interval of length at least $X^{.95}$.
Define
$$
 \begin{aligned}
 p&=\rho=\exp(-1/(8\ln 2)),\\
 F(s)&=\int_0^1\sqrt{1+s\cos(2\pi x)}\,dx,\\
 J(p)&=\frac12\max_{0\le s\le1}
          \big(p\sqrt{1+s}+(1-p)F(s)\big)^2.
 \end{aligned}                                                    \tag{1}
$$
For fixed $\epsilon>0$, nonzero integer $k$ and nonnegative
integer $d$, there are at most $O_{\epsilon,k,d}(1)$ rows
$N\le r<2N$ with
$$
    \sup_{\deg f\le d}
       \left|\mathbb E_t e\big(kY_r(t)+f(t)\big)\right|
                                > J(p)+\epsilon ,                \tag{2}
$$
where $f$ ranges over real polynomials. Here $J(p)<.8839$.
In (2) we can use the supremum over $1\le |k|\le C$ for any
fixed $C$ by taking the union of the exceptional sets.
Constants are independent of the chosen interval and residue.
The exceptional rows can depend on them.

For example, averaging the original $C_i(t)$ over $I$ gives
$$
                        |\mathbb E_t C_i(t)|\le J(p)+o(1).
$$
The same bound holds on restricting to **any** growing subset of
rows, with arbitrary unit rotations per row and arbitrary fixed
degree polynomial twists. In fact (2) first takes the modulus
of each separate average. The estimate concerns cancellation
over $t$ and gives no pointwise bound for every $t$.

## 2. The omitted factors on finitely many translates

Use the exact phases
$$
 x(t)=e(kD_m(t)),\quad y(t)=e(kD_L(t)),\quad z(t)=y(t)\overline{x(t)} .
$$
Let $W$ be any set of at most $C$ distinct integers with
$|w|\le CN$, for any fixed $C$. Uniformly, the joint law of
$z(t+wh)$ for $w\in W$ is approximated in continuous tests by
$$
      z_w=g_{w+1}\overline{g_w},\qquad
      g_j\ \text{independent},\quad
      g_j\sim\sqrt p\,\delta_1+(1-\sqrt p)\,d\theta .             \tag{3}
$$
Here $d\theta$ is uniform probability on the unit circle.
Use the same variable at any repeated site. In particular each
$z_w$ has law $p\delta_1+(1-p)d\theta$, and changes in one
independent variable affect at most two $z_w$. All evaluations
just beyond the scan use the same defining sums.

For details, write
$Z_l(t)=\sum_{s=1}^l2^{-s}(V(t+G+s)-V(t+s))$ and use
$g_j=e(k(Z_L-Z_m)(t+jh))$. We can replace $m$ by infinity
there by the [uniform bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).
The [Fourier calculation for omitted slots](paired-poisson.md#2-reduction-to-individual-large-primes)
applies to any fixed joint character on these distinct sites.
Here is the change of averaging variable. First take a fixed
class modulo $h$, decomposing the interval if necessary.
Subdivide the interval into pieces of length
$\asymp X^{.95}$. Each class then has
$X^{.95-.1/\ln2+o(1)}$ members on a piece. The small-prime
factor is fixed there, and freezing the linear prefactor at a
representative of the piece costs $O_C((X^{-.05}+Nh/X)m^{1+o(1)})$
in the linearized sum, for each fixed character. For primes
above $P$ other than $p_*$, every label specifies one class
of the new averaging variable. The uncancelled $\chi$ terms at a single site
cost $O(2^{-L})$. The prime $p_*$ exceeds the
cutoff $U_0$ of the calculation. All distinct labels have
nonzero differences by $p_*\nmid G+e$ for $|e|\le3m$ and
$h>3m$. Their absolute differences have logarithm $O_C(m)$, and there
are $O_C(\sqrt{\ln m})$ distinct differences for the
$O(\sqrt{\ln m})$ retained slots, since only slot differences
matter for each pair of sites and sides.

Thus the same [collision and rounding estimates](paired-poisson.md#3-which-primes-can-have-two-labels)
give $o(1)$ total error. Each nonzero coordinate of the
character uses two labels per slot and a fixed nonzero integer
multiplier. It contributes half the [four-label exponent](paired-poisson.md#4-the-poisson-exponent-and-cancellation),
so its factor tends to $\sqrt p$. This proves (3) by trigonometric
approximation. The convergence is uniform for bounded families
of continuous tests with a common modulus of continuity in
bounded dimension, by a finite net. It also proves the stated
limit $p$ for the omitted harmonic since the reference tail at
$m$ is $o(1)$ uniformly.

## 3. A matrix with few large singular values

Suppose $n$ distinct rows satisfy (2), with polynomials chosen
to witness this. Translate the base to $a=t+ih$ and write
$b_j=2r_j-i$, $1\le j\le n$. Absorb rotations in the
polynomials $f_j$ and translate their arguments accordingly,
so that the real parts of
$$
       \mathbb E_a e(f_j(a))\overline{x(a)}y(a+b_jh)
$$
are all greater than $J(p)+\epsilon$. Now fix a small
$0<\delta<1$ and a large integer $l_0$. For some
$l\ge l_0$ bounded in terms of $n,\delta,l_0$ the set
$$
 S=\left\{\sum_{j=1}^n c_jb_j: c_j\ge0\text{ integral},
                                  \ \sum_j c_j\le l\right\},
 \qquad V_0=S+\{0,b_1,\ldots,b_n\}
$$
satisfies $|V_0|\le(1+\delta)|S|$. Indeed the sets at successive
levels grow at most polynomially, with size at most $(l+1)^n$,
and $V_0$ is the next level. Also $|S|\ge l+1$. Translating
the average by $wh$ for any $w\in S$ costs $o(1)$ uniformly,
since $Nh=X^{.8+.1/\ln2+o(1)}=o(X^{.95})$. This works for
a single residue class too.

On $V_0$ with normalized counting measure form the matrix
$$
       (A_a v)_w=\frac1n\sum_{j=1}^n e(f_j(a+wh))v_{w+b_j}
                     \qquad (w\in S)
$$
with zero rows outside $S$. Write $v_0=|V_0|$ and
$\xi_w=x(a+wh)$, $\eta_w=y(a+wh)$ for the two unit vectors,
so $\eta_w=z(a+wh)\xi_w$ pointwise. With inner product conjugate
linear in the first argument, the translated lower bound is
$$
       \mathbb E_a\Re\langle \xi,A_a\eta\rangle
                  \ge (J(p)+\epsilon)/(1+\delta)-o(1).          \tag{4}
$$
The operator norm is at most one by averaging partial shifts.
The squared Hilbert–Schmidt norm is $|S|/n$ since the $b_j$
are distinct.

First consider a fixed matrix $A$ of this form. Let $P_A$
project onto the span of the left and right singular vectors
for singular values greater than $\delta$. Then
$$
 \operatorname{rank} P_A\le 2v_0/(n\delta^2),\qquad
 |\langle \xi,A\eta\rangle|\le
             \tfrac12(\|P_A \xi\|_2^2+\|P_A \eta\|_2^2)+\delta . \tag{5}
$$
This follows by retaining just the indicated singular values.
By duality, if $Z_w=z(a+wh)$ then
$$
 (\|P_A \xi\|_2^2+\|P_A \eta\|_2^2)^{1/2}
 \le\sup_{u,v}\frac1{v_0}\sum_{w\in V_0}
                                |u_w+\overline{Z_w}v_w| ,       \tag{6}
$$
where $u,v$ lie in the range of $P_A$ and
$\|u\|_2^2+\|v\|_2^2\le1$. This uses $|\xi_w|=1$.
In particular no independence assumption on the actual
length-$m$ labels is needed.

## 4. Uniform control of the projection

In the model (3), for each fixed pair $u,v$ as in (6) the
expectation of the average on the right is at most
$\sqrt{2J(p)}$. Indeed at each coordinate put
$R^2=|u_w|^2+|v_w|^2$, $s=2|u_wv_w|/R^2$ for $R>0$.
The atom contributes at most $pR\sqrt{1+s}$, the uniform part
exactly $(1-p)RF(s)$. Average using $\mathbb E_w R\le1$.

The probability of exceeding this bound by $\delta$ is at most
$\exp(-c\delta^2 v_0)$, with $c>0$ absolute. Changing one
$g_j$ changes at most two terms and costs at most
$2(|v_j|+|v_{j-1}|)/v_0$, taking entries outside $V_0$ as zero.
The sum of squared costs is at most $16/v_0$, giving the claim
by bounded differences. A $\delta$-net for the unit ball of
pairs in (6) has size at most
$$
                (1+2/\delta)^{8v_0/(n\delta^2)}
$$
by Euclidean volume comparison. Passing to the net costs at
most $2\delta$ by Cauchy–Schwarz.

We must allow the polynomial weights to vary with $a$.
Choose a representation of each $w\in S$ by the $c_j$ in
Section 3. For each $j$, the exponent $f_j(a+wh)$ becomes
a polynomial of degree at most $d$ in the $n$ integer
coordinates of that representation. There are
$D=\binom{n+d}{d}$ monomials. Round every coefficient modulo
one to within $\delta/(10D(l+1)^d)$. This gives a fixed family
of at most
$$
                  (C D(l+1)^d/\delta)^{nD}
$$
matrices, approximating all $A_a$ to error at most $\delta$
in operator norm by the partial shifts. For each rounded
matrix use its own projection and net.

Choose $\delta$ small in terms of $\epsilon$, then $n$ large
in terms of $\delta$, and finally $l_0$ large in terms of
$n,d,\delta$. The union bound over the nets and matrices
costs probability at most $\delta$ since $v_0\ge l+1$.
The maximum over all these finite nets of the right hand
averages in (6) is a bounded continuous test of the $Z_w$
with uniform modulus of continuity. The dimension $v_0$
is bounded independently of scale. Thus its second moment
transfers to the actual $a$ by (3), and is at most
$2J(p)+O(\delta)+o(1)$, using the trivial bound $\sqrt2$
on the maximum. Equations (5) and (6) now give
$$
             \mathbb E_a|\langle \xi,A_a\eta\rangle|
                         \le J(p)+O(\delta)+o(1),
$$
contradicting (4). This proves (2).

## 5. A numerical upper bound

Expand $\sqrt{1+s\cos(2\pi x)}$ and integrate. All nonconstant
even terms are negative, hence
$$
 F(s)\le F_{128}(s)=1+
       \sum_{j=1}^{64}\binom{1/2}{2j}\binom{2j}{j}(s/2)^{2j}
                   \qquad(0\le s\le1).
$$
Use continuity at one. Direct rational addition gives
$F_{128}(1)<.90119$ and $F_{128}'(1)>-.552$.
Since $F_{128}'$ is decreasing and $.834<p<.835$,
$p\sqrt{1+s}+(1-p)F_{128}(s)$ is increasing. Therefore
$$
 J(p)\le\tfrac12(.835\sqrt2+.165\cdot.90119)^2<.8839 .
$$
The numerical bound concerns the full first harmonic at the
original length $L$. With $m$ in place of $L$ the two vectors
coincide and this argument gives only the bound one.
