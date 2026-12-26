# A bound of .84972 from twelve consecutive starts

The [grid estimate](paired-grid-rank.md) bounds the actual
first harmonic of the disjoint lists by $.884$ outside a bounded
number of rows. Averaging over consecutive starts brings the
bound below **$.84972$**. Each class of starts modulo $3H$
may have its own polynomial twist. We take the modulus on each
class before averaging over the classes.

The improvement comes from following the two list phases through
eleven doublings. Their initial values can depend arbitrarily on
the omitted terms. At each site a single choice of initial phase
must account for all twelve comparisons.

## 1. The bound

Use the [original disjoint test](paired-disjoint.md#1-the-statistic)
with its strict pair, signs, odd pairing and any permitted auxiliary
prime. Keep all slots at the original lengths $L$ and $m$. Write
$h=3H$, $e(x)=\exp(2\pi i x)$ and
$$
 \begin{aligned}
 D_q(t)&=\sum_{s=1}^q2^{-s}
          \sum_{u,v=0,1}(-1)^{u+v}V(t+uh+vG+s),\\
 Y_r(t)&=D_L(t+2rh)-D_m(t+ih),\qquad i=0,1 .
 \end{aligned}
$$
Fix either reference. Take any interval $I$ of at least $X^{.95}$
consecutive integers inside the scan $t=3n-3+j$ of the disjoint
test. For each residue $c\bmod h$ put $I_c=I\cap(c+h\mathbb Z)$.
For a fixed nonzero integer $k$ and fixed nonnegative integer $d$
define
$$
 B_r=\sum_{c\bmod h}\frac{|I_c|}{|I|}
       \sup_{\deg f\le d}
            \left|\mathbb E_{t\in I_c}e(kY_r(t)+f(t))\right| ,
$$
where the polynomials have real coefficients. Let
$$
       p=\exp(-1/(8\ln 2)),\qquad
       J_* = \frac{1+p^2}{2}+.0081\,p(1-p)<.84972 .
$$

**Theorem.** For any fixed $\epsilon>0$, uniformly in the interval
and legal parameters,
$$
          \#\{N\le r<2N:B_r>J_*+\epsilon\}
                             \ll_{\epsilon,k,d}1.               \tag{1}
$$
In particular one may use the threshold $.84972$. The estimate
also holds simultaneously for both references and any fixed
finite set of nonzero harmonics by taking unions.

The average of $B_r$ over any growing subset of rows is therefore
at most $J_*+o(1)$. In particular the original cosine test satisfies
$|\mathbb E_{t\in I} C_i(t)|\le J_*+o(1)$. For a single fixed
residue class the [earlier bound](paired-grid-rank.md#1-the-bound)
still applies. The improvement in (1) uses the average over all
classes. The [rationality prediction](paired-poisson.md#1-statements)
for the original cosine test is $p+o(1)$, with
$p=.83498887\ldots$, so the bound allows that prediction.

## 2. Two phases with a prescribed difference

Put
$$
     \omega_j=(12-j)^2/650\quad(0\le j<12),\qquad
     g(u)=\sum_{j=0}^{11}\omega_j\cos(2\pi 2^ju),\qquad
     H_*(v)=\max_u\{g(u)+g(u+v)\}.
$$
The weights sum to one. Section 3 proves
$$
                        \int_0^1 H_*(v)\,dv\le1.0081 .          \tag{2}
$$

Let $X_0,Y_0$ be any unit complex random variables such that
$Z=Y_0\overline{X_0}$ has law $p\delta_1+(1-p)\,d\theta$,
where $d\theta$ is uniform probability on the unit circle. Then
$$
     \sum_{j=0}^{11}\omega_j
       \left(|\mathbb E X_0^{2^j}|^2+|\mathbb E Y_0^{2^j}|^2\right)
                                     \le 2J_* .                 \tag{3}
$$
Indeed take an independent copy $X_0',Y_0',Z'$. Write
$e(u)=X_0\overline{X_0'}$, $e(v)=Z\overline{Z'}$. The left
side is the expectation of $g(u)+g(u+v)$. If both ratios are
on the atom this sum is at most two. If exactly one is on the
atom, $v$ is uniform and (2) applies. If both are from the
uniform component the conditional expectation is at most one.
To see this, in the conditional law on that component the two
functions $X_0^{2^j}$ and $Y_0^{2^j}$ are orthogonal unit vectors
since $\mathbb E[Z^{2^j}\mid Z\ne1]=0$. Bessel's inequality against the
constant function gives the claim for each $j$. The total is
at most
$$
             2p^2+2p(1-p)\cdot1.0081+(1-p)^2=2J_* .
$$

For two complex arrays $u=(u_j),v=(v_j)$ define
$$
 \begin{aligned}
 R(u,v)^2&=\sum_j\omega_j(|u_j|^2+|v_j|^2),\\
 \Phi_{u,v}(z)&=\max_{|\lambda|=1}
       \Re\sum_j\omega_j
             (\overline{u_j}+\overline{v_j}z^{2^j})\lambda^{2^j}.
 \end{aligned}
$$
For $Z$ of the stated law, (3) implies the dual bound
$$
                    \mathbb E\Phi_{u,v}(Z)\le\sqrt{2J_*}\,R(u,v).
                                                               \tag{4}
$$
Choose $X_0$ to maximize the expression at each value of $Z$
and set $Y_0=ZX_0$. Cauchy–Schwarz in the weighted sum and (3)
give (4). Equivalently maximize first on a finite grid of the
circle, using the first maximizer in a fixed ordering, and pass
to the limit by continuity. The maximum is always between zero
and $\sqrt2 R(u,v)$, by averaging in $\lambda$ for the lower
bound and by Cauchy–Schwarz for the upper bound.

## 3. Certificate for the weighted maximum

Let $M=16384$ and $K=\|g''\|_\infty\le
4\pi^2\sum_j4^j\omega_j$. We have
$$
 \int_0^1 H_*(v)\,dv
   \le \frac1M\sum_{b=0}^{M-1}\max_{0\le r<M}
           \{g(r/M)+g((r+b)/M)\}+\frac{K}{4M^2}.               \tag{5}
$$
Here $r$ in the grid maximum ranges over integers. For fixed
$v$ take a maximizing $u$. Round $Mu$ and $M(u+v)$ by adding
the same uniform random number in $[0,1)$ and taking floors.
Both roundings are unbiased with variance at most $1/4$.
Taylor's bound after division by $M$ therefore costs at most
$K/(8M^2)$ per term. The rounded difference is either
$\lfloor Mv\rfloor$ or $\lceil Mv\rceil$, with mean $Mv$.
Thus the expected sum after rounding is at most the linear
interpolation of the two corresponding grid maxima. Integrating
this interpolation gives the grid average in (5).

Run `python3 -B experiments/paired_grid_doubling.py` for the
[integer certificate](experiments/paired_grid_doubling.py).
It bounds each grid cosine from above by reflecting its argument
to $[0,\pi]$, replacing $\pi$ by the smaller $3.141592653$,
using the Taylor polynomial through degree 16, and rounding
up to a multiple of $10^{-6}$. The omitted alternating series
starts with a negative term of decreasing magnitude. The
maximum at $b$ equals that at $M-b$ by interchanging the two
arguments. The resulting upper bound in (5), using
$\pi<22/7$ for the error term, is
$$
       \frac{10727778631406}{16384\cdot650\cdot10^6}
       +\left(\frac{22}{7\cdot16384}\right)^2
                              \frac{12427508}{650}<1.0081 .
$$
This proves (2). For the final rounding in Section 1,
$\ln2<.693147181$ and the exponential series through degree
five give $p<.834989$. The formula for $J_*$ is increasing
in $p$ and gives $J_*<.84971936$.

## 4. Consecutive starts on a fixed set of translates

Set
$$
 x(t)=e(kD_m(t)),\qquad y(t)=e(kD_L(t)),\qquad
 z(t)=y(t)\overline{x(t)} .
$$
For any set $W$ of at most $C$ integers $|w|\le CN$ with
fixed $C$, put $a=t+ih$ and $Z_w=z(a+wh)$. By the
[omitted factors on finitely many translates](paired-grid-rank.md#2-the-omitted-factors-on-finitely-many-translates),
the joint law of these $Z_w$ is approximated in continuous
tests by
$$
       Z_w=g_{w+1}\overline{g_w},\qquad
       g_l\text{ independent of law }
       \sqrt p\,\delta_1+(1-\sqrt p)\,d\theta .                \tag{6}
$$
In this model each $Z_w$ has the law in (4). The error is $o(1)$
uniformly for bounded families of tests with a common modulus
of continuity in bounded dimension. Every evaluation just beyond
the scan uses the same defining sums.

For $s=a+wh$ and each $0\le j<12$ we have
$$
           x(s+j)=x(s)^{2^j}+o_{L^1}(1),\qquad
           y(s+j)=y(s)^{2^j}+o_{L^1}(1),                       \tag{7}
$$
where the norm uses $t\in I$. Indeed
$$
   D_q(s+1)-2D_q(s)\equiv
        2^{-q}\sum_{u,v=0,1}(-1)^{u+v}
                           V(s+uh+vG+q+1)\pmod1 .
$$
At $q=m$ the right side is uniformly $O(1/\ln m)$ by the
[proper-divisor bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).
At $q=L$ put $B=\ln m$, $U=m\exp(2\sqrt B)$. For any of the
four arguments $b$, the probability of a prime divisor
$P<p'\le U$ is bounded by
$\sum_{P<p'\le U}1/p'+O(U/|I|)=o(1)$, with $P=m/10$.
Outside that event use $V(b)\le b\sum_{p'>U,\ p'\mid b}1/p'$.
The mean of this upper bound times $2^{-L}$ is
$$
       \ll X2^{-L}\left(1/U+\ln X/|I|\right)=o(1)
$$
by counting multiples, since $b\le4X$ and
$X2^{-L}\le2m\exp(\sqrt B/4)$. The exponential thus has
one-step error $o(1)$ in mean absolute value. Iteration a
fixed number of times proves (7).

## 5. One matrix for each shift

Suppose $n$ distinct rows $r_l$ have $B_{r_l}>J_*+\epsilon$,
with $n$ a large fixed integer to be chosen. Put $b_l=2r_l-i$.
By choosing the polynomial separately on each residue class
and including a rotation in its constant term, we obtain
functions $f_l$ polynomial of degree at most $d$ on each
class modulo $h$, with
$$
      \mathbb E_a\Re\left(e(f_l(a))\overline{x(a)}
                                  y(a+b_lh)\right)>J_*+\epsilon
                            \qquad (1\le l\le n).              \tag{8}
$$
Here $a$ is uniform on $I+ih$ and the polynomial arguments
have been translated accordingly.

Fix $0<\delta<1$ small and an integer $s_0$ large. As in the
[grid construction](paired-grid-rank.md#3-a-matrix-with-few-large-singular-values),
there is an $s\ge s_0$ bounded in terms of $n,\delta,s_0$
such that
$$
 T=\left\{\sum_{l=1}^n c_l b_l:c_l\ge0\text{ integral},
                              \ \sum_l c_l\le s\right\},\qquad
 W=T+\{0,b_1,\ldots,b_n\},\qquad |W|\le(1+\delta)|T|.
$$
Indeed the next level after $T$ is $W$ and the size at level
$s$ is at most $(s+1)^n$, excluding geometric growth through
all sufficiently many successive levels. Also $|W|\ge s+1$.
Write $v_0=|W|$ and use normalized counting measure on $W$.

For $0\le j<12$ form the matrices
$$
   (A_{a,j}v)_w=\frac1n\sum_{l=1}^n e(f_l(a+j+wh))v_{w+b_l}
                \quad(w\in T)
$$
with zero rows outside $T$. Define the unit vectors
$$
       \xi_{j,w}=x(a+wh)^{2^j},\qquad
       \eta_{j,w}=y(a+wh)^{2^j}=Z_w^{2^j}\xi_{j,w}.
$$
Translate (8) by $j+wh$ and average over $1\le l\le n$ and
$w\in T$. The translation costs $o(1)$ since
$Nh=X^{.8+.1/\ln2+o(1)}=o(|I|)$. Replacing the two phases by
their powers costs $o(1)$ by (7). With inner product conjugate
linear in the first argument we get
$$
   \mathbb E_a\sum_j\omega_j\Re\langle\xi_j,A_{a,j}\eta_j\rangle
                 \ge (J_*+\epsilon)/(1+\delta)-o(1).            \tag{9}
$$
The twelve matrices may be different. In particular no relation
between the twists on consecutive residue classes is used.

Each matrix has norm at most one as an average of partial shifts
with unit coefficients. Its squared Hilbert–Schmidt norm is
$|T|/n$ since the $b_l$ are distinct. We next approximate the
twelve matrices in operator norm by a list from a fixed finite
family. Choose one representation by $(c_l)$ for each $w\in T$.
For fixed $a,j,l$ the exponent $f_l(a+j+wh)$ is a polynomial
of degree at most $d$ in those coordinates, since the residue
of $a+j+wh$ is fixed as $w$ varies. With $D=\binom{n+d}d$
monomials round every coefficient modulo one to within
$\delta/(10D(s+1)^d)$. Thus at most
$$
                  (C D(s+1)^d/\delta)^{12nD}                   \tag{10}
$$
lists suffice, with an absolute $C$. The operator error for
each matrix is at most $\delta$ by the partial shift bound.
The rounded matrices retain both norm bounds.

## 6. Simultaneous projections and concentration

For a fixed rounded list, let $P_j$ project onto the span of
the left and right singular vectors of the $j$th matrix at
singular values greater than $\delta$. Then
$\operatorname{rank}P_j\le2v_0/(n\delta^2)$. For a list
approximating the actual matrices at $a$, removing the smaller
singular values and accounting for the rounding gives
$$
  \sum_j\omega_j\Re\langle\xi_j,A_{a,j}\eta_j\rangle
       \le 2\delta+\tfrac12\sum_j\omega_j
                          (\|P_j\xi_j\|_2^2+\|P_j\eta_j\|_2^2).
                                                               \tag{11}
$$
Let $u_j,v_j$ lie in the range of $P_j$ and impose
$$
     \|(u,v)\|_\omega^2
            =\sum_j\omega_j(\|u_j\|_2^2+\|v_j\|_2^2)\le1 .
$$
By duality, the square root of the weighted sum of squared
norms in (11) is at most
$$
    \sup_{u,v} F_{u,v}(Z),\qquad
    F_{u,v}(Z)=\frac1{v_0}\sum_{w\in W}
        \Phi_{(u_{j,w})_j,(v_{j,w})_j}(Z_w).                   \tag{12}
$$
Indeed in the dual pairing use the common initial value
$\lambda=x(a+wh)$ for the twelve terms at each $w$, then
maximize over $\lambda$ there. This is the step that preserves
the doubling relation while using different projections.

For a fixed pair of arrays in (12), (4) and Cauchy–Schwarz
over $w$ give $\mathbb E F_{u,v}\le\sqrt{2J_*}$ in the model
(6). Write $V_w=(\sum_j\omega_j|v_{j,w}|^2)^{1/2}$, setting
it to zero off $W$. Changing $g_l$ affects only $Z_l,Z_{l-1}$
and costs at most $2(V_l+V_{l-1})/v_0$. The sum of squared
costs is at most $16/v_0$. McDiarmid's inequality gives
$$
       \Pr\{F_{u,v}>\sqrt{2J_*}+\delta\}
                            \le \exp(-\delta^2 v_0/8).
$$
A $\delta$-net in the weighted unit ball for the fixed list
has cardinality at most
$$
                      (1+2/\delta)^{96v_0/(n\delta^2)}
$$
by the rank bounds and Euclidean volume comparison. Passing to
the net costs at most $\sqrt2\delta$ in (12) by Cauchy–Schwarz.

Choose $\delta$ small in terms of $\epsilon$, then $n$ large
in terms of $\delta$, and finally $s_0$ large in terms of
$n,d,\delta$. The union bound over all nets and all lists (10)
has failure probability at most $\delta$. Indeed the logarithm
of the net size is then at most $\delta^2 v_0/32$, and the
logarithm of (10) grows only as $O_{n,d,\delta}(\ln(s+1))$
while $v_0\ge s+1$.

The maximum of $F_{u,v}$ over the resulting finite collection
is bounded by $\sqrt2$. It is Lipschitz in the supremum norm
of $Z$ with constant at most $2^{11}$, by (12) and
$|z^{2^j}-z'^{2^j}|\le2^j|z-z'|$ for unit complex numbers.
Its second moment therefore transfers to the actual average
over $a$ by (6), since $v_0$ is bounded independently of $X$.
That moment is at most $2J_*+O(\delta)+o(1)$. Equations
(11) and (12) now bound the left side of (9) by
$J_*+O(\delta)+o(1)$, a contradiction for sufficiently small
$\delta$. This proves (1).
