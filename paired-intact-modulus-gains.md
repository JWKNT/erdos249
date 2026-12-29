# A common weight for both differences of moduli

Keep the original odd pairing, both reference subtractions,
every row and frequency one. Average in rows and starts
**before** taking absolute values. With one bounded weight
the modulus of each actual average falls below that of its
own true omission by at least $.53$ times the corresponding
discrepancy, up to the scan boundary. In particular, even a
constant rotation chosen independently at each reference
cannot recover this loss in projection onto the respective
omission direction.

The discrepancy could still vanish. This does not settle
irrationality.

## 1. Statement and a three-start inequality

Use [Charge §1](paired-intact-charge.md#1-statement) with
its strict legal trials, uniform rows, taper, discrepancy
$H_i$ and boundary term $\mathcal B$. Write
$$
 a_i(t)=\mathbb E_r e(A_i(t,r)),\qquad
 u_i(t)=\mathbb E_r e(U_i(t,r)),\qquad C_i(t)=\Re a_i(t).
$$
Thus the true omission includes the reference omission.
Use the bar for the tapered average as in Charge and
a star for complex conjugation. Write $p=\rho=.83498887\ldots$.

**Theorem.** At all sufficiently large scales with the
fixed taper constant sufficiently large, there exists
$1\le\omega\le K$ for an absolute $K$, determined by
$C_0,C_1$ and the taper, such that
$$
  \boxed{\left|[u_i]_\omega\right|-\left|[a_i]_\omega\right|
      \ge .53\,\bar H_i-O(\mathcal B)\quad (i=0,1).}           \tag{1}
$$
The central plateau permits dropping the boundary term
at unbounded scales simultaneously for all trials.

For a complex unit $z$ and $x=\Re z$ we have
$$
   |8z+9z^2+z^4|/18\le(2+x)/3 .                              \tag{2}
$$
The squared right side minus the squared left side is
$16(1-x)(x+1/2)^2/81$. The affine bound is exact at
$z=1$ and at both primitive cube roots.

With $(w_0,w_1,w_2)=(8,9,1)/18$ write
$LF(t)=\sum_{j=0}^2 w_j F(t+j)$ when these starts are present.
Uniformly at such starts
$$
        |La_i(t)|\le (2+C_i(t))/3+o(1),
      \qquad u_i(t)=p+o(1).                                  \tag{3}
$$
Indeed, the unit at the next start differs from the
square of the current unit by $o(1)$ in mean absolute
error over rows, by exact doubling for $Y_i$ and the
entering-slot estimate for $U_i$ in
[Adaptive §2](paired-intact-adaptive-weight.md).
Two steps also cost $o(1)$. Apply (2) before averaging
over the rows. The omission estimate is the uniform
complex mean used in Adaptive (8).

## 2. The unmodified taper near zero discrepancy

Write
$$
 m_i=|\bar u_i|-|\bar a_i|,\qquad
 d_i=m_i-\gamma\bar H_i,\qquad \gamma=.5301 .
$$
We first prove for absolute $C,c>0$, up to $O(\mathcal B)$,
$$
        d_0\ge-C\bar H_0,\qquad
        d_1\ge c\bar\ell-C\bar H_0,                           \tag{4}
$$
where $\ell(t)$ is the distance in turns from
$Z(t)=e(D_\infty(t)-D_\infty(t+h))$ to $1$.
The first bound is the chord inequality. For the second,
$e(Y_1)=Ze(Y_0)$ gives $H_1\le H_0+\ell$ and
$$
 \left|\bar a_1-\bar u_1\bar Z\right|
    \le 2\pi\bar H_0+
       \left|\overline{(u_1-\bar u_1)(Z-1)}\right|
    \le 2\pi\bar H_0+o(1)\bar\ell .
$$
Since $Z(t+1)=Z(t)^2$, (2) gives
$$
  1-|\bar Z|\ge (1-\Re\bar Z)/3-o(1)\bar\ell-O(\mathcal B)
       \ge 1.13\bar\ell-o(1)\bar\ell-O(\mathcal B).
$$
For the first inequality replace $\bar Z$ by the mean
of $LZ$ in the interior, translating $Z-1$ to pay only
$O(\bar\ell/(Nh))$ plus the two end strips. For the second
use [Weighted §3](paired-intact-weighted.md) as in
Adaptive (9). Now $1.13p>\gamma$ proves (4). No absolute
$o(1)$ term is needed in (4).

## 3. A second bound for the unmodified taper

For sufficiently small fixed $\eta>0$ and $\mathcal B<\eta$,
put $x=\bar C_i$ and
$$
 P_i=.00005+\min\left\{1/3,\ (1.4775-x)/5.13,\
                         .04126+(1-x)/3.39\right\}.
$$
We claim
$$
   \bar H_i\le P_i,\qquad m_i\ge1.34 P_i-.15 .                \tag{5}
$$
As in [Two Stars §1](paired-intact-two-stars.md), it
suffices to prove both with strict slack in all limits
with the scale and taper constant tending to infinity
and $\mathcal B\to0$. Keep the notation for the limits.
The limiting joint law of $Y_i,U_i$ is doubling invariant
with omission law $p\delta_0+(1-p)\,du$. In particular
$\bar H_i\le1/3$ by $2\|y\|+\|2y\|\le1$.
Two Stars (1) gives $5.13\bar H_i\le p-x+.6425$.
The triangle inequality gives one more bound
$$
 \bar H_i\le(1-p)/4+\mathbb E\|A_i\|
            \le .04126+(1-x)/3.39
$$
by the invariant form of the doubling estimate in §2.
Together these prove the first claim.

Here is a bound on $|\bar a_i|$ which applies to either
reference separately. Use the two random block laws of
Two Stars §1 and the notation $x_1,y_1$ for the two
off-atom moduli called $x,y$ in
[Ellipse §1](paired-intact-ellipse.md). For $q=1-p$,
$$
   |\bar a_i|\le
      \mathbb E[(p+q x_1)(p+q y'_1)]
       \le p^2+pq\sqrt{2(1.019)/1.37}+q^2/2 <.88 .            \tag{6}
$$
Indeed, after the two conditional draws the unit of the
turn $A_i$ factors into the conjugate complete unit at the
source and the actual unit at the target. The two blocks
have the same law. Ellipse (1) gives
$\mathbb E(x_1+y_1)^2\le 2(1.019)/1.37$ and Bessel gives
$x_1^2+y_1^2\le1$, bounding $2\mathbb E x_1 y'_1$ by one.

Also apply the variance and slope inequalities of
[Crossed Modulus §§1–2](paired-intact-crossed-modulus.md)
to this invariant actual unit. The following bounds give
$|\bar a_i|+1.34P_i<.98485$.

| Range of $x$ | Upper bound on $|\bar a_i|$ | Upper bound on $P_i-.00005$ |
|---|---|---|
| $[-1,-.2325]$ | $1/\sqrt{3-2x}$ | $1/3$ |
| $[-.2325,.54]$ | $1/\sqrt{3-2x}$ | $(1.4775-x)/5.13$ |
| $[.54,.7]$ | $1/\sqrt{3-2x}$ | $.04126+(1-x)/3.39$ |
| $[.7,.875]$ | $\sqrt{x^2+.731^2(1-x)^2}$ | $.04126+(1-x)/3.39$ |
| $[.875,1]$ | $.88$ | $.04126+(1-x)/3.39$ |

Each resulting sum is convex, so it suffices to substitute
the endpoints. Since $|\bar u_i|=p$ in the limit, this
proves (5).

## 4. Simultaneous choice using only the cosines

When $\mathcal B\ge\eta$, weight one works with an enlarged
boundary constant. Otherwise use the mixture convention
$F_{(\theta)}=\theta F_0+(1-\theta)F_1$ of Charge. Take
$$
 E_\theta=\{t\in I:t+2\in I,\ p-C_{(\theta)}(t)>.6262\},
 \qquad q_\theta=\overline{\mathbf1_{E_\theta}} .
$$
By [Two Edges §3](paired-intact-two-edges.md), Charge (2)
holds with these events and division at $s=.6$, where
$s=\max(\theta,1-\theta)$. Excluding one additional end
point costs $O(\mathcal B)$. Write $q_c,q_d$ for the
minima of $q_\theta$ in $s\le.6,s\ge.6$ respectively,
and $Q$ for the mass at equal weights and threshold $.6255$
on the full scan, as in Charge §6. Then
$Q\ll\bar H_0+\bar\ell\ll Q+\mathcal B$ by that section.

It follows that for fixed $b>0$ small and $C$ sufficiently
large the following measured numbers satisfy
$D_i\le d_i+O(\mathcal B)$.
$$
 \begin{aligned}
  D_0&=\max\{-Cq_d,-Cq_c-.1bQ,(1.34-\gamma)P_0-.15\},\\
  D_1&=\max\{-Cq_d,-Cq_c+bQ,(1.34-\gamma)P_1-.15\}.
 \end{aligned}
$$
Indeed the first entries follow from (4) and the estimate
$\bar H_0\ll q_d+\mathcal B$. For the second entries,
(4) first gives $d_1\ge c'Q-C'\bar H_0-O(\mathcal B)$.
Then use $\bar H_0\le C_\epsilon(q_c+\mathcal B)+
\epsilon\bar\ell$ with $\epsilon$ sufficiently small after
choosing $b<c'/2$. The third entries follow from (5).
In particular $D_{(\theta)}\ge-Cq_\theta$ for every mixture.

For each event form the vector
$$
 R_{i,\theta}=\overline{\mathbf1_{E_\theta}
            (p-(2+C_i)/3-\gamma P_i-.00005)} .
$$
For a given mixture, if $P_{(\theta)}\ge.1856$, then
$D_{(\theta)}\ge0$ since $(1.34-\gamma).1856>.15$.
Otherwise
$$
 R_{(\theta),\theta}\ge
    \left(\frac{.6262-2(1-p)}3-\gamma\cdot.1856-.00005\right)
         q_\theta>.0002 q_\theta
$$
when $q_\theta>0$, with nonnegativity also for zero mass.
Thus every mixture is nonnegative on at least one of
$D,D+10^4 C R_{\cdot,\theta}$. There are only finitely
many distinct vectors. Separation shows that a convex
combination is coordinatewise nonnegative. Choose such
a combination by maximizing the smaller coordinate.

Write $b_\theta$ for its masses on the augmented vectors
and let $B_t=10^4 C\sum b_\theta\mathbf1_{E_\theta}(t)$.
Use the weight
$$
    \omega(t)=1+\sum_{j=0}^2 w_j
                     \frac{\lambda(t-j)}{\lambda(t)} B_{t-j}
$$
with absent terms zero and the taper $\lambda$ of Charge.
This is bounded as claimed. Reindexing shows
$\overline{\omega F}=\bar F+\overline{B\,LF}$.
Set $\zeta_i=(\bar u_i)^*/|\bar u_i|$. By (3),
$\Re(\zeta_i Lu_i)\ge p-.00005$ eventually. Therefore
$$
 \begin{aligned}
 &|\overline{\omega u_i}|-|\overline{\omega a_i}|
                 -\gamma\bar\omega\,\bar H_i\\
 &\quad\ge d_i+
      \overline{B\big(\Re(\zeta_i Lu_i)-|La_i|-\gamma\bar H_i\big)}\\
 &\quad\ge D_i+10^4 C\sum_\theta b_\theta R_{i,\theta}
                          -O(\mathcal B)\ge-O(\mathcal B).
 \end{aligned}
$$
Here the $.00005$ allowance covers both errors in (3)
together by taking the scale sufficiently large.
Divide by $\bar\omega\ge1$. The fixed slack in $\gamma$
permits the endpoint argument of Charge §7 on the
central plateau, proving (1) in both forms.

The same weight retains $[g_i]_\omega\ge.53\bar H_i-
O(\mathcal B)$. In fact put $u=[u_i]_\omega$, $a=[a_i]_\omega$.
The signed gain is
$$
      \Re(u-a)\ge |u|-|a|-\left|1-\frac{u^*}{|u|}\right|\,|u-a|.
$$
By (3) the direction error is $o(1)$, and
$|u-a|\le 2\pi K\bar H_i$ by the chord bound.
The same strict slack therefore suffices.
