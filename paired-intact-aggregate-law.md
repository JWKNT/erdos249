# A local law for one aggregate congruence

Fix **one** original row, step, gap and reference. Use independent
fair bits as coefficients on consecutive starts. The underlying
comparison keeps frequency one, the two positions and every
shift of the odd pairing.

Split the complete discrepancy by Möbius inversion. Retain the
first $K=5m$ digits of the large-divisor contribution as **one**
modular sum. Even given any value of this sum, the corresponding
small-divisor contribution obeys a local probability bound down
to the standard deviation of the remaining tail and beyond.
We identify the profile as the convolution of a normal law with
the actual unconditioned discrepancies. The result allows exact
equality of the original actual and omitted units.

## 1. Statement

Use [Disjoint §§1–2](paired-disjoint.md) at any legal trial,
fix $N\le r<2N$ and $i\in\{0,1\}$, and put
$$
 \begin{gathered}
    m=1+\lfloor\log_2 X\rfloor,\qquad K=5m,\qquad Q=2^K,\qquad
    I=[2.56X,2.60X]\cap\mathbb Z,\\
    \mathcal B(T)=(T^h-1)(T^G-1)(T^{2rh}-T^{ih}),\qquad
    (Tf)(n)=f(n+1),\qquad e(y)=\exp(2\pi\mathrm i y).
 \end{gathered}
$$
Here $h=2p_*\Pi$ is three times the stride $H$ of Disjoint.
In physical coordinates write
$D_\infty(t)=\Delta_h\Delta_G\sum_{j\ge1}2^{-j}V(t+j)$
with the proper-divisor sum $V$ there.
The actual reading $A_i$ minus its true omitted reading $U_i$
is denoted by $Y_t$. Thus
$$
  Y_t=D_\infty(t+2rh)-D_\infty(t+ih)
        \equiv -2^t\mathcal B(2)S\pmod1,\qquad
  S=\sum_{n\ge1}\varphi(n)2^{-n}.
$$

For squarefree $D$ in the band $.01\sqrt X\le D\le.011\sqrt X$
write
$$
 \begin{aligned}
    C_D&=\sum_{d\le D}\frac{\mu(d)2^d}{(2^d-1)^2},&
    \theta_t&=-2^t\mathcal B(2) C_D,\\
    R(n)&=\mathcal B(T)\left(\varphi(n)-
                \sum_{d\mid n,\ d\le D}\mu(d)n/d\right),&
    Z(t)&=\sum_{j\ge1}2^{-j}R(t+j),\\
    c_t&=\sum_{j=1}^K2^{K-j}R(t+j)\pmod Q,&
    z_t&=Z(t+K)/Q .
 \end{aligned}
$$
In particular
$$
       \theta_t-c_t/Q\equiv Y_t+z_t\pmod1.                  \tag{1}
$$
Indeed $\sum_{u\ge1}u2^{-du}=2^d/(2^d-1)^2$, and the
terms preceding any shift give integers in the shifted series.
So $Y_t\equiv\theta_t-Z(t)$, and (1) follows by splitting at $K$.

For independent fair bits $\xi_t$ put
$$
  T_*=\sum_{t\in I}\xi_t\theta_t,\qquad
  C_*=\sum_{t\in I}\xi_t c_t\bmod Q,\qquad
  W=\sum_{t\in I}\xi_tY_t,\qquad
  \mu_*=\tfrac12\sum_{t\in I}z_t,\qquad
  s^2=\tfrac14\sum_{t\in I}z_t^2 .
$$
Thus $\mu_*,s$ are the actual mean and standard deviation
of the real tail sum before conditioning.

**Theorem.** Fix any $A>0$. Apart from $o(\sqrt X)$ cutoffs
in the indicated band, uniformly in $b\bmod Q$ and all
circle arcs $J$ of length $|J|\ge X^{-A}$, one has
$$
 \begin{aligned}
  \Pr(C_*=b)&=(1+O(e^{-m^2})) /Q,\\
  \Pr(T_*-b/Q\in J\mid C_*=b)
    &=\Pr(W+\mu_*+s\mathcal N\in J)
                  +o\big(\min(1,|J|/s)\big).                   \tag{2}
 \end{aligned}
$$
All arc tests are modulo one. On the right take a standard
normal $\mathcal N$ independent of the **unconditional** $W$.
The exceptions may depend on the trial. The estimates are
uniform in that choice.

In particular
$$
  \sup_{|J|=u}\Pr(T_*\in J\mid C_*=b)
    \le \int_{-u/(2s)}^{u/(2s)}
              e^{-v^2/2}\frac{dv}{\sqrt{2\pi}}
                +o(\min(1,u/s)).                                \tag{3}
$$
For $u\le1/2$ translate the interval to maximize the unwrapped
normal mass and bound the other translates by Gaussian decay,
using $s=o(1)$ below. For $u>1/2$ use one. Under rationality,
$Y_t\equiv0$ on all these starts at large scales, so (3)
is an equality up to the stated error, by centering at
$b/Q+\mu_*$. Whether this happens is open.

## 2. Inverse input

We use the following bounds, with norms of vectors over $I$
and $\|x\|$ denoting distance to the nearest integer for a scalar.
Write $R_t^+=R(t+K+1)$ for $t,t+1\in I$. For all but $o(\sqrt X)$
of the cutoffs we need
$$
 \begin{gathered}
    \|R^+\|_2= X^{1+o(1)},\qquad
    \sum_{t,t+1\in I}\|\beta R_t^+\|^2\le 16m^2
             \quad\Longrightarrow\quad
                     \|\beta\|\le X^{-1+o(1)}.                      \tag{4}
 \end{gathered}
$$
These follow from the [single-row inverse estimate](paired-intact-aggregate-inverse.md)
with threshold $m^4$ on the sum of squares. By
$R_t^+=Q(2z_t-z_{t+1})$ and the divisor bound in that
estimate, we have
$$
      s=X^{1+o(1)}/Q,\qquad
      \max_t |z_t|\le X^{.5+o(1)}/Q .                            \tag{5}
$$
Indeed $6Qs\ge\|R^+\|_2$. For the upper estimates apply
the pointwise bound $X^{.5+o(1)}$ in $Z(t+K)$ out through
$10m$ places, using $O(n\ln n)$ for $R(n)$ beyond those
places since $\sum_{d\mid n}n/d\le n(1+\ln n)$.

## 3. Eliminating all off-diagonal frequencies

Write $H=X^{2A+20}$. We claim that, discarding another
$o(\sqrt X)$ cutoffs, for **all** integers $|\ell|\le H$
and $-Q/2<k\le Q/2$ with $k\ne\ell$,
$$
  \sum_{t\in I}\|\ell\theta_t-kc_t/Q\|^2>m^2.                    \tag{6}
$$
Here the exclusion refers to ordinary integer equality.

If (6) fails, use $c_{t+1}-2c_t\equiv R_t^+\pmod Q$
and $\theta_{t+1}=2\theta_t$ to get
$\sum_t\|(k/Q)R_t^+\|^2\le 9m^2$ by the triangle
inequality in Euclidean norm. Hence $|k|/Q\le X^{-1+o(1)}$
by (4), giving $\max_t |kz_t|\le X^{-.5+o(1)}$. By (1),
at all but $O(m^2)$ starts we have
$$
 \|(\ell-k)\theta_t+k Y_t\|\le1/8.                              \tag{7}
$$
The phase on the left doubles modulo one. Thus on a run of
$n$ such starts the initial distance is at most $2^{-n}$.

Discard the $X^{o(1)}$ indices dividing $Gh(2r-i)$. Partition
the cutoff band into blocks of $\lfloor X^{.1}\rfloor$
consecutive integers, allowing a short last block. Suppose three
retained cutoffs in one block fail (6), with respective witnesses
$(\ell_j,k_j)$, $1\le j\le3$. After deleting the exceptions in
(7) for all three, we obtain a common run beginning at $t_*$
of length $n\gg X/m^2$. There exist integers $b_j$, not all
zero, of size $O((H+Q)^2)$ satisfying
$$
    \sum_j b_j k_j=\sum_j b_j(\ell_j-k_j)=0.
$$
Use the signed minors of order two or a two-coordinate
relation when the rank is one.

Set $a_j=b_j(\ell_j-k_j)$. These sum to zero and are not
all zero. Since $Y_t$ is independent of the cutoff,
$$
  \left\| 2^{t_*}\mathcal B(2)\sum_j a_j C_{D_j}\right\|
                         \ll (H+Q)^2 2^{-n}.                    \tag{8}
$$
All summands through $\min_j D_j$ cancel. The remaining
denominator divides the product of $(2^d-1)^2$ over this
block, at most $2^{O(X^{.6})}$. Thus (8) forces integrality.

This is impossible. Take the largest $D_j$ with $a_j\ne0$.
The product of the full prime powers in $2^{D_j}-1$ at primes
where two has order $D_j$ has binary logarithm
$\varphi(D_j)+O(\ln D_j)\ge X^{.49}$ by
[Aggregate Precision §3](paired-intact-aggregate-precision.md).
These primes cannot divide the factors at smaller indices or
$\mathcal B(2)$, by our exclusions. The coefficient of the
final term is $a_j\mu(D_j)$, nonzero and polynomially
bounded. Hence the term retains a denominator at those primes.
This proves (6), with at most two further exceptions per block.

## 4. The surviving frequencies

For a vector of turns $v=(v_t)$ write
$$
   P(v)=\mathbb E e\left(\sum_t\xi_t v_t\right)
       =\prod_t\frac{1+e(v_t)}2,\qquad
   |P(v)|\le\exp\left(-2\sum_t\|v_t\|^2\right)
$$
by the cosine bound. Fourier inversion gives
$$
   Q\,\mathbb E[\mathbf1_{C_*=b}\, e(\ell T_*)]
     =\sum_{-Q/2<k\le Q/2}e(kb/Q)\,
                             P(\ell\theta-kc/Q).
$$
At $\ell=0$, (6) proves the first assertion of (2). For
$|\ell|\le H$ we get
$$
 \mathbb E[e(\ell(T_*-b/Q))\mid C_*=b]
   =\mathbf1_{-Q/2<\ell\le Q/2}\,P(\ell Y+\ell z)
                                 +O(e^{-m^2}).                 \tag{9}
$$
In particular all dependence on the residue disappears in
this estimate.

First suppose $|\ell|\le m/s$, so the indicator is one and
$\max|\ell z_t|\le X^{-.5+o(1)}$. Then
$$
        P(\ell Y+\ell z)
         = P(\ell Y) e(\ell\mu_*)\exp(-2\pi^2\ell^2 s^2)
                    +O(X^{-.5+o(1)}).                          \tag{10}
$$
Indeed, if $\sum\|\ell Y_t\|^2>16m^2$ then both sides
before the error are exponentially small since
$\|\ell z\|_2\le2m$. Otherwise $\sum\|\ell Y_t\|=O(m^2)$.
To see this, remove the $O(m^2)$ positions with distance
above $1/8$, and sum geometrically on each remaining run,
where the centered representatives double exactly.
The difference between $P(\ell Y+\ell z)$ and
$P(\ell Y)P(\ell z)$ is therefore $O(m^2\max|\ell z_t|)$.
Indeed for each individual factor the difference is
$(1-e(\ell Y_t))(1-e(\ell z_t))/4$, and the factors all
have modulus at most one. Finally use
$\log\cos(\pi u)=-\pi^2u^2/2+O(u^4)$ for $|u|\le1/4$
in $P(\ell z)$. The total fourth-power error is
$O(m^2\max|\ell z_t|^2)$, proving (10).

Next let $m/s<|\ell|\le Q/2$. We claim
$\sum_t\|\ell Y_t+\ell z_t\|^2>m^2$. Otherwise (4) as
in §3 gives $|\ell|/Q\le X^{-1+o(1)}$. In particular
$\max|\ell z_t|\le X^{-.5+o(1)}$. Thus at all but
$O(m^2)$ positions we have $\|\ell Y_t\|\le1/8$.
Remove the exceptions and the last $10m$ positions of
each remaining run. At the surviving positions,
$\|\ell Y_t\|\le 2^{-10m}$ by doubling. Also the squared
norm of $\ell z$ removed is $O(m^3 X^{-1+o(1)})=o(1)$.
As its initial norm was $2|\ell|s>2m$, the triangle
inequality now contradicts the assumed bound.
This shows that both (9) and the comparison characteristic
function in (10) are $O(e^{-m^2})$ for $m/s<|\ell|\le H$.

## 5. Arc comparison

Set $u=|J|$ and $\delta=X^{-A-6}$. Enlarge and shrink
the arc by $\delta$ at each end, using the whole circle
if necessary for the enlargement. Convolve the two resulting
indicators with the law of a sum of two independent uniforms
on $[-\delta/2,\delta/2]$ to obtain upper and lower bounds.
Their Fourier coefficients at nonzero $\ell$ are
$$
  O\big(\min(u,1/|\ell|)
           \min(1,1/(\delta|\ell|)^2)\big).
$$
The absolute sum beyond $H$ is $O((\delta H)^{-2})$.
Through $m/s$, the sum of the bounds is
$O(\min(mu/s,\ln X))$ by (5). Therefore (9)–(10) compare
the two laws against either smoothed test with error
$o(\min(1,u/s))$. The wrapped normal has density $O(1/s)$,
so the cost on the right of (2) of replacing a smoothed test
by the original indicator is $O(\delta/s)$, also admissible.
This proves (2).

The term $P(\ell Y)$ in (10) involves the original intact
comparison. For $\ell=1$ its modulus is exactly
$\prod_{t\in I}|\cos(\pi Y_t)|$. The zero discrepancies
giving modulus one still satisfy every bound above.
