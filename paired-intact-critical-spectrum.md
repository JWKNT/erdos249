# Row Fourier energy at the intact cutoff

There is one transition near each $m^{2n}$ for fixed $n\ge1$
in the spectrum of the true omission at $L$. The limits give
an **unweighted product bound** for each of the two intact
cosines using the actual energies on predetermined frequency
sets. We also give a weighted bound detecting deviations of
either sign. These estimates leave open whether the actual
energies depart from the omission law at unbounded scales.

Use [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs)
at any legal gap, step and start. Retain all rows,
the odd pairing and the two references. Write $b=\ln 2$,
$e(x)=\exp(2\pi\mathrm i x)$ and
$$
 \begin{aligned}
  a(r)&=e(D_L(t+2rh)),\qquad z(r)=e(D_\infty(t+2rh)),\\
  w(r)&=a(r)\overline{z(r)},\\
  A_i&=D_L(t+2rh)-D_m(t+ih),\\
  Y_i&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
  g_i&=\Re\mathbb E_r(e(U_i)-e(A_i)).
 \end{aligned}
$$
Thus $e(U_i)$ differs from $w$ by a constant unit.
Use normalized row norms and
$\widehat f(s)=\mathbb E_r f(r)e(-sr/N)$, $0\le s<N$.

## 1. The law and the comparisons

For $u>0$ fixed put
$$
  j(u)=\left\lfloor\log_2(X/(m\exp(u\sqrt B)))\right\rfloor,\qquad
  w_u=e(D_{j(u)}(t+2rh)-D_\infty(t+2rh)).
$$
In particular $w_{1/4}=w$.
Define a random integer $K$ and marks $Y_1',Y_2',\ldots$ all
independent with laws
$$
 K\sim {\rm Poisson}(\lambda_u),\qquad
 \lambda_u=4u^2/b,\qquad
 \Pr(Y_1'\in dy)=\frac{2}{u^2}(u-y)\mathbf1_{0<y<u}\,dy .
$$
Order the pairs $(K,\sum_{j=1}^K Y_j')$ lexicographically.
Write $F_u(n,v)$ for their probability of lying at or
below $(n,v)$, with $n\ge1$, $v\in\mathbb R$.
Put $F_u(0,0)=e^{-\lambda_u}$.

Take $W=\lceil\exp(B^{1/3})\rceil$. For $Q\ge1$ let $P_Q$
be the orthogonal projection onto the row Fourier coordinates
$s$ with
$$
     \|s/N-c/D\|\le W/N\quad\text{for some }1\le D\le Q,\quad
               0\le c<D,\quad(c,D)=1 .
$$
Here $\|\cdot\|$ is circular distance. Put
$\mathcal L_S(f)^2=\max_{|E|\le S}\sum_{s\in E}|\widehat f(s)|^2$.

**Thresholds.** For each fixed $n\ge1$, $v\in\mathbb R$ take
$Q=m^n\exp(v\sqrt B)$, $S=\lfloor Q^2\rfloor$. Then
$$
 \boxed{\displaystyle
       \|P_Q w_u\|_2^2=F_u(n,v)+o(1),\qquad
       \mathcal L_S(w_u)^2=F_u(n,v)+o(1).}                   \tag{1}
$$
Both assertions hold also for $Q=S=1$ with $(0,0)$.
In particular the initial mass for $w$ is
$\rho^2=\exp(-1/(4b))$. The errors are uniform in the
trial and start.
The same limits hold on any consecutive subinterval
of at least a fixed positive fraction of the rows,
using its length in place of $N$ for the Fourier grid.

**Actual lists.** Fix a finite increasing list of the cuts
$(0,0),(n_1,v_1),\ldots,(n_d,v_d)$ above. Use orthogonal
projections $P^{(j)}$ onto the successive differences of the
nested sets, starting with $P^{(0)}=P_1$ and ending with the
remaining coordinates $P^{(d+1)}$. Use $q_j\ge0$ for the
square roots of the corresponding increments of $F_{1/4}$,
including the initial mass and the final remainder to one.
Set
$$
    p_j(t)=\|P^{(j)}a\|_2,\qquad
    \Delta(t)=1-\sum_j p_j(t)q_j
              =\frac12\sum_j(p_j(t)-q_j)^2 .
$$
All these tests of $a$ use the **intact finite phase** at
frequency one. Write $[f]$ for the uniform average over the
scan $I$, and $x_j=[p_j^2]^{1/2}$. At each reference separately,
$$
 \boxed{\displaystyle
    [\Re\mathbb E_r e(A_i)]\le x_0\sum_j x_jq_j+o(1),\qquad
    [g_i]\ge\rho-x_0\sum_j x_jq_j-o(1).}                    \tag{2}
$$
In particular if $x_0\le\rho+o(1)$, any fixed separation
between the vectors $x$ and $q$ gives a fixed positive gain
at both references in ordinary scan average.

Use $\langle\cdot\rangle$ for normalized central tapered
average and $\langle\cdot\rangle_\omega$ for that average
with the common finite weight of
[Cosine Loss](paired-intact-cosine-loss.md). Then
$$
 \boxed{\displaystyle
   \left\langle\frac{g_0+g_1}2\right\rangle_\omega\ge
                .48455\langle 2\Delta-\Delta^2\rangle-o(1).}           \tag{3}
$$
One may take the maximum of $\Delta(t)$ over the following
tests separately at every start. For any fixed finite list
of $u>0$ use $e(D_{j(u)}(t+2rh))$ in place of $a$ and $F_u$
in place of $F_{1/4}$ when forming $\Delta$. The gains
themselves still use $L$. Under exact agreement all these
$\Delta$ must be $o(1)$ uniformly, and (1) holds for every
corresponding finite prefix as well.

## 2. The prime factors of the Fourier denominators

Approximate $w_u$ as in [Poisson §§2–3](paired-poisson.md).
For clarity put
$$
 Z=X2^{-j(u)},\quad Z_l=Z2^{-l},\quad
 U=m\exp((u+2)\sqrt B),\quad
 H=\lceil(u+2)\sqrt B/b\rceil .
$$
A label $\alpha=(d,e',l)$ with $d,e'\in\{0,1\}$ and
$1\le l\le H$ has physical input
$n_\alpha=t+2rh+dh+e'G+j(u)+l$.
For each prime $P<p\le U$ write $c_{\alpha,p}$ for the
row class where it divides $n_\alpha$. Discard primes
through $mB^2$ and primes dividing any nonzero difference
of the labels' inputs. The inputs are distinct and $p_*$
exceeds $U$. Each surviving prime has disjoint hit classes.
There are real numbers $v_\alpha$ independent of the row,
$Z_l/B\ll |v_\alpha|\ll Z_l$, such that
$$
 \left\|w_u-\prod_p f_p(r)\right\|_2=o(1),\qquad
 f_p(r)=1+\sum_\alpha(e(v_\alpha/p)-1)
                          \mathbf1_{r=c_{\alpha,p}\bmod p},       \tag{4}
$$
with the product over surviving primes. Indeed in Poisson
(5) start the tail at $j(u)$ and use the negative sign.
Take $v_\alpha=-(-1)^{d+e'}Z_l(t+e'G)F_P(n_\alpha)/X$,
with the small prime factor $F_P$ fixed along the progression.
The same estimates apply since $Z=m\exp(u\sqrt B+O(1))$.
Specifically the tails and freezing cost
$$
 O\big(Z(2^{-H}/P+1/U+B/N+1/p_*+BNh/X)\big)
$$
in mean absolute value, and linearization costs
$O(Z(P^{-2}+B^2/N))$. Discarded primes through $mB^2$
give any hit with probability $O(H\ln B/B)+o(1)$.
There are $O(H)$ distinct differences and each has
$O(m/B)$ prime divisors above $mB^2$, so the larger
discarded primes cost $O(H^2/B^3)+o(1)$. Passing to
bounded units gives (4).

Use independent uniform residues at these primes. Define
$$
     a_p=\mathbb E f_p=1+\sum_\alpha(e(v_\alpha/p)-1)/p,
   \qquad \theta_p=1-|a_p|^2,\qquad y_p=\ln(p/m)/\sqrt B .
$$
On the product space take the Fourier expansion of
$\prod f_p$. When choosing a character with probability
given by its squared coefficient, its reduced denominator
$D$ is exactly the product of independent prime selections
with probabilities $\theta_p$, by Parseval and CRT.

The measures $\sum_p\theta_p\delta_{y_p}$ converge weakly
to
$$
                    \frac8b (u-y)_+\,dy\qquad(y\ge0).           \tag{5}
$$
Indeed on any fixed interval $J\subset[0,u+2]$ the mass is
$$
 2\sum_\alpha\sum_{\substack{m<p\le Z_l\\ y_p\in J}}\frac1p+o(1).
$$
Expand $1-|a_p|^2$. Quadratic errors sum to $O(H^2/m)$,
and discarded primes can be restored by the bounds following
(4). The terms above $Z_l$ cost $O(H/B)$ in total by
partial summation. The cosine terms through $Z_l$ cost
$O(H\ln B/B)$ by [Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation).
That proof applies to every subinterval, since its
prime number theorem error is uniform at both endpoints
and the integral on $|v_\alpha|/p\ge1$ uses a decreasing
weight. Mertens gives the inner prime sum as
$$
 \frac1{\sqrt B}
      |J\cap [0,(u-bl/\sqrt B)_+]|+O(1/B).
$$
Sum over four columns and use a Riemann sum to obtain (5).

As $\max\theta_p=o(1)$, the number of selected primes
and sum of their marks converge jointly in distribution
to $(K,\sum_{j=1}^K Y_j')$. Indeed their joint characteristic
function is the product of
$1+\theta_p(\exp(\mathrm i(s+t'y_p))-1)$, with the sum of
quadratic log errors $o(1)$, giving the stated law by (5).
Each selected prime contributes $B+y_p\sqrt B$ to $\ln D$.
Thus $\Pr(D\le Q)=F_u(n,v)+o(1)$ in (1), by continuity
of the conditional sum law for $K=n\ge1$. At $Q=1$ use
the no-selection probability directly.

## 3. Recovering the energy on the row grid

Fix a large integer $R>n$. We can truncate the product-space
Fourier expansion to fractions whose denominators use at most
$R$ primes with row $L^2$ error tending to zero as $X\to\infty$
and then $R\to\infty$. Here are details to justify passing
between the two measures.

First expand $\prod_p(1+(f_p-1))$ through degree $R$ in the
choices $f_p-1$, which need not have mean zero.
The pointwise error is at most $2^{R+1}\binom D{R+1}$,
where in this paragraph $D$ counts prime hits on the row.
Indeed stop at the $(R+1)$st choice and leave later factors
intact. For fixed $k$ the mean of $\binom Dk$ under either
measure is at most $C_u^k/k!+o(1)$ since $\sum_p4H/p=O_u(1)$
over surviving primes, and each prescription at distinct
primes costs at most $1/N$ in CRT rounding with $m^{O_k(1)}$
prescriptions.
Counting two $k$-subsets by their union gives
$\binom Dk^2\le 16^k\sum_{j=k}^{2k}\binom Dj$.
Consequently the error tends to zero in both $L^2$ norms
in the stated order of limits.

The orthogonal truncation has at most this error in the
product space. Both polynomials use at most $m^{O_R(1)}$
frequencies, with denominators at most $U^R$, and
coefficients $m^{O_R(1)}$ by expansion. Their difference
has squared norms agreeing to $o(1)$, by separation
$U^{-2R}$ and the geometric sum bound. This proves the
row assertion by the triangle inequality.

In the orthogonal truncation denote the coefficients by
$b_{c,D}$ for reduced $c/D$. We have
$$
 \sum_{c,D}|b_{c,D}|^2\le1,\qquad
       |b_{c,D}|\le(8H)^R/D ,
$$
since every nonzero local frequency costs at most $8H/p$.
On the row grid each term $e(cr/D)$ has squared Fourier
mass $1-O(1/W)$ within $W/N$ of its frequency, by the
geometric bound. This conclusion holds with absolute
error $o(1)$ for weighted sums of the masses, uniformly
over any grid subset. Indeed for any two distinct terms
the sum of absolute products of their grid coefficients
is $O(U^{2R}\ln(2N)/N)$, as at each point one is bounded
by $O(U^{2R}/N)$ and each has $\ell^1$ norm $O(\ln(2N))$.
The polynomial number in $m$ of such cross terms is harmless.

The frequency neighborhoods are disjoint, including those
for all $D\le Q$. Thus the squared norm after applying
$P_Q$ equals the mass from $D\le Q$ up to vanishing error.
Every product denominator up to $Q$ is within the
truncation. This proves the first part of (1) after
removing the truncation.

For $n\ge1$ fix $\epsilon>0$. The neighborhoods for
$D\le Qe^{-\epsilon\sqrt B}$ use
$O(WQ^2e^{-2\epsilon\sqrt B})=o(S)$ coordinates, giving
the lower bound $F_u(n,v-\epsilon)-o(1)$ for $\mathcal L_S^2$.
For the upper bound allow all mass from
$D\le Qe^{\epsilon\sqrt B}$. In the truncation each grid
coordinate receives at most $(8H)^{2R}Q^{-2}e^{-2\epsilon\sqrt B}$
squared mass from a larger denominator in its own neighborhood,
apart from total tails and cross terms of $o(1)$.
Summing this cost over $S$ coordinates gives $o(1)$.
Remove the truncation and let $\epsilon$ tend to zero
to prove the second assertion. For $S=1$ the constant
frequency carries the no-selection mass and all other
coefficients are $o(1)$ by the same proof, since every
nontrivial denominator is above $m$. A fixed fractional
row interval changes the rounding and geometric estimates
by bounded factors only.

## 4. The unweighted comparison

In the row norm, let $V$ be the space of functions constant
on each of $J$ consecutive intervals $E$ of equal length
$R_0=\lfloor N/J\rfloor$ partitioning the rows up to fewer
than $J$ unused rows, and zero on the unused rows. Take
$J$ fixed. For every unit vector $v\in V$,
$$
                      \|P^{(j)}(vw)\|_2=q_j+o(1) .              \tag{6}
$$
To verify this, use the truncation of §3 multiplied by $v$.
It still has arbitrarily small row error since $\|v\|_\infty$
is bounded for fixed $J$. Each $v(r)e(cr/D)$ has row norm
one and grid coefficients bounded by
$O_J(\min(1,1/(N\|s/N-c/D\|)))$, by summing on the intervals.
The same tails and cross-term estimates therefore prove (6)
on the full grid, uniformly over the unit sphere in $V$.

Let $\mathrm{pr}_V$ denote orthogonal projection in row space.
Testing $z=a\bar w$ against these $v$ gives
$$
 \|\mathrm{pr}_V z\|_2\le\sum_j p_j(t)q_j+o(1).
$$
Put
$$
  M(t)=\mathbb E_r a(r),\qquad
  Z(t)=\frac1{R_0}\sum_{s=0}^{R_0-1} e(D_\infty(t+2sh)).
$$
Since $Nh=o(X)$, translating any bounded average on
$I$ by $O(Nh)$ costs $o(1)$. Thus
$$
 [|Z|^2]=[\|\mathrm{pr}_V z\|_2^2]+o(1)
           \le \left(\sum_j x_j q_j\right)^2+o(1)
$$
by the triangle inequality in the scan norm. Indeed the
projection energy is $R_0/N$ times the sum over $E$ of
$|Z(t+2h\min E)|^2$. Also $|M(t)|\le p_0(t)$ since
the zero frequency lies in the first set.

By [Disjoint (5)](paired-disjoint.md), the reference
unit is within $o(1)$ of $e(D_\infty(t+ih))$.
Average the scan over translations by $2sh$ for
$0\le s<R_0$. Since $|M(t+2sh)-M(t)|\le 2s/N$, this gives
$$
 \left|[\mathbb E_r e(A_i)]\right|
    \le |[M(t)\overline{Z(t+ih)}]|+O(1/J)+o(1)
    \le x_0\sum_j x_jq_j+O(1/J)+o(1).
$$
Let $J$ tend to infinity and use the uniform true omission
mean from Poisson to get (2).

## 5. The weighted comparison

For each fixed $u$ the finite unit $a_u=e(D_{j(u)}(t+2rh))$
satisfies $a_u\overline{w_u}=z$ identically. Hence
$$
  \|\mathrm{pr}_V z\|_2\le\sum_j\|P^{(j)}a_u\|_2 q_{u,j}
           +o(1)=1-\Delta_u(t)+o(1),
$$
where $q_{u,j}$ uses the corresponding increments of $F_u$.
Indeed (6) applies with $w_u$ at this $u$. This is simultaneous
on any fixed finite list, so use $\Delta_*=\max_u\Delta_u$.

Repeat §4 with $M(t)=\mathbb E_r z(r)$ formed from the
complete remote unit. All translation errors are still $o(1)$
with the central taper by bounded variation and mass $\gg X$.
Now $|M(t)|\le\|\mathrm{pr}_V z\|_2+o(1)$ by the negligible
number of unused rows. Thus
$$
 \left|\left\langle\mathbb E_r e(Y_i)\right\rangle\right|
   \le\langle(1-\Delta_*)^2\rangle+O(1/J)+o(1).
$$
Let $J$ tend to infinity and apply Cosine Loss (1) to get
(3). Under exact
agreement $z$ is constant in the rows, so every $a_u$
is simply a rotation of $w_u$. The predicted energies
are then compulsory, with no contradiction proved here.
