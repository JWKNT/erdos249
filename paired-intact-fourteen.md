# Fourteen fixed row functions at the original frequency

The signed gain on the **unchanged** lists bounds a least
squares error of the actual first harmonic. The fit needs
only fourteen functions per short interval of rows.
All are specified by the last $m-L$ slots in two columns
at each of four neighboring positions. In particular an
estimate for any one of the residuals below applies even
when the actual harmonic is supported in the sparse
frequency set of [Fourier Union](paired-intact-fourier-union.md).

We also obtain a factor $.82675$ on the total squared
projections of the measured harmonic in
[Möbius Projections (3)](paired-intact-mobius-projections.md).
This uses the same original gap, step, signed comparison,
all rows and both references. There is no positive lower
bound here for the measured energy itself.

## 1. The two fits

Use [Fourier Union §1](paired-intact-fourier-union.md)
and $p=\rho=\exp(-1/(8\ln2))$. At a fixed start $t$
let $s=t+2rh$, $N\le r<2N$, and use normalized row norm.
Write
$$
 \begin{aligned}
   f&=e(D_L(s)),& z&=e(D_\infty(s)),& W&=f\bar z,\\
   V_j&=e((Z_L-Z_m)(s+jh)),& W_*&=V_1\bar V_0 .
 \end{aligned}
$$
Here $D_k=\Delta_h Z_k$ and $Z_k$ is the difference
of proper-divisor sums across $G$. Thus
$W_*=e((D_L-D_m)(s))=W+o(1)$ uniformly.
For each $V_j$ let $X_j$ indicate the $\lfloor\sqrt p N\rfloor$
rows where $V_j$ is closest to one, breaking ties by row
index. Likewise let $Q$ indicate the $\lfloor p N\rfloor$
rows where $W_*$ is closest to one.

Split the rows into $K$ consecutive pieces of as equal
sizes as possible, $K\to\infty$ at any rate, $K\le N$.
On each piece fit $f$ separately by complex linear
combinations of
$$
 \begin{gathered}
   1,\quad W_*,\quad Q,\\
   W_*\Re V_j,\quad W_*X_j\qquad(-1\le j\le2),\\
   W_*\Re(V_{j+1}\overline{V_j})\qquad(-1\le j\le1).
 \end{gathered}                                                  \tag{1}
$$
Let $R_{14}(t)$ be the minimum squared error averaged
over all rows. Use $R_2(t)$ when fitting just $1,W_*$.
A start-dependent constant rotation of $f$ changes neither,
so we can fit either original $e(A_i)$ directly.

**Theorem.** At every legal gap and step one common bounded
weight determined by the two measured cosines and the
taper satisfies, for both original signed gains,
$$
 \boxed{\displaystyle
   \langle g_i\rangle_\omega\ge
   \max\{.82675\langle R_{14}\rangle,\,
                .81065\langle R_2\rangle\}-o(1).}                \tag{2}
$$
Here the means use the central taper as in Fourier Union,
or the uniform full scan. Uniformity in $K$ is at any
prescribed lower rate of growth.

The corresponding residuals for $e(U_i)$ are uniformly
$o(1)$, since these units are $W_*$ times a row-constant
rotation up to $o(1)$. The same holds for the measured
units whenever the complete discrepancies vanish.

## 2. Which tests are needed

Write $\Gamma(t)^2=1-R_{14}(t)$, $S=\langle\Gamma^2\rangle$
and $D=1-S$. If a bounded row test $H$ can be approximated
to $o(1)$ in row norm by (1), then
$$
           |\langle f,H\rangle_r|
              \le\Gamma(t)\|H\|_{2,r}+o(1).                    \tag{3}
$$
In this display the brackets with two arguments denote the
row inner product. This follows by orthogonal projection.
The inequality also applies in successive limits with the
approximation error taken to zero last. We check all uses
of [Fourier Union (2)](paired-intact-fourier-union.md) needed
for the simultaneous bound. This permits dropping the large
union of Fourier neighborhoods entirely.

A fixed number of cuts into intervals causes an error on at
most $O(1/K)$ of the rows when moved to piece boundaries.
Bounded factors with variation $O(|k|/N)$ on shifting by
$k$ rows can also be frozen on the pieces. In particular
this holds for any of the factors $b(s+jh)$ in Fourier
Union §6, where $b(t)=\mathbb E_r e(D_L(t+2rh))$.
All replacements of $W$ by $W_*$ cost $o(1)$.

The finite atom indicators converge in the sense needed
for the argument. On each fixed fractional block of rows
the limiting law of each $V_j$ is $\sqrt p\delta_1$
plus uniform mass $1-\sqrt p$, by Fourier Union §2.
For $W_*$ the masses are $p,1-p$. A ball of fixed small
radius $\epsilon$ about one contains more than the required
number of rows on the full interval and differs from the
selected set in $O(\epsilon)+o(1)$ normalized mass.
Thus one can first approximate the indicators by continuous
cutoffs and then narrow the cutoffs. This applies on fixed
fractional blocks too. In particular $W_*Q-Q=o_{L^2}(1)$.

* For Fourier Union (3), the test is $W$ times block
  constants. Both fits allow this test.
* For its (6), the two tests on each fixed block are
  $WQ$ and $W(1-Q)$ in the limit. Use respectively
  $Q$ and $W_*-Q$. The two limiting squared norms on a
  block of fractional size $1/J$ are $p/J$ and $(1-p)/J$.
  The tests for other base positions simply translate
  the start before taking the outer mean.
* For its (15) the test is
  $W B_*(s-ih)+c\chi b(t)$ with $c$ fixed,
  $\chi=1$ or $Q$. Here $B_*$ is a sum of two sliding
  means times real weights $w$. For the simultaneous
  estimate the explicit $w$ in Fourier Union §6 uses
  only a constant, real parts of two adjacent $V_j$,
  their two atom indicators and the real part of the
  product of one unit with the other's conjugate.
  Indeed expand $D'_0$ there. With dominant reference
  zero the two adjacent pairs used are $(0,1),(-1,0)$,
  and for reference one they are $(1,0),(2,1)$.
  These give exactly the indicated terms after multiplication
  by $W_*$. Thus (3) supplies the same inequality.

These are the only projection inputs to Fourier Union
§§3–8 for the simultaneous coefficient. The stationarity,
angular exclusions and inverse sign bound involve the
unchanged local laws. In particular
[Four Advances §6](paired-intact-four-advances.md)
applies with the new $S$, giving the first term in (2).
The proof uses only negligible total variation under
translations by $O(Nh)$ and the vanishing boundary cost in
the small-loss argument. Both hold for the full scan with
the plateau taken to be the full interval.

## 3. Two functions and an unweighted bound

Now use $\Gamma(t)^2=1-R_2(t)$ and again
$S=\langle\Gamma^2\rangle$, $D=1-S$. Even with no
additional weight,
$$
       \langle C_i\rangle\le \tfrac12(1+p) S+o(1),
       \qquad C_i(t)=\Re\mathbb E_r e(A_i).                     \tag{4}
$$
Indeed use Fourier Union (15) with $w=\chi=1$ and the
chosen reference alone. Here $n=P_0=1$, $m_0=p$.
The test in its proof is just
$W b(s-ih)+b(t)$, so the second fit suffices in (3).

For $D\le .4$ use Fourier Union §7 verbatim to get
$pD-o(1)$ for each mixture in the bounded weight box.
It uses only Fourier Union (3), already justified for
the two functions. For $D>.4$ each mixture has
$$
     p-C_{(\theta)}>.6262
$$
on a set of normalized mass bounded away from zero.
Otherwise [Two Edges §3](paired-intact-two-edges.md)
in [Charge (2)](paired-intact-charge.md) gives
$\langle H_0\rangle=o(1)$ along a sequence, since the
boundary cost tends to zero and $\ell\le 1/2$ there.
But $D\le2\pi\langle H_0\rangle+o(1)$ by Fourier Union (3).
With a sufficiently large fixed boost on this event
the gain is therefore at least $.6261-o(1)$.

Combine this with (4). We have
$$
  \max\{.6261,p-.9175(1-D)\}\ge .81065 D
$$
by checking the intersection, using
$.8349888<p<.835$. This proves the second bound of (2)
for each mixture. Maximize the lesser proxy mean in the
larger of the two bounded boxes of weights. The minimax
argument of Fourier Union §7 gives both statements with
the same weight.

## 4. Multiplying the bound on the measured Möbius projections

Let $\mathcal D_t$ be the sum-of-squares test in
[Möbius Projections (3)](paired-intact-mobius-projections.md)
with exactly its admissible reports and twists. Then the
same choice of bounded weight, enlarging the box if needed,
also satisfies
$$
 \boxed{\displaystyle
    \langle g_i\rangle_\omega\ge
       .82675\langle\mathcal D_t(e(A_i))\rangle-o(1)
         \qquad(i=0,1).}                                        \tag{5}
$$
The claim includes the bounded families of torus tests
in §4 there. All rates in the admissibility conditions
are fixed as there. Since the tests use squared moduli,
$\mathcal D_t(e(A_i))=\mathcal D_t(f)$ for either $i$.

At each $t$ the square root of $\mathcal D_t$ is a
seminorm. Uniformly on functions with any fixed absolute
bound, $\mathcal D_t(F)\le\|F\|_{2,r}^2+o(1)$ by the
projection estimate there, multiplying $F$ by the
common initial phase $e(\theta_{p_0})$ and rescaling.
Moreover for all the tests $H$ used in §2 above,
$$
                         \mathcal D_t(H)=o(1).                  \tag{6}
$$

To see this, approximate $H$ in row norm to arbitrary
fixed accuracy by finite sums of terms
$$
             e(\nu r/N) H_0(V_{-1},V_0,V_1,V_2)
$$
with fixed integers $\nu$ and fixed bounded continuous
functions $H_0$, allowing bounded scalar coefficients
depending on $t$. This follows by the atom approximation,
freezing the slowly varying factors, and trigonometric
approximation of the interval indicators in mean square.
Here only the particular tests of the proof are needed,
with the number of intervals fixed before taking limits.
The extra linear phase is absorbed into the free twist,
or by adding a coordinate and a bounded Lipschitz factor
in the torus version.

For each of the four $V_j$ append the prime tests used
to approximate the true omission in Möbius Projections
§1, omitting all primes of $\mathcal P$ in these extra
tests. The additional cost remains $o(m)$ and the miss
events at $\mathcal P$ stay unchanged. Indeed there
are $O(\sqrt{\ln m})$ slots per column and we need only
primes through $m\exp(O(\sqrt{\ln m}))$, as in Poisson.
Each column separately has the same tail approximation,
since its arguments have the same row step, with the
uniform $O(1/\ln m)$ error in replacing the full series
by the $m$ slots. The bounded coprimality terms in
these two-column tails cost $O(2^{-L})$. Hits at removed primes cost $o(1)$
in probability as in Möbius Projections §1. Thus $H_0$
is approximated by a bounded function of this enlarged
report up to $o(1)$ in row norm. By conditional Jensen
and the proof of (3) there on the constant input, each
such report function has tested energy $o(1)$, including
the bounded torus families. The seminorm bound controls
all approximation errors. This proves (6).

Now take $\Gamma(t)=\sqrt{(1-\mathcal D_t(f))_+}$.
For any of the above tests with norm bounded away from
zero, subtract the orthogonal projection of $f$ onto
the line through $H$. The coefficient is bounded, so
(6) and the seminorm estimate give
$$
       \mathcal D_t(f)\le
          1-\frac{|\langle f,H\rangle_r|^2}{\|H\|_{2,r}^2}+o(1).
$$
Thus (3) holds with this new $\Gamma$, including for
norms tending to zero by Cauchy. The proof in §2 now
gives (5). In particular the factor is on the entire
sum of squared projections, with no division by the
number of Möbius cutoffs. The tested energy of the
true omission tends to zero by Möbius Projections.
