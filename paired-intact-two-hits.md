# One or two divisor hits at the square-root cutoff

Fix one original row, gap, step and reference in
[Aggregate Law §1](paired-intact-aggregate-law.md).
For each integer cutoff $D$ take the mean of the
small-divisor phase over individual starts. Across
the cutoff band the mean modulus is at most $.7562+o(1)$.
This also holds for the complete large-divisor remainder.
Both estimates permit exact agreement between the two
phases, so they give no signed gain for the intact comparison.

## 1. Estimates

Use $m=1+\lfloor\log_2 X\rfloor$, $M=\sqrt X$, $B=\ln m$,
$e(x)=\exp(2\pi\mathrm i x)$ and uniform starts in
$I=[2.56X,2.60X]\cap\mathbb Z$. Keep all eight original
addresses, so with $i$ the reference and $r$ the fixed row,
$$
 \begin{aligned}
 \mathcal B(T)&=(T^h-1)(T^G-1)(T^{2rh}-T^{ih}),\\
 \theta_{D,t}&=-2^t\mathcal B(2)
                    \sum_{d\le D}\frac{\mu(d)2^d}{(2^d-1)^2},\\
 z_D&=\mathbb E_t e(\theta_{D,t}-V_t).
 \end{aligned}
$$
The target $V_t$ is any common turn independent of $D$ with
$\mathbb E_t\|V_{t+1}-2V_t\|=o(1)$, where $\|\cdot\|$ denotes
distance to the nearest integer.

**Theorem.** For $D$ uniform on $[.01M,.011M]$ among
either all integers or the squarefree integers,
$$
 \boxed{\displaystyle
 \Re\mathbb E_D z_D\le .7509+o(1),\quad
 \mathbb E_D|z_D|^2\le .62635+o(1),\quad
 \mathbb E_D|z_D|\le .7562+o(1).}
$$
The proportion with $|z_D|>\exp(-1/(8\ln2))$
is less than $.21576$ for sufficiently large scales.
The estimates are uniform in the trial and hold at any
fixed nonzero harmonic. They apply also to $Z_D(t)$ and
$c_D(t)/Q$ of Aggregate Law, since $\theta_{D,t}-Z_D(t)$
is a common exact doubling orbit modulo one and
$Z_D(t)-c_D(t)/Q=o(1)$ modulo one uniformly by the
divisor bound there.

For any two cutoffs in the band with $D'=D+\Delta>D$
set
$$
       \lambda=\frac{24}{\pi^2}\frac{m\Delta}D=O(1),\qquad
       U=\theta_{D',t}-\theta_{D,t}.
$$
Along every sequence with $\lambda\to l$ and $0\le l\le2$,
**every weak limit of $U$ contains Haar measure with
weight at least $l-l^2/2$**. More precisely,
$$
 1-\lambda-o(1)\le\Re\mathbb E_t e(U)
               \le |\mathbb E_t e(U)|
               \le 1-\lambda+\lambda^2/2+o(1).                 \tag{1}
$$
These bounds are uniform and apply also to any fixed
nonzero harmonic. Thus at $\lambda=1+o(1)$ the upper
bound is $1/2+o(1)$.

We count divisor pairs at distinct physical inputs in §3
and handle repeated hits at the same input in §4.

Put $J=\lfloor m/2\rfloor$. At a slot $(\sigma,j)$, where
$\sigma$ runs over the eight exponents of $\mathcal B$ and
$1\le j\le J$, a hit is
$$
     n=t+\sigma+j=d u,\qquad D<d\le D',\qquad \mu(d)\ne0 .
$$
The addresses $\sigma+j$ are all distinct by legality.
In $L^1$ distance on the circle,
$$
       U=\sum_{\text{hits}}\pm 2^{-j}u+o(1).                  \tag{2}
$$
This follows by expanding the shifted low Möbius sum as
in Aggregate Law. The sign is the coefficient of $T^\sigma$
in $-\mu(d)\mathcal B(T)$. For $j>J$ each possible $d$ has hit
probability $O(1/M)$ and quotient $O(M+j/M)$. Thus the
mean tail costs $O(2^{-J}\Delta)=O(1/m)$.
The expected hit count is $\lambda+o(1)$ by counting
multiples and elementary squarefree summation.

## 2. An average large-divisor tail for slot differences

For any two distinct slots write
$\delta=\sigma'+j'-\sigma-j$. Uniformly for each fixed
pair of columns, with equal addresses omitted,
$$
 \lim_{R\to\infty}\limsup_{X\to\infty}
  \frac1{J^2}\sum_{j,j'}\sum_{g\mid\delta,\ g>R}\frac1g=0.    \tag{3}
$$
To see this, first take only $g$ supported on primes
$\le m$. The proportion of admissible pairs for each
$g$ is at most $1/g+1/J$ by counting classes of $j'$.
Hence the tail is $O(1/R+B/J)$ by Mertens, since the sum
of $1/g$ over all such smooth numbers is $O(B)$.
The bound without the tail restriction is $O(1)$.
For each nonzero $\delta=O(X)$ the factor in the divisor
sum attributable to primes above $m$ is $1+O(1/B)$,
since there are at most $O(m/B)$ such prime divisors.
This proves (3).

## 3. Distinct-slot factorial moment

The expected number of **ordered** pairs of hits at
distinct slots is
$$
                          \lambda^2+o(1).                       \tag{4}
$$
Take $g=(d,d')$, necessarily dividing $\delta$.
There are $O(g)$ starts for each such divisor pair,
by CRT since $d d'\asymp X$. The diagonal $d=d'$
costs $o(1)$ over all slots, since it requires
$d\mid\delta$, leaving $X^{o(1)}$ choices per slot pair.
For $d\ne d'$ the number of possible divisor pairs
at a given $g\le\Delta$ is $O((\Delta/g)^2)$.
Thus (3) allows us to take $g$ bounded and fixed, and
the assertion is immediate if $\lambda\to0$.
We may now suppose $\Delta\asymp M/m$ by taking subsequences.

Write $d=ga,d'=gb$, with $g,a,b$ squarefree and pairwise
coprime. For a fixed pair of slots with $g\mid\delta$, the
number of starts for a given $a,b$ is given by
$$
 u\in (I+\sigma+j)/(ga),\qquad
                     u\equiv-(\delta/g)\bar a\pmod b .
$$
Here the interval notation uses real endpoints before
counting its integers. Summed over $a,b$ in their ranges
the number is
$$
       \sum_{a,b}\frac{|I|}{g a b}+o(\Delta^2),               \tag{5}
$$
uniformly in the slots. In fact $b\asymp M$ for fixed
$g$, and we divide the interval endpoints by $b$.
Replacing $a$ in both endpoints by $D/g$ costs $O_g(1/m)$
in the normalized endpoints. Thus (5) follows by uniform
distribution of $-(\delta/g)\bar a/b$ for fixed $b$ with
$\gcd(b,\delta/g)\le M^{.1}$. The other $b$ number at
most $M^{.9+o(1)}$ by the divisor bound.
For clarity the discrepancy here is absolute $o(\Delta)$
in counts, without normalizing by the number of allowed $a$.
For each fixed nonzero Fourier index, expand squarefreeness
of $a$ using square divisors $k^2$ with $k\le m$, at cost
$O_g(\Delta/m+\sqrt M)=o(\Delta)$ for the tail.
Expand $(a,g)=1$ by inclusion and exclusion. Each
substitution $a=c x$ with $(c,b)=1$ leaves an interval
shorter than $b$ and a reciprocal phase $e(A\bar x/b)$
with $(A,b)\ll M^{.1}$. Terms with $(c,b)>1$ are absent.
Completion gives the bound
$$
        O\left((\ln b)4^{\omega(b)}
                        b^{3/4}(A,b)^{1/4}\right)
$$
per substitution. Indeed Fourier expansion of an interval
costs $O(\ln b)$, and by CRT the complete sum factors
over the primes of $b$. For a prime $p$ and nonzero
reciprocal coefficient $u$ modulo $p$, the sum over $x\ne0$
of $e((u\bar x+v x)/p)$ is $O(p^{3/4})$. When $v\ne0$
there are $p-1$ equal sums by rescaling, and the total
fourth moment over $u,v$ is $\le3p^4$ by orthogonality.
In fact a pair of nonzero residues with prescribed sum
and sum of inverses has at most two possibilities unless
the sum is zero, where there are $p-1$. When $v=0$ the
sum is $-1$. The trivial estimate for primes dividing
$A$ completes the proof. Summing the bounds and applying
the Erdős–Turán discrepancy inequality proves (5).

For fixed squarefree $g$ the density of permitted pairs
$a,b$ in the two intervals of length $\Delta/g$ is
$$
      c_g=\prod_{p\mid g}(1-1/p)^2
                   \prod_{p\nmid g}(1-1/p)^2(1+2/p).
$$
Indeed first impose conditions at finitely many primes.
The tail at primes $p>L_0$ in the squarefree tests
costs $O_g(1/L_0+\sqrt M/\Delta)$ in proportion.
The common-prime tail off the diagonal costs
$O_g(1/L_0)$ since a common divisor is at most
$\Delta/g$. The diagonal is negligible.

The number of ordered distinct slots satisfying
$g\mid\delta$ is $(8J)^2/g+O_g(J)$.
Using $1/(g a b)=(1+o(1))g/D^2$ in (5) and (3),
the total expected pair count is
$$
 \left(\frac{8J\Delta}D\right)^2
               \sum_{g\ \mathrm{squarefree}}\frac{c_g}{g^2}
       +o(1)=\lambda^2+o(1).
$$
The Euler factors are $(1-1/p^2)^2$. This proves (4).

## 4. Removing multiple hits at one address

Keep only hits with $\tau(d)\le m^{.9}$, where $\tau$
is the number of positive divisors. This loses $o(1)$
in expected count. We may suppose $\Delta\asymp M/m$,
since otherwise on a subsequence with $\lambda\to0$
the entire expected count tends to zero. For a uniform
$d$ in this interval, the number of distinct prime
factors through $M^{1/4}$ has mean $B+O(1)$ and variance
$O(B)$ by Mertens and counting multiples of primes and
pairs of primes with total rounding cost $O(\sqrt M/\Delta)$.
There are at most four remaining prime factors, and
$\tau(d)=2^{\omega(d)}$ for squarefree $d$. Thus by Chebyshev all
but $o(\Delta)$ squarefree divisors pass, and each costs $O(m/M)$
in expected hits.

At a given slot the probability of hits at both $d$
and $d'\ne d$ is $O((d,d')/X)$. For each retained $d$,
$$
    \sum_{0<|d'-d|\le\Delta}(d,d')
          \le 2\Delta\tau(d)\le2\Delta m^{.9},
$$
by summing over divisors of $d$ dividing the difference.
Hence the expected number of ordered pairs of retained
hits at a single slot, summed over slots, is
$O(m^{1.9}\Delta^2/X)=o(1)$.

## 5. Haar on the one-hit and two-hit events

Let $K$ count the retained hits, and write $U_*$ for
the corresponding sum in (2) modulo one. It agrees with
$U$ up to $o(1)$ in mean circle distance by (2) and §4.
We claim for each fixed $a\in\mathbb Z\setminus\{0\}$ and
$k=1,2$ that
$$
           \mathbb E_t\mathbf1_{K=k}e(a U_*)=o(1).               \tag{6}
$$
The two-hit case may be restricted to distinct slots by §4.

For $0<\eta<1/10$ fixed let $L=\lfloor\eta m\rfloor$.
Shifting $t$ by $0\le l<L$ changes slot indices $j$
to $j-l$, retaining all divisors, cofactors and signs.
The probability of any hit within the $L$ departing or
$L$ entering slots is $O(\eta)+o(1)$ by counting multiples.
Thus (6) is unchanged up to $O(\eta)+o(1)$ if the
exponential is replaced by
$$
      \frac1L\sum_{l=0}^{L-1} e(a2^l U_*),
$$
and we may restrict to $j>L$ for every retained hit.

For every fixed $\epsilon>0$, each $L<j\le J$ and each
real $y$, except on $O(M\exp(-c_\epsilon L))$ integers
$1\le u\le C M$ we have
$$
   \left|\frac1L\sum_{l=0}^{L-1}
           e(a 2^l (\pm2^{-j}u+y))\right|\le\epsilon .          \tag{7}
$$
Indeed reduce $a u$ modulo $2^j$. Its distribution is
bounded by a constant depending on $a,C$ times the
uniform measure, since $2^j\ll M$. Keep a sufficiently
large fixed number of leading binary digits in
$\{2^l a u/2^j\}$ and omit the bounded number of final
indices with too few digits left. On each progression
of $l$ of step equal to this number of retained digits,
the truncated exponentials are independent with mean
zero under the uniform measure. Apply Hoeffding after
the deterministic rotations $e(a 2^l y)$.

For $k=1$ the exceptional count in (7) multiplied by
$O(mM)$ possible slot and divisor choices is $o(X)$.
For $k=2$ write $u,v\asymp M$ for the two cofactors
and use $y=\pm 2^{-j'}v$. For each fixed choice of
slots and $u,v$ the number of divisor pairs, and hence
starts, satisfying
$$
                        d'v-du=\delta\ne0
$$
is $O((u,v))$, by counting $d$ in a class modulo
$v/(u,v)$. For $(u,v)\le\exp(c_\epsilon L/2)$,
(7) gives $o(X)$ exceptional starts even after summing
over slots and $v$. Larger gcds divide $\delta$ and
their total count for each slot pair is at most
$$
     O\left(M^2\sum_{g\mid\delta,\ g>\exp(c_\epsilon L/2)}
                  \frac1g\right)=o(X/m^2)
$$
by the divisor bound. This proves (6), sending $X$ to
infinity and then $\eta,\epsilon$ to zero.

## 6. Combining the estimates

By §§2–4,
$$
    \mathbb E K=\lambda+o(1),\qquad
    \mathbb E K(K-1)\le\lambda^2+o(1).
$$
Since $\mathbf1_{1\le k\le2}\ge k-\binom k2$ at nonnegative
integers, (6) proves the Haar assertion and the upper
bound of (1). Also
$\mathbf1_{k=0}-\mathbf1_{k\ge3}\ge1-k$ gives the lower
bound. In fact the sets of starts giving the Haar part
are asymptotically invariant under every fixed translation.

For example, taking $\lambda=1+o(1)$, we have
$$
                 |z_D|+|z_{D'}|\le 1+2/\pi+o(1).
$$
Indeed rotate the units separately before summing.
On the Haar part the expected modulus of the sum is
$\int_0^1 2|\cos\pi x|\,dx=4/\pi$. Averaging over the
whole cutoff band gives
$\mathbb E_D|z_D|\le1/2+1/\pi+o(1)$, since
$D'=D+\lfloor\pi^2D/(24m)\rfloor$ misses only
$O(M/m)$ integers there and the end losses are negligible.

## 7. Complex energy and arbitrary rotations

Let $h_0=(\lambda-\lambda^2/2)_+$. There are stronger
bounds for the signed mean, energy and amplitude.
$$
 \begin{aligned}
 \tfrac12\Re(z_D+z_{D'})&\le 1-.4982 h_0+o(1),\\
 \tfrac12(|z_D|^2+|z_{D'}|^2)
         &\le 1-.4982(2h_0-h_0^2)+o(1),\\
 \tfrac12(|z_D|+|z_{D'}|)
         &\le 1-.4876 h_0+o(1).                             \tag{8}
 \end{aligned}
$$
As in §6, take $\lambda=1+o(1)$ and sum to obtain
the stated averages over integer cutoffs.

Indeed, pass to any subsequence with a joint weak limit
of the endpoint phases and of the indicator $1\le K\le2$,
with $h_0$ converging. The bounds are trivial if $h_0\to0$.
After subtracting the common target the endpoint phases
double under $t\to t+1$ with mean error $o(1)$,
and the indicator changes with probability $o(1)$.
Thus the joint law of the endpoint phases has an invariant
component of weight at least $\lim h_0$ with Haar
difference by (6). [Haar Cap](paired-intact-haar-cap.md)
bounds the signed mean on this part by $.5018$, proving
the first estimate. The argument works for each fixed
nonzero harmonic since it preserves Haar measure.

Now subtract an independent copy of the pair coordinatewise. Whenever at least one of the two
draws lies in this component, the new difference is Haar.
This part of the new law is itself invariant. Apply
Haar Cap to it, and the trivial bound elsewhere. The marginal first moments
of this new pair are the squared moduli in (8), proving
the second estimate.

For the last, we certify that an equal mixture of
an arbitrary doubling invariant pair and one with the
same invariance and Haar difference satisfies
$$
             \tfrac12\big(|\mathbb E e(x)|+
                       |\mathbb E e(y)|\big)<.7562.          \tag{9}
$$
Taking this mixture with weight $2\lim h_0$ and the
trivial bound for the leftover mass proves (8).
The equal-mixture estimate is for the modulus of
each marginal after mixing, allowing independent phase
rotations when projecting both means onto the real axis.

### The certificate

Run the [integer verifier](experiments/paired_intact_two_hits.py)
from the repository root with NumPy and assertions enabled.

```sh
python3 -B experiments/paired_intact_two_hits.py
```

The checker uses the same triangular interpolation
as Haar Cap §3. Negate the second turn so $x+y$
is Haar in the second component. Put
$c(t)=\cos(2\pi t)$, $N_0=64$, $Q_0=2^{24}$ and
$K_0=2048$. Test the real objective
$$
       c(x-a/N_0)+c(y-b/N_0)
$$
at all integer indices. By exchange and conjugation
it suffices that $0\le a\le N_0/2$ and $-a\le b\le a$.
Rounding the two arguments of the original moments
to the nearest such mesh directions gives at least
$\cos(\pi/N_0)$ times the sum of their moduli.
Use the lower bound $1-5/N_0^2$ for this cosine.

All tabulated cosine values have error below two units
at scale $Q_0$, by the checked Machin bounds and Taylor
remainders. The smooth cosine differs from its periodic
linear interpolant on a mesh of size $1/n$ by at most
$\pi^2/(2n^2)$ by the second derivative estimate.

For the unconstrained component, majorize each marginal
separately. In `one` the checker uses a trial potential
$P$ linearly interpolated on the grid with $K_0/2$
intervals. Replacing the cosine by its interpolant with
$K_0$ intervals, the maximum of
$$
        P(x)+c(x-a/N_0)-P(2x)
$$
is reached on the finer grid. The two potentials
cancel in expectation by invariance. The last application
of `iterate` checks this maximum after grouping preimages,
with one extra unit allowed for midpoint rounding.
The choice of the potential in the first 40 iterations
therefore needs no convergence assumption. The resulting
bound `s` includes both rounding allowances and smooth
interpolation errors for both marginals.

For the constrained component the universal upper bound
$4/\pi<1.274$ follows by taking the modulus of the sum
of the first rotated unit and the conjugate of the
second, since $x+y$ is Haar. When this estimate does
not suffice, use `two`. Set $R=N_0/2$, $J_0=7$ and
$M_0=2^{J_0}R$. In the invariant law take
$u=x+y$ and $z=2^{J_0}x$. Thus $u$ is uniform and
$(z,2^{J_0}u-z)$ has the prescribed joint law.
Use a potential $P(u,z)$ with grid $M_0\times R$
and triangular interpolation as in Haar Cap.
On the doubled mesh cut along diagonals of constant
$2^{J_0}u-z$, the following expression using cosine
interpolants of mesh size $1/N_0$ is affine on each
triangle:
$$
 P(u,z)+c(z-a/N_0)+c(2^{J_0}u-z-b/N_0)-P(2u,2z).
$$
Its mean is at most the arithmetic mean of its row
maxima at the fine vertices, by interpolation in $u$.
Again the potentials cancel in expectation. In the final
pass the checker computes the row maxima after grouping
the preimages in $z$, with midpoint interpolation along
the stated diagonal. The value `h` includes five units
for two cosine errors and one midpoint error, and both
smooth interpolation errors. The first 20 iterations
only select the trial potential. The checked potential
sizes make all operations safe in signed 64-bit integers,
including the sum over $2M_0$ rows.

The joint check is needed on 50 pairs of directions.
The largest combined upper bound `s+h` is
$415189744061/137438953472$. After dividing by four
for the mixture and the pair mean and by the
direction-rounding factor this gives $.75614879$
as an upper bound, proving (9).

## 8. Restricting to squarefree cutoffs

The same three mean estimates hold when averaging over **squarefree** cutoffs alone.
In fact at every $D$ in the band,
$$
            |z_{D+1}-z_D|\ll m/M
$$
by the union of the first $8m$ possible hits and the
mean tail from (2) with one divisor. This remains true
for the common subtraction and each fixed harmonic.
Thus the total variation of the sequence over the band
is $O(m)$, including after taking real parts, absolute values or
absolute squares. Partial summation against
$\mu^2(D)-6/\pi^2$ costs $O(m\sqrt M)=o(M)$ by elementary
squarefree summation.

For an absolute level-set consequence let $0<\alpha<.2438$
be fixed and put
$$
           a=1-\sqrt{1-2\alpha/.4876}.
$$
The fraction with $|z_D|>1-\alpha$ is at most
$a/2+o(1)$ in either the unrestricted or squarefree
population. Indeed use the coordinate
$u=(24m/\pi^2)\ln D$, whose differences agree with
$\lambda$ up to $o(1)$ in bounded ranges. For any small
fixed $\epsilon>0$, (8) prohibits distances in
$[a+\epsilon,2-a-\epsilon]$ between exceptional points.
Partition $u$ into
windows of length two, ignoring one end loss of $O(M/m)$
cutoffs. In each window of length two mark all mesh
intervals of length at most $\epsilon$ meeting the
exceptional set, using $O(1/\epsilon)$ equal intervals.
Regard their union $E$ as a subset of the circle of
length two. The set $E+[a+3\epsilon,2-a-3\epsilon]$
is disjoint from $E$, apart from possible endpoints.
For nonempty $E$ this translated enlargement has measure
at least
$$
             \min(2,|E|+2-2a-6\epsilon),
$$
by filling the complementary arcs at one end. Thus
$|E|\le a+3\epsilon$. The Jacobian to return to cutoff
indices varies by $1+O(1/m)$ on a window. Squarefree
counting on the $O(m/\epsilon)$ mesh intervals again
has negligible total error. Letting $\epsilon\downarrow0$
gives the assertion.

In particular the exceptions with $|z_D|>\exp(-1/(8\ln2))$
have fraction below $.21576$ for all sufficiently large
scales. This concerns only the individual low Möbius
phase and any allowable common target. It gives no
positive lower bound on the intact signed gain.
