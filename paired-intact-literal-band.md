# Global divisor deletions of optimal reciprocal order

A **single set of integers** specifies every deletion. At all
four remote columns delete $\varphi(d)$ wherever that integer
$d$ occurs in the proper-divisor list. Keep both original
references. The set has reciprocal sum of order $(\ln m)/m$,
where $m$ is the bit length of $X$. Smaller order cannot give
a fixed change in mean, even allowing all divisor sizes.

For a single short interval of divisors just below $\sqrt X$,
the modulus of the mean unit of the change over starts is at most
$1/2+o(1)$. Its own omitted tail is uniformly negligible. We
also give a family of deterministic sets with the same cost.
Apart from at most two choices, every member gives both signed
gains above $.08408$. The exceptional choices may include the
unmodified comparison.

## 1. The trial and the sets

Use the original [odd pair](paired-disjoint.md) at any legal
step and gap. Write $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$P=m/10$, $\Pi=\prod_{p\le P}p$, $h=2p_*\Pi$,
$N=\lfloor X^{.8}\rfloor$ and
$L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor$.
Average $t=3n-3+j_0$ uniformly on the full consecutive scan.
Use $x=t+2rh$ with any fixed $N\le r<2N$ or with uniform
weight over those rows.

Use $e(z)=\exp(2\pi\mathrm i z)$, $\Delta_a f(t)=f(t+a)-f(t)$,
and the turns
$$
 \begin{aligned}
    V(n)&=\sum_{1<d<n,\ d\mid n,\ (n/d,\Pi)=1}\varphi(d),&
    D_j(x)&=\Delta_h\Delta_G\sum_{l=1}^j 2^{-l}V(x+l),\\
    A_i&=D_L(x)-D_m(t+ih),&
    U_i&=A_i-D_\infty(x)+D_\infty(t+ih),\quad i=0,1.
 \end{aligned}
$$
For a fixed set $E$ write $Z_E$ for $D_L(x)$ restricted
to the terms with $d\in E$, keeping the original signs.
Use the signed gain
$$
     g_i(E)=\Re\mathbb E\left(e(U_i)-e(A_i-Z_E)\right).
$$
The empty choice is the intact gain.

Let $\gamma_E$ denote Euler's constant and put
$$
       D=\sqrt X\exp(-B^4),\qquad
       y_d=2 e^{-\gamma_E}\frac mB(d/D-1).
$$
For a bounded finite union $J$ of fixed half-open intervals in
$[0,\infty)$ use $E(J)=\{d:y_d\in J\}$. Its reciprocal sum is
$(e^{\gamma_E}/2)|J|B/m+o(B/m)$.

**Theorem.** For two such sets $E=E(J)$, $F=E(J')$ write
$\lambda=|J\triangle J'|$ and $p=\max(0,\lambda-\lambda^2/2)$.
Then
$$
 \begin{aligned}
   |\mathbb E e(Z_E-Z_F)| &\le 1-p+o(1),\\
   \frac{g_i(E)+g_i(F)}2
       &\ge \rho-1+.4982\,p-o(1),\qquad
           \rho=\exp(-1/(8\ln2)).                               \tag{1}
 \end{aligned}
$$
The estimates hold uniformly in the trial and at every
individual row, hence also with all rows. In particular for
$\lambda=1$ we have
$$
            \frac{g_i(E)+g_i(F)}2>.08408.                        \tag{2}
$$
Taking $F=\varnothing$, $J=[0,1)$ gives the single-interval
test against the intact comparison.

For an arbitrarily large fixed family use the following
construction. Partition $[0,2)$ into $2^k$ equal intervals
indexed in binary order by $v\in\mathbb F_2^k$. For each
$w\in\mathbb F_2^k$ take the union $J_w$ of the intervals
with $v\cdot w=1$. These unions have pairwise symmetric
differences of length one, and $J_0=\varnothing$.
By (2) at most one member can have gain at most $.08408$
for a given reference. Hence all but at most two work for
both. The family is fixed before choosing the gap, step or
row. The exceptional members can depend on the trial and
on the choice between a row and the full average.

Each nonempty member changes $2+o(1)$ individual
terms in expectation, as shown below. If the same deletion
is applied beyond the cutoff, the change in the omitted
unit is uniformly $X^{-1/2+o(1)}$ or smaller. For slots
through $3m$, sum $2^{-j}O(D)$ times the divisor bound.
Beyond $3m$ sum the trivial bound $O(2^{-j}D^2)$.

## 2. Optimal order of the reciprocal sum

For any fixed set of indices $E$ we have
$$
     \mathbb E\,\#\{\text{deleted occurrences}\}
                \ll\frac mB\sum_{d\in E}\frac1d.                 \tag{3}
$$
Indeed a term at a given position has input $n=du\le4X$
with $u>1$ and no prime divisor through $P$. If $4X/d\le P$
there are no choices. Otherwise for $Y=4X/d\in(P,P^2]$ the
available $u$ are primes and number $O(Y/B)$.
For $Y>P^2$ the same estimate follows from the elementary
upper sieve in [Literal Incidence](paired-intact-literal-incidence.md).
Divide by the scan length and sum over the $O(m)$ positions.
Since any change in a unit costs at most two in chord,
$o(B/m)$ reciprocal sum can only give a vanishing change
in a mean. In contrast (1) gives a mean squared chord of
at least $1-o(1)$ from the empty choice at cost $O(B/m)$.

## 3. A uniform component of the angle change

Fix a row. Put $M=\lfloor m/2\rfloor$ and let $R$ count
all occurrences of $E\triangle F$ on the four remote
columns in slots $1\le j\le M$. These are actual terms
with $d\mid x+\sigma+j$ and $((x+\sigma+j)/d,\Pi)=1$
at $\sigma\in\{0,h,G,G+h\}$. By
[Literal Incidence](paired-intact-literal-incidence.md),
$$
         \mathbb E R=\lambda+o(1),\qquad
         \mathbb E R(R-1)=\lambda^2+o(1).
$$
Indeed in its coordinate $m(d/D-1)/B$ the total length
is $e^{\gamma_E}\lambda/2$. There are $4M$ positions,
all distinct by legality, and the same-position pair
contribution is $o(1)$. Through $L$ instead of $M$ the
mean count is $2\lambda+o(1)$ by the same first moment.
Each one position costs $O(1/m)$ in mean. The later
positions $M<j\le L$ therefore cost only $O(2^{-M}D/m)$
in mean absolute **turn**, since $\varphi(d)\le d\le2D$.

Put $\mathcal G=\{R=1\text{ or }2\}$. Since
$\mathbf1_{\mathcal G}\ge R-\binom R2$, we have
$\Pr(\mathcal G)\ge p-o(1)$. Set $X_* = e(Z_E-Z_F)$.
In every subsequential limit of this experiment, the
subprobability law of $X_*$ on $\mathcal G$ is precisely
its mass times Haar measure.

To prove this, first restrict to $R=1$. For every nonnegative
continuous test of the hit unit, the integral restricted to
$R=1$ is bounded by the integral summed over all hits. For
$R=2$ use half the analogous integral over all ordered pairs,
testing their product. Give each term the sign of its column
times the sign of its membership in the set difference.
By [Literal Digits (1)](paired-intact-literal-digits.md), the
dominating measures tend to $\lambda$ times Haar and
$\lambda^2/2$ times Haar respectively. Indeed apply the
one- and two-hit estimates with fixed integer frequencies,
separating the finitely many sign choices, and approximate
continuous functions by trigonometric polynomials. Either
unit being tested may omit slots after $M$ by the mean
error just proved. Thus the limiting law on $\mathcal G$
is absolutely continuous.

Advancing the start by one changes $R$ only if a hit
enters or leaves, at cost $O(1/m)$ in probability. For
$e(Z_E)$ and $e(Z_F)$ the advance squares each unit up
to uniform $o(1)$ by the entering term bound at $L+1$.
The limiting subprobability law is therefore invariant under
squaring. Absolute continuity makes each Fourier coefficient
at nonzero $k$ tend to zero along $2^j k$ as $j\to\infty$,
and invariance makes it constant there. This proves the claim,
and hence the first inequality in (1).

## 4. Comparison with the actual first harmonic

For clarity we check the omission mean and advance at **fixed**
$r$. Uniformly in the legal trial,
$$
       \mathbb E_t e(U_i)=\rho+o(1),\qquad
       \mathbb E_t|e(A_i(t+1))-e(2A_i(t))|=o(1).                \tag{4}
$$
Indeed, truncating the complete terms in $U_i$ at $m$ costs
$o(1)$ in mean chord by the usual bound on the tail at $m$.
For an input $n$ between $X$ and $5X$,
$$
    V(n)\le n\sum_{p\mid n,\ p>P}1/p\ll X/B.
$$
This follows from Disjoint §2 and the number of such primes.
Sum to $3m$, then use $V(n)\le n$.
Apply [High Window §7](paired-intact-high-window.md)
to the four remote columns from $L+1$ through $m$.
With $b=\ln2$, $m-L=B/b+\sqrt B/(4b)+O(1)$, the exponent
there is
$$
    4\sum_{0\le s<m-L}\ln\max(1,sb/B)
                      = 1/(8b)+o(1)
$$
by expanding the positive terms to first order. This gives
the first assertion. The reference entering term for the
advance costs $O(1/B)$ by the same tail bound. For the
remote entering term set $Y=X2^{-L}$. A prime between $P$
and $Y$ divides the input with total probability
$O(\sum_{P<p\le Y}1/p)=o(1)$ by Mertens' theorem. Larger
primes cost $O(Y\sum_{p>Y}1/p^2)=o(1)$ in mean chord since
the probability of each divisibility is $O(1/p)$.
The term leaving the list is integral after doubling.
This proves (4).

Take a subsequential limit of the joint law of
$$
    e(A_i-Z_E),\qquad e(A_i-Z_F),\qquad \mathbf1_{\mathcal G}.
$$
It is invariant under simultaneous squaring of the units
with the indicator unchanged. On $\mathcal G$, if its
limiting mass is positive, the quotient is Haar by §3.
Thus the conditional mean of the two real parts averaged
together is at most $.5018$ by
[Haar Cap (1)](paired-intact-haar-cap.md).
Off $\mathcal G$ use one. Subtracting from the common
limiting omitted mean $\rho$ proves (1), since every
limiting mass of $\mathcal G$ is at least $p$.
Finally $\rho-1+.4982/2=.08408887288\ldots$ gives (2).

The unmodified gain may vanish. In that case the test with
$F=\varnothing$ forces the single-interval gain to be
at least $.16817+o(1)$ at the same reference. We have not
excluded this behavior of the actual complement.
