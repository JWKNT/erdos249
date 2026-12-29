# A common family of global deletions at the minimal scale

Keep the original proper-divisor lists, odd pairing, rows
and references. There are nested sets of indices $E(c)$ with
$$
     \sum_{d\in E(c)}\frac1d
            =\left(\frac{e^{\gamma_E}}2 c+o(1)\right)
                                      \frac{\ln m}{m}
$$
such that deleting just those terms from the remote lists
multiplies their actual first harmonic by $e^{-c}$ up to
vanishing error. This holds in mean absolute error over
the starts for the row averages, and for the start averages
at every individual row. The **same sets** work for all legal
gaps, steps and both references at a scale.

The construction uses two moments of the incidences and
independent random choices of divisor indices. The law after
fixing these choices holds even against large families of
tests chosen before the random choices. In particular, one
can include the intact angles and true omissions in the tests.
The order of the reciprocal sum is optimal by
[Literal Band §2](paired-intact-literal-band.md).
The remaining discrepancy on the original unmodified lists
is unresolved.

## 1. Statement

Use [Literal Band §1](paired-intact-literal-band.md) including
$A_i(t,r)$, $U_i(t,r)$, $e(y)=\exp(2\pi\mathrm i y)$ and
the signed contribution $Z_E$ to the four remote columns.
Write $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$D=\sqrt X\exp(-B^4)$ and
$$
        y_d=2 e^{-\gamma_E}\frac mB(d/D-1).
$$
Both $t$ and $r$ have the ordinary uniform laws. At each
trial specify a family of functions $|F(t,r)|\le1$ of
cardinality at most $\exp(X^{1/2-\epsilon})$, for any
fixed $0<\epsilon<1/2$. The families can vary with the
parameters and scale.

**Theorem.** There are increasing sets $E(c)$ for $c\ge0$,
$E(0)=\varnothing$, as above with all $0\le y_d\le\Lambda$
for some $\Lambda\to\infty$ arbitrarily slowly. For any
fixed $0=c_0<c_1<\ldots<c_k$ and fixed integers $a_j$ let
$$
    W=\sum_{j=1}^k a_j Z_{E(c_j)\setminus E(c_{j-1})},
           \qquad z=\exp\left(-\sum_{a_j\ne0}(c_j-c_{j-1})\right).
$$
Uniformly in the trials,
$$
 \boxed{\begin{aligned}
    \sup_r\sup_F|\mathbb E_t F(e(W)-z)|&=o(1),\\
    \mathbb E_t\sup_F |\mathbb E_r F(e(W)-z)|&=o(1).
 \end{aligned}}                                                 \tag{1}
$$
The same conclusion holds with the supremum at a fixed $t$
in the second line taken from its own family of the given
size. Thus the increments have the Fourier coefficients of
independent sums of uniform circle jumps, with Poisson means
$c_j-c_{j-1}$. The tests can include arbitrary bounded
functions of any prescribed reports with at most
$X^{1/2-2\epsilon}$ values by taking a finite net at mesh
$1/m$ on the unit disk at each value.

In particular include the true units $e(A_i)$, $e(U_i)$ and
their quotient in the families. Write
$$
   C_i(c,t)=\Re\mathbb E_r e(A_i-Z_{E(c)}),\quad
   O_i(t)=\Re\mathbb E_r e(U_i),\quad
   g_i(c,t)=O_i(t)-C_i(c,t).
$$
Then
$$
 \begin{aligned}
     C_i(c,t)&=e^{-c} C_i(0,t)+o_{L^1(t)}(1),\\
     g_i(c,t)&=(1-e^{-c})O_i(t)+e^{-c}g_i(0,t)
                                         +o_{L^1(t)}(1).
 \end{aligned}                                                  \tag{2}
$$
Here $O_i(t)=\rho+o(1)$ uniformly by [Poisson (1)](paired-poisson.md)
and the reference tail bound, $\rho=\exp(-1/(8\ln2))$.
Consequently $c=1/2$ gives both gains above $.22845$ on
$1-o(1)$ of the starts, at every step and gap. It also
gives this bound for the start averages at every fixed row,
using [Literal Band (4)](paired-intact-literal-band.md).
This costs just $1+o(1)$ deleted occurrences in mean over
starts at each row, including the late slots. Any fixed
$c>1/(8\ln2)$ gives a positive margin. As in Literal Band,
extending the deletion to the true omission changes its unit
by at most $X^{-1/2+o(1)}$. In particular the distinction
between actual and omitted **changes** is uniform in the
parameters. Under rationality (2) would give
$g_i(c,t)=\rho(1-e^{-c})+o_{L^1(t)}(1)$.

## 2. The full band

First fix $\Lambda>1$. At a given trial count the hits
in $0\le y_d<\Lambda$ through $M=\lfloor m/2\rfloor$,
with the four remote signs. Denote their number by $R$
and their signed individual turns by $x_l$, $1\le l\le R$.
For each fixed integer $a\ne0$ put $T_a=\sum_{l\le R}e(a x_l)$.
Then uniformly at each fixed row,
$$
 \begin{aligned}
    \mathbb E_t R&=\Lambda+o(1),&
    \mathbb E_t(R-\Lambda)^2&=\Lambda+o(1),&
    \mathbb E_t|T_a|^2&=\Lambda+o(1).                            \tag{3}
 \end{aligned}
$$
The first two follow from
[Literal Incidence (1)](paired-intact-literal-incidence.md)
as in Literal Band §3. In the last identity the diagonal
gives $\mathbb E_t R$. All distinct pairs give $o(1)$
by [Literal Digits (1)](paired-intact-literal-digits.md)
after separating the signs. The slots $M<j\le L$
add $\Lambda+o(1)$ more occurrences in mean, but only
$o(1)$ in mean absolute turn summed without signs.

Discard from the pool $d$ with $(d,\Pi)>\exp(m^{.9})$.
By counting multiples of each divisor $g\mid\Pi$ above
this threshold their number is at most
$$
  2D\,e^{-m^{.9}/2}\sum_{g\mid\Pi}g^{-1/2}
       \le 2D\exp(-m^{.9}/2+O(\sqrt m)).
$$
This costs $o(1)$ in the mean count over starts, by summing
$O(m/d)$ over the discarded $d$.
Also set aside those starts where some $d$ in the pool
occurs at more than one input. For each pair of distinct
remote addresses this requires $d$ to divide their fixed
nonzero difference. There are $X^{o(1)}$ such indices even
after summing over the address pairs, by the divisor bound.
Thus these starts have measure $X^{-1/2+o(1)}$ at each fixed
row. We will use (3) for the full counts and bound these
two exceptional events by their probabilities.

## 3. Thinning the indices once for the whole scale

Give every remaining index an independent uniform label in
$(0,\Lambda)$ and include it in $E(c)$ if the label is at
most $c$. Write $\mathbb E_*$ for expectation over the labels.
Take $\Lambda>4c_k+1$. On a nonexceptional start, through $M$
the label expectation of $e(W)$ is the product
$$
    \prod_{l=1}^R\left(1+
      \frac1\Lambda\sum_{j=1}^k(c_j-c_{j-1})(e(a_j x_l)-1)\right).
$$
Each factor has modulus at most one. The logarithm obtained
by summing the principal logarithms is
$$
       \sum_{a_j\ne0}\frac{c_j-c_{j-1}}{\Lambda}(T_{a_j}-R)
                                   +O_{c_k}(R/\Lambda^2).
$$
By (3) its difference from $\ln z$ has mean absolute value
on this event, weighted by the event probability, at most
$O_{c_k}(\Lambda^{-1/2})+o(1)$. Exponentiation is
$1$-Lipschitz on the closed left half-plane. Restore the
exceptional starts and later slots at mean cost $o(1)$.
We obtain
$$
      \sup_r\mathbb E_t|\mathbb E_*e(W)-z|
                      \ll_{c_k}\Lambda^{-1/2}+o(1).             \tag{4}
$$

For a given $F$ consider either $\mathbb E_t F e(W)$ at
fixed $r$ or $\mathbb E_r F e(W)$ at fixed $t$.
Changing one label changes either quantity by at most
$X^{-1/2+o(1)}$. Indeed at any one position the divisibility
condition costs $O(1/d)$ for the first average and
$$
     O\left((2h,d)/d+1/N\right)=X^{-1/2+o(1)}
$$
for the second, since $(2h,d)\le4p_*(\Pi,d)$ and we
discarded the large gcds. There are only $O(m)$ positions.
The same bound applies to the mean count over starts
at fixed row and to the reciprocal sum multiplied by $m/B$.
The number of labels is at most $X^{1/2+o(1)}$. Hence the
bounded differences inequality applied to real and imaginary
parts gives probability at most $\exp(-X^{1/2-o(1)})$ of
deviation above $1/m$ from the label mean.

Sum this probability over all the prescribed tests and all
trial parameters, starts and rows. The test count is as in
§1 and there are only polynomially many other numerical
choices. The resulting probability tends to zero. This
proves (1) with error $O_{c_k}(\Lambda^{-1/2})+o(1)$ by
(4), since the second line of (1) allows the bound
$\mathbb E_r|\mathbb E_*e(W)-z|$ at each $t$ before averaging
$t$. The counts and scaled reciprocal sums concentrate about
$2c+o(1)$ and $e^{\gamma_E}c/2+o(1)$ respectively by §2
and inclusion probability $c/\Lambda$.

For each fixed positive integer $l$ impose the preceding
estimates for all time parameters on the mesh $1/l$ up
to $l$, all $k\le l$ and $|a_j|\le l$. Use for instance
$\Lambda=(l+2)^6$. Let $l$ increase sufficiently slowly by
diagonal selection, including the concentration estimates for
all counts on this mesh. Approximating each fixed time by
a mesh point affects the units by at most two whenever
a term in a crossed interval occurs, and otherwise by zero.
For each mesh interval the mean count over starts is at
most $2/l+o(1)$ uniformly over rows. This controls both
errors in (1) and supplies the claimed limits for real times.
The reciprocal sum follows by monotonicity. This proves
the theorem.
