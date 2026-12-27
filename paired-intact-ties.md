# At most one exact cosine tie, up to a repeated equation

Use the [original scan](paired-intact-point.md) and either
cutoff $L$ or $m$ on all remote rows, with $m$ for the reference.
Allow the scale $X$, legal gap $G$, step $h=3H$, start $t$ and
reference $i$ all to vary. Use $R=2N-1$, $N=\lfloor X^{4/5}\rfloor$.
A tie means the unweighted mean cosine on all $N$ rows equals
the true omitted cosine mean at that same start.

**Theorem.** Suppose two trials of bit lengths at least $128$
both give ties. Then $S$ is rational or the trials have the same
$$
                         (N,h,t,G,i)                           \tag{1}
$$
and their vectors of actual harmonics agree up to a common
factor $+1$ or $-1$. Conversely these coincidences
give the same Laurent equation up to a global sign.
For irrational $S$ there is at most **one** such equation with
a tie across these scales, including both references together.

Two large integer scales $X\le Y$ with
$$
          Y\ge\left\lceil(\lfloor X^{4/5}\rfloor+1)^{5/4}
                      \right\rceil                             \tag{2}
$$
cannot both have a tie for irrational $S$. This includes every
fixed ratio above one and costs at most
$(5/4)X^{1/5}+O(1)$ extra scale units. The test in (2)
is simply a change of $N$. A smaller change in scale by itself
need not even change the trial equation, since identical
arithmetic parameters and overlapping scans are possible.

The algebraic assertion is uniform in the scalar $z=e(S)$.
Here and below a root of unity is also called a torsion point.
Two equations inequivalent up to sign can share only torsion points. For the
true measurements this leaves open the possibility that all
the phases agree at every sufficiently large scale. Sections
5 and 6 give the explicit constants and extensions to signed
row subsets and integer weights.

## 1. One tie and the direct house estimate

Use $e(y)=\exp(2\pi i y)$ and write $A$ for the actual angle
at the chosen remote length. Set $z=e(S)$, $a_r=e(A_{r,i}(t))$ and
$$
   M_r=2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih}),\qquad
   M=M_R,\quad m_*=M_{R-1},\quad \Delta=M-m_*.
$$
The [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives $e(U_{r,i})=a_r z^{M_r}$. The tie is exactly
$$
 \sum_{r=N}^R (a_r z^{M_r}+a_r^{-1}z^{-M_r}-a_r-a_r^{-1})=0. \tag{3}
$$
Multiplication by $a_R^{-1}z^M$ produces a monic equation of
degree $2M$ over the cyclotomic integers of
$K=\mathbb Q(\zeta_{2^m})$, with constant coefficient $a_R^{-2}$,
a unit. Hence $z$ is an algebraic unit and its degree over
$\mathbb Q$ is at most $2M[K:\mathbb Q]\le2MX$.

Write $H(z)$ for the largest conjugate modulus.
Each embedding extends to all the coefficients in (3),
where the $a_r$ remain of modulus one. If $H(z)>1$,
separating the largest monomial yields
$$
                    H(z)^\Delta\le4N-1.                        \tag{4}
$$
If $S$ is irrational, $z$ is not a root of unity. By
[Dimitrov's Schinzel–Zassenhaus theorem](https://annals.math.princeton.edu/articles/22975),
an algebraic unit of degree $D$ other than a root of unity
has $\log_2 H(z)\ge 1/(4D)$. One may apply the stated
constant-term version to the reciprocal of the minimal polynomial.
For two ties indexed by $1,2$ this gives, in either order,
$$
                    \Delta_2\le8 M_1 X_1\log_2(4N_2-1).        \tag{5}
$$
Write $H_*=t+G+(2R+1)h$. At every scale
$$
 M=2^{H_*}(1-2^{-G})(1-2^{-h})(1-2^{-(2R-i)h}),\qquad
       0<m_*/M<2^{-2h}.                                       \tag{6}
$$
Thus $M/2^{H_*}=1+O_A(X^{-A})$ for every fixed $A$, by
$G\ge m^{1.08}$ and $h=X^{.1/\ln2+o(1)}$. Also
$$
       2.556X-3\le H_*\le (2.709+o(1))X
$$
by the scan, $G\le.075X$ and $Nh=o(X)$. Consequently (5)
alone gives $Y/X\le 2.709/2.556+o(1)=301/284+o(1)$ for
any two ties with $X\le Y$. In particular the scales are
comparable. The next step uses their common top dyadic order.

## 2. Eliminating the largest row

Number the ties so that $H_{*,2}\ge H_{*,1}$ and put
$$
 k=2^{H_{*,2}-H_{*,1}},\qquad
 \delta=M_2-kM_1,\qquad
 C(x)=a_{2,R_2}a_{1,R_1}^{-k}x^\delta .
$$
Here $a_{j,r}$ denotes the actual harmonic at row $r$ of tie $j$.
By (6) and comparability, for $Y=\max(X_1,X_2)$ and any fixed $A$,
$$
         E:=|\delta|+m_{*,2}+k m_{*,1}\ll_A M_2Y^{-A}.        \tag{7}
$$
Define the Laurent polynomials
$$
 B_j(x)=\sum_{r=N_j}^{R_j}(a_{j,r}+a_{j,r}^{-1})
          -\sum_{r=N_j}^{R_j-1}
             (a_{j,r}x^{M_{j,r}}+a_{j,r}^{-1}x^{-M_{j,r}}).
$$
With $W=a_{1,R_1}z^{M_1}$ the two equations become
$$
 W+W^{-1}=B_1(z),\qquad
 C(z)W^k+C(z)^{-1}W^{-k}=B_2(z).
$$
Let $T_k$ be the monic trace polynomial for $k\ge1$, defined
by $T_k(w+w^{-1})=w^k+w^{-k}$. Multiplying the second
equation after subtraction by its version with $W,W^{-1}$
interchanged gives $F(z)=0$ for
$$
 F=B_2^2-(C+C^{-1})B_2T_k(B_1)+C^2+C^{-2}+T_{2k}(B_1).
$$
Its Laurent exponents are in $[-2E,2E]$. If it is nonzero,
the absolute degree of $z$ is at most $4EY$, since both
dyadic coefficient fields lie in the larger one. By (4)
and the same absolute house bound this requires
$$
            \Delta_2\le16EY\log_2(4N_2-1).
$$
This contradicts (7), since $\Delta_2\sim M_2$. Therefore
$F$ is identically zero.

## 3. Classifying the identity

In the field $\mathbb C(x)$ the polynomial
$w^2-B_1(x)w+1$ is irreducible. Indeed any rational root
and its inverse are integral over $\mathbb C[x,x^{-1}]$,
hence are Laurent polynomials since this ring is integrally
closed. Its units are constant multiples of monomials, whereas
$B_1$ has at least two distinct positive exponents.
In the quadratic extension the two roots are $w,w^{-1}$.
The identity $F=0$ says that one of the factors
$Cw^k+C^{-1}w^{-k}-B_2$ and its conjugate is zero, hence
both are zero. Subtraction gives
$(C-C^{-1})(w^k-w^{-k})=0$. The second factor cannot
vanish since $B_1$ is nonconstant. Thus $\delta=0$ and
$C=\pm1$, so $B_2=\pm T_k(B_1)$.

For $k\ge2$ let $u>v>0$ denote the two largest exponents of
$B_1$. The two largest exponents of $T_k(B_1)$ are
$ku$ and $(k-1)u+v$. Indeed the second one comes uniquely
from replacing one top monomial by the next, and all lower
powers of $B_1$ have degree at most $(k-1)u$. Their ratio,
smaller over larger, exceeds $1/2$. In $B_2$ each successive
pair of positive exponents has ratio below $2^{-2h_2}$ by
(6) applied at that row. This rules out $k\ge2$.

Hence $k=1$, $M_2=M_1$ and the full ordered supports coincide.
The number of positive exponents gives $N$. Three successive
positive exponents determine $2^{2h}$ as the ratio of two
successive differences. The differences then recover
$2^t(2^G-1)(2^h-1)$ since the row numbers are known. Its
two-adic valuation is $t$, giving $G$ next and then $i$
from any exponent. Coefficient comparison gives the common
sign on the lower rows, and $C=\pm1$ gives the same sign on
the top row, as claimed.

This argument works with all rows simultaneously,
without any assertion that an equality of means is an equality
row by row. For a singleton row alone the latter cosine equality
already forces $z^{M_r}$ to be either $1$ or $a_r^{-2}$.

## 4. The remote cutoff at sufficiently large scales

For this section take sufficiently large scales and assume
$S$ irrational and two ties. Given (1), write $m_j$ for the two
bit lengths and $K_j\in\{L_j,m_j\}$ for the remote cutoffs.
The equality of $N$ implies $X_2/X_1=1+O(X_1^{-4/5})$.
Thus $|m_2-m_1|\le1$ and $|L_2-L_1|\le1$. Since
$h=2\Pi p_*$, equality of $h$ forces both the small-prime
sets and the auxiliary prime to agree. In fact the auxiliary
prime far exceeds both small cutoffs.

If one comparison is at its short length and the other is at
its long length, the ratio of their ordinary harmonics cannot
be constant across rows. The row-dependent part of this ratio
is, up to inversion, $e(D_L(2r)-D_{m'}(2r))$ at the common
start and step, where $L$ is the short length of one trial and
$m'$ the full length of the other. Its mean has modulus
$\rho+o(1)$ by the [omitted law](paired-poisson.md) at the
short scale and the uniform $O(1/B)$ bound for the omission
at the other scale. Here $\rho=\exp(-1/(8\ln2))<1$.
These statements apply to the identical rows $N,\ldots,R$
at their respective scales.

The only remaining case with $K_1\ne K_2$ is a single extra
slot at $k=\max(K_1,K_2)$. Write $X$ for the larger scale,
$m$ for its bit length and $B=\ln m$. The row-dependent part
of the difference of the trial angles is up to sign
$$
       2^{-k}\Delta_G\Delta_h V(t+2rh+k).
$$
Take $p$ prime in $[m e^{\sqrt B},2m e^{\sqrt B}]$ avoiding
the nonzero differences of the four offsets $0,h,G,G+h$.
The excluded primes number $O(m/B)$ so such a prime exists.
It is coprime to $2h$. In the class of $r\bmod p$ making
the first site divisible by $p$, no other site is divisible
by $p$. Also take a class avoiding $p$ on all four sites.

On either class exclude all other primes from $P$ (exclusive)
through $p B^3$ on the four sites. This costs $o(1)$ by the
reciprocal prime estimate and $O(p/N)$ rounding per prime.
The expected reciprocal sum above $pB^3$ on these sites is
$O(1/(pB^4)+Bp/N+1/p_*)$, including the exceptional prime of
the step. Hence each class admits a row for which the remaining
reciprocal sum is below $1/(pB^2)$. By the product formula
for $V$ the marked row contributes
$$
       (t+2rh+k)F_P(t+2rh+k)/p+O(X/(pB^2)+1)
$$
before division by $2^k$. The unmarked row contributes only
$O(X/(pB^2)+1)$. Since $F_P\gg1/B$, their difference is
nonzero, and $X/p=o(2^k)$ at either cutoff. The ordinary
phase ratio therefore varies with the row, a contradiction.

Thus necessarily $K_1=K_2$. If the reference length changes
by one while the remote cutoff agrees, its extra slot costs
$O(1/B)$ uniformly. The common sign must then be positive,
and that reference slot must vanish exactly. Consequently
all repetitions in the theorem have **identical actual
harmonic vectors**, even without the sign allowance.

## 5. A fully explicit threshold and signed row subsets

The main uniqueness statement through §3 holds already when
both bit lengths are at least $128$, assuming just the stated
trial parameter ranges. To see this let $u$ be the lesser bit
length, $v$ the greater, and $\epsilon=2^{-u^{1.08}}$.
The elementary primorial bound $\prod_{p\le n}p\le4^n$
gives $h\le4m^3 2^{.2m}$. For the primorial bound induct on
integers, using $\binom{2k+1}k\le 2^{2k}$ to account for the
primes in $(k+1,2k+1]$, with even integers above two composite.
Hence for each trial
$$
 2^m\le H_*\le20m^3 2^m,\qquad 1-3\epsilon\le M/2^{H_*}<1,
             \qquad m_*/M\le\epsilon.
$$
The lower bound for $h$ here uses $h\ge12m^3$.
Apply (5) with the greater bit length in position two.
Taking logarithms gives
$$
     2^v\le20u^3 2^u+u+4+\log_2(v+2).
$$
This implies $v<u+3\log_2 u+6\le1.22u$. Indeed otherwise
$2^v\ge64 u^3 2^u$ and the preceding right side is less
than $2^v$. Now relabel by increasing $H_*$. The dispersion
of the two factors $M/2^{H_*}$ is at most $3\epsilon$,
giving $E\le6\epsilon M_2$. A nonzero norm polynomial
would force
$$
          1\le192\epsilon\,2^v(v+2),
$$
which fails since $u^{.08}>1.47$ for $u\ge128$.

The support uniqueness through the first paragraph of §3's
conclusion (coincidence of all exponents and coefficients up
to common sign) even works for two arbitrary nonempty signed
subsets of rows. Here a signed tie means vanishing of a sum of
actual minus omitted cosines with weights in $\{-1,1\}$ on
the subset. Absorb the signs into $a_r$, and use the largest
included row in $H_*$ and $M$. For a singleton there can be
no tie for irrational $S$. If the first subset has only two
rows, $B_1$ has only one positive exponent $u_0$. If its
constant coefficient vanishes, then $B_1=w_0+w_0^{-1}$
for a unit monomial $w_0$ with a root of unity coefficient,
forcing $a_{1,R_1}z^{M_1}=w_0(z)^{\pm1}$, hence $z$ torsion.
Otherwise the quadratic remains irreducible by the same argument,
and for $k\ge2$ the second largest exponent in $T_k(B_1)$
is $(k-1)u_0$, at least half the largest. Here $T_k$ has
no term of degree $k-1$, by the recurrence
$T_{l+1}(x)=xT_l(x)-T_{l-1}(x)$.
The contradiction with the support of $B_2$ still holds.
This gives uniqueness of the literal Laurent equation up to
sign for all signed subsets, without assuming the original
parameters can be recovered from a sparse subset.

## 6. Integer relations of very large height

There is a stronger version for the differences
$$
             d_r=\cos(2\pi A_{r,i})-\cos(2\pi U_{r,i}).
$$
Allow any nonzero integer vector $v$ with
$\max|v_r|\le 2^X$ and ask whether $\sum_r v_r d_r=0$.
For irrational $S$, at all sufficiently large scales **any two
such relations have identical Laurent equations up to scalar**
after ordering their nonzero support. The bound $2^X$ may be
replaced throughout by $2^{X^C}$ for any fixed $C>0$.

Thus at fixed gap, step and reference there is at most one
exceptional start in the whole scan, simultaneously over all
these weights. Indeed the common two-adic valuation of the
positive exponents is $t+ih$. At that start the possible weight
vectors, for a fixed choice of cutoff, lie on a single rational
line. In particular for every other start, the sums
$\sum_r n_r d_r$ with $0\le n_r\le2^X$ integral are all distinct.
The statement concerns exact equality only.

Here are the modifications. Let $H\ge1$ bound the weights,
omit the zero coefficients and denote the largest selected row
by $R$. A singleton already forces torsion. Equation (3)
with coefficients $v_r$ still has degree $2M$ after clearing
negative powers, but a unit leading coefficient is no longer
assured. If $z$ is an algebraic integer of absolute degree $D$,
the house argument gives
$$
                     \Delta\le4D\log_2(4NH).
$$
Indeed the leading coefficient has complex modulus at least
one under every embedding. If $z$ is not an algebraic integer,
write its minimal equation in primitive integral form and take
a prime $p$ dividing its leading coefficient. Some $p$-adic root
$\beta$ has $|\beta|_p>1$, since otherwise all ratios of the
integer coefficients to the leading one would be $p$-integral.
We normalize by $|p|_p=1/p$. In the minimal equation at $\beta$
two terms have the same maximal norm. Hence $\log_p|\beta|_p$
is a positive rational with denominator at most $D$, and is
at least $1/D$. Extend the embedding to the coefficients of
the relation. All roots of unity have norm one there, so
$$
             |v_R|_p |\beta|_p^\Delta\le1,\qquad
             \Delta\le D\log_2 H.
$$
This proves the required degree bound in both cases.

In particular (5) still gives comparability after replacing
$4N_2-1$ by $4N_2 H_2$ there. Since
$\log_2(4N_2 H_2)=O_C(Y^C+\ln Y)$, (7) still forces
the norm polynomial to vanish. To form it divide the weighted
relation by $v_R$, so its left side is again $W+W^{-1}$ with
$W=a_Rz^M$. The lower coefficients in $B_j$ now carry the
real factors $v_r/v_R$. A reducible quadratic still implies
$B_1$ is the sum of a unit monomial and its inverse. With a
single lower row this forces $|v_r/v_R|=1$ and constant term
zero, already the torsion case of §5. Otherwise the argument
in §§2–3 and §5 gives $k=1$, identical supports and
$B_2=\pm B_1$ with the matching sign on the leading row.
Restoring the overall weight proves the scalar assertion.
For a fixed trial the nonzero positive coefficients are
$v_r a_r$, so the original weight vectors are proportional.

For an explicit threshold with $H=2^X$ take $u\ge8192$ in
the notation of §5. There $\log_2(4NH)\le 2^{v+1}$, so
$2^v\le20u^3 2^u+u+v+5$, again implying
$v<u+3\log_2 u+6$. A nonzero norm would force
$1\le192\cdot 2^{2v+1-u^{1.08}}$, impossible since
$u^{.08}\ge 2^{1.04}>2.05$ and
$6\log_2u+21<.05u$. This explicit bound, like §5, is
independent of the arithmetic nature of $z$.

## 7. Row rotations at a torsion tie

Suppose $z$ is torsion and the actual mean exceeds
$3/4+1/(4N)$. For true ties this inequality holds at all
sufficiently large scales by the omitted law at $L$ and
the tail bound at $m$. Write $Q=2^h$ and
$$
 f_0=2^t(2^G-1)(Q-1)(Q^2-1),\qquad
 f_1=2^t(2^G-1)(Q-1)^2 Q .
$$
Then $M_r=f_i n_r$ with $n_r=(Q^{2r}-1)/(Q^2-1)$ for
$i=0$ and $n_r=(Q^{2r-1}-1)/(Q-1)$ for $i=1$. In each
case $n_r\equiv1\bmod 2^m$ and consecutive terms are coprime,
since their difference is a power of $Q$ times either one
or $Q+1$, and the second sequence is one modulo $Q+1$.
Let $y=z^{f_i}$ and $q=2^m$.

In (3) average over the automorphisms of $K(y)/K$.
If the two-part of the order of $y$ exceeds $q$,
the automorphism $y\mapsto-y$ fixing $K$ makes every
average of $y^{\pm n_r}$ zero, since $n_r$ is odd.
This would give $\Re\mathbb E_r a_r=0$.

For an odd prime $p$ in the order of $y$, whenever
$p\nmid n_r$ the averages of $y^{\pm n_r}$ have modulus
at most $1/(p-1)$. Indeed we may first average on the
$p$-power component alone by the Chinese remainder theorem.
The average of all primitive roots of order $p^j$
is $-1/(p-1)$ for $j=1$ and zero for $j>1$.
By coprimality of successive $n_r$, at most
$\lceil N/2\rceil$ rows are divisible by $p$.
It follows that
$$
     \Re\mathbb E_r a_r\le \frac{\lceil N/2\rceil}{N}
              +\frac{\lfloor N/2\rfloor}{N(p-1)}
                      \le 3/4+1/(4N),
$$
again impossible. Hence $y^q=1$.

Thus $z^{M_r}=y$ in every row. The tie requires either
$y=1$ or $y=\overline Z/Z$ where $Z=\mathbb E_r a_r$.
Doubling $m$ more times kills the rotation. Every row then
agrees with its omission at every later start of the same
trial from $t+m$ on. If both references tie at the same
start, $z$ is torsion by the theorem. Moreover
$(Q+1)f_1=Q f_0$. The rotation at reference one has order
dividing both $2^m$ and $Q+1$, so is already trivial.
