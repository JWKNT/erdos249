# The constant term at polynomial Fourier ranks

The same asymptotic formula governs four statistics of the true
omission. These include the magnitude of a Fourier coefficient
at a given rank and the energy left after deleting
the largest coefficients. We keep the original row interval
and odd pairing. A deviation of any one statistic on the
intact units would imply strict gains at both references,
as quantified below. We do not prove such a deviation.

The proof samples prime denominators together with the
local Fourier characters. Their entropy determines how
many factors to take. This keeps sufficiently many
separated tests even after arbitrary deletions.

Use [Wiener](paired-intact-wiener.md), [Energy](paired-intact-wiener-energy.md),
[Profile](paired-intact-wiener-profile.md), and
[Constant](paired-intact-wiener-constant.md). For fixed
$\epsilon>0$, the rank $n$ can be any integer in
$$
       N^\epsilon\le n\le N\exp(-K_N B^{1/4}),\qquad
                           K_N=(\ln N)/B.
$$
Set $T=\sqrt B$, $K=(\ln n)/B$, $c=(\ln n)/m$, and use $Z$
of Constant. Thus $c$ replaces $c_*$ but the rows and model
are unchanged. Set $w=w_J^\nu$ at any fixed $u>0$,
$1\le J\le\infty$ and nonzero integer $\nu$ as in Constant §1.
Define
$$
    s=\frac{uT+\ln T+\ln(Z/c)-2u^2}B,\qquad
    Q_n=s\ln n+K .
$$
Write $c_l(f)$ for the $l$th largest magnitude of the
normalized Fourier coefficients of a row list $f$, and
$$
    E_n(f)=\sum_{l>n} c_l(f)^2,\qquad R_n(f)=\sum_{j=0}^{n-1} E_j(f).
$$

**Theorem.** Uniformly in every trial, $J$ and the rank $n$ above,
for fixed $u,\nu,\epsilon$,
$$
 \boxed{\begin{aligned}
  \ln(n c_n(w))&=Q_n+o(K),&
  \tfrac12\ln(n E_n(w))&=Q_n+o(K),\\
  \tfrac12\ln R_n(w)&=Q_n+o(K),&
  \ln\sum_{l\le n} c_l(w)&=Q_n+o(K).
 \end{aligned}}                                                \tag{1}
$$
The estimates for $R_n$ and $\sum_{l\le n} c_l$ extend through
$n=N$ by monotonicity and Constant (1), since
$R_N(w)\le\|w\|_A^2$ and $Q_n$ changes by $o(K)$ over the
remaining range. Section 6 extends the result to arrays of slots,
and §7 covers ranks down to $\exp(m\exp(-V\sqrt B))$ for any
fixed $V>0$. The value of $\ln Z$ can also be computed
to $o(1)$ by the short integral in Constant §6.

## 1. Upper bounds

Use the completed products $D$ and $L(D)=2\ln D-\omega(D)B$
of Constant, and group terms with $L(D)\le\ln n+K B^{1/4}$
into $g$. Then
$$
   \|g\|_A\le\exp(Q_n+o(K)),\qquad
   \sqrt n\|w-g\|_2\le\exp(Q_n+o(K))
$$
where the second norm takes the square root of mean square.
The first bound follows from Constant §§2–3, replacing $c_*$
by $c$ in the tilt and using $K\asymp K_N$. For the second
use Constant §4. Its bound on a group of terms with
$D_0\le D<2D_0$ and $k=\omega(D)$ gives
$$
 \sqrt n\|F\|_2\le
      \exp\left(kuT-\tfrac12(2\ln D_0-kB-\ln n)
                             +O(K\ln B)\right).
$$
Indeed this uses the sum of squares there multiplied by
$n/N$ before taking square roots. Here $L_0'=2\ln D_0-kB$
satisfies $k\le(L_0'+O(1))/(B-O(1))$ since every prime
exceeds $P$. Hence when $L_0'\ge\ln n+K B^{1/4}-O(1)$
the contribution is negligible even after summing the polynomial number of groups.
Indeed after this substitution the exponent decreases with
slope $-1/2+o(1)$ in $L_0'$, starting at
$Q_n+O(K\ln B)$ when $L_0'=\ln n$. The stopped sum costs at most
$\sqrt{n/N}\exp((u/2+o(1))K_N T)$ by the **sum of squares**
bound of Profile §6. This is negligible both if $n\le N^{.9}$
and if $n>N^{.9}$. The geometric tail is smaller still.

The four upper bounds follow by Cauchy and best approximation.
In detail the top $n$ absolute sum is at most
$\|g\|_A+\sqrt n\|w-g\|_2$, and dominates $n c_n(w)$.
For each $j<n$, $E_j(w)^{1/2}\le E_j(g)^{1/2}+\|w-g\|_2$.
Summing squares gives $R_n(w)^{1/2}\le
\|g\|_A+\sqrt n\|w-g\|_2$, since
$R_n(g)\le\sum_l l c_l(g)^2\le\|g\|_A^2$.
Also $n E_n(w)\le R_n(w)$.

## 2. Pointwise model values

Use the smoothed tests $T_w(a/D)$ with weight $g_0$ (called $g$
in Energy §3). Write $C(a/D)$ for the corresponding model integral.
Reindex primitive numerators by their local nonzero characters
$a_p\bmod p$ for $p\mid D$. Use the prime set $\mathcal P$
of Constant. Write
$$
 F_p(a_p)=\left|\sum_\alpha c_\alpha^0
                                 e(-a_p r_{\alpha,p}/p)\right|.
$$
For any $k\le K_N$ such primes and local characters
satisfying $F_p(a_p)\ge A/T$ for all $p$, one has uniformly
$$
  |C(a/D)|=\exp(o(K))\prod_{p\mid D} \frac{F_p(a_p)}{p^2}.       \tag{2}
$$
Indeed repeat Profile §§2–3 with functional $p$ times a single
Fourier coefficient at $a_p$, times a scalar of modulus one
aligning the linear term. This costs one on each residue
indicator and annihilates constants. Its linear value is
$F_p(a_p)$ in place of $M_p$. Use $a_*=A/T$ as lower amplitude,
and $T_0=C\sum_\alpha|c_\alpha^0|\ll A\ln B$ as the coefficient
bound. All estimates hold with these parameters since
$$
   KT_0/a_*^2=o(1),\quad T_0^2/(a_*Y B^{10})=o(1),\quad
   K/a_*=o(m/T_0),\quad K\ln(T_0/a_*)=o(m a_*/T_0).
$$
In particular the singleton approximation and connected-family
sum give the two-sided modulus estimate
$\exp(o(K))\prod(F_p(a_p)/p)$ for the simultaneous functional
at $c^0$. Its perturbation has relative error $o(1)$ in mean
as in Profile. The model mean with selected primes missing
and weight $g_0$ stays bounded below in modulus by the argument
in Energy, since the weight has mean $1/2+o(1)$ and total
phase drift is $o(1)$. Dividing by $D$ proves (2).

## 3. Tilted samples at the entropy threshold

Give pairs $(p,a_p)$ satisfying §2 the probability
$$
   \mu_{p,a_p}=W^{-1}\frac{F_p(a_p)}{p^2}e^{-sL(p)}
$$
with $W$ chosen to normalize the sum. On each prime we have
discarded at most $A/T$ from $M_p$, a relative $O(1/T)$
by Profile (3). Thus Constant §2 gives
$$
   W=K(1+o(1)),\qquad
   \max_p\sum_{a_p}\mu_{p,a_p}\ll T/(Y B^{10}),\qquad
   \mathbb E_\mu(L(p)-B)^2=O(B).
$$
Introduce the information $I=-\ln\mu_{p,a_p}$, with mean $h_0$.
Since $\ln F_p=B+uT+O(\ln B)$ on allowed pairs,
$$
    I=(1+s)L(p)+B-\ln F_p+\ln W
     =L(p)+\ln K+O(\ln B)+O(|L(p)-B|/T).
$$
In particular $\mathbb E_\mu(I-B-\ln K)^2=O(B)$.

Let $\eta=1/\ln B$. Choose the least $k$ for which
$$
        k h_0-\ln k!\ge\ln n+3\eta K .
$$
Then $k=K(1+O(1/T))$, $k\le K$, and the overshoot is $O(B)$.
Indeed the successive increments are $h_0-\ln k$ and are
$B+O(T)$ for $k\asymp K$. In this range they are at least
$B+2uT-O(\ln B)$ by $L(p)\ge B+2uT$, the expression for $I$
and $\mathbb E_\mu|L(p)-B|=O(T)$. Apply Stirling, which also
gives
$$
             k\mathbb E_\mu L(p)=\ln n+O(K\ln B).
$$

Sample $k$ pairs successively, excluding all pairs with a
previously used prime and renormalizing at each step.
The maximum total excluded probability at any step is
$K\max_p\sum_{a_p}\mu_{p,a_p}=o(B^{-10})$. By Cauchy and
the second moments above the conditional means of $I,L(p)$
change by $o(\eta)$ and the conditional variances are $O(B)$.
Subtract the conditional means for orthogonal increments.
Since $kB=o((\eta K)^2)$, Chebyshev gives, with probability
$1-o(1)$,
$$
 \begin{aligned}
   \ln n+2\eta K
     &\le\sum_{p\mid D} I(p,a_p)-\ln k!\le\ln n+4\eta K,\\
   L(D)&=\ln n+O(K\ln B).
 \end{aligned}                                                \tag{3}
$$
The expression in the middle of the first line is the negative
logarithm of the probability of this unordered set of pairs,
up to error $o(\eta K)$, since each of its $k!$ orders has the
same product probability before renormalizations.

Hence (3) yields at least $n\exp(\eta K)$ distinct primitive
fractions, each with
$$
    \ln |C(a/D)|
        = k\ln W-\ln k!+sL(D)-\ln n+o(K)
        = Q_n-\ln n+o(K).                                      \tag{4}
$$
This uses (2), $\eta=o(1)$, $s\ln B=o(1)$ and Stirling.

## 4. Transfer and separation

The products in (3) have
$$
   D\le D_+=\exp((\ln n+kB+O(K\ln B))/2)\le N .
$$
By the reciprocal count in Constant §4 there are at most
$D_+\exp(-kB+O(K\ln B))$ such denominators. Consequently
their sum is at most $n\exp(O(K\ln B))$.
The number of fractions in (3) within $1/N$ of a different
one from the same collection is $\ll (\sum_D D)^2/N=o(n)$
by the gcd count in Wiener §5 and our upper rank restriction.

By the proof of Wiener (4) including the first estimate in
Wiener (3), the total error on replacing all model values (4)
by the corresponding smoothed tests is at most
$$
    (n/N)\exp(K_N uT+O(K_N\ln B)).
$$
The weight has bounded variation and supremum, so the same
proof applies as in Energy §3. By (4) the number of tests
with absolute error larger than half their model magnitude
is therefore at most
$$
     n\exp\left(-(K_N-K)(B-uT)+O(K_N\ln B)\right)=o(n).
$$
This again uses the upper rank restriction.

There remain more than $n m^3$ tests separated by $1/N$, each
with absolute value at least $\exp(Q_n-o(K))/n$.
Remove those within $m^2/N$ of any of the first $2n$ grid
coefficients in decreasing magnitude. This costs $O(nm^2)$
tests. By the rapid decay of the smoothing kernel in
Energy §3 and $\|w\|_A\le\sqrt N$, in each surviving test
the removed grid coefficients and all other coefficients
at distance more than $m^2/N$ have negligible contribution.
Thus at least one of the remaining $O(m^2)$ coefficients
near any one of these tests has magnitude
$\ge\exp(Q_n-o(K))/n$. This lower bound for $c_{2n}$ proves
all four lower bounds in (1).

## 5. Consequences at frequency one

Write $Q_n(w)$ to indicate the omission supplying $Z$.
In particular the unconditional argument of Energy §5 now gives
for consecutive starts, with $f_t=a_j(t,\cdot)$,
$$
   R_n(f_t)^2R_n(f_{t+1})\ge
                          \exp(2Q_n(w_1^2)-o(K)).
$$
At any one start and finite $J$,
$$
    R_n(a_j)R_n(a_{j+J})\ge\exp(2Q_n(w_J)-o(K)).
$$
Indeed the approximation cost of Energy (10)–(11) is
submultiplicative on unit-valued lists and differs from
$\sqrt{R_n}$ by a factor at most $1+\sqrt{1+\ln n}$,
whose logarithm is $o(K)$. Use $w_1^2=f_t^2\overline{f_{t+1}}$
or $w_J=a_j\overline{a_{j+J}}$. Both bounds hold through rank $N$.

For the intact comparison itself use $w=w_\infty$ with $\nu=1$,
and $Q_n=Q_n(w)$ computed using Constant §6. Let $n$ be in
the range of (1), and take a start $t$ in the scan at distance
at least $Nh\ln^2 X$ from either end. Suppose for a fixed
$\delta>0$ one of the four left sides of (1), evaluated
on $f_t$, differs from $Q_n$ by at least $\delta K$.
Here a zero value before taking logarithms counts as a deviation.
Then with the common weight and taper of Constant §7, the two
original signed gains at the cutoff $L$ satisfy
$$
 \boxed{\displaystyle
       \langle g_i\rangle_\omega
       \gg (nh)^{-1}\exp(2Q_n-\delta K),\qquad i=0,1.}         \tag{5}
$$

Indeed the four statistics before taking logarithms are
$n c_n$, $\sqrt{n E_n}$, $\sqrt{R_n}$ and the top $n$
absolute sum. The last three are Lipschitz in normalized
row $L^2$ norm with constant $\sqrt n$ by best approximation,
the proof of Energy (10), and Cauchy, respectively. Thus for a deviation
in any of these statistics, at all sufficiently large scales,
$$
    \|f_t-\lambda w\|_2\gg n^{-1/2}\exp(Q_n-\delta K/2)
                         \qquad(|\lambda|=1).
$$
For the first statistic, use the upper bound at
$\lfloor n/2\rfloor$ and the lower bound on $c_{2n}(w)$
in §4. Halving $n$ changes $Q_n$ by $o(K)$ and we may
use $\epsilon/2$ for the lower rank limit. An upward deviation
of $c_n(f_t)$ forces at least $n/2$ large differences among
the first $n$ sorted magnitudes. A downward deviation forces
at least $n$ such differences from rank $n$ through $2n$.
In either case their absolute differences are at least
$n^{-1}\exp(Q_n-\delta K/2)$. The same row bound follows by
Parseval since sorting absolute values does not increase
Euclidean distance.

Now $f_t\overline w=e(D_\infty(t+2hr))$. Minimizing over
$\lambda$ gives a row variance for this last unit of at
least a constant times $n^{-1}\exp(2Q_n-\delta K)$.
The translated-window argument of Constant §7 gives (5),
retaining all original terms, rows and references.

## 6. Arrays of slots

All claims in (1) also hold under the hypotheses of
[Arrays §2](paired-intact-wiener-arrays.md) for a general
slot array. This includes the products of many starts and
the signed tables specified there. Use its $A,u$,
$Z=1/(2u)$, and the prime set in its §3.
The upper bounds follow as in §1 using Arrays §§3–5.

For the lower bounds use smoothed tests of $fw$ with the
auxiliary multiplier $f$ of Arrays §6. Restrict to
$F_p(a_p)\ge a_*=A B^{-\delta/2}$ using $\delta$ of
Arrays §2. This discards only a relative $O(B^{-\delta/2})$
of $M_p$ by Arrays (5). The lower bound of (2) still holds
on this range with the multiplier. Indeed repeat Arrays §6
with the single-mode functionals as in §2 here. With
$T_0\ll A B^{1-\delta}$ from Arrays (4) and $U=AB^{20}$,
we have
$$
    KT_0/a_*^2=o(1),\quad T_0^2/(a_*U)=o(1),\quad
    K/a_*=o(m/T_0),\quad K\ln(T_0/a_*)=o(m a_*/T_0).
$$
In particular $KT_0/(ma_*)\ll B^{-\delta/2}$.
This verifies all steps in the simultaneous functional
lower bound, including the conditional second moment and
the exceptional event estimate, with $a_*$ as lower amplitude.
The smoothing weight has positive mean and bounded variation
and the remaining drift of the model unit is $o(1)$.
Thus $|C(a/D)|\ge\exp(-o(K))\prod_{p\mid D}(F_p(a_p)/p^2)$
for the model of $fw$. The entropy argument is unchanged
since $\ln F_p=B+uT+O(\ln B)$ still holds on allowed pairs.

For §4 the transfer bound uses Arrays §7. To recover individual
coefficients of $w$, write the multiplier $f$ as a sum of
real row exponentials, using at most $\exp(O(B^3))$ terms
with absolute coefficient sum at most $\exp(O(B^3))$.
Indeed each class in Arrays §6 has modulus at most
$U^{\lceil B^2\rceil}$ and expands as an average over
characters of that modulus. Discard all tests within $m^2/N$
of a sum of a top $2n$ grid frequency of $w$ and any such
multiplier frequency. This discards only
$n\exp(O(B^3))=o(n\exp(\eta K))$ tests. Decay of the
smoothing kernel is sufficient even after the extra factor
$\exp(O(B^3))$. Each surviving test therefore forces a
coefficient of $w$ outside its top $2n$ of modulus at least
$\exp(Q_n-o(K))/n$, as before.

## 7. Ranks below all fixed powers of the row count

The estimates (1) also apply whenever $\ln n=m e^{-vT}$ and
$n\le N^{1/10}$, uniformly for $v$ in any fixed interval
$[0,V]$.
Normalize by $K=\ln n/B$. Put $T=\sqrt B$,
$A_*=m e^{uT}$, $b_0=B-vT$ and
$$
 \begin{aligned}
    L(d)&=2\ln d-\omega(d)b_0,\\
    sB&=(u+v)T+\ln T+\ln Z_{u+v}-(u+v)(2u+v),\\
    Q_n&=s\ln n+K.
 \end{aligned}
$$
Here $Z_{u+v}=T\sum_{p\in\mathcal P}(M_p/(A_*p))
  \exp(-2(u+v)\ln(p/A_*)/T)$ with the same original prime set.
In particular Constant §6 gives $Z_{u+v}$ by replacing the
factor $1/u$ there by $1/(u+v)$.

The normalization and entropy calculations of §3 apply since
$L(p)=B+(2u+v)T+2Ty_p\ge B+(2u+v)T$,
$$
 W=(1+o(1)) A_* Z_{u+v}e^{-s(B+(2u+v)T)}/T=(1+o(1))K.
$$
The information identity becomes
$I=(1+s)L(p)+b_0-\ln F_p+\ln W$, still
$L(p)+\ln K+O(\ln B+|L(p)-B|/T)$.
Pointwise estimates of §2 have logarithmic error $o(K)$
for $k\le K$ since they only involve the number of selected
primes, and all bounds there improve with smaller $K$.
In the transfer and spacing estimates of §4 replace the
$kB$ in $D_+$ and the $-kB$ in the count by $kb_0$ and
$-kb_0$, respectively. Both errors are negligible since
$n\le N^{1/10}$.

For the small effective denominators $L(D)\le\ln n+K B^{1/4}$
repeat Constant §3. Necessarily $k=\omega(D)=O(K)$ by $p>P$.
The errors of its product estimate are $o(K)$ in the logarithm,
since there are at most $O(K)$ factors each costing $1+o(1)$
on the good prime set, and the polynomial cost in $m$ is
negligible. The non-main prime terms still cost $o(K)$ since
$A\asymp A_* Z_{u+v}$ and $A\exp(-s L(P))\asymp m e^{-vT}/T$, where $L(P)=2\ln P-b_0$
denotes the prime weight argument at $P$.
Products $D\ge N^{1/3}$ and stopped terms use Constant §4
and Profile §6. In the large product groups the bound
of §1 with the original $B$ applies. There
$2\ln D_0-kB\ge(1-o(1))\ln D_0$ by $p>P$.
Thus the normalized $L^2$ error after multiplication by
$\sqrt{n}$ remains exponentially small in $m$.

A refinement is needed for $D<N^{1/3}$ with $L(D)$ above
the threshold. Group by $k$ and $D_0\le D<2D_0$ as in §1,
and let $F$ denote the group sum. For two denominators
$D,D'$ the mean absolute product of their completed terms is
$$
    \ll\frac{(CY)^{2k}}{D_0^2}\frac1{\mathrm{lcm}(D,D')}.
$$
Indeed sum the coefficient bounds over all tuples of
residues, and each compatible pair of classes occurs with
probability $\ll 1/\mathrm{lcm}(D,D')$ by CRT. Hence
$$
 \|F\|_2^2\ll\frac{(CY)^{2k}}{D_0^2}\sum_D\frac1D
                                            \sum_{D'}\frac{(D,D')}{D'}.
$$

The inner sum is at most $\tau(D)\prod_{P<p\le N}(1+1/p)
=\exp(O(k+B))$ by summing over divisors of $D$.
The outer reciprocal sum is bounded by
$(CB)^k/k!\le\exp(-kb_0+O(k\ln B+K))$ using
$\ln K=b_0-\ln B$. Thus
$$
 \sqrt n\|F\|_2\le
   \exp\left(k(u+v)T-\tfrac12(2\ln D_0-kb_0-\ln n)
                                 +O(k\ln B+K)\right).
$$
Write $L_0=2\ln D_0-kb_0$, so that
$k\le(L_0+O(1))/(B+vT-O(1))$. The same negative slope
argument as in §1 finishes the upper bound.

The conclusions of §5 persist at these ranks with the new
$Q_n$, since halving the rank changes $v$ by
$O(1/(T\ln n))$, and one can enlarge $V$ by one.
Equation (1) also extends to the arrays of §6 with
$A_*=A$, $u=T^{-1}\ln(A/m)$ and $Z_{u+v}=1/(2(u+v))$.
Indeed the exceptional prime cost in Arrays §5 is at most
$m\exp(-(u+v)T+o(T))=o(K)$. The bounds on other primes use
the same value of $A\exp(-s L(P))$ as above. The scalar
bounds in the CRT estimate can use $O(AB)$ instead of $CY$,
adding only $O(k\ln B)$ in the exponent, and the multiplier
still costs $\exp(O(B^3))=\exp(o(\eta K))$.
