# Fourier energy beyond a polynomial number of coordinates

Use [Wiener §1](paired-intact-wiener.md#1-statement-and-intact-consequences)
on the original odd pairing, with any strict gap, legal step and
start. We estimate the energy left after deleting the largest
$s$ row Fourier coefficients of the omission. For $s$ between
two fixed powers of the row count $N$, the leading exponent is
$-1$, with a correction of order $1/\sqrt{\ln m}$. The next
term involves the small prime factors of the input arguments.

This gives two unconditional lower bounds for the **actual
intact lists** at consecutive starts. One uses just the energy
beyond rank $s$. The other uses the sum of those energies
through rank $s$ and works at every fixed polynomial rank.
Both leave room for agreement with the true omissions.

## 1. Estimates

Write $B=\ln m$, $b=\ln2$, $x=t+2rh$ and fix $u>0$. Use
$$
 \begin{gathered}
  j=\lfloor\log_2(X/(m\exp(u\sqrt B)))\rfloor,\quad
  Y=X2^{-j},\quad T_u=u\sqrt B+\tfrac12\ln B,\\
  a_j(t,r)=e(D_j(x)),\quad w_J(t,r)=e(D_j(x)-D_{j+J}(x)),\\
  \delta=\delta_J(t)=\min_{1\le l\le J,\ v=0,1}
        \{bl-\ln F_P(t+vG+j+l)\},\qquad H=\min(J,1+\delta).
 \end{gathered}
$$
Here $J$ can be any positive integer or $\infty$. At $u=1/4$
we have $j=L$, and $a_L,w_\infty$ give the original actual
and omitted units at frequency one, up to constant rotations
at either reference. For a row list $f$, set
$$
 \begin{aligned}
     \widehat f(a)&=\mathbb E_{N\le r<2N}f(r)e(-ar/N),\\
     E_s(f)&=\min_{|I|\le s}\sum_{a\notin I}|\widehat f(a)|^2,
       & R_s(f)&=\sum_{l=0}^{s-1} E_l(f) .
 \end{aligned}
$$
The coordinates are in $\mathbb Z/N\mathbb Z$ and $s$ is an
integer. Thus $E_s$ is the best squared error with $s$ Fourier
coordinates. If $c_1\ge\cdots\ge c_N$ are the magnitudes in
decreasing order, then $R_s(f)=\sum_{n=1}^N\min(s,n)c_n^2$.

Fix $0<\epsilon<1/2$. All implied constants can depend on
$u,\epsilon$. For $w=w_J^\nu$, $\nu=1,2$, uniformly in the
trial, the length $J$ and $N^\epsilon\le s\le N^{1-\epsilon}$,
$$
 \boxed{\displaystyle
    \frac{B}{2\ln s}\ln(s E_s(w))
           = T_u-\delta+O(1+\ln H),\qquad
    \frac{B}{2\ln s}\ln R_s(w)
           = T_u-\delta+O(1+\ln H).}                          \tag{1}
$$
Even the individual magnitudes in decreasing order satisfy
$$
        \frac{B}{\ln s}\ln(s c_s)
                         =T_u-\delta+O(1+\ln H).
$$
For the true omission, [Wiener §6](paired-intact-wiener.md#6-variation-over-the-scan)
gives $\delta_\infty\ll\sqrt{\ln B}$. In particular
$$
       E_s(w_\infty)=
          s^{-1+2u/\sqrt B+(\ln B+O(\sqrt{\ln B}))/B}.
$$

For the actual list write $f_t=a_j(t,\cdot)$. Then on the
same range of $s$,
$$
 \boxed{\displaystyle
   R_s(f_t)^2 R_s(f_{t+1})
        \ge s^{(2/B)(T_u-\delta_1(t)-O(1))}.}                 \tag{2}
$$
Thus at one of every two successive starts $R_s(f)$ is at
least $s^{(2u/3+o(1))/\sqrt B}$. This uses only the energy
profile through rank $s$, even for $s$ well above $N^{1/3}$.
For the individual tail we have
$$
 \boxed{\displaystyle
  E_s(f_t)+E_s(f_{t+1})\gg E_{s^3}(w_1^2)
       \ge s^{-3+(6/B)(T_u-\delta_1(t)-O(1))}}
                   \qquad(N^\epsilon\le s\le N^{(1-\epsilon)/3}).
                                                                  \tag{3}
$$
At a common start, two finite cutoffs satisfy
$$
 \begin{aligned}
 R_s(a_j)R_s(a_{j+J}) &\ge
        s^{(2/B)(T_u-\delta_J(t)-O(1+\ln H))}
                     &&(N^\epsilon\le s\le N^{1-\epsilon}),\\
 E_s(a_j)+E_s(a_{j+J})&\gg s^{-1}\sqrt{E_{s^2}(w_J)}
                     &&(N^\epsilon\le s\le N^{(1-\epsilon)/2}).
 \end{aligned}                                                  \tag{4}
$$
Under exact agreement $e(D_\infty(x))$ is constant across
the rows and (1) for $w_\infty$ must also hold for $f_t$.
We have no violation of these predictions.

## 2. An upper bound before ordering the coefficients

Set $A=Y e^{-\delta}$, $\eta=(T_u-\delta+\ln H)/B$ and
$1/p=1-\eta$. Since $\delta\le\ln B+O(1)$,
$\eta\sim u/\sqrt B$. We claim
$$
                  \|\widehat w\|_p\le \exp(O(m/B)) .           \tag{5}
$$
The norm on the frequency side uses counting measure.

Use the expansion in [Wiener §2](paired-intact-wiener.md#2-the-model-and-a-bound-for-all-numerators-at-one-denominator),
stopping when the product of selected primes first exceeds $N$.
A completed term on a class modulo $d\le N$ costs at most
$O((\ln N)^2)$ times its coefficient bound in Fourier $\ell^1$,
as there. Its Fourier $\ell^2$ cost is $O(d^{-1/2})$ times
the same bound by Parseval. Interpolation gives
$O((\ln N)^2)d^{-\eta}$ times the bound in Fourier $\ell^p$.
For a stopped term the support contains at most one row.
Its $\ell^p$ norm is bounded by its cost times $N^{-\eta}$,
hence by its cost times $d_{\rm prev}^{-\eta}$ with the final
selected prime removed from the product.

In the summation leading to Wiener (3) one can therefore
omit the factor $N^\eta$, since the norm estimates supply
precisely the inverse powers inserted there. Indeed
$$
  v_0=\sum_{q\le5X,\ q\nmid 2h}\rho_q q^{-\eta}
      \ll \frac{e^{-\eta B}}{\eta B},\qquad
  v_0\sum_\alpha y_\alpha\ll v_0 H A\ll m/B
$$
with $q$ prime, $\rho_q=-\ln(1-1/q)$ and $y_\alpha$
the coefficient bounds of Wiener. The sum of costs is thus
$m^{O(1)}\exp(O(m/B))$. The discarded geometric tail costs
$o(1)$ even in Fourier $\ell^1$. This proves (5).

The $n$th largest magnitude is at most
$n^{-1/p}\exp(O(m/B))$. Summing the squares above rank $s$
gives $E_s(w)\ll s^{-1+2\eta}\exp(O(m/B))$. Summing with
weights $\min(s,n)$ gives
$R_s(w)\ll\eta^{-1}s^{2\eta}\exp(O(m/B))$.
These are the upper bounds in (1). Since $R_s\ge s E_s$,
it remains to prove the first lower bound.

## 3. Many separated tests after smoothing

We use smoothed tests at rational frequencies so that deleting
$s$ grid coordinates has little effect away from those coordinates.
On $\mathbb Z$ let $g$ be the convolution of the indicator of
$[0,\lfloor N/2\rfloor)$ with $m$ copies of uniform probability
on $[0,\lfloor N/(4m)\rfloor)$. It is supported in $[0,N)$,
with supremum at most one, mean $1/2+o(1)$ there and total
variation at most two. By geometric summation
$$
    |\mathbb E_{0\le n<N} g(n)e(-\xi n)|
        \le \min\left(1,\frac{C m}{N\|\xi\|}\right)^m.          \tag{6}
$$
Here $\|\xi\|$ is distance to the nearest integer. Set
$T_f(\xi)=\mathbb E_r g(r-N)f(r)e(-\xi r)$.

Use $L_*=\lfloor\sqrt B\rfloor$ dyadic prime intervals
$[Q_i,2Q_i)$ with $Q_i=Y B^3 2^i$ and $0\le i<L_*$.
Choose the distinguished label $\alpha_0$ attaining $\delta$
as in [Wiener §4](paired-intact-wiener.md). Conjugate the
unit if necessary so that the distinguished coefficient has
$A_0=c_{\alpha_0}(N)\asymp A$ positive. This preserves $E_s$
and $R_s$. Exclude primes dividing $2h$ or a difference
between this argument and a distinct label of the first
$\lceil100B\rceil$ slots. The differences are nonzero by
legality. Their total logarithmic size $O(Bm)$ excludes only
$O(m)$ primes, leaving $\asymp Q_i/B$ choices per interval.

Choose $k_i$ primes from interval $i$, where
$\sum_i k_i=k$, $|k_i-k/L_*|\le1$. Here $k\asymp m/B$ is
specified below. Let $\mathcal D$ consist of all such products.
Put
$$
 \begin{gathered}
    d_*=\ln Y+3\ln B+\tfrac12(L_*-1)\ln2,\qquad D_*=\exp(kd_*),\\
    n_* =d_*-\ln B-\ln(k/L_*),\qquad M_* = A^k/D_* .
 \end{gathered}
$$
For every $D\in\mathcal D$,
$$
     D=D_*\exp(O(k)),\qquad
     |\mathcal D|=\exp(k n_*+O(k)).                            \tag{7}
$$
Indeed rounding the $k_i$ in the weighted sum of $\ln Q_i$
costs $O(L_*^2)$ since their sum is fixed. Use
$\ln\binom ab=b\ln(a/b)+O(b)$ for $1\le b\le a/2$
in the product of binomial counts.

Suppose $|\mathcal D|D_*\le N^{1-\epsilon/2}$.
Write $C(a/D)$ for the primitive model coefficient
$[g(\lfloor r\rfloor-N)\widehat W_r(a/D)]$ in the integral
notation of Wiener §2. Then
$$
 \begin{aligned}
    \sum_{a\bmod D}^* |T_w(a/D)-C(a/D)|
                         &\le D N^{-1+o(1)},\\
    \sum_{a\bmod D}^* |C(a/D)|&\ge M_*\exp(-O(k)),\\
    \max_{a\bmod D}^* |C(a/D)|&\le
                  D_*^{-1} M_*\exp(O(k(1+\ln H))).              \tag{8}
 \end{aligned}
$$
For the first line the proof of Wiener (4) applies with the
bounded-variation factor $g$. For the second, repeat the mixed
difference in Wiener §§3–4, retaining the product
$\prod_{q\mid D}(A_0/q)$ over primes in Wiener (7). Indeed
$k=o(A_0)$, $k\to\infty$ and $\max_{q\mid D} A_0/q=o(1)$.
Suppressing the chosen primes costs $O(kY/Q_0^2)=o(1)$,
and the other labels affected by forcing the hits lie past
the first $\lceil100B\rceil$ slots. The smoothing preserves
the bound away from zero on the model mean used in Wiener §4.
It has mean $1/2+o(1)$, and the model unit varies uniformly
by $O(YNh/X)=o(1)$ with the affine parameter $r$ at fixed
prime residues. Thus the same proof gives
$(c A_0)^k/D\ge M_*\exp(-O(k))$. For the last line, use
the coefficient bound from Wiener §5 with total scale
$O(H A)$ in place of $O(Y)$. It gives the upper bound
$D^{-1}\prod_{q\mid D}\rho_q\,(C H A+k)^k$, as needed.

Discard all primitive fractions within $1/N$ of a different
one from another chosen denominator. The number discarded
per $D$ is $O(D\sum_{D'}D'/N)$ by the gcd count of Wiener §5,
so the loss is negligible by (7)–(8). Indeed
$M_*=N^{-o(1)}$, $\exp(O(k(1+\ln H)))=N^{o(1)}$ and
$\sum_{D'} D'/N\le N^{-\epsilon/2+o(1)}$.
The remaining tests are separated by $1/N$ on the circle.
We obtain a set $\mathcal T$ of cardinality at most
$|\mathcal D|D_*\exp(O(k))$, with
$$
      \sum_{\xi\in\mathcal T}|T_w(\xi)|
                       \ge |\mathcal D|M_*\exp(-O(k)).          \tag{9}
$$

## 4. Deleting the best cyclic coordinates

Choose $k$ so that
$$
    \ln(|\mathcal D|D_*)\ge\ln s+C_0k(1+\ln H)
$$
for a sufficiently large fixed $C_0$. More explicitly,
for $k\asymp m/B$, (7) gives
$$
 \ln(|\mathcal D|D_*)=
  k\left(B+(2u+\ln2)\sqrt B+\tfrac{13}2\ln B+O(1)\right).
$$
Take
$$
 k=\left\lceil
  \frac{\ln s}{B+(2u+\ln2)\sqrt B+\tfrac{13}2\ln B
                                 -2C_0(1+\ln H)}
     \right\rceil .
$$
The required lower bound follows for large $C_0$, and
$$
  |\mathcal D|D_*\le s\exp(O(k(1+\ln H)))\le N^{1-\epsilon/2}.
$$

For any set $I$ of at most $s$ grid frequencies,
discard from $\mathcal T$ the tests within $m^2/N$ of any
$a/N$ in $I$. Separation removes $O(sm^2)$ tests. By
the last line of (8) and the lower bound on $|\mathcal D|D_*$
this costs less than half the right side of (9), using also
the total transfer error in the first line of (8).
For the remaining tests replace $w$ by the residual $w'$
after deleting $I$. This costs negligibly by (6) and
$\|w\|_A\le\sqrt N$, since $(C/m)^m$ beats every power of $N$.

The bound
$\sum_{\xi\in\mathcal T}|T_{w'}(\xi)|^2\ll\|w'\|_2^2$
follows by separation, where row norms use probability measure.
Indeed on the disjoint arcs of length $1/N$ about these tests,
$$
 |F(\xi)|^2\le 2N\int_{\rm arc}|F|^2
                  +2N^{-1}\int_{\rm arc}|F'|^2
$$
by integrating the fundamental theorem of calculus from points
of the arc and applying Cauchy. For $F=T_{w'}$ use Parseval
after summing, since all its frequencies are at most $2N$
in absolute value. Cauchy in (9) therefore gives
$$
 E_s(w)\gg
       \frac{(|\mathcal D|M_*)^2}{|\mathcal D|D_*}
                               \exp(-O(k)).
$$
Now
$$
 \ln(|\mathcal D|M_*)=k(T_u-\delta+O(1)),\qquad
 k=\frac{\ln s}B\left(1+O(1/\sqrt B)\right).
$$
These formulas give the lower bound in (1).

To obtain the individual assertion about $c_s$, the upper bound
follows directly from (5). For the lower bound use (1) with
$\epsilon/2$ and
$$
      s'=\left\lceil s^{1+C(1+\ln H)/B}\right\rceil .
$$
For sufficiently large fixed $C$ this gives
$E_{s'}(w)\le E_s(w)/2$. Indeed the common exponent in (1)
is $-1+o(1)$ with errors bounded by a fixed multiple of
$(1+\ln H)/B$. Thus $s' c_s^2\ge E_s(w)-E_{s'}(w)$ gives
the desired lower bound.

## 5. Lower bounds for the actual units

For the cumulative bounds we use one approximation cost at
each rank. With $\|g\|_A=\|\widehat g\|_1$, put
$$
   K_s(f)=\inf_g\big(\|g\|_A+\sqrt s\,\|f-g\|_2\big).
$$
This is the usual $K$-functional of the Fourier coefficient
vector for $(\ell^1,\ell^2)$ at parameter $\sqrt s$. We have
$$
       \sqrt{R_s(f)}\le K_s(f)
                    \le (1+\sqrt{1+\ln s})\sqrt{R_s(f)}.       \tag{10}
$$
Indeed $\sqrt{R_s(f)/s}$ is Lipschitz with constant one in
the row norm by the same fact for each $\sqrt{E_l(f)}$ and
the triangle inequality for the Euclidean norm of their list.
Also, writing $c_n(g)$ for the sorted Fourier magnitudes of $g$,
$$
 R_s(g)\le\sum_n n c_n(g)^2
      \le\sum_n c_n(g)\sum_{i\le n}c_i(g)\le\|g\|_A^2.
$$
This proves the first inequality. For the second,
take $g$ to be the best $s$-term approximant and use
$\sum_{n\le s} c_n\le\sqrt{(1+\ln s)R_s(f)}$ by Cauchy.

For unit-valued $f_1,f_2$ the key property is
$$
                    K_s(f_1 f_2)\le K_s(f_1)K_s(f_2).          \tag{11}
$$
In fact for two candidate lists $g_i$ put $A_i=\|g_i\|_A$
and $d_i=\sqrt s\,\|f_i-g_i\|_2$. We have $A_2+d_2\ge1$
by the triangle inequality and Parseval. Use $g_1 g_2$ to
approximate the product. Its Wiener norm is at most $A_1 A_2$
by convolution, and $\|g_1\|_\infty\le A_1$. Thus
$$
 K_s(f_1 f_2)\le A_1 A_2+d_1+A_1 d_2
                              \le(A_1+d_1)(A_2+d_2).
$$
Taking infima proves (11).

By the identity in Wiener §1,
$w_1^2=f_t^2\overline{f_{t+1}}$ and
$w_J=a_j\overline{a_{j+J}}$. All costs are unchanged under
conjugation. Equations (10)–(11) give in particular
$$
   R_s(w_1^2)\ll (1+\ln s)^3 R_s(f_t)^2 R_s(f_{t+1}).
$$
This estimates the square at the same rank as both actual
lists. By (1) the logarithmic cost is absorbed in the $O(1)$
term in (2). The two-factor argument gives the first part of (4).

For the individual tail in (3), let $F,G'$ be best $s$-term
approximants to $f_t,f_{t+1}$, with $d$ the larger of their
normalized $L^2$ errors. We use
$$
                         \|F\|_\infty\le1+2sd.
$$
Indeed $|F|^2-1$ has Fourier support of size at most $s^2+1$
and $L^2$ norm at most $(1+\|F\|_\infty)d$. By Cauchy
its supremum is at most $2s$ times this bound. Evaluating at
the maximum and dividing by $1+\|F\|_\infty$ proves the claim.
The same holds for $G'$.

If $sd>1$ then (3) follows from (1), since
$E_{s^3}(w_1^2)\le s^{-3+o(1)}$. Otherwise the two approximants
have supremum at most three, so $F^2\overline{G'}$ approximates
$w_1^2$ with $L^2$ error $O(d)$ by telescoping. This product
uses at most $s^3$ Fourier coordinates, proving (3).

For the second line of (4) define $d$ likewise for the two
cutoffs. Telescoping with the general supremum bound gives
$\sqrt{E_{s^2}(w_J)}\ll d+sd^2$. Since by (1) the left side
exceeds $1/s$ for large scales, $sd\gg1$, and the bound follows.

## 6. Signed comparison with the omission

For any fixed finite list of $u>0$ one can test the measured
energy at every integer rank $N^\epsilon\le s\le N^{1-\epsilon}$.
Given $u,s,t$, use an interval $I_{u,s,t}$ of possible values
for $\sqrt{E_s(w_\infty)}$ from (1), with sufficiently large
fixed constants in the error. Define
$$
    R(t)=\max_{u,s}\operatorname{dist}
              \left(\sqrt{E_s(a_j)}, I_{u,s,t}\right)^2 .
$$
One can include the analogous tests for $c_s$, since sorting
absolute values is Lipschitz with constant one in the supremum
norm and this norm of the Fourier transform is bounded by the
row norm. The same applies to $\sqrt{R_s(a_j)/s}$
and $\sqrt{R_s(w_\infty)/s}$ by §5.

With the original gains at $L$ and the normalized weight of
[Cosine Loss](paired-intact-cosine-loss.md), at all large scales
$$
       \left\langle\frac{g_0+g_1}2\right\rangle_\omega
                    \ge .242275\langle R\rangle
                              -O(\exp(-X^{.05})).
$$
In fact $a_j\overline{w_\infty}=e(D_\infty(x))$ for every cut.
The squared distance of $a_j$ from $w_\infty$ rotated by the
reference unit $e(D_\infty(t+ih))$ is $2V_i(t)$ in the notation
of Cosine Loss. The statistics are unchanged by that rotation,
so $R(t)\le 2V_i(t)$ for both $i$. Apply the normalized form
of Cosine Loss (1) with its central plateau. The error follows
from $X/(Nh)=X^{.2-.1/\ln2+o(1)}$.

A fixed-factor violation of either energy bound at even one
point on the central plateau would thus detect strict gain.
The actual lower bounds in §1 do not force such a violation.
