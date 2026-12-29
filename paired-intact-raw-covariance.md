# First-harmonic covariance when a prime enters the sieve

At a bit boundary where a new prime enters, small gains on
the lower scale force small conditional first harmonics of
the two raw odd-pair readings on the upper scale. If the
upper gains are small too, the two actual readings must be
strongly correlated, while their omissions have negligible
covariance. This applies to **every** choice of the two
legal step primes. It also allows a report of individual
proper-divisor hits in one narrow band just below $\sqrt X$.

The original comparison takes the difference of these two
readings on the same row. High covariance permits that
difference to agree with its omission. The result does
not prove irrationality.

## 1. Statement

Use [Disjoint](paired-disjoint.md) at consecutive scales
$$
         m=10p,\qquad X_+=X=2^{m-1},\qquad X_-=X-1,
$$
where $p$ tends to infinity through primes. Write $m_+=m$,
$m_-=m-1$, $B=\ln m$. Use a common strict gap $G$ legal
on both scales with $p\nmid G$. For $s\in\{-,+\}$ let
$$
 \begin{aligned}
 \Pi_s&=\prod_{\ell\le m_s/10}\ell,\qquad h_s=2q_s\Pi_s,
       &N_s&=\lfloor X_s^{.8}\rfloor,\\
 V_s(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi_s)=1}}\varphi(d),
       &Z_{s,k}(y)&=\sum_{n=1}^k2^{-n}\Delta_G V_s(y+n),\\
 D_{s,k}(y)&=\Delta_{h_s}Z_{s,k}(y),
       &L_s&=\left\lfloor\log_2\frac{X_s}
                    {m_s\exp(\sqrt{\ln m_s}/4)}\right\rfloor .
 \end{aligned}
$$
Products are over primes and $\Delta_a f(y)=f(y+a)-f(y)$.
Choose each legal step prime $q_s\in[m_s^3,2m_s^3]$
independently, so $q_s\nmid G+n$ for $|n|\le3m_s$.

Take the consecutive scan $t=3n-3+j$ with $4\mid n$,
$.852X_s\le n\le .878X_s$ and $0\le j\le11$. Use the
central taper of [Charge §1](paired-intact-charge.md#1-statement),
with plateau $[2.557X_s,2.633X_s]$, writing $\bar f$ for
its average and $[f]_\omega=\overline{\omega f}/\bar\omega$.
Use uniform rows $N_s\le r<2N_s$.
For each original reference $i=0,1$ set
$$
 \begin{aligned}
 A_{s,i}&=D_{s,L_s}(t+2rh_s)-D_{s,m_s}(t+ih_s),\\
 Y_{s,i}&=D_{s,\infty}(t+2rh_s)-D_{s,\infty}(t+ih_s),
            \qquad U_{s,i}=A_{s,i}-Y_{s,i},\\
 H_{s,i}(t)&=\mathbb E_r\|Y_{s,i}\|,\qquad
       \eta_s=\min_i\bar H_{s,i},\\
 g_{s,i}(t)&=\mathbb E_r\Re\big(e(U_{s,i})-e(A_{s,i})\big).
 \end{aligned}
$$
Here $e(y)=\exp(2\pi\mathrm i y)$ and $\|y\|$ denotes
distance to the nearest integer. By
[Four Advances](paired-intact-four-advances.md),
$[g_{s,i}]_\omega\ge2.57\bar H_{s,i}-o(1)$
with one bounded positive weight at each scale.

At the upper scale put $x=t+2rh_+$. Our two actual readings
and their omissions are
$$
   P_j=Z_{+,L_+}(x+jh_+),\qquad
   O_j=P_j-Z_{+,\infty}(x+jh_+),\qquad j=0,1 .
$$
Thus $P_1-P_0$ is exactly the finite remote difference.
In addition to $t$, give a report $\mathcal T$ of
divisibilities by primes through $m^6$ at the four remote
columns in slots $L_++1,\ldots,L_++\lceil10B\rceil$.
It may include $r$ modulo any prescribed $X^{o(1)}$ integer.

Optionally give the full list of eligible summands in
all four remote columns and slots $1,\ldots,L_+$ whose
divisor $v$ satisfies
$$
        D\le v\le D(1+c B/m),\qquad D=\sqrt X\exp(-B^4).
$$
Record the column, slot and $v$. Use fixed $c>0$ or
put $c=0$ when this list is absent.

For any pair of readings $F=(F_0,F_1)$ define
$$
 K(F)=\mathbb E(e(F_1-F_0)\mid t,\mathcal T)-
    \mathbb E(e(F_1)\mid t,\mathcal T)
                \overline{\mathbb E(e(F_0)\mid t,\mathcal T)} .
$$
The bar on a complex factor denotes conjugation. Write
$\langle\cdot\rangle$ for tapered expectation over starts
and rows. Set $\rho=\exp(-1/(8\ln2))$,
$\lambda_d=4d e^{-\gamma_E}c$ with Euler's constant
$\gamma_E$, and for any fixed integer $d\ge2$ put
$$
    b_d=1/d+\lambda_d^2+
                  4\pi\frac{\lfloor d^2/4\rfloor}{d}\eta_- .
$$

**Theorem.** Uniformly over the indicated legal trials,
$$
 \boxed{\begin{aligned}
  \langle|\mathbb E(e(P_j)\mid t,\mathcal T)|^2\rangle
       &\le b_d+o(1) \qquad(j=0,1),\\
  \langle|K(P)|\rangle &\ge1-b_d-2\pi\eta_+-o(1),\\
  \langle|K(O)|\rangle &=o(1).
 \end{aligned}}                                                  \tag{1}
$$
Translating $P_0,P_1$ by turns known from the start and
report preserves both moduli in (1). In
particular one may omit any report-selected subset of
the listed summands in this test. All gains still use
the untouched difference.

With only $t$ given, (1) holds with $\rho$ in place of
$1$ and $c=0$. A signed version uses the original finite
reference $D_i^*=D_{+,m}(t+ih_+)$.

With or without the report, for each reference separately,
$$
 \boxed{\displaystyle
 S_i=\langle\Re(e(-D_i^*)K(P))\rangle
       \ge\rho-b_d-\min(\bar g_{+,i},\,2\pi\bar H_{+,i})-o(1).}   \tag{2}
$$
The corresponding omission score is $o(1)$.

For example take $d=4$ and $0\le c\le .01$. Either both
weighted gains exceed $.05$ at **every** legal lower
step, or the following hold for **each** legal upper
step.

* Both upper weighted gains exceed $.05$, or the mean
  absolute covariance of the actual readings exceeds
  the omission counterpart by more than $.37$ with
  the report and $.21$ with only the start given.
* For each upper reference the ordinary tapered gain
  exceeds $.05$ or the signed covariance score exceeds
  its omission counterpart by more than $.28$.

Indeed in the second case $\eta_-\le .05/2.57+o(1)$,
giving $b_4\le .503+o(1)$ and $b_4\le .495+o(1)$ without
the band. If a lower weighted gain tends to zero, take
$d$ arbitrarily large after the scale limit with $c=0$.
The first line of (1) then tends to zero.

The gap condition $p\nmid G$ loses only $o(1)$ proportion
in any common family satisfying the sumset assertion of
[Fixed Linear §1](paired-intact-fixed-linear.md) at the
upper scale. Otherwise bounded signed sums of multiples
of $p$ would include a positive integer $m^{o(1)}<p$.
For instance take the retained pairs of Fixed Linear §§2,6
at the first scale $X$ of the upper bit range. Their gaps
are $o(X)$ with $G/m^{1.08}\to\infty$.
The required gap modulus at $X-1$ divides the one at $X$.
The same centers in $[2.45X,2.65X]$ and pairing depths
in $[1.01X,1.02X]$ work at $X-1$ by the inequalities of
[the two-position scan](mobius-digit.md#1-the-two-positions).
In particular the shifted depths are at least
$(1.01+3\cdot.85-2.65)X-O(1)$, above the original
visibility bound $.9X+2$.

## 2. Aligned rows and the change of sieve

Write
$$
       a=\frac{p q_+}{(p q_+,q_-)},\quad
       b=\frac{q_-}{(p q_+,q_-)},\quad M=\lfloor N_-/a\rfloor,
       \qquad H=2h_- a=2h_+ b .
$$
Use $0\le u<M$ uniform and rows
$$
       r_-=N_-+v+a u,\qquad
       r_+=N_++w bM+z+b u,
$$
with independent uniform integers $0\le v<a$, $0\le z<b$,
$0\le w<\lfloor N_+/(bM)\rfloor$. Each marginal row law
agrees with its original law up to $O(1/p)$ total variation
since $b/a\asymp1/p$. Subtract twice the corresponding
step times each row's constant part from a common start
$t$ to form starts $t_s$. The common physical origin is
$x=t+Hu$. The shifts of starts cost $o(1)$ in total
variation since $N_s h_s\le X^{.95}$ and the central
taper is within $o(1)$ of the uniform law on its plateau.
This still holds with any fixed number of additional
shifts by either step. Boundary losses are negligible
for every bounded test used below.

Use $j=0,\ldots,d-1$ and the upper reports at
$t_++jh_-$. Let $F(y)=\prod_{\ell<p,\ \ell\mid y}(1-1/\ell)$.
By [Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$V_+(y)-V_-(y)$ vanishes off multiples of $p$ and
otherwise equals $-(y/p)F(y)+\mathbf1_{(y,\Pi_-)=1}$.

Consequently
$$
 Z_{+,\infty}(x+jh_-)-Z_{-,\infty}(x+jh_-)
       =B_j(t)u+C_j(t),\qquad
 B_j=-\frac Hp\sum_{n\ge1}2^{-n}
           \Delta_G(\mathbf1_{p\mid y}F(y))_{y=t+jh_-+n}.        \tag{3}
$$
All divisibilities here are fixed along the aligned row.

**Separation.** Except at $o(X)$ starts, simultaneously
for distinct $j,k$ in the list,
$$
        \|l(B_j-B_k)\|>X^{-.40}
                            \qquad(1\le l\le X^{.01}).           \tag{4}
$$

Truncate (3) at $m$, at cost $O(X^{-.84})$ even after
multiplication by $l$, since $H/p=X^{.1/\ln2+o(1)}$.
The truncated slopes depend only on $t\bmod\Pi_+$,
so we may use independent uniform prime residues, at
negligible rounding cost. Fix $t$ modulo $p$ and two.
For a given pair $j,k$ there remain forty labels
$$
        t+i h_-+n+\epsilon G,\qquad
        i\in\{j,k\},\quad\epsilon\in\{0,1\},\quad 1\le n\le m
$$
divisible by $p$. Their $n$ indices are distinct on
each side $\epsilon$.

Consider primes $\exp(B^{.95})<z'<\sqrt p$.
Discard those dividing any nonzero difference of indices
or any nonzero difference of two differences. This costs
$o(1)$ in reciprocal mass by the bounded number of
integers of size at most $2m$. Since $z'\mid h_-$, the
only remaining possible collisions of labels modulo
$z'$ are across sides with $z'\mid G+e$, $e=n_1-n_0$.

There is at most one such difference $e$ per prime.
Partition by this difference or absence of collisions.
One class has divergent reciprocal mass by Mertens.
Except on a set of probability $o(1)$ every label has
a prime hit from that class.

Choose a target label with $.18m\le n\le .39m$.
If the class has collisions then every collision has
the same coordinate difference $i_1-i_0$, since
$(i_1-i_0)h_-\equiv-G-e\bmod p$.
For nonzero difference choose side zero and the extreme
coordinate for which adding the difference exits $\{j,k\}$.
Thus the target is isolated. For zero difference,
$e\ne0$ by $p\nmid G$. Choose the earlier side so any
companion is later in that same coordinate. When $|e|=1$
choose the target argument odd, possible since the range
contains two representatives of its class modulo $p$.
Without collisions any target works.

At a failure of (4) erase the least such prime hit at the
target by replacing its residue uniformly with one missing
all labels. At a fixed output the possible original truncated
differences have form $B_*+C/z'$, where $B_*$ is the output
difference. Up to sign $C$ equals $(H/p)2^{-n}$ times
the output factor $F$ at the target, or times
$F(y)-2^{-|e|}F(y')$ at the target and its companion.
These factors are independent of the candidate erased prime.
For $|e|\ge B$ the difference has magnitude $\gg1/B$
by Mertens. Otherwise it cannot vanish since equality
would require identical odd prime supports by the largest
prime in the symmetric difference. The factor at two cannot
give the required ratio, by the parity choice for $|e|=1$.
The denominator divides $2^{|e|}\Pi_-$ in this last case.

Thus $X^{-.392}<|C|<X^{-.034}$ for large $m$.
The candidates are separated by more than $X^{-.395}$,
yet their interval meets at most one $2X^{-.40}$
neighborhood of a rational of denominator at most
$X^{.01}$. Failure of (4) requires such a neighborhood,
so at most one erased prime works. Its original residue
was prescribed, and there were at least $z'-40$ choices
for its replacement. The total incoming mass at this
output is at most $2\exp(-B^{.95})$ times its uniform
mass. Summing proves (4).

## 3. Orthogonality with one prescribed hit

Give a basic report $\mathcal R$ of the starts, alignment
indices and all $d$ translated upper reports without
their literal lists. These determine the corresponding
omissions to $o(1)$ uniformly. Indeed freeze sizes at
the start, use the product formula of Disjoint (2)
with the recorded primes and discard the remaining slots,
at total cost
$$
       O\big(X2^{-L_+}(N_+h_+/X+m^{-5}+2^{-10B})\big)=o(1).
$$
One may drop the bounded coprimality term at this depth.

Let $\mathcal L$ be the union of all the translated literal
lists, merging identical physical addresses. A mark is a
slot offset from $x$ and a qualifying divisor at that offset.
Only these two fields are included per mark.
For $\alpha=B_j-B_k$, $j\ne k$, we claim
$$
 \begin{aligned}
    \mathbb E f(\mathcal R)e(\alpha u)&=o(1),\\
    \mathbb E\sum_{\ell\in\mathcal L}
                 f_\ell(\mathcal R)e(\alpha u)&=o(1) .          \tag{5}
 \end{aligned}
$$
Here tests are arbitrary of modulus at most one, with a
different test for each candidate mark. The expectation
uses the aligned sample of §2. With $T=|\mathcal L|$,
[Literal Incidence (1)](paired-intact-literal-incidence.md)
gives
$$
         \mathbb E T=O_{d,c}(1),\qquad
         \mathbb E T(T-1)\le\lambda_d^2+o(1),                  \tag{6}
$$
by fixing the row and using at most $4dm$ distinct inputs.
Hence starts exceptional in (4) can be dropped even in
the second line of (5) by Cauchy.

Here are the row-count details. For a fixed good start
and alignment indices, the direct row disclosures specify congruences
of modulus $X^{o(1)}$. On any progression under consideration
expand each bounded test in mixed differences of the terminal
hit indicators at distinct primes, first fixing primes where
the hits are constant and merging coincident residues. There
are $O_d(B)$ labels. Keep terms up to $K=\lceil B^3\rceil$
primes. On a row with $Z$ hitting primes the error is zero
for $Z\le K$ and at most $2\cdot3^K\binom ZK$ otherwise,
by grouping terms of the inclusion-exclusion expansion.
In the independent residue model the mean error is at most
$2(3C_d B)^K/K!=o(1)$ by Mertens. Both the expansion
and this majorant use progression indicators with total
coefficient cost $\exp(O_d(B^4))$, by choosing the primes,
labels and signs. Thus on any progression of length
$\ge X^{.27}$ the same error estimate holds by CRT with
one rounding per term. The absolute error bound still
applies after multiplying by $e(\alpha u)$.

For the first line of (5) all resulting moduli are
$X^{o(1)}$, as is the number and coefficient cost of
the terms. Geometric summation using (4) costs
$O(X^{.40})$ per term, absorbed by $M=X^{.8+o(1)}$.

For the second line write $v$ for the literal divisor,
$g=(v,H)$ and $v'=v/g$. The case $g>X^{.001}$ costs
$o(1)$ in total by averaging first over $t$ at each row.
Indeed the hit probability is $O(1/v)$ and
$$
     \sum_{\substack{g\mid H\\g>X^{.001}}}
            \sum_{\substack{v\asymp D\\g\mid v}}1/v
           \ll \tau(H)(X^{-.001}+1/D)=X^{-.001+o(1)}
$$
before summing over slots. Here $\tau$ denotes divisor count.

For smaller $g$, divisibility of an input by $v$ specifies
at most one class of $u\bmod v'$. In this class the quotient
has step $H/g$. Its coprimality to $\Pi_+$ is determined
by refining modulo $g$ in the progression index, since any
prime of $\Pi_+$ missing from $H/g$ divides $g$.
After these restrictions and the direct disclosures the
progressions still have length $X^{.3+o(1)}$ or longer.
The summed truncation errors are negligible by $\mathbb E T$
in (6). The retained terms have modulus $v' l$ with
$l\le gX^{o(1)}$ and total coefficient cost $\le gX^{o(1)}$
per candidate mark, including all refinements.

For each $g\le X^{.001}$ and $l\le X^{.002}$, at most
$$
              O\big((D/g)X^{-.004}\big)
$$
integers $v'\asymp D/g$ satisfy
$\|\alpha l v'\|\le X^{-.004}$. Indeed apply Erdős–Turán
through $\lfloor X^{.005}\rfloor$ on this interval, using
(4) to bound each exponential sum by $O(X^{.40})$.

For any $v'$ exceptional for some such $l$, bound the
original term by its divisibility probability $O(g/D)$
at this start. Summing over $g\mid H$, $l$ and slots costs
$X^{-.002+o(1)}$. For all other candidates the geometric
sum at every retained term costs $O(X^{.004})$. The
normalized total is
$\ll M^{-1}m D X^{.001+.004+o(1)}=o(1)$.
This proves (5).

## 4. Projection and the original signs

Write $z_j=e(B_j u)$. For any unit random variable $W$ on
the aligned sample we have
$$
    \frac1d\sum_{j<d}
       \mathbb E|\mathbb E(W z_j\mid\mathcal R,\mathcal L)|^2
                    \le1/d+\lambda_d^2+o(1).                  \tag{7}
$$
Indeed choose a unit vector $v$ in the direction of the
conditional mean vector, arbitrarily at zero. The left
side is at most $\mathbb E|v^*z|^2/d$ by Cauchy. Extend
the choice of $v$ to all reports. For
$f(\mathcal L)=|v(\mathcal R,\mathcal L)^*z|^2/d\in[0,1]$
use
$$
           f(\varnothing)+\sum_{\ell\in\mathcal L}
                        \big(f(\{\ell\})-f(\varnothing)\big).
$$
This agrees with $f$ for $T\le1$. For $T\ge2$ the
absolute error is at most $T\le T(T-1)$ since there
are $T$ positive and $T$ negative terms in the difference.
On expanding the squares, each diagonal sum is $1/d$,
and the off-diagonal terms have mean $o(1)$ by (5).
Use (6) to obtain (7).

Take $j_0=\lfloor d/2\rfloor$ and
$W=e(Z_{-,\infty}(x+j_0 h_-))$. Telescope the lower
differences from $j_0$ to $j$ at step $h_-$. Use the
lower reference realizing $\eta_-$, at each corresponding
translated lower start. By row alignment, replacing
each complete lower difference by that reference costs
$\eta_-+o(1)$ in mean circular error. The references
are known from the starts. Thus by (3) the finite upper
unit $e(P_0)$ at translated start $t_++jh_-$ differs
from $Wz_j$ times a known rotation by mean chord at most
$2\pi |j-j_0|\eta_-+o(1)$, using also the recorded tail.
The mean error in a squared modulus of a conditional mean
is at most twice this cost. Drop the extra conditioning
for each translated start separately by Jensen. The
mean squared conditional modulus is stable under the
$o(1)$ total variation in §2, since for $|Z|=1$ and
data $R$ it equals
$$
      \sup_{|f|\le1}\mathbb E\big(2\Re(Z\overline{f(R)})
                                              -|f(R)|^2\big).
$$
Average over $j$ and use
$\sum_{j<d}|j-j_0|=\lfloor d^2/4\rfloor$ in (7).
This gives (1) for $P_0$. For $P_1$ translate the
common origin and lower telescope by $h_+$, keeping
the upper reports at their original starts. Equation (4)
applies to the translated slopes and (5) allows exactly
the same reports. This proves the other marginal bound.

The product of the two conditional means costs at most
$b_d+o(1)$ in mean modulus by Cauchy. The mixed unit
$e(P_1-P_0)$ is within mean chord $2\pi\eta_++o(1)$ of
a known unit by the complete upper reference and reported
omissions. This gives (1), since $e(O_j)$ itself is known
up to $o(1)$. For (2) the first term of $S_i$ equals the
original observed cosine mean. Adding $\bar g_{+,i}$
replaces it by the omission cosine mean $\rho+o(1)$
by [Poisson (1)](paired-poisson.md) and the uniform
$O(1/B)$ reference tail from Disjoint (5). Also
$\bar g_{+,i}\le2\pi\bar H_{+,i}$ by the chord bound.
Without a report the marginal bounds follow by Jensen,
and this same comparison gives the required
lower bound on the mean modulus of the mixed conditional
mean by choosing the minimizing reference.

Finally, given just the start, the two omission units
have covariance $o(1)$ by the independent-prime argument
of [Poisson §§2–3](paired-poisson.md). Explicitly, in
the first $O(\sqrt B)$ future slots there one keeps
primes between $mB^2$ and $m\exp(2\sqrt B)$ after
removing all divisors of differences of distinct labels.
All these removals have $o(1)$ error for each unit as
there. CRT gives the exclusive single-hit model at each
prime, independently across primes. Replacing the
$O(\sqrt B)$ labels at each prime $\ell$ by independent
Bernoulli variables of parameter $1/\ell$ costs total
variation $O(B\sum_{\ell>mB^2}\ell^{-2})=o(1)$.
The two halves now use disjoint variables. This proves
the no-report assertion and completes the comparison.
