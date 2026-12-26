# One proper divisor on every row

In one of the four remote lists remove **exactly one** actual
summand on every row. Use one ordering of the divisor indices
for the entire scale. The resulting signed angle, and the signed
angle minus its omitted part, are equidistributed on the full
progression at **every start**. This is true even given a
prescribed record of nearly all the bits needed to specify the
row. The removed term itself has the same equidistribution
property. Its entire subsequent contribution in this list is
doubly exponentially small in the bit length.

The [fixed set result](paired-single-divisor.md) removes a
common set of divisor indices everywhere and gets a positive
proportion of rows with exactly one deletion. Here the ordering
is common and each list removes just its first eligible divisor
in that ordering. The deleted index can depend on the list.
The remaining and deleted angles can still cancel when added
with the original coefficients. This leaves the intact harmonic
open.

## 1. The rule and the result

Use the [original disjoint test](paired-disjoint.md#1-the-statistic)
with both signs and the original odd pairing, writing
$B=\ln m$, $P=m/10$, $h=3H$, $t=3n-3+j$ and
$$
 A(r)=D_K(2r)-D_m(i),\qquad
 U(r)=A(r)-D_\infty(2r)+D_\infty(i).
$$
Use either $K=L,m$, either reference $i$, any legal strict pair
and any admissible auxiliary prime. Fix one endpoint
$(u,v)\in\{0,1\}^2$. It has sign $\sigma=(-1)^{u+v}$ and inputs
$$
             x_s=t+(2r+u)h+vG+s,\qquad 1\le s\le K .
$$
Fix $0<\epsilon\le1/25$. Put $Y_s=X2^{-s}$. Take any nonempty
subset $I$ of the slot window
$$
                  m^{1+3\epsilon}\le Y_s\le m^{1+4\epsilon}.
                                                                  \tag{1}
$$
All these slots are strictly before $L$ for large $X$.
Write $w=|I|$. Using the whole window gives
$w=\epsilon\log_2 m+O(1)$.

Use the following candidates
$$
 s\in I,\qquad p\mid x_s,\qquad
        Y_s m^{-\epsilon}<p\le Y_s m^{-\epsilon/2},\qquad
                    d=x_s/p,\quad p\ \text{prime}.              \tag{2}
$$
Every candidate is an index in $V(x_s)$, since $p>P$ and
$1<d<x_s$. Assign independent uniform priorities in $[0,1]$
to the positive integers through $4X$ once at this scale.
Take the candidate $d$ of lowest priority. If there is none,
take the least prime $p>2P$ and choose the smallest positive
$s$ with $p\mid x_s$. This gives $s\le p\le3P<K$ for large
$X$ and again $d=x_s/p$ is a valid term. The proportion using
this fallback is $O_\epsilon(1/w)$, improving to
$O_\epsilon(1/w^2)$ on the longer progressions below.

Remove the index $d$ in this one list, including its infinite
continuation, and leave the other seven lists untouched. Denote
the resulting angles by $A',U'$. Then
$$
   \Theta=A-A'=\sigma2^{-s}\varphi(d),\qquad
                |U-U'|\le 2^{-X/m^2}.                         \tag{3}
$$
Indeed $d\ge X/m^{1+4\epsilon}>2X/m^2$, so it occurs just
once through slot $K$. A later occurrence is at least $d$
slots after the selected one. Geometric summation proves (3).
No totient values enter the ordering or selection.

Take any progression of $M$ rows in $[N,2N)$ with positive
$P$-smooth step. Write $r$ for a uniform row on it. Define
$$
 \delta(w,M)=
 \begin{cases}
       w^{-1/2},& M\ge m^5,\\
       w^{-1/2}\ln(2w),&m^{2+8\epsilon}\le M<m^5 .
 \end{cases}
$$
Before assigning priorities, for each discrete test choose any
record $Z=Z(r)$ with at most $M/w$ values. It can be computed
from the complete intact lists, their tails and the row number.

**Theorem.** With probability tending to one, a single ordering
works simultaneously for all the above data. For each of
$F=\Theta,A',A'-U'$ the mean conditional discrepancy satisfies
$$
 \sum_z\Pr(Z=z)\sup_J
  \left|\Pr(F\bmod1\in J\mid Z=z)-|J|\right|
                       \ll_\epsilon\delta(w,M),                 \tag{4}
$$
where $J$ ranges over circle intervals. In fact one may choose
up to $\exp(M/w)$ records per test, and additionally translate
$F$ by any of $\exp(M/w)$ prescribed functions of $r$. All
these choices precede the ordering. A translation depending
only on $Z$ is free even after the ordering.

For example, on the full window and progression one can reveal
$\lfloor\log_2(N/w)\rfloor$ arbitrary bits of intact data and
still have error $O_\epsilon(1/\sqrt{\ln m})$. This is within
$\log_2\ln m+O_\epsilon(1)$ bits of specifying the row.
The first harmonic of the modified actual sum is $o(1)$ if
$w\to\infty$, while by (3) and the
[omitted-prime law](paired-poisson.md#1-statements),
$$
  \mathbb E_r e(U')=
    \begin{cases}
       \exp(-1/(8\ln 2))+o(1)& K=L,\\
       1+o(1)& K=m
    \end{cases}
      \qquad\text{if }\ln M/\ln m\to\infty .                    \tag{5}
$$
Here $e(y)=\exp(2\pi i y)$. This is an unconditional distinction
for the lists with one summand removed.

## 2. The angles before choosing priorities

Write $a_s=t+uh+vG+s$ and
$$
   F_P(x)=\prod_{\ell\le P,\ \ell\mid x}(1-1/\ell),
       \qquad c_s=\frac{a_s}X F_P(a_s),\qquad
       \theta_{s,p}=\sigma c_s Y_s/p .
$$
All products here are over primes. We have $1/B\ll c_s\ll 1$
by Mertens' theorem. For any particular row, the maximum absolute
error on replacing the angles in (2) by $\theta_{s,p}$, taken
as zero for no candidates, is at most
$$
 H(r)=C m^\epsilon
     \left(\frac{Nh}{X}+
        \sum_{s\in I}\sum_{\ell>P,\ \ell\mid x_s}\frac1\ell\right).
                                                                  \tag{6}
$$
Indeed $F_P(x_s/p)=F_P(a_s)$ and the other Euler factors in
$\varphi(x_s/p)/(x_s/p)$ lose at most the displayed reciprocal
sum. This includes prime squares. Except for the auxiliary
prime all primes above $P$ have hit probability at most
$1/\ell+1/M$. Hence
$$
 \mathbb E_r H(r)\ll m^\epsilon
 \left(X^{-.2+.1/\ln 2+o(1)}+
          w((mB)^{-1}+B/M+m^{-3})\right)\ll m^{-1/2}.
$$

For $s\in I$ let $\mathcal P_s$ be the prime range in (2).
Define
$$
  \lambda_s=\sum_{p\in\mathcal P_s}1/p,\qquad
  \lambda=\sum_{s\in I}\lambda_s .
$$
Then $\lambda_s\asymp_\epsilon1$, since the ratio of the logarithms of the endpoints
is bounded above and bounded away from one. In particular $\lambda\asymp_\epsilon w$.
For any fixed $A>0$, uniformly in circle intervals $J$,
$$
   \sum_{p\in\mathcal P_s}\frac{\mathbf1_{\theta_{s,p}\bmod1\in J}}p
              =\lambda_s|J|+O_{\epsilon,A}(B^{-A}).             \tag{7}
$$

To check (7), split the prime interval into pieces with ratio of
endpoints $1+\asymp m^{-2\epsilon}$, using equal logarithmic
lengths. On each piece ending at $y$ the length exceeds
$y^{.9}$ since $y\ge m^{1+2\epsilon}$. By
[Thorner and Zaman, p. 3](https://arxiv.org/pdf/2108.10878v2#page=3)
at modulus two the log-weighted prime count is the length
times $1+O_A(B^{-A})$ for every fixed $A$.
Multiplying by $1/(y\ln y)$ thus compares the reciprocal prime
mass to $dx/(x\ln x)$ with the same relative error. The angle
varies by $O(m^{-\epsilon})$ on the piece. Therefore one may
use the integral with $J$ enlarged or shrunk by that amount.
Under the change $v=c_sY_s/x$ the integral has decreasing
weight
$$
            \frac{dv}{v\ln(c_sY_s/v)},\qquad
        c_s m^{\epsilon/2}\le v\le c_s m^\epsilon .
$$
The integral of $\mathbf1_{\sigma v\bmod1\in J}-|J|$ against
this weight is $O(m^{-\epsilon/2})$ by its bounded primitive
and the initial weight bound. This proves (7), including
intervals wrapping around zero.

## 3. Counting candidates on a row

For a circle interval $J$, let $C_J(r)$ be the number of
candidates with $\theta_{s,p}\bmod1\in J$. Put $C_*(r)$ for
the total number of candidates and
$$
   \lambda_J=\sum_{s\in I}\sum_{p\in\mathcal P_s}
                  \frac{\mathbf1_{\theta_{s,p}\bmod1\in J}}p .
$$
We prove
$$
    \mathbb E_r\sup_J |C_J(r)-\lambda_J|
                         \ll_\epsilon w\delta(w,M).             \tag{8}
$$
This assertion concerns the actual candidate sets at each row,
before any choice of priorities.

For fixed $p$ the candidate divisibilities specify distinct
residues of the progression index, since $p>m$ and $p$ is
coprime to the slope. In the model using independent uniform
residues at each prime, $C_J$ is a sum of independent Bernoulli
variables, one per prime. Its mean is $\lambda_J$. Thus
$$
 \mathbb E_r(C_J-\lambda_J)^2\ll\lambda_J+m^{-\epsilon/2},
 \qquad
 \mathbb E_r(C_J-\lambda_J)^4\ll\lambda_J+\lambda_J^2+m^{-\epsilon/2}
 \quad(M\ge m^5\text{ for the fourth moment}).                 \tag{9}
$$
Indeed the model bounds follow by expanding the centered
moments, retaining for the fourth moment only one prime four
times or two primes twice each. For the comparison with actual
rows, expand into individual hit indicators. Each product has
expectation within $1/M$ of the independent value by CRT, also
for repetitions and incompatible specifications. The total
cost for moment $a$ is
$O((w m^{1+3.5\epsilon})^a/M)$ since every candidate prime
is at most $m^{1+3.5\epsilon}$. This proves (9). Taking the
full circle and applying Markov proves both claimed bounds
for the fallback.

At each dyadic level $0\le j\le\lceil\log_2 w\rceil$ use the
$2^j$ equal half-open subintervals of the circle. The expected
maximum absolute centered count among them is
$O_\epsilon(\sqrt w)$ by summing the second moments and taking
a square root. With the fourth moment available the analogous
bound is
$$
                O_\epsilon\big(w^{1/4}+w^{1/2}2^{-j/4}\big)
$$
by (7) and (9). To bound an arbitrary interval, bracket by grid
intervals on the finest level. Their expected model counts
differ by $O_\epsilon(1)$ by (7). Each grid interval is a
union of at most two dyadic intervals per level, splitting at
zero if necessary. Summing the maximum estimates gives (8).

## 4. One ordering for the whole scale

For a fixed test, including its progression, the priorities
used at distinct rows are independent. Indeed the arguments
$x_s$ in this one endpoint across all rows are distinct and
lie in an interval of length at most
$$
             2Nh+2m=X^{.8+.1/\ln 2+o(1)}< X/m^2 .
$$
No candidate index divides two of them by (3). Within one
argument different primes give different indices. Thus, for a
nonempty candidate set, each candidate is equally likely to
be chosen. A fallback choice is deterministic.

Let $\nu_r$ be the law of $\Theta\bmod1$ under the random
ordering on a fixed row and write $\operatorname{disc}$ for
the supremum over circle intervals of absolute difference
from uniform probability. We first have
$$
            \mathbb E_r \operatorname{disc}(\nu_r)
                         \ll_\epsilon\delta(w,M).               \tag{10}
$$
Indeed outside $C_*<\lambda/2$ normalize $C_J$ by $C_*$
and use (7) and (8), also for $C_*$. The exceptional rows
cost $O_\epsilon(1/w)$ by (9). Moving from model angles to
the actual summands increases discrepancy by at most $2H(r)$
by enlarging or shrinking intervals. Its expectation is
negligible by (6). Equation (10) also holds for the individual
laws of $A',A'-U'$ with any prescribed rowwise translations
since these are reflections and translations of $\Theta$ up
to the error in (3).

For completeness, if $b$ independent observations on the circle
have arbitrary respective laws, the expected supremum of the
difference of their empirical counts and expected counts over
all circle intervals is $O(\sqrt b)$. Introduce independent
copies, use Jensen to bound by the expected supremum of
differences of the two counts, and randomly swap each observation
with its copy by independent fair signs. Conditional on both
samples the result is bounded by the sum of the suprema of the
absolute signed interval counts on the two samples. Each is at
most three times the maximum absolute partial sum of $b$ signs
in sorted order, of expectation $O(\sqrt b)$ by the $L^2$
maximal inequality.

Apply this to each record fiber of size $b_z$. Together with
(10) the expected left side of (4) is bounded by
$$
       O_\epsilon(\delta(w,M))+\frac{O(1)}M\sum_z\sqrt{b_z}
                         \ll_\epsilon \delta(w,M)
$$
by Cauchy–Schwarz. Changing one row choice changes the left
side by at most $1/M$. By bounded differences the chance of
exceeding the expectation by $3/\sqrt w$ is at most
$\exp(-18M/w)$. There are at most $X^{O(1)}$ discrete tests
including progressions, windows and all subsets $I$, and at
most $\exp(2M/w)$ pairs of extra choices per test. Since
$M/w\gg m^{2+8\epsilon}/B$ the union still costs $o(1)$.
This proves (4). The discrepancy bounds the first harmonic
up to an absolute factor by integration by parts, and (5)
then gives the comparison claimed above.

## 5. An exact finite check

Run `python3 -B experiments/paired_one_priority.py` for the
[128-row example](experiments/paired_one_priority.py) from the
[disjoint test](paired-disjoint.md#6-a-finite-comparison-on-518-disjoint-intervals).
The illustrative bands here use slots $9$ through $16$ and
$\max(7,Y_s/512)<p\le\min(256,Y_s/4)$. One ordering with
seed 249 was used at all twelve starts and four possible choices
of endpoint. Among the 6,144 lists, the script counts 29,792
candidate occurrences and nine uses of the fallback. At both
cutoffs $16,23$ and both references all 24,576 comparisons
remove exactly one summand. The earliest subsequent occurrence
in any of these lists is at slot 86,565 and
$|U-U'|\le2^{-86548}$.

The following upper bounds hold for **each** of $\Theta,A',A'-U'$
across all these tests.

| Record | Mean conditional discrepancy below |
|---|---:|
| None | $.196$ |
| $r$ modulo 16 | $.475$ |
| First four fractional bits of intact $A$ | $.478$ |

For the last record the conditional discrepancy of $A$ itself
exceeds $.947$ throughout. The discrepancy checks use integer
arithmetic and the error bound after 80 slots. The finite
experiment uses reduced parameters and does not test the
asymptotic rates.
