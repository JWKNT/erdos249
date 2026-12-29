# Nearly all the leading bits of one whole proper-divisor slot

Fix the start, gap and step in the original odd pairing. A slot
at depth $j$ proportional to the bit length $m$ can supply
**any fixed fraction below one of its $j$ fractional bits**,
uniform in mean conditional total variation. This holds on
the positive proportion of rows where the input has three
prime factors in a specified range.

One can disclose the exact cofactor, the row through $j+1$
dyadic places, all the prime reports of
[Early Bits](paired-intact-early-bits.md) before erasure,
and the true floor words of both omissions. The theorem also
allows linear functions of the row and the sublist readings
with both ends retained. Section 2 gives the resulting
constraints on the other actual proper divisors.
We do not bound their ability to cancel the selected slot.

The mechanism is multiplicativity on three large primes
$a,b,c$. Even after fixing $ab$ and $c$ modulo a power of
two, the value $(a-1)(b-1)$ varies with the residue of $a$.
Averaging over the class of $c$ reduces the word estimate
to a collision count for that value. Joint Fourier expansion
keeps the cost of the prime reports independent of the
number of candidate words.

## 1. The word and the disclosures

Use [Early Band §1](paired-intact-early-band.md#1-statement)
at any legal physical start $t$, gap $G$ and auxiliary prime
$p_*$. In particular
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad h=2p_*\Pi,\quad H=2h,\quad
 N=\lfloor X^{.8}\rfloor,\qquad N\le r<2N,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,
 \quad W=\lfloor c_0\sqrt{\ln X}\rfloor,\quad
 Y=e^W,\quad Y'=e^{3W}.
 \end{gathered}
$$
All factors $q$ in the products are prime. Take $r$ uniform
on the original rows. Write
$$
 \begin{aligned}
 F_y(n)&=\prod_{q\le y,\ q\mid n}(1-1/q),&
 \chi_y(n)&=\mathbf1_{(n,\prod_{q\le y}q)=1},\\
 V_y(n)&=\sum_{\substack{1<d<n,\ d\mid n\\
                         q\mid n/d\Rightarrow q>y}}\varphi(d)
       =nF_y(n)-\varphi(n)-\chi_y(n).
 \end{aligned}
$$
For $\Delta_a f(x)=f(x+a)-f(x)$ define
$$
 \begin{aligned}
 D_k(x)&=\sum_{l=1}^k2^{-l}\Delta_h\Delta_G V_P(x+l),
                         &&k=L,m,\infty,\\
 A_i(t)&=D_L(t+Hr)-D_m(t+ih),\\
 U_i(t)&=A_i(t)-D_\infty(t+Hr)+D_\infty(t+ih),
                         &&i=0,1.
 \end{aligned}
$$
Thus $U_i$ is the true omission. We use the same row at
ordinary shifts $t+v$.

Fix constants
$$
  \frac14<\lambda<\lambda'<\frac13,\qquad
  0<\varepsilon<\frac12,\qquad
  0<\delta<(\lambda-.2)/2,\qquad 0<\kappa<1-3\lambda'.
$$
Take a slot with positive sign on the remote base $t+Hr$
$$
 \begin{gathered}
     \delta m\le j\le(\lambda-.2-\delta)m,\qquad
     n_*=t+j,\quad n=n_*+Hr,\quad g=(n_*,H),\\
                          g\le X^{1-3\lambda'-\kappa}.
 \end{gathered}                   \tag{1}
$$
For any fixed start the gcd condition excludes only $o(m)$
slots. Indeed summing $\ln g$ over the slots costs
$O(m\ln m)$ by summing the contributions of prime powers
dividing $H$. This permits every fixed linear depth below
$(1/3-.2)m$ up to those exclusions. There is no parity
condition. Since $H=X^{.1/\ln 2+o(1)}$, one may also choose
parameters for which the gcd condition is automatic.

Let $\mathcal K$ be the event that $n$ has three distinct
prime factors in $(X^\lambda,X^{\lambda'}]$. Write
$n=dabc$ with these primes in uniformly random order on
$\mathcal K$. There are exactly six orderings, as
$4\lambda>1$. The extra ordering can be ignored when the
disclosures do not use it. Write $\mathcal L_{\mathcal K}$
and $\Pr_{\mathcal K}$ for law and probability on this event.

Choose a band parameter $a_0$ with
$$
    0\le (a_0-.1)/\ln 2<\delta/8,\qquad
    M_o=\prod_{P<q\le a_0m}q,\quad H'=HM_o,\quad
    Q=2^{j+4}.
$$
For $y=P$ or $a_0m$ put
$$
               Z_y=2^{-j}V_y(n),\qquad
               [x]_v=\lfloor2^v\{x\}\rfloor .
$$
In particular $Z_P$ is the **entire unmodified address**
in both $A_i$. The version $Z_{a_0m}$ is everything at
that address left out by the band.

The basic record $\mathcal B$ consists of the following.

* Give $s=r\bmod M_o$, $r\bmod 2^{j+1}$, the cofactor $d$,
  the individual classes of $a,b,c\bmod H'$ and the two
  classes $ab,c\bmod Q$.
* For each $z\in\{0,h,G,G+h\}$ give all prime incidences
  at $t+Hr+z+l$, through $Y$ for $1\le l\le 3W$, and through
  $Y'$ for $L-W<l\le L+\lfloor2.5W\rfloor$. No reports are
  erased.
* Give the true integers $\lfloor2^W U_i(t+v)\rfloor$ and
  $\lfloor2^W A_i(t+v)/X\rfloor$ for both references at
  $0\le v\le W$.

One may enlarge this record to $\mathcal G$ by either or
both of the next observations.

* In the notation of [Early Bits §1](paired-intact-early-bits.md#1-statements-at-the-original-depths),
  give $[S_i(v)]_{2W}$ and $[C_v^\sigma]_{2W}$ for both
  references and $0\le v\le W$, with cutoff parameter
  $a_0$ and either fixed choice of $\sigma$. These are the
  sublist and its late remote part. In particular $\sigma=1$
  keeps the last $W$ slots of both lists in full.
* Give at most four words $[\beta r+\gamma]_q$, each of
  length $q\le\eta m$, for a sufficiently small fixed
  $\eta>0$. The real slopes may depend on $d,s$. The
  intercepts may depend on $\mathcal B$.

**Theorem.** Let $b_*=\lfloor(1-\varepsilon)j\rfloor$ and
write $\mathsf U_v$ for uniform law on the $2^v$ words of
length $v$. With $c_0,\eta$ sufficiently small depending
only on the fixed parameters, uniformly in the trial,
$$
 \begin{aligned}
   \Pr(\mathcal K)&=\frac16\ln^3(\lambda'/\lambda)+o(1),\\
   \left\|\mathcal L_{\mathcal K}([Z_y]_{b_*},\mathcal G)
       -\mathsf U_{b_*}\otimes\mathcal L_{\mathcal K}(\mathcal G)
       \right\|_{\rm TV}&\le e^{-\Omega(W)}.
 \end{aligned}                   \tag{2}
$$
The second line is the mean over the disclosed records of
the conditional total variation distance from uniform.
It holds for each $y$ separately. In fact any test of the
word and $\mathcal G$, bounded by one and centered over the
uniform word for each record, still has expectation
$O(e^{-\Omega(W)})$ after multiplication by $e(\alpha r)$,
where $e(x)=\exp(2\pi\mathrm i x)$ and $\alpha$ may depend
on $d,s$.

For the first line use [Large Factor (4)](paired-intact-large-factor.md#2-counting-prescribed-large-factors)
with three primes, no added class condition and a fixed
cofactor margin smaller than $\kappa$. Its reduced input is
$n/g$. None of these primes divide $H$, and (1) puts the
entire triple product below its required cutoff. The mean
ordered count is therefore the sum of reciprocal products
over distinct triples plus $o(1)$. Mertens' theorem and the
six orderings give the result.

## 2. What the remaining actual terms would have to predict

Write $A_i=A_i(t)$, $U_i=U_i(t)$ and $T_i=A_i-Z_y$.
For the whole-slot choice $y=P$, $T_i$ retains every other
actual term and the entire reference with its original sign.
The first harmonic of the selected slot satisfies
$$
    \mathbb E_{\mathcal K}\left|
      \mathbb E_{\mathcal K}(e(Z_y+\alpha r)\mid\mathcal G)
                                 \right|\le e^{-\Omega(W)} .   \tag{3}
$$
Indeed use (2) with the unit direction of the conditional
mean and approximate $e(Z_y)$ by its value at the left
endpoint of its digit cell. The resulting roots of unity
have mean zero over the uniform word. By the disclosed floors,
(3) also holds after subtracting either true omission
in the phase. Thus on **all** original rows, for any fixed
real $\alpha$,
$$
   \mathbb E_r\big(1-\Re e(Z_y+\alpha r-U_i)\big)
           \ge \tfrac16\ln^3(\lambda'/\lambda)-o(1).
$$
Here we used nonnegativity off $\mathcal K$. This compares
one actual address to the true omission.

There is also a signed distinction at frequency one **on the
selected rows**,
$$
       \mathbb E_{\mathcal K}\Re\big(e(U_i)-e(Z_y+\alpha r)\big)
                            =e^{-1/(8\ln2)}+o(1).
$$
We justify the omitted mean here because the divisibility
event restricts the rows. Use the first
$D_0=\lceil4\log_2 m\rceil$ slots past $L$ on all four
remote bases and their prime tests through $m^4$.
These reports determine $U_i$ up to $o(1)$ uniformly.
Keep the entire reference tail as a fixed constant.
On the remote labels replace $V_P(n')$ by
$n'(F_P(n')-F_{m^4}(n'))$ and freeze the row displacement
in the outside factor. The cost, including truncation, is
$$
        O\big(X2^{-L}(m/m^4+HN/X+1/X+2^{-D_0})\big)=o(1).
$$
Here $X2^{-L}=m^{1+o(1)}$.

The law of these reports changes by $o(1)$ in total
variation on conditioning by $\mathcal K$. In fact the
single-group proof of [Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations)
applies at all reporting primes outside $H$. Their total
class mass is $O(\ln m)$ by Mertens. Retain patterns of
at most $D_1=2\lceil(\ln m)^2\rceil$ hits and majorize
the remaining avoidance conditions by even inclusion-exclusion
through order $D_1$. The factorial bounds there give $o(1)$
for discarded mass and total excess on all rows. Indeed
the total number of signed terms and each modulus are
$\exp(O((\ln m)^3))=X^{o(1)}$, so rounding is negligible.
On every one of these progression terms
[Large Factor (4)](paired-intact-large-factor.md#2-counting-prescribed-large-factors)
gives the same main probability for $\mathcal K$ up to
a uniform power saving. The progression modulus is $X^{o(1)}$,
all large primes remain units, and the extra gcd factor
is at most that modulus, leaving a usable cofactor margin
$\min(\kappa/2,.005)$.
Use the reciprocal triple sum before passing to its limit.
Summing the power errors costs $o(1)$ and removing the
majorants on the event costs at most their unconditional
errors divided by $\Pr(\mathcal K)$. This proves the comparison
of laws. The claimed signed distinction now follows from
[the unconditioned omission estimate](paired-poisson.md#1-statements)
and (3). The depth-$m$ reference tail is uniformly $o(1)$
since for $n'\asymp X$ there are $O(m/\ln m)$ prime factors
above $P$, giving $V_P(n')\ll X/\ln m$, and the tail past
another $m$ slots is negligible.

In particular for any turn $B(\mathcal G)$ and any allowed
slope $\alpha$, the signed gain of the intact comparison on
these rows obeys
$$
 \mathbb E_{\mathcal K}\Re\big(e(U_i)-e(A_i)\big)
 \ge e^{-1/(8\ln2)}
      -2\pi\mathbb E_{\mathcal K}\|T_i-B(\mathcal G)-\alpha r\|
      -o(1).
$$
Use (3) for the proposed replacement of $T_i$ and the
Lipschitz bound for $e$. Here $\|\cdot\|$ is distance
modulo one.

Suppose a menu depending on $\mathcal G$ gives at most $D$
proposed turns for $T_i$. For any $\rho,\tau\ge0$,
$$
 \begin{aligned}
 &\Pr_{\mathcal K}\big(\|A_i-U_i\|\le\rho,\quad
          T_i\text{ within }\tau\text{ of some menu entry}\big)\\
 &\qquad\le D\left(2(\rho+\tau)+2^{-W}+2^{1-b_*}\right)
                       +e^{-\Omega(W)} .
 \end{aligned}                   \tag{4}
$$
Indeed for each entry the two conditions place $Z_y$ on an arc of
length at most $2(\rho+\tau)+2^{-W}$, using the omitted
floor. Cover the union by digit cells meeting the arcs
and apply (2) once.

More precisely, put $v=\lfloor(1-\varepsilon')W\rfloor$
for any fixed $0<\varepsilon'<1$. Then
$$
 \begin{aligned}
   &\left\|\mathcal L_{\mathcal K}([T_i]_v,\mathcal G)
        -\mathsf U_v\otimes\mathcal L_{\mathcal K}(\mathcal G)
       \right\|_{\rm TV}\\
   &\qquad\le e^{-\Omega_{\varepsilon'}(W)}
                +\Pr_{\mathcal K}(\|A_i-U_i\|>2^{-W}).
 \end{aligned}                   \tag{5}
$$
Couple $Z_y$ to a uniform turn independent of the record
with matching $b_*$ bits off the exceptional probability
in (2). Subtract that uniform turn from the disclosed
floor approximation to $U_i$. Outside the failure event
in (5) the model differs from $T_i$ by at most $3\cdot2^{-W}$
in circular distance. A uniform turn is that close to the
$v$-bit grid with probability $O(2^{v-W})$. The same proof
applies to $T_i-S_i(0)$ when the sublist word is disclosed.
For $y=a_0m$ the latter removes the entire selected address
from the complementary list.

Under exact agreement the continued remainder
$A_i-U_i-Z_y$ also has uniform leading $b_*$ bits in
the sense of (2). Apply (2) with $\varepsilon/2$ and
project the reflected coupled turn onto $b_*$ bits,
taking the constants small enough for the longer word.
Thus a menu of $D$ guesses for that word has success
probability at most $D2^{-b_*}+e^{-\Omega(W)}$.
Each of these uniform-word conclusions permits erasing
just **one bit** of that word and giving all its other
bits. Indeed project onto the chosen bit and the enlarged
record, then replace the model marginal of the enlarged
record by its actual marginal. The mean conditional total
variation from a fair bit costs at most twice the original
error.

For the leading bit one may even disclose future words of
the actual remainder. Define
$T_i(t+l)=A_i(t+l)-2^l Z_y$ at the same physical address.
Modulo one,
$$
       T_i(t+l)=U_i(t+l)-2^l Z_y+2^l(A_i-U_i),
$$
because the continued comparison doubles under each
ordinary advance. Give $[T_i(t+l)]_{v-l}$ for
$1\le l<v$, as well as digits two through $v$ of $T_i$.
The mean conditional variation from a fair first bit
is still bounded by $e^{-\Omega_{\varepsilon'}(W)}$
plus twice the failure probability in (5). Indeed use
the same uniform coupled turn, doubled $l$ times, and
the true omitted floor at each advance. Outside the
failure event the errors are $O(2^{l-W})$, costing
$O(v2^{v-W})$ for all the grids. In the model, translating
the uniform turn by $1/2$ flips the unknown bit and
leaves every disclosed word fixed. Transfer the joint
law and its marginal as before.

These are necessary conditions. We have no predictor for
the rest of the actual list that violates them.

## 3. Boxes and a common positive measure

We prove the test assertion following (2). First we use
only the basic record. We shall replace the odd prime
reports by nonnegative majorants, paying for this once
in total variation. On the new measure the word test
saves a fixed power of $X$ even against a linear row
phase. Section 7 uses that power to supply the extra words.

### Valuations and true floor reports

We may discard
$$
                         v_2(\varphi(d))>\varepsilon j/8       \tag{6}
$$
at power-saving cost. The contribution of odd primes
dividing $H$ is $o(m)$ deterministically. Indeed the
sum of $v_2(q-1)$ over $q\le P$ is bounded by summing
$\pi(P)$ for the first $\lceil\log_2\ln m\rceil$ levels
and $P/2^l$ for the subsequent levels $l$. The step prime
costs $O(\ln m)$. Also
$\Pr(2^l\mid n)\le 8\cdot 2^{-l}+1/N$, since $v_2(H)=3$.

For other primes expand the positive product
$\prod_{q\mid d,\ q\nmid H}2^{v_2(q-1)/2}$ about one.
Each squarefree divisor arising is at most
$d\ll X^{1-3\lambda}<X^{.25}$ and divides $n$. A divisor
$u$ coprime to $H$ has hit probability at most
$1/u+1/N\le 2/u$. Thus the expectation of the product
times $\mathbf1_{\mathcal K}$ is at most
$$
             2\exp\left(\sum_{3\le q\le X^{.25}}
                       \frac{2^{v_2(q-1)/2}}q\right)
                               \le \exp(O(\ln m)).
$$
On a dyadic interval $[V,2V)$ use Brun–Titchmarsh on
$1\bmod 2^l$ for $2^l\le\sqrt V$, giving
$O(V/(2^l\ln V))$ primes. The larger levels have count
$O(V/2^l)$ up to $2^l\le2V$. The reciprocal sum on
the interval is $O(1/\ln V+V^{-1/4})$, as needed.
Markov and the first line of (2) now justify (6).

By [Early Bits §2](paired-intact-early-bits.md#2-the-prime-records-and-the-exact-floor-observations)
all floor reports in $\mathcal B$ can be predicted from
the prime reports with error probability $e^{-\Omega(W)}$.
The error bound remains valid on $\mathcal K$ by division
by its positive probability. Use those predictions in
the model.

### Progressions

Fix $s=r\bmod M_o$ with $0\le s<M_o$ and put
$g'=(n_*+Hs,H')$. Then $g'\mid d$ and
$dabc\equiv n_*+Hs\bmod H'$. Write
$$
                     \Delta=HN/X=X^{-.2+.1/\ln2+o(1)} .
$$
Split each prime range into dyadic size ranges
$a\asymp A,\ b\asymp B,\ c\asymp C$, adjusting endpoints
to avoid short final ranges. Partition each range into
consecutive intervals of relative lengths
$\asymp\Delta e^{-W}$, again avoiding short ends.
With $d$ fixed keep product boxes contained in the
interval for $n$ and drop those crossing its endpoints.

The total integer volume after imposing the congruence
and requiring the three factors coprime to $H'$ is
$O((N/M_o)m^3)$ for this $s$. Endpoint losses have the
additional factor $O(e^{-W})$. Indeed fixing $d,b,c$
leaves one class for $a$ modulo $H'/g'$ and an interval
of length $O(HN/(dbc))$, or total length
$O(e^{-W}HN/(dbc))$ at the endpoints. Even at the ends,
the upper bound $O(e^{-W}Ng'/(M_o dbc))$ absorbs rounding
since $dbc\ll X^{1-\lambda}$. Sum over $g'\mid d$ and
the other two factors with harmonic weights. For convenience
include the diagonal tuples with repeated primes inside
the retained boxes. These cost $o(Ne^{-W})$ in all by
counting $q^2\mid n$ for $X^\lambda<q\le X^{\lambda'}$.
Each such input has bounded multiplicity.

Split each box into unit classes of $a,b,c\bmod H'$
satisfying the congruence. The respective lengths of
the integer progressions are comparable to
$$
        L_a=A\Delta e^{-W}/H',\quad L_b=B\Delta e^{-W}/H',
                      \quad L_c=C\Delta e^{-W}/H'.
$$
Since $M_o=X^{(a_0-.1)/\ln 2+o(1)}$, all three are
$\gg Q X^{\delta/2}$. Keep the prime indicators on
the three progressions.

### Odd reports as functions of the product

For the estimates below set
$$
               \zeta=\varepsilon\delta/10^7,\qquad Z=X^\zeta.
$$
The reports at primes dividing $H'$ or $d$ are fixed.
At each remaining prime the reports are tests of at most
$26W$ classes of $abc$, since every input is $dabc$ plus
a fixed offset. These primes are odd and exceed $P$.
Keep only the distinct classes, remembering all labels
for each. By [Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations),
there are nonnegative majorants $M_\pi(abc)$ for the
indicators of retained patterns $\pi$, with the following
properties.

* In total over all patterns the majorants expand into
  at most $Z$ signed residue indicators of $abc$, with
  moduli at most $Z$ coprime to $H'$.
* At fixed prime $a,b$ the sum over patterns of absolute
  differences from the true indicators, averaged on the
  $c$ progression, is $e^{-\Omega(W)}$. This counts discarded
  patterns with approximating weight zero. It holds also
  for the progression restricted to any allowed dyadic
  class modulo $Q$.

Indeed use width $3W$ and interval exponent $10\zeta$
in that lemma, taking $c_0$ small enough. Multiplication
by $ab$ permutes the reporting classes, since both primes
exceed $Y'$. The excess of retained majorants and the
discard probability control the absolute error by positivity.
These same majorants, defined on the product, can be used
with any of the three variables as the free one.

Construct a positive measure $\mu$ on tuples and records
using the boxes and the actual prime indicators, replacing
the pattern indicators by $M_\pi$, with the predicted
floors filled in. Each tuple has the original normalization
$1/(6N\Pr(\mathcal K))$ before the pattern weights.
Keep $r=(dabc-n_*)/H$ as a coordinate. For the slot
turn use the formula
$$
 Z_y\equiv \Theta_{u,z}+
              \frac{\ell(a-1)(b-1)(c-1)}{2^J}\pmod1,\qquad
 \begin{gathered}
   J=j-v_2(\varphi(d)),\qquad \ell=-\varphi(d)/2^{j-J},\\
                    u=ab\bmod Q,\qquad z=c\bmod Q .
 \end{gathered}                                                 \tag{7}
$$
Here $\ell$ is odd. This formula follows by multiplicativity,
since $d\ll X^{1-3\lambda}$ is smaller than each prime.
It also defines our extension on the diagonal.
The translate $2^{-j}(nF_y(n)-\chi_y(n))$ is known modulo
one at fixed $u,z$ and fixed box data. All prime factors
through $y$ are fixed by the classes modulo $H'$. The
Euler product denominator has at most one factor of two,
so $n\bmod 2^{j+1}$ suffices. Also $u,z$ determine
$r\bmod 2^{j+1}$ because $v_2(H)=3$.

The preceding absolute error estimate summed with the
integer volume bound proves that $\mu$ differs from the
true joint law by $e^{-\Omega(W)}$ in total variation.
This comparison includes the row, the slot and the record.
No factor for the number of words occurs. The pointwise
sum of all pattern weights is at most $Z$.

## 4. The power bound and the nonresonant case

For every function $f$ of the basic record and $[Z_y]_{b_*}$,
bounded by two and centered over the uniform word at
each record, we claim
$$
           \left|\int f\,e(\alpha(d,s)r)\,d\mu\right|
                                          \ll Z^{-1/2}.         \tag{8}
$$
Extend tests by zero on unused records. The measure is
the same for all slopes and tests. At
fixed $d,s$ put $\omega=\alpha(d,s)d M_o$, so that the
twist up to a constant is $e(\omega abc/H')$.

We use an elementary inverse estimate. If
$\|\theta n+\gamma\|\le t_0$ on at least a fraction
$\rho$ of $D$ consecutive integers, $0<t_0\le\rho/20$
and $D\ge1000\rho^{-2}$, then some $1\le q\ll1/\rho$
has
$$
                         \|q\theta\|\ll t_0/(\rho^2 D).
$$
By Dirichlet take $q\le\lceil10/\rho\rceil$ and
$\theta=l/q+\beta$ with $q|\beta|\le\rho/10$.
If $\beta\ne0$, counting the near hits separately on
the classes modulo $q$ gives
$$
             \rho D\le (|\beta|D+3)q(1+2t_0/(q|\beta|)).
$$
The terms other than $6t_0/|\beta|$ account for less
than half of $\rho D$, proving the assertion. The case
$\beta=0$ is immediate.

Fix the three size ranges. Call $c$ exceptional if
$$
       \|\omega H' c q Q/8\|\le Z^{60}Q/(L_a L_b)
                            \quad\text{for some }1\le q\le Z^{30}.
                                                               \tag{9}
$$
For every nonexceptional prime $c$ we have a saving
$O(Z^{-1})$ relative to the integer volume on the $a,b$
progressions. Write $a=a_{\rm init}+H'A_1$, $b=b_{\rm init}+H'B_1$,
starting at the first terms of the progressions.
Split $a$ into its classes $x\bmod Q$. For fixed $x,b,c$
the slot word is fixed. At each candidate pattern the
whole test is fixed as well. Thus in the $a$ lifts we
have the prime indicator and the twist multiplied by
at most $Z$ signed progression indicators with coefficients
bounded by two, one expansion across all patterns.

Use Cauchy on the $a$ lifts to remove the prime indicator
and expand in $b,b'$. If the absolute normalized average
exceeds $Z^{-1}$, the squared upper bound exceeds $Z^{-2}$.
For each pair of prime $b,b'$ there are at most $Z^2$
pairs of progression conditions. Each nonempty intersection
has step $H'q_0 Q/8$ with $q_0\le Z^2$. The remaining
phase in $a$ has ratio $e(\omega c(b-b')q_0 Q/8)$.
By geometric summation, for a fraction at least $Z^{-5}$
of all integer pairs $B_1,B'_1$ there must be some such
$q_0$ with
$$
            \|\omega c H'(B_1-B'_1)q_0 Q/8\|\le Z^6 Q/L_a .
$$
Indeed all other pairs contribute $O(Z^{-4})$ in total
and a single pair costs at most $4Z^2$ in the normalized
inner average. Here the enlargement to integer pairs is
after taking the absolute bounds.

Each difference has probability $O(1/L_b)$. Some $q_0$
therefore works on a fraction $\ge Z^{-8}$ of the whole
difference interval. The inverse estimate above gives
(9), a contradiction. This proves the saving on each
$x$ class with its own normalization.

If at most $C/Z^4$ integers $c$ of the size range are
exceptional, their total contribution before normalization
is $O(Ng'/(M_o d Z^3))$. Indeed use the count with
$d,b,c$ fixed from §3 and the pointwise bound $Z$ for
the pattern weights, then sum over all $b$ and these $c$.
Sum over $g'\mid d$, the size ranges and $s$ at polynomial
cost in $m$ after normalization. Together with the
nonexceptional estimate this proves (8) in this case.

## 5. Reduction to the dyadic problem

Otherwise some single $q\le Z^{30}$ in (9) works on
a fraction at least $Z^{-35}$ of the whole $c$ range.
Apply the inverse estimate of §4 again. We obtain a
rational $\omega_0$ satisfying
$$
       \operatorname{den}\omega_0\mid q_*Q/8,\qquad
       1\le q_*\le Z^{70},\qquad
       |\omega H'-\omega_0|\le Z^{135}/(C L_a L_b).             \tag{10}
$$
Return to **all** $c$ in the size range, without selecting
exceptional values. Write $c=c_{\rm init}+H'C_1$ on each progression.
Up to a constant and individual linear terms in
$A_1,B_1,C_1$, the twist in turns is
$$
    \omega H'\,(c_{\rm init}A_1B_1+b_{\rm init}A_1C_1+a_{\rm init}B_1C_1+H'A_1B_1C_1).
$$
The constant and individual terms enter the three bounded
prime weights. The bracket has size $O(C L_a L_b)$
since $L_a/A=L_b/B=L_c/C$. Subdivide the three intervals
into pieces of lengths comparable to $Z^{-145}$ of their
original lengths. The error in replacing $\omega H'$ by
$\omega_0$ varies by $O(Z^{-10})$ on each subbox.
Freeze it there at cost $O(Z^{-9})$ including the
pointwise majorant bound.

Write $q_*=q_1 q_2$ with $q_1$ odd and $q_2$ dyadic.
Split the progression indices modulo $q_1$, so the step
on the three variables is now $H'q_1$. The odd rational
part of the bracket phase is fixed. For the dyadic part
with coefficient $\theta$, its contribution is
$\theta abc/(H')^2$ up to a constant and individual linear
terms. The odd part of $\theta/(H')^2$ has denominator
dividing $(H'/8)^2$, so on the original progressions it
again gives only a constant and individual linear terms.
Its dyadic part has denominator dividing $Q'=8Qq_2$,
since $v_2(H')=3$.

Consequently the remaining rational phase is fixed at
$$
              u'=ab\bmod Q',\qquad z'=c\bmod Q'.
$$
All the individual linear terms have entered bounded
prime weights $p_a,p_b,p_c$, each depending on its own
variable with the subbox and odd classes fixed, before
the dyadic split. In particular $p_a p_b$ does not
depend on $z'$. All lift lengths after this split are
$\gg X^{\delta/3}$. We may replace dyadic class frequencies
by uniform shares with relative error $O(X^{-\delta/3})$,
paying at most another factor $Z$ for pattern weights.
In this averaging $u',z'$ are uniform on their respective
classes modulo eight. At fixed $u'$ the independent
choice $x=a\bmod Q'$ is uniform on its class modulo eight,
and $b\bmod Q'=u'/x$. All inverses here are of odd units.

The original majorants are retained, including their
original coefficients. In each signed progression term
for $abc$, conditions at primes now dividing $H'q_1$ are
fixed and removable. The term is zero or remains a
condition on $abc$ of odd modulus at most $Z$, coprime to
the new step. There are still at most $Z$ such terms.
In particular the original pointwise bound is sufficient
even when prime conditions have been frozen.

### Smoothing the word test

At fixed $u',z'$ and fixed pattern, regard the centered
test as a function of a turn constant on the digit cells
of width $2^{-b_*}$. Convolve in the turn with the Fejér
kernel of order
$$
             K=\lfloor2^{(1-\varepsilon/2)j}\rfloor .
$$
At distance at least $D=2^{-(1-3\varepsilon/4)j}$ from
the digit grid the error is $O(1/(KD))$, by integrating
the kernel bound $O(1/(K\|x\|^2))$.

The fraction within $D$ of the grid is
$O(2^{-\varepsilon j/8})$ in the uniform dyadic averages
with prime indicators dropped. To see this use (7) as
the definition of the turn also on the integer lifts.
The fraction of $z'$ with $v_2(z'-1)>\varepsilon j/8$
is $O(2^{-\varepsilon j/8})$. Otherwise at fixed $u',z'$
the nonconstant part of $2^{b_*}Z_y$ is
$$
          \frac{\ell'(x+u'/x)}{2^R},\qquad
       \ell'\text{ odd},\quad
       R=J-b_*-v_2(z'-1)\ge 3\varepsilon j/4.
$$
For a nonzero harmonic $|k|\le2^{\varepsilon j/4}$ put
$R'=R-v_2(k)$. Fix $x$ modulo $2^{\lceil R'/2\rceil}$
and average the lifts. Inversion modulo $2^{R'}$ is
affine on these lifts with slope $-x^{-2}$, so the
average vanishes unless
$x^2\equiv u'\bmod 2^{\lfloor R'/2\rfloor}$.
There are at most four roots, by dividing by one root
and counting square roots of unity. This bounds the
harmonic by $O(2^{-R'/2})$. Erdős–Turán with the indicated
cutoff gives discrepancy $O(2^{-\varepsilon j/8})$.
The boundary set uses an arc of length
$2^{b_*+1}D=O(2^{-\varepsilon j/4})$, as needed.
Even multiplying the smoothing and boundary errors by
$Z$ for the pointwise weights saves a power.

## 6. Averaging the word frequencies together

At fixed $u',z'$ add the majorants times the smoothed
tests, including the fixed rational phase. Use
$w=abc$ for the **odd** reports and $v=Z_y-\Theta_{u,z}$
for the turn in (7). We obtain an expansion
$$
          \sum_{0<|k|\le K}\sum_{\beta\in\mathcal R}
                                   h_{k,\beta} e(kv+\beta w),
                \qquad \sum_{k,\beta}|h_{k,\beta}|^2\ll Z^2 .   \tag{11}
$$
Here $\mathcal R$ consists of the reduced fractions modulo
one with denominators at most $Z$ coprime to $H'q_1$.
Indeed each of the at most $Z$ indicator terms of §5
has such a Fourier expansion. There is no constant term
in $v$ by centering for every pattern. The square estimate
is joint Parseval on the circle and the common odd period,
since the expanded function has modulus at most $2Z$.
In particular its cost does not increase with $K$.
The coefficients can depend on $u',z'$.

Write $\mathbb E_{a,b\mid u'}$ for the average over $x$
and the two integer lifts with the indicated dyadic classes.
For prime $a,b$ multiplication by $ab$ permutes $\mathcal R$,
since both exceed $Z$. Let $\mathsf P_{ab}$ denote this
permutation of coefficient vectors. Use Cauchy over the
$c$ lifts at $z'$ to remove $p_c$. The squared absolute
average over the three factors at $u',z'$ is bounded by
twice
$$
 \left\|
       \sum_k\mathbb E_{a,b\mid u'}
        p_a p_b\, e\!\left(
           \frac{k\ell(a-1)(b-1)(z'-1)}{2^J}\right)
                  \mathsf P_{ab}h_k
 \right\|_2^2 .                                                 \tag{12}
$$
Indeed one first combines all contributions to each odd
frequency. On the $c$ progression the step is coprime
to all odd denominators. Distinct frequencies remain
distinct with spacing at least $Z^{-2}$. The off-diagonal
inner products are $O(Z^2 X^{-\delta/3})$ by geometric
summation. There are at most $O(Z^2)$ frequencies, so
the off-diagonal row sums are $o(1)$.

On each denominator the permutations act by multiplication
on unit numerators. Diagonalize them in the orthonormal
basis of multiplicative characters. By Cauchy in $k$ on
each coordinate and (11), the expression (12) is at most
a constant times
$$
       Z^2\max_\chi\sum_{0<|k|\le K}
       \left|\mathbb E_{a,b\mid u'}
           p_a p_b\chi(ab)\,
           e\!\left(\frac{k\ell(a-1)(b-1)(z'-1)}{2^J}\right)
       \right|^2 ,
$$
where $\chi$ runs over all characters of the denominators,
including the character of modulus one.

Bound the maximum by the sum over the $O(Z^2)$ characters.
At fixed $k,\chi$ the pair weights are independent of $z'$.
Expand the square and use orthogonality over $z'$ on
its class modulo eight. Bounding the surviving weights
by one gives the collision probability
$$
              \Pr_{x,x'}\left(
                   2^{J-3-v_2(k)}\mid (x-x')(xx'-u')\right),  \tag{13}
$$
where $x,x'$ are independent uniform choices in the same
class modulo eight. This follows by differencing
$(x-1)(u'/x-1)$ and clearing the odd denominators.

For $R=J-3-v_2(k)>0$ the probability is
$O((R+1)2^{-R})$. Indeed $h_0=x-x'$ is uniform on
multiples of eight and independent of $x$. When
$v_2(h_0)=l<R$, the remaining condition is
$$
              (x-h_0/2)^2\equiv u'+h_0^2/4\bmod 2^{R-l}.
$$
The right side is odd, so at most four classes occur.
Each such $l$ costs $O(2^{-l}2^{-(R-l)})$, and
$2^R\mid h_0$ costs $O(2^{-R})$.

Since $J\ge(1-\varepsilon/8)j$, all these exponents
are positive. Summing (13) and using
$\sum_{k\le K}2^{v_2(k)}\ll K\ln(2K)$ gives a squared
bound
$$
               O(Z^4 j^2 K\,2^{-J})
                  \ll Z^4 j^2 2^{-3\varepsilon j/8}.
$$
Cauchy over $z'$ gives a saving much stronger than $Z^{-1}$
because $j\ge\delta m$. The same holds for the rounding
and smoothing errors in §5. Combining with §4 and summing
the integer volumes with their polynomial losses proves
(8).

## 7. Adding the observations

Use the basic record on the positive measure of §3,
so all prime reports and the predictions are available.
On the true rows replace restored late terms by
[Early Bits (5)](paired-intact-early-bits.md#4-the-conditional-harmonic).
By the [boundary estimate there](paired-intact-early-bits.md#exact-grid-words-with-the-final-slots-restored),
this preserves the required $2W$-bit words except on
$e^{-\Omega(W)}$ of the rows. Indeed the restored
contribution changes by at most $e^{-2.2W}$ and the
boundary estimate excludes the critical neighborhoods
of the grid for the late words, including both reference
shifts. Adding an early fraction on the grid of step
$2^{-W}$ just permutes the $2W$-bit cells. Conditioning
on $\mathcal K$ costs a bounded factor.

At fixed $s$ each original late contribution before
restoration is affine in $r$, with slope determined by
$s$. This follows from the fixed divisibilities through
$a_0m$. The restoration approximation depends only on
the prime reports. The early fractions are determined
by the reports and the dyadic row class, since their
inputs are needed only modulo $2^W$ and each Euler
product denominator has at most one factor of two.
Thus the additional observations, using the approximations
also on $\mu$, are all words of the form
$$
            [\beta r+\gamma]_q ,
$$
with slope fixed at $d,s$ and intercept allowed to
depend on the basic record. There are at most $3(W+1)$
words of width $2W$ and four of width at most $\eta m$.

For any one word, membership in any given cell is an
interval condition on $\{\beta r\}$. On $N\le r<2N$
its indicator has an exact expansion into additive row
characters with coefficient envelope of total mass
$O(\ln X)$, independent of the interval. To see this,
if $\{\beta\}$ is rational of denominator at most $2N$
use it directly. Otherwise bracket it by consecutive
Farey fractions of order $2N$ and use their mediant of
denominator at most $4N$. The order of all $\{\beta r\}$
is unchanged inside that Farey interval, since a change
would require $\beta r$ or $\beta(r-r')$ integral.
Thus the selected rows correspond to a cyclic interval
of residues at the mediant, allowing a different interval.
The discrete Fourier coefficients of any interval modulo
$D$ are $O(1/(1+|l|_D))$ at index $l$, where $|l|_D$
is the least absolute representative. Index by signed
representatives and pad with zeros to $4N$ if necessary.
The frequencies are fixed by $d,s$ and the envelope
is uniform in the record.

Now take a test centered over the uniform word of the
slot for each enlarged record. Expand over the possible
values of all extra observations and then by these
additive characters. Centering is preserved on each
term since the coefficients depend only on the basic
record. After normalization by the coefficient envelopes
we can apply (8), also allowing the additional twist of
the theorem. The total cost on $\mu$ is
$$
           \ll 2^{6W(W+1)+4\eta m}
                   (C_1\ln X)^{3(W+1)+4} Z^{-1/2}
                         \ll Z^{-1/4}
$$
with $C_1$ absolute, for instance when $c_0^2,\eta\le\zeta/64$
in addition to the earlier smallness conditions. Transfer
the bounded test back to the true joint law and restore the exact words, paying the exponential
errors only once. This proves the test assertion and
hence (2) by duality.
