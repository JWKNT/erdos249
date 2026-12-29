# Choosing the rotation of the odd difference at almost every start

Work at the single prime crossing of
[Entry Shift](paired-intact-entry-shift.md). In a list of
$O(\ln m)$ translates of the start, visits to the selected
residues there supply every direction on the circle to
any fixed accuracy. Unless both lower signed gains are
positive at order $1/\ln m$, this allows us to prescribe
how the **whole upper odd difference** and both its
references change, at almost every start.

For a half-turn the actual and omitted autocorrelations
of the remote reading have opposite signs. The reference
also changes by a half-turn, so the rotations can cancel
in the original reference subtraction. This does not
establish irrationality.

## 1. Statement

Use [Entry Shift §1](paired-intact-entry-shift.md#1-original-trials-and-bounds)
at $m=10p$ with $p$ prime, $B=\ln m$, $X=2^{m-1}$,
and scales $X-1,X$. Fix any common legal strict gap
$G$ with $p\nmid G$. Thus $\Pi_-$ is the product of
primes below $p$, $\Pi_+=p\Pi_-$, $h_\pm=2q\Pi_\pm$,
and $q$ is uniform among the common legal step primes.
Write $s=2h_-$, $e(u)=\exp(2\pi\mathrm i u)$ and
$\Delta_b F(t)=F(t+b)-F(t)$. Use uniform starts
$t\in I=[2.557X,2.633X]\cap\mathbb Z$ and uniform
original rows $N\le r<2N$. Retain the turns
$$
 \begin{aligned}
 A(t,r)&=D_{+,L}(t+2rh_+),& T_i(t)&=D_{+,m}(t+ih_+),\\
 U(t,r)&=A(t,r)-D_{+,\infty}(t+2rh_+),&
 U_i^*(t)&=T_i(t)-D_{+,\infty}(t+ih_+)
 \end{aligned}
$$
of Entry Shift, where $i=0,1$. Put $\rho=\exp(-1/(8\ln2))$.

**Theorem.** For $0<\epsilon<.1$ there are $c_\epsilon,C_\epsilon>0$
such that, at all sufficiently large crossings, at least
$1-\epsilon$ of the common step primes satisfy one of
the following.

* Both lower signed gains, using the central taper and
  common [Four Advances](paired-intact-four-advances.md)
  weight, exceed $c_\epsilon/B$.
* At least $1-\epsilon$ of the starts $t$ have this
  property for **every** complex unit $\zeta$. There is
  a translation $b=js$, $1\le j\le C_\epsilon B$, with
  $$
    \begin{aligned}
      |\mathbb E_r e(\Delta_b A)-\rho^2\zeta|&<\epsilon,
       &|\mathbb E_r e(\Delta_b U)-\rho^2|&<\epsilon,\\
      |e(\Delta_b T_i)-\zeta|&<\epsilon,
       &|e(\Delta_b U_i^*)-1|&<\epsilon\quad(i=0,1).
    \end{aligned}                                               \tag{1}
  $$
  Given the gap and target, the same index $j$ for all
  readings can be chosen from $q$ and $t\bmod\Pi_+$
  alone. Both starts are in the original scan.

Section 4 gives the joint law for a bounded list of targets.

## 2. Counting visits and their phases

Use the selection of [Entry Shift §3](paired-intact-entry-shift.md#3-selecting-the-starts)
with fixed $0<c<.001$. Write $P_0=2\Pi_-$ and
$$
 J=[\log_2 P_0-2cm,\log_2 P_0-cm]\cap\mathbb Z .
$$
That construction supplies $\gg m/B$ primes
$\mathcal W\subset[p/2,p)$ and $\sigma\in\{0,G\}$.
Use the periodic indicator $E(t)$ that some $n\in J$
gives $y=t+\sigma+n$ odd and divisible by $p$ and by
at least one $w\in\mathcal W$. The index is unique.
Put
$$
    \nu=\sum_{w\in\mathcal W}1/w\asymp1/B,\qquad
    \delta=\mathbb E_t E(t)=(1+o(1))|J|\nu/(2p).
$$
For the function $C$ of Entry Shift (4), put
$z(t)=e(q C(t))$. For fixed $M>1$, $D=\lceil M/\delta\rceil$
and nonnegative integers $k$, set
$$
       L_k(t)=\frac{1}{D\delta}
            \sum_{1\le j\le D} E(t+js) z(t+js)^k .
$$
We claim
$$
  \mathbb E_{q,t}(L_0-1)^2\le M^{-1}+o(1),\qquad
  \mathbb E_{q,t}|L_k|^2\ll M^{-1}+\sqrt c+o(1)
                       \quad(k\ge1\text{ fixed}).             \tag{2}
$$
The leading constants are independent of $c,M$.
Throughout these calculations use independent uniform
residues of $t$ at primes through $p$, with a power
saving by CRT. Truncate $C$ at $m$ with exponentially
small error as in Entry Shift §4.

### Simultaneous indices

For an off-diagonal pair at distance $1\le a<D$ in the
list, translate to $t,t+as$. Condition on $n\in J$
giving the required parity and the hit at $p$ for $t$,
each such event of probability $1/(2p)$. At the other
start the necessary index $n'\in J$ must satisfy
$$
       n'-n\equiv-2a h_-\pmod p,\qquad n'-n\equiv0\pmod2 .
$$
It is unique if it exists, and distinct from $n$.
Let $A_a(q,n)$ indicate its existence. For the triangular
weights $\lambda_a=2(D-a)/(D(D-1))$ we have uniformly in $n$
$$
  \mathbb E_q\left|\sum_{1\le a<D}\lambda_a A_a(q,n)
                       -|J|/(2p)\right|=o(1).                 \tag{3}
$$

Indeed $a h_-\bmod p$ must lie in the interval of
residues $(n-n')/2$ with $n'\in J$ of the prescribed
parity. Its relative length is $|J|/(2p)+O(1/p)$.
Every class of $q\bmod p$ has mass $O(1/p)$ by
the Selberg majorant of Entry Shift §2 applied
to its progression of length $O(m^2)$. All sieve
moduli there are coprime to $p$, so the main bound
is $O(m^2/B)$ with rounding $O(m^{.04})$, and
there are $\gg m^3/B$ common legal primes.
Consequently at each fixed nonzero integer $l$,
$\|l qP_0/p\|>D^{-1/2}$ except on a set of primes
of vanishing proportion, using distance to the
nearest integer. Geometric summation and partial
summation for $\lambda_a$ give a vanishing weighted
Fourier coefficient there. Approximation of intervals
from above and below by fixed trigonometric polynomials
proves (3), uniformly by first using a fixed finite
grid of endpoints.

### Two prime hits

Given the two indices, each target requires a prime
hit from $\mathcal W$. No prime in the set can hit
both since it divides $h_-$ and $0<|n-n'|<p/2$.
Replacing the two hit indicators by their counts
costs $O(\nu^3)$ in mean for their product, by
the third factorial moment of the total count.
Thus the joint probability is $\nu^2+O(\nu^3+\nu/m)$,
since identical primes are excluded. Averaging with
(3) gives $(1+o(1))\delta^2$ for the weighted
off-diagonal probability, including the factor
$|J|/(2p)$ for the first index. The diagonal costs
$1/(D\delta)$ and $\mathbb E L_0=1+o(1)$, proving
the first bound in (2).

For $k\ge1$ sample all old residues given the parity.
Draw $w,w'$ independently in $\mathcal W$ with law
$\mu_w=1/(\nu w)$ and overwrite their respective
residues to force the two hits. The weighted model
for the product of counts is exactly $\nu^2$ times
this experiment restricted to distinct draws.
Repeated draws have probability $O(B/m)$.

Apart from negligible exceptions, overwriting these
residues multiplies $z(t)^k\overline{z(t+as)^k}$ by
$$
                       e(qD_n/w)e(qD'_{n'}/w').
$$
The coefficients are computed before the replacements,
independently of $w,w'$. In particular $D_n$ depends on
neither $q$ nor $a$. To check this, in each $C$ sum use
the list of at most twenty labels divisible by $p$.
The original residues at $w,w'$ miss both lists except
with probability $O(1/m)$. A new hit from $w$ in the
other list would require an index $v$ on side $\sigma'$
with
$$
       v-n+\sigma'-\sigma\equiv0\pmod w,\qquad
       v-n+\sigma'-\sigma+a s\equiv0\pmod p .
$$
There are $O(1)$ possible indices in the first congruence,
each costing one class of $q\bmod p$ in the second,
as $1\le a<p$. They cost $O(1/p)$ in the prime average
with the indicator $A_a$ retained. For the reverse hit,
sum first over $n'$ and use displacement $-a$.
This bounds the reverse exceptions after averaging in $n$
since at fixed $q,a$ the eligible map $n\mapsto n'$ is
injective.

Thus each replacement affects only its own list.
By Entry Shift §4, up to sign,
$$
 D_n=k P_0\,2^{-n}\big(F(y)-2^{-|e|}F(y')\big)
$$
with the second term only for the possible later
companion $y'$ at lag $|e|$ there. Here $F$ uses the
original residues at primes below $p$. The argument
there gives $2^{cm/2}\le|D_n|\le 2^{3cm}$ except
on $o(1)$ old assignments, also after the fixed
multiplier $k$. Therefore, by Entry Shift (3) and
Cauchy, the function
$$
       F_n(q)=\mathbb E_{\rm old}
                    \left|\sum_w\mu_w e(qD_n/w)\right|
$$
satisfies $\mathbb E_q F_n(q)\ll\sqrt c+o(1)$ uniformly in $n$.

Take absolute values after averaging in $w$, bounding
the second factor trivially. The absolute pair mean
averaged in $q$, before normalization by $\delta^2$,
is at most
$$
          \frac{\nu^2}{2p}\sum_{n\in J}
               \mathbb E_q A_a(q,n) F_n(q) + o(\nu^2)
$$
uniformly in $a$ at fixed $c,M$. Average in $a$ with
weights $\lambda_a$ **before** bounding the mean
of $F_n$. Since $F_n\le1$, (3) gives a bound
$O(\delta^2\sqrt c)+o(\delta^2)$.
Adding the diagonal proves (2).

## 3. Prescribing the rotation

For any fixed tolerance $\xi>0$ and positive integer $d$,
the selected list
$$
             z(t+js),\qquad 1\le j\le D,\quad E(t+js)=1
$$
contains at least $d$ entries within chord $\xi$
of **every** unit, except on an arbitrarily small
fraction of $(q,t)$, for suitable $M,c$.
Indeed choose finitely many arcs, one contained
in each such neighborhood. Use nonnegative continuous
functions bounded by one, of positive integral
supported on the respective arcs. Approximate them
uniformly by fixed trigonometric polynomials to
within a quarter of their integrals. By (2) and
Markov, taking $M$ sufficiently large, then $c$
sufficiently small, we have $L_0$ as close to one
and each required $L_k$ as close to zero as needed.
Thus each arc receives at least a fixed positive
multiple of $D\delta\ge M$ entries. Markov again
gives the assertion for at least $1-\epsilon/2$
of starts for at least $1-\epsilon$ of primes.

Take $\xi=\epsilon/4$ and choose the first such
$j$ approximating $\zeta z(t)$. These decisions use
only the indicated residues, since $C$ is periodic
modulo $\Pi_+$.
Let $\eta_q=\min_i\bar H_{-,i}$ be the tapered lower
discrepancy of Entry Shift §5. By (6) there and
telescoping,
$$
  \mathbb E_t\max_{1\le j\le D}
       |e(\Delta_{js}D_{+,\infty}(t+b'))
                      -z(t+js)\overline{z(t)}|
           \le D(8\pi\eta_q+O(X^{-.05})).
$$
This is uniform at $b'=i h_+$ and $b'=2rh_+$,
as all the additional translations have size
$O(Nh_+)$. If the lower gain alternative fails,
Four Advances gives $\eta_q\le c_\epsilon/(2B)$
for large scales. Since $D\ll_{\epsilon,d} B$,
choosing $c_\epsilon$ sufficiently small bounds
each reference error and the row mean of the
remote error by $\epsilon/4$ outside another
$\epsilon/2$ fraction of starts.

Uniformly in the indices $j$ under consideration,
$$
      \mathbb E_r e(\Delta_{js}U)=\rho^2+o(1),\qquad
                    |U_i^*|=O(1/B).
$$
Indeed the proof in Entry Shift §5 applies since
$0<2j<p$, as detailed below. The complete derivative
units approximate $\zeta$ to within $\epsilon/2$
in mean chord on the good starts. Multiplication
by the respective omitted units now gives (1).

## 4. Joint law and the shared rotation

For each fixed $d$ we can use distinct indices
$j_1,\ldots,j_d$ for arbitrary prescribed targets
$\zeta_1,\ldots,\zeta_d$, even if some coincide.
Allow the constants to depend on $d$ and reduce
the tolerances as needed in §3. Write $b_l=j_l s$.
On the same good starts the law over uniform rows of
$$
     \big(e(\Delta_{b_l}A), e(\Delta_{b_l}U),
             e(\Delta_{b_l}T_0), e(\Delta_{b_l}T_1)\big)_{l=1}^d
$$
is within $\epsilon$ in bounded Lipschitz distance,
for the sum of chord metrics, of
$$
     \big(\zeta_l Z_l\overline{Z_0}, Z_l\overline{Z_0},
                   \zeta_l,\zeta_l\big)_{l=1}^d ,
$$
where $Z_0,\ldots,Z_d$ are independent with law
$\rho\delta_1+(1-\rho)\,\mathrm{Haar}$ on the unit circle.

It suffices to check the joint limit of the unshifted
and $d$ shifted omission units. At each fixed integral
Fourier vector use [Poisson §§2–4](paired-poisson.md)
on all nonzero coordinates together. Between distinct
copies the differences of the labels have form
$$
         u h_+ + vG + 2a h_- + e,\qquad
       |u|,|v|\le1,\quad 0<2|a|<p,\quad |e|\le3m .
$$
They are nonzero by legality of $q$ when $v\ne0$,
and by $h_->3m$ and $h_+=p h_-$ otherwise.
The discarded difference primes and CRT errors in
Poisson therefore obey the same bounds up to fixed
factors. The small-prime products remain constant
along rows within each copy, with the same bounds.
The local first-moment exponents add, giving
$\ln\rho$ per nonzero coordinate. This proves
the claimed independence in the limit uniformly,
also against bounded Lipschitz tests by finite
uniform nets and Fourier approximation. Applying
the complete-turn chord bounds of §3 proves the
statement.

In particular the same factor $\zeta_l$ appears at
each reference and at the remote pair. This explains
why the translation test alone allows the original
comparison to agree with its omission.
