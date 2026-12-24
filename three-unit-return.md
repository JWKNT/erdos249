# Three unit coefficients with a strict drop and exact recovery

Write $a_j=\varphi(j)/2$, $P_2=0$, $P_j=2P_{j-1}+a_j$ for $j\ge3$,
$s_j=\sum_{h\ge1}2^{-h}a_{j+h}$ and $W(n)=2a_n+a_{n+1}$.
For three centers put
$$
 D_j(f)=f_{n_3+j}-f_{n_1+j}-f_{n_2+j},\qquad
 M_j=1+v_2(D_j(P)),\qquad e_j=D_j(s)/2^{M_j}.
$$

**Unconditional result.** There are unbounded scales $X$ at which for each of
$\gg X/\ln X$ depths $K\asymp X$ there are $X^{1-o(1)}$ disjoint
triples of distinct centers $n_i\asymp X$ such that
$$
\begin{gathered}
 D_{-1-K}(a)\text{ is odd},\qquad W(n_3)=W(n_1)+W(n_2),\qquad
 |D_0(a)|\asymp X,\\
 M_{-1}=(2+o(1))\ln\ln X,\qquad M_0=O(1),\qquad M_1=M_{-1}+2,\\
 D_1(P)=4D_{-1}(P),\qquad D_1(s)=4D_{-1}(s),\qquad e_1=e_{-1}.
\end{gathered}                                                     \tag{1}
$$
One common level triple works. The positions $n_i-1-K$ stay legal at
depths $K,K+1,K+2$ and give actual midpoints. The absolute normalized endpoint errors are at most
$X/(\ln X)^{2\ln 2+o(1)}$. Section 6 allows us to arrange that they grow at
that rate. A separate [two-position argument](two-unit-return.md) gives a growing middle level.

We use a **difference** of two blocks of the same type and a
**single** block of another type. This last block is chosen after
examining the large Fourier coefficients of the first type.
It has much smaller $W(n)/n$ while its position remains nearby.

## 1. Prime tuples with a nonnegative Fourier weight

Here are the analytic inputs and the details needed to use unequal
fixed slopes. Throughout, $M$ tends to infinity through primes,
$w\to\infty$ sufficiently slowly, $U=\prod_{p\le w}p$,
$B=\ln\ln M$, $w\le\ln B$ and
$$
             \Lambda=\left(\frac{\varphi(U)}{U}\ln M\right)^k.
$$
Fix a sufficiently large $k$. For any fixed distinct positive integers
$A_i$ take $L_i(z)=A_iUz+1$, $1\le i\le k$. Call $z$ rough if
no $L_i(z)$ has a prime factor below $M^\rho$, for a sufficiently
small fixed $\rho>0$. A hit means that at least two $L_i(z)$ are
prime and $z$ is rough.

* In a fixed dyadic interval $[N,2N)\subset [1,M]$, $N\asymp M$,
  let $\chi(z)\ge0$ be a trigonometric polynomial with a bounded
  number of terms and bounded coefficients, with arbitrary frequencies.
  Then
  $$
   \frac{\Lambda}M\sum_{z\text{ hit}}\chi(z)
      \ \ge\ c_k\frac1M\sum_z\chi(z)-o(1),                      \tag{2}
  $$
  with both sums on the interval.
* On $\mathbb Z/M\mathbb Z$, represented by $[1,M]$, take
  $0\le F\le\Lambda\mathbf1_{\rm rough}$. With normalized Fourier
  transform and $m_F=\mathbb E F$,
  $$
    m_F\ll1,\qquad \|\widehat F\|_{5/2}\ll m_F^{1/2},\qquad
    \sum_{\xi\in J}|\widehat F(\xi)|^2\ll m_F                   \tag{3}
  $$
  for every bounded-cardinality frequency set $J$, the last implied
  constant independent of that bound once $M$ is large enough.

For (2) use [Matomäki–Shao, Theorem 6.2 and the proof of
Proposition 7.2](https://arxiv.org/pdf/1512.03213#page=14).
The proposition is stated for common slopes. Here is the adaptation.
First hold $w$ fixed, above all prime factors of the $A_i$ and
$A_i-A_j$ for $i\ne j$. Use the proof of their Lemma 3.2 with
the large fixed exponent of Section 9, simultaneously on the
finite list of phases $\gamma/(A_iU)$ for each frequency $\gamma$
of $\chi$ and each $i$. This gives a single $Q$ at most a fixed
power of $\log N$. Retain classes $c\bmod Q$ with
$\gcd(\prod_i L_i(c),Q)=1$. Their number is
$Q\prod_{p\mid Q,\,p>w}(1-k/p)$. For $z=Qn+c$ the tuple has no
roots at $p\mid UQ$ and exactly $k$ distinct roots at every other
prime. Its singular series is uniformly comparable to
$$
   (U/\varphi(U))^k\prod_{p\mid Q,\,p>w}(1-k/p)^{-1}.
$$
The coefficients are positive and polylogarithmic.

In their Section 9, (9.1) and (9.3) concern the weight alone.
One can use the approximations with $i=1$ for these two estimates.
For (9.2) one checks a *single* prime form at a time, so in that
calculation take the paper's $W=A_iU$, $h_i=0$, $b=1$. In detail,
for each $i$ the phase
$\gamma$ has the form $A_iU a/q+\beta$ of (9.5), with either
$q\mid Q$ or $q/(q,Q^2)\ge(\log N)^A$. Indeed one makes the
Dirichlet approximations in Lemma 3.2 to the entire list at once,
then applies its denominator selection, with the complexity
parameter enlarged to bound the length of the list.
The bounds on $\beta$ in (9.5)–(9.6) thus apply separately with
$W=A_iU$. In the major case after
$p=A_iU(Qn+c)+1$ the modulus is $A_iUQr$, with the same prime
main term $A_iUQ/\varphi(A_iUQr)$ in (9.2). In the minor case
$q/(q,(A_iUQ)^2)\ge (\log N)^A/(A_iU)^2$, so the estimates of
Section 9.2, including Lemma 8.5, have the same savings. For clarity on the rescaling in Lemma 8.5, the argument
before (9.6) permits setting a sufficiently tiny $\beta$ to
zero at negligible cost. Otherwise (9.5) forces $q$ to be at
most a fixed power of $\ln N$ and gives
$|\beta|\le (\ln N)^{O(1)}/N$. This absorbs the additional
fixed factors $A_iU$ in the first bound in (9.6). Thus (9.1)–(9.4) give Theorem 6.2
on every retained class of weight at least $N/(Qw^{10})$,
with $\delta=1/2$ and $k$ large enough for two primes.
Rounding $N/Q$ and endpoints costs $O(1)$ terms per class.
Decrease the roughness exponent to pass from $N/Q$ to $M$.
The positive constant in the theorem is independent of the weight
complexity and $w$, as explained just after its statement.

For summation of classes, the normalized nontrivial character sums of
the retained classes are $O_k(1/w)$ by CRT. At a nontrivial local
character the sum vanishes or its relative size is at most $k/(p-k)$
at some $p>w$. Thus their Lemma 7.4 gives (2), losing
$O_{k,\chi}(1/w)$ for fixed complexity, including the cost of light
classes. The use of $w\to\infty$ can be diagonal throughout:
first prescribe an integer bound on all fixed slopes, weight
complexities, coefficients and $M/N$, then take $M$ sufficiently
large for that bound and each fixed $w$. Increase the bound and $w$
arbitrarily slowly. This permits any later choices of **fixed**
parameters, even choices made after passing to a subsequence.
By uniform approximation of a nonnegative continuous function on
a fixed torus by nonnegative trigonometric polynomials (for example
Fejér averages), (2) holds also for such a function of finitely
many phases, including $z/M$. Indeed (3) controls the error on the
left. In particular we may localize to smaller open intervals.

For (3), [Green–Tao, Propositions 3.1 and 4.2](https://arxiv.org/pdf/math/0405581#page=7)
give a majorant $C_{k,\rho}\beta_R\ge\Lambda\mathbf1_{\rm rough}$
with $R=\lfloor M^{\rho/2}\rfloor$. The singular series of our tuple
is $\asymp(U/\varphi(U))^k$. We have
$\widehat\beta_R(0)=1+o(1)$ and
$\sup_{\xi\ne0}|\widehat\beta_R(\xi)|=o(1)$.
Indeed in their Fourier expansion the nonconstant fractions have
denominators $w<q\le R^2$ and coefficients $O_k(q^{-1/2})$.
At any frequency the nearest such fraction costs $O_k(w^{-1/2})$,
and the others cost $O_k(R^4\ln M/M)$ by spacing and the geometric
sum bound. Restriction applied to $F/\beta_R$, set to zero at zeros,
gives the middle estimate in (3), since
$\mathbb E F^2/\beta_R\ll m_F$ as in [Matomäki–Shao,
Proposition 5.1](https://arxiv.org/pdf/1512.03213#page=10).
For the last estimate apply Cauchy–Schwarz against $\beta_R$ to
$\mathbb E F(z)\sum_{\xi\in J}b_\xi e(\xi z/M)$.
The weighted mean square of the polynomial is at most
$(1+o_J(1))\sum|b_\xi|^2$ by the Fourier estimates just obtained.

## 2. The entering levels are spread out

Suppose $n=DUz+u$ with fixed positive integers $D,u$, and no form
$n-j$, $j\ge1$, proportional to any $L_i$. Use the finite measure
$\Lambda/M$ per rough $z\in[1,M]$. We show
$$
 V=1+v_2(P_{n-1})=(2+o(1))B\quad\text{off a set of measure }o(1),
 \qquad \sup_a\operatorname{mass}(V=a)=o(1).                    \tag{4}
$$
We give details since one cannot transfer small exceptional sets
merely by forgetting roughness. Discard $z<M^{1/2}$ at a cost
of $o(1)$ mass so that all predecessor arguments below are positive.

We use the elementary upper sieve for at most $k+1$ excluded
residues per prime up to a sufficiently small fixed power of
the interval length. To recall a version with controlled expansion,
for a cutoff $Z_0$ split primes into
$(Z_0^{2^{-i-1}},Z_0^{2^{-i}}]$, $i\ge0$, ignoring bounded primes
if needed. Use even Bonferroni truncation at $2(C+i)$ hits in
each block and multiply these nonnegative upper bounds.
In the independent residue model the mean is at most a constant
times the product of the survival probabilities. Indeed the sum
of hit probabilities in each block is bounded by a constant $D_k$
by Mertens, the survival product is bounded below for primes above
$2k+2$, and errors $D_k^{2(C+i)+1}/(2(C+i)+1)!$ are summable.
The expansion has squarefree moduli at most $Z_0^{4C+4}$
and at most $(k+1)^{\omega(d)}$ classes per modulus $d$, with
coefficients of size at most one. Thus it may be multiplied
by congruence conditions at disjoint primes and averaged on an
interval at a cost of one rounding error per term. We take $\rho$
small enough that $\rho(4C+4)<.01$.

Set $r=1+\lfloor3B\rfloor$, $Z=\exp((\ln B)^2)$ and
$Y=M^{1/B^6}$. At $w<p\le Y$ record each root of the $k$ forms.
For $Z<p\le Y$ also record the $r$ roots of $n-j$,
$1\le j\le r$. They are all distinct there for large $M$:
the relevant nonzero determinants after removing $U$ are $O(B)$.
In the independent model, at each prime every listed root gets
probability $1/p$, with the remaining probability on no hit.

Under the rough measure **every event** of these predecessor
records has mass at most a fixed constant times its independent
probability conditional on no candidate hits, plus $o(1)$ uniformly.
Indeed use the preceding upper sieve on $Y<p<M^\rho$.
For the primes through $Y$ use the complete record law by
Bonferroni as in [prime Poisson comparison, Section 2](prime-poisson.md).
Here the independent mean number of nonempty records is $O(B^2)$.
Take $m=\lceil B^3\rceil$. The patterns of more than $m$ hits
are bounded by the $m$th factorial moment divided by $m!$.
On each specified pattern of at most $m$ hits use the neighboring
truncations of orders $m-1,m$ on the remaining primes. Together the
independent errors are $\ll e^{O(B^2)}(O(B^2))^m/m!$, negligible
even after multiplication by $\Lambda$. In the expansion the
small-prime moduli are at most $Y^{2m}$, and the multiplicity per
modulus is at most $(2(k+r))^{2m}=M^{o(1)}$. Thus CRT rounding
after the upper sieve costs $O(M^{.1})$ in unnormalized counts.
The two independent candidate survival factors together are
$\ll1/\Lambda$ by Mertens. This proves the asserted domination.

Conditional on no candidate hits, at $Z<p\le Y$ each predecessor
root has probability $1/(p-k)$. Replace the vector at each such $p$
by $r$ independent Poisson counts of that mean, at total variation
cost $O(\sum_{p>Z}r^2/(p-k)^2)=o(1)$. Give each count weight
$v_2(p-1)$. By [the prime sum estimates (2)–(5)](prime-poisson.md),
the sums per coordinate can be coupled to independent compound
Poisson variables of parameter $B$ with mark law $2^{-j}$,
$j\ge1$, within $O((\ln B)^2)$ simultaneously except with
probability $o(1)$. Indeed the weighted discrepancy in Poisson
means per coordinate with weights $2^{j/4}$ is $O(\ln B)$.
The replacement of $1/(p-1)$ by $1/(p-k)$ costs $O_k(1)$ in
this estimate. Exponential Markov and a union bound suffice.

Here are the omitted factors in the actual integers $n-j$.

* The power of two contributes $O((\ln B)^2)$ outside mass $o(1)$
  by sieving in a progression modulo $2^{\lceil(\ln B)^2\rceil-O(1)}$.
  The odd primes through $w$ contribute $O(w\ln w)$ deterministically.
* For the other omitted odd primes through $M^{.1}$ the sum of
  $2^{v_2(p-1)/4}/p$ is $O(\ln B)$ by the same prime estimates.
  For any squarefree product $d\le M^{.3}$ of these primes,
  imposing $d\mid n-j$ costs mass
  $\ll d^{-1}\prod_{p\mid d}(1-k/p)^{-1}$ by the upper sieve,
  since this is one class modulo $d$. Split the prime divisors
  into at most six groups of product $\le M^{.3}$ by filling
  consecutively. Every completed group except the last has
  product $>M^{.2}$. As in [the omitted factor estimate (8)](prime-poisson.md),
  summing over eligible subsets with weight
  $\prod 2^{v_2(p-1)/4}$ costs at most $B^{O(1)}$. This bounds
  the total contribution by $O((\ln B)^2)$ outside mass $o(1)$
  even over all $r$ positions.
* For a prime divisor $p>M^{.1}$ with $p\equiv1\bmod 2^a$,
  $a=\lceil(\ln B)^2\rceil$, put $m=(n-j)/p\ll UM^{.9}$.
  For each $m$ count $p\ll UM/m$ in that progression, ignoring
  the integrality of $z$ but sieving $p$ and the $k$ forms
  $A_i(mp-u+j)+D=D L_i(z)$ at primes not dividing $D$.
  Outside the prime factors of
  $$
   2mD\prod_i A_i(D-A_i(u-j))\prod_{i<l}(A_i-A_l)
  $$
  there are $k+1$ distinct roots, and the integer displayed is
  nonzero by hypothesis. Sieve through $M^{\rho'}$ with fixed
  $0<\rho'\le\rho$ sufficiently small. The progression to sieve
  has length of order $UM/(m2^a)\gg M^{.09}$ when the upper
  endpoint is taken with a fixed sufficiently large constant.
  The loss from the omitted primes is $B^{O_k(1)}$ by Mertens
  (split at $(\ln M)^2$). The count is therefore
  $\ll B^{O_k(1)} UM/(m2^a(\ln M)^{k+1})$.
  Summing over $m$, multiplying by $\Lambda/M$, and using
  $U\le B^{O(1)}$ gives $o(1)$ even after summing over $j$.
  There are boundedly many such large prime divisors per integer.

Consequently the minimum of $v_2(\varphi(n-j))+j-1$ for
$1\le j\le r$ is within $o(\sqrt{B/\ln B})$ of the corresponding
model minimum in the sense of the above upper domination.
By [the compound Poisson minimum](poisson-extremes.md) the model
has a unique minimum with gap exceeding any such error with
probability $1-o(1)$. Its minimum is $(2+o(1))B$ and, after
centering and division by $\sqrt{6B/\ln B}$, has continuous
limiting law. For example, in the notation there the survival
probability of the centered, rescaled minimum at $x$ is
$\prod_{0\le s\le 3B}(1-\Pr(Z\le a+bx-s))\to\exp(-e^x)$.
Thus any interval of length $o(\sqrt{B/\ln B})$
has probability $o(1)$ uniformly. Later terms cannot attain the
minimum, which reads $1+v_2(P_{n-1})$ exactly by uniqueness.
This proves (4).

## 3. The tuples and the physical intervals

Take the [fixed tuple in Sections 2–3 of the bounded-weight argument](bounded-return.md).
We recall the notation for this primary tuple and use primes on the
symbols of a second tuple constructed below. There are fixed positive
$b_1<\cdots<b_k$ and $F$. For $e=(i,j)$, $i<j$, put
$$
 g_e=b_j-b_i,\quad u_e=b_i/g_e,\quad D_e=F/g_e,\quad
 f(a)=\varphi(a)/a,\quad C_e=2f(u_e)+f(u_e+1).
$$
These $u_e,D_e$ are integers. At hits of the two candidates
$1+Ft/b_i,1+Ft/b_j$ we have for $t$ large
$$
 n_e(t)=D_et+u_e,\qquad
 a_{n_e(t)}=\alpha_e t,\qquad W(n_e(t))=\omega_e t,\qquad
 \alpha_e=D_e f(u_e)/2,\quad \omega_e=D_e C_e/2.
                                                                    \tag{5}
$$
The formulas follow from $n_e(t)=u_e(1+Ft/b_i)$ and
$n_e(t)+1=(u_e+1)(1+Ft/b_j)$. Enlarge $F$ by a fixed multiple to
make all coefficients integral. No predecessor form is proportional to
a candidate since $b_i-h g_e$ for $h\ge1$ is never a vertex.
We use $t=Uz$ for primary blocks.

Choose $k-1$ small positive rational $y_i$, increasing so fast
that $y_{i+1}\min_e D_e>10^5y_i\max_e D_e$, with $y_{k-1}<1/4$.
Apply (2) in each interval $y_i<z/M<1.001 y_i$, using a
continuous cutoff. Pass to a subsequence with a fixed primary
edge $e_i$ in each interval whose hits have positive lower mass.
Let $F_i$ be $\Lambda$ times the indicator of its rough two-prime
hits there, keeping only the typical levels of (4). Thus
$m_{F_i}\ge\delta>0$. Put $H_i=y_i D_{e_i}$. Primary centers
of type $i$ lie in
$$
               [H_i,1.002H_i]UM.
$$

Here and below all selections retain an unbounded subsequence.
For each $F_i$ order the nonzero frequencies by decreasing
$|\widehat F_i|$ (arbitrary rule for ties), and pass to a
subsequence along which the modulus at each fixed rank converges.
By (3) the squared limits are summable. Keep a finite initial
segment for each $i$ with the sum of squared limits *after* it
below $\delta^2/8$. Denote the concatenated vector of kept
frequencies divided by $M$ by $\theta\in\mathbb T^d$, which
can vary with $M$.

For each $l\in\mathbb Z^d$ pass diagonally to a subsequence on
which the centered integer representative of $M l\cdot\theta$
modulo $M$ is constant $k_l$ or tends to infinity in absolute value.
The former $l$ form a subgroup and $l\mapsto k_l$ is additive.
There is a fixed $\tau\in\mathbb R^d$ with
$l\cdot\tau=k_l$ for all such $l$, by choosing a basis of the
subgroup. For uniform $1\le z'\le M$, the pair
$$
          (z'/M,\,z'\theta-\tau z'/M)
$$
converges in law to Lebesgue measure on $[0,1]$ times Haar
measure on the subgroup annihilated by these $l$. Indeed on
their characters the second coordinate gives one identically
for large $M$ and on every other fixed character the normalized
sum over any interval tends to zero by the geometric sum bound.
This also proves the assertion for a disconnected subgroup.

We now choose the second tuple. Write $R=\prod_e\omega_e$.
For each second edge $f'=(i,j)$ we require, for one common
interval $y'<z'/M<1.001y'$ inside $(0,1/2)$,
$$
\begin{gathered}
 .93H_i UM < n'_{f'}(URz') < .95H_i UM,\\
 c_{f'}=R\omega'_{f'}/\omega_{e_i}\in\mathbb Z_{>0},\qquad
 c_{f'} z'/M < \min(.001,\, .01/(1+\|\tau\|_\infty)),\qquad
 \alpha'_{f'}/\omega'_{f'}\ne\alpha_{e_i}/\omega_{e_i}.            \tag{6}
\end{gathered}
$$
The first line concerns positions and the second concerns increments.

For clarity, take consecutive gaps in the second construction
within relative $.001$ of $T/H_i$ with fixed sufficiently large
$T$. The gap selection proof in [bounded-return.md](bounded-return.md)
allows these intervals. Choose preliminary vertex windows of
sufficiently small fixed positive multiples of $T$ about positions
with the given consecutive gaps, and then use exactly that CRT
and random selection. The ratio of successive desired gaps is
below $10^{-5}$, so all gaps starting at $i$ are within relative
$.002$ of $T/H_i$. Require the nonvertex condition for predecessors
using the private gap primes as there. In translating by a common
integer to get the $b'_j$, give each vertex its own finite set of
private prime divisors above all the gaps. The products of
$1-1/p$ over these sets can be made as small as desired and
decreasing by arbitrarily large factors from vertex to vertex,
by Euler's theorem on reciprocal primes. The factor estimates in
that proof still apply to the *other* factors because the new
CRT conditions are fixed before averaging the translation.
Consequently, in every edge, $f(u'_{f'})$ and $f(u'_{f'}+1)$
are arbitrarily small and the second divided by the first is
arbitrarily small. This gives the last condition of (6), since
the second slope ratios approach $1/2$ and the first ones are
strictly below $1/2$. Take $F'$ large enough for integrality and
$y'=.94 T/(F'R)<1/4$. This gives the position condition. Lastly,
$$
  c_{f'} z'/M
    = \frac{C'_{f'}}{2\omega_{e_i}}
      \frac{n'_{f'}(URz')-u'_{f'}}{UM}
$$
is as small as needed by our choice of private factors,
independently of the size of $F'$. This proves (6).

## 4. Matching a difference to a single block

On the interval in (6), impose simultaneously
$$
      \|c_{f'}\theta_l z'\|_{\mathbb T}<.05
                  \quad(1\le l\le d,\ \text{all } f').           \tag{7}
$$
The limiting law above and (6) give a positive mean for a
continuous cutoff supported here. Indeed a small fixed neighborhood
of zero in the Haar factor works for every point of a closed
subinterval of positive length. By (2) there is a second edge
$f'=(i,j)$ with positive lower mass of hits in this set, along
a further subsequence, now with candidates
$1+(F'R/b'_l)Uz'$. Remove atypical levels by (4), and require
$v_2(z')\le J_0$ for a large enough fixed $J_0$. The removed
mass for the latter condition is $O(2^{-J_0})$ by the upper
sieve in that residue class, since 2 divides $U$.
Let $G$ be $\Lambda$ times the indicator of retained parameters.
Write $F_*=F_i$, $c=c_{f'}$, and $m_G\ge\delta'>0$.

We claim
$$
 \mathbb E_{z,z'}F_*(z)G(z')F_*(z+cz')
   =\sum_\xi |\widehat F_*(\xi)|^2\operatorname{Re}\widehat G(c\xi)
   \gg1.                                                         \tag{8}
$$
The constant term is at least $\delta^2 m_G$, and the kept
frequencies contribute nonnegatively by (7).
For any fixed larger rank cutoff the intervening frequencies
cost at most $m_G(\delta^2/8+o(1))$ by the choice of the kept
segment. Beyond this cutoff the absolute contribution is bounded by
$$
 (\sup_{\rm tail}|\widehat F_*|)^{1/2}
 \|\widehat F_*\|_{5/2}^{3/2}\|\widehat G\|_{5/2}
$$
by Hölder and invertibility of $c$ modulo $M$.
By (3) this tends uniformly to zero as the cutoff tends to infinity.
Here we can take the larger cutoff **after** knowing $\delta'$.

All three entering valuations can be required distinct.
For example let $F_{*,a},G_a$ denote restriction to $V=a$ at
the respective centers. The contribution with the first and
second valuations equal is at most
$$
 \sum_a\|\widehat F_{*,a}\|_\infty^{1/2}
  \|\widehat F_{*,a}\|_{5/2}^{1/2}
  \|\widehat G_a\|_{5/2}\|\widehat F_*\|_{5/2}
 \ll (\sup_a m_{F_{*,a}})^{1/4}
       \sum_a m_{F_{*,a}}^{1/2} m_{G_a}^{1/2}
 =o(1)
$$
by (3), (4) and Cauchy–Schwarz. The same estimate with the two
restricted factors in any other two positions applies to the
other equalities.

## 5. Reading the return

By (6) there is no wrap in (8). Take centers
$$
 n_1=n_{e_i}(Uz),\qquad n_2=n'_{f'}(URz'),\qquad
 n_3=n_{e_i}(U(z+cz')).
$$
They are distinct, $n_2<n_1<n_3$. From (5) we have
$$
  W(n_3)-W(n_1)=W(n_2),\qquad
  D_0(a)=Uz'(\alpha_{e_i}c-R\alpha'_{f'}).
$$
The latter coefficient is a fixed nonzero integer by (6).
Thus $|D_0(a)|\asymp UM$ and $v_2(D_0(a))=O(1)$ since $U$ is
squarefree. Distinct entering valuations give $M_{-1}$ equal
to their minimum. The recurrence now proves the remaining
algebraic claims of (1).

There are $\gg M^2/\Lambda^3$ triples by (8). Each center occurs
in $O(M)$ of them, since fixing one of $z,z',z+cz'$ leaves at
most $M$ choices. Greedy deletion and pigeonholing the levels
give $X^{1-o(1)}$ disjoint triples, with $X=H_iUM$.
All centers are in $[.93X,1.002X]$. Any $K\in[.39X,.41X]$
keeps the three positions legal through the last depth.
By [the pairing sieve](pair-split.md#4-obtaining-the-odd-pairing),
each triple gives $\gg X/\ln X$ depths with $n_3-1-K$ a prime
congruent to $3\bmod4$ and the other two current entries even.
Indeed one excludes the two nonzero shifts by the same uniform
upper bound separately. Incidence counting gives the stated
number of common depths with $X^{1-o(1)}$ triples at each.
At each depth the bits in (1) are much shorter than $K$, so the
finite labels and the full prefixes agree at the required
precisions. This proves the midpoint assertion.

## 6. Size of the real errors in this example

One may arrange $|D_{-1}(s)|,|D_0(s)|\asymp X$, giving an actual
factor $(\ln X)^{2\ln2+o(1)}$ between the absolute normalized
errors at the middle and ends. We specify the details because
this particular family then cannot yield vanishing endpoint errors.

In the secondary tuple we can keep $f(u'_{f'}+2)\ge c_*>0$
for all edges independently of how small we make the private
products in Section 3. To see this, first fix the preliminary
offsets $h_i$ and gaps. Choose the private primes larger than
three times the span of the offsets, requiring divisibility
of a single translated vertex each. None divides the translated
$2h_j-h_i$ (meaning the common translation plus $2h_j-h_i$),
since this offset is not a vertex. The primes up to the fixed
cutoff and those dividing any gap cost a bounded product
independent of the private primes. For unassigned primes above
the cutoff bound the reciprocal sum dividing any of these
translated offsets jointly with the sums for the vertices,
by the same arithmetic progression averaging used in the
[tuple construction](bounded-return.md). The expectation is
$O_k(\sum_{p>P}p^{-2})+o(1)$ for fixed cutoff $P$ and fixed
CRT data as the number of translations tends to infinity.
Thus these sums can all be made bounded, with the vertex
requirements above, by taking $P$ sufficiently large at the
outset. This proves the claimed lower bound, since $u'_{f'}+2$
divides the corresponding translated offset.

For any of our fixed center types $n=DUz+u$ and fixed $h\ge2$,
$$
            f(n+h)=f(u+h)+o(1)
$$
outside rough mass $o(1)$. Indeed the small prime factors through
$w$ match. The expected reciprocal sum from $w<p\le M^{.1}$ in
the rough measure is $O(\sum_{p>w}p^{-2})$ by the same progression
sieve as in Section 2. The larger prime factors contribute $o(1)$
deterministically. Truncating the geometric series at a large
constant and then letting this constant increase shows
$$
 s_{n+1}=n\,\sigma_u+o(UM),\qquad
 \sigma_u=\tfrac12\sum_{h\ge2}2^{1-h}f(u+h)\in(0,1/2]
$$
off mass $o(1)$. The deletions may be made before selecting the
primary spectra and before choosing $G$, respectively.
Since $\sigma_{u'_{f'}}\ge c_*/4$ while
$n_3-n_1=O(C'_{f'}X)$ and $|D_0(a)|=O(C'_{f'}X)$ by (5)–(6)
with constants depending only on the primary tuple, choose all
$C'_{f'}$ sufficiently small in Section 3. Then
$D_1(s)=\sigma_{u_{e_i}}(n_3-n_1)-\sigma_{u'_{f'}}n_2+o(X)$
is negative of size $\asymp X$ and dominates $4|D_0(a)|$ in
magnitude. Now $D_{-1}(s)=D_1(s)/4$ and
$D_0(s)=D_1(s)/2-D_0(a)$ give the assertions.
