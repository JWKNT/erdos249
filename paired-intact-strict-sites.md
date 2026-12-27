# Interior sites on the two sides of a strict gap

We keep one full proper-divisor sum on each side of a **single**
strict gap, with their original weights and signs. In the signed
estimate the entire opposite side may even be left intact. For
the two individual sums we also prove a joint conditional
distribution result for blocks of $\gg\sqrt m$ bits. The starts
range over ordinary intervals. No averaging over changes of slot
indices or over unrelated shifts is used.

## 1. Two estimates

Use the [disjoint lists](paired-disjoint.md#1-the-statistic) at
a large integer scale $X$. Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad h=2p_*\Pi,\quad N=\lfloor X^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}
      \right\rfloor,\qquad e(x)=\exp(2\pi i x).
 \end{gathered}
$$
Here $p$ denotes a prime and an allowed step uses any prime
$p_*\in[m^3,2m^3]$ dividing none of $G+a$, $|a|\le3m$, for the
physical gap $G$. Take $t$ uniform in any integer subinterval
$I$ of the consecutive starts $3x-3+j$ with $4\mid x$,
$.852X\le x\le.878X$, $0\le j\le11$. Take $r$ uniform on the
integers $N\le r<2N$, independently. Define
$$
 \begin{aligned}
 F_R(y)&=\prod_{p\mid y,\ p\le R}(1-1/p),\qquad
 \chi(y)=\mathbf1_{(y,\Pi)=1},\\
 V(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi)=1}}\varphi(d)
         =yF_P(y)-\chi(y)-\varphi(y),\\
 D_b(a)&=\sum_{u,v=0}^1(-1)^{u+v}\sum_{j=1}^b
              2^{-j}V(a+uh+vG+j),\\
 A_i&=D_L(t+2rh)-D_m(t+ih),\qquad
 Y_i=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i .
 \end{aligned}
$$
The identity for $V$ follows by including both endpoints,
summing over the divisors of the part prime to $\Pi$, and
removing the endpoints when present.

Call $v=0,1$ the two sides. Each contains a remote arm with
base $t+2rh+vG$ and a reference arm with base $t+ih+vG$,
$i\in\{0,1\}$. A site is one argument at a specified arm,
$u$ and slot $n$. Fix $0<\epsilon<.1$ and $A\ge1$. Call
$\epsilon m\le n\le(1-\epsilon)m$ interior. Set
$$
 J=\lfloor c\sqrt m\rfloor,\quad D=2^J,\quad
 s=\lfloor\nu J\rfloor,\quad K=2^s,\qquad
 J_0=\lfloor\nu\sqrt J\rfloor
$$
with $c>0$ sufficiently small, then $\nu>0$ sufficiently small.

At every sufficiently large scale there are at least
$X m^{-O(1)}$ strict center pairs in the
[controlled family](paired-gap-primes.md), representing at least
$X^{1/2+\delta-o(1)}$ distinct gaps for some fixed $\delta>0$,
with the original odd pairing, satisfying both estimates below
simultaneously for all their allowed steps and either reference.

### Signed estimate

On one side take the low list, restricting $d$ to $d\le D$
throughout with the cofactor test unchanged. Restore **all**
terms at any one interior site on that side. Optionally restore
the full terminal slots $j\ge m-s$ through the respective cutoffs
on that side too. On the opposite side use the same rule with
any interior site, just the low list, or the **entire original
side**. Denote the resulting reading by $Z_i$. Then
$$
 \boxed{\displaystyle
   \mathbb E_r\max\left|\mathbb E_{t\in I} e(k(Z_i-U_i))\right|
       \ll_{\epsilon,A}
       \begin{cases}
          (\ln m)/m & 1\le|k|\le m^A,\quad |I|\ge X/m^A,\\
          1/\sqrt m & 1\le|k|\le K,\quad |I|\ge X/K .
       \end{cases}}                                             \tag{1}
$$
In each line take the maximum over its integer harmonics,
intervals, allowed steps, references, sides and site choices.
One may omit $U_i$ or use the omission of the altered list
(continuing the same low or full terminal rule). One may also
use separate integer harmonics within the indicated upper
bound on each side, nonzero on the side with the specified
interior restoration.

In fact the opposite factor may be any function of its translated
base $t+vG$ bounded by one in modulus and chosen before the
search for pairs. One may prescribe up to $m^A$ or $K$ choices,
respectively, per row, step and discrete trial (site choices,
list rules, references and harmonics). The menu is common to
all intervals $I$ and independent of $G$. This explains why
an entire opposite side, including its true omission, is
admissible. The estimate concerns a signed average over starts.
It leaves open the intact product on both sides.

### Joint conditional blocks

Choose any two interior sites on opposite sides,
$z=t+a_1(r)$ at slot $n$ and $z'=t+a_2(r)+G$ at slot $n'$.
They may be on different arms. For $|I|\ge X/K$ disclose data
$\mathcal D$ consisting of

* $r$, $\lfloor Kt/X\rfloor$ and $t\bmod K$,
* the low $s$ bits of **both** $V$ and $\varphi$ at **both** sites,
* the valuations through primes $p\le 2^{4J_0}$, capped at
  $1+\lfloor\log_p 2^{4J_0}\rfloor$, of at most $A J_0$
  integer affine forms in $t$. These forms may depend on the
  row, trial and selected gap. Zero takes the cap.

Write $b_n(w)=\lfloor K\{w/2^n\}\rfloor$. For each of
$F,F'\in\{V,\varphi\}$ independently, we have
$$
 \boxed{\displaystyle
 \mathbb E_{\mathcal D}
 \left\|\mathcal L\big((b_n(F(z)),b_{n'}(F'(z')))\mid\mathcal D\big)
         -\operatorname{Unif}(\{0,\dots,K-1\}^2)\right\|_{\rm TV}
         \ll_{\epsilon,A}\frac{1}{\sqrt m}.}                \tag{2}
$$
For sites on the same arm this holds even at **every fixed row**.
The comparison uses the actual marginal law of the disclosed data.
It concerns two individual sites, with no assertion of a uniform
marginal for an entire intact side.

There is also a one-coordinate version of (2). Disclose in
addition the other tested block and **any prescribed $s$-bit
message** from that other side. The remaining block has the
same bound against uniform in conditional mean over the rows.
The message can be any function of that side's translated base,
specified before selecting the pairs as for (1). For instance
it can encode the bin occupied by the entire signed phase of
that side. This version makes no uniformity assertion about
the disclosed block given the message.

For the two individual sites alone we also have the rates
of (1) for their signed harmonics. For example, take
$z=t+2rh+n$ and $z'=z+G$ with any interior $n$. Then
$$
   \max_{r,I,k,n}\left|\mathbb E_{t\in I}
      e\big(k(V(z')-V(z))/2^n\big)\right|\ll_{\epsilon,A}(\ln m)/m
$$
in the polynomial range of (1), also with either $V$ replaced
by $\varphi$.

## 2. A pure totient estimate on ordinary intervals

Set $\eta=\epsilon/100$, $\tau=\eta/1000$, $\rho=\tau/100$.
Use capped records as in §1 with $J$ in place of $J_0$, at
$O(J)$ prescribed integer affine forms, with the implicit constant
fixed before $c$. Here and below all test functions are bounded
by one in modulus. For $X^{1-3\eta}\le Z\ll X$ and any interval
of integers $y\asymp Z$, any function $H$ of the record, and
any reduced fraction $a/Q$ with
$Z^{\epsilon/2}\le Q\le Z^{1-\epsilon/2}$, we claim
$$
     \frac1Z\left|\sum_y H(y)e(a\varphi(y)/Q)\right|
                         \le e^{-\Omega(J)}.                  \tag{3}
$$
We give the details for this range of denominators, using the
[record expansion (5)–(6)](paired-intact-chirp.md#2-arithmetic-and-records).
Expanding any such record test in a sum of periodic characters
costs $e^{-\Omega(J)}$ in normalized mean, with denominators
and sum of absolute coefficients at most $T=\exp(C_0J^2)$.
More precisely, on an interval of length $H_1$ the total
absolute error is $H_1e^{-\Omega(J)}+O(T)$. The expansion also
holds with any further formal arguments, taking the sup norm
over these arguments in the bounds for coefficients and errors.

Require on the factors $b$ used below that
$\omega(b)\le s_1=\lfloor J/\ln m\rfloor$ and
$\Omega(\varphi(b))\le4J^2/\ln m$. Here $\omega,\Omega$
count prime factors without and with multiplicity.
Outside $O(Ze^{-\Omega(J)})$ inputs, every divisor $b$ of $y$
passes these filters. Indeed the cost of $s_1$ distinct primes
dividing $y$ is $O((O(\ln m))^{s_1}/s_1!)$ in proportion,
by counting multiples from 1. Prime exponents above $J$ or
prime divisors $p$ with $\Omega(p-1)>J$ cost
$O(2^{-J}+(3/2)^{-J}m^{O(1)})$, using
$\sum_{j\le O(X)}(3/2)^{\Omega(j)}/j\le
\prod_{p\le O(X)}(1-3/(2p))^{-1}$. These exclusions suffice
by multiplicativity. The multiplicity of each output $\varphi(b)$
on filtered factors is $\exp(O(J^2))$. Distribute prime factors
of the output among at most $s_1$ ordered packets, choosing
an exponent at most $2m$ for each. At a given exponent $d$,
$p^{d-1}(p-1)$ determines $p$. Take $c$ small enough that
both this multiplicity and $T$ are $\le X^\rho$.

If the largest prime $P^+(y)\le Z^{.7}$, discard inputs
having a prime power $p^j>Z^{.7}$, $j\ge2$, as a divisor.
This costs $O(mZ^{-.35})$ in proportion by summing reciprocals
of prime powers dyadically. Put the largest entire
prime-power packets in $v$ up to and including the first crossing
of $Z^{.1}$ and write $y=u v$. Thus $Z^{.1}\le v\le Z^{.8}$ and
$u\gg Z^{.2}$. Impose the unique crossing, the upper bound on
$P^+(v)$ and the factor filters. Ordering by decreasing prime gives
$P^+(u)<P^-(v)$, with $P^-$ the least prime factor, so
$\varphi(y)=\varphi(u)\varphi(v)$. The order condition and
interval endpoints separate over dyadic boxes at polynomial
cost in $m$. Indeed the last crossing test is on $v$ alone,
and at each $v$ the order and product tests are intervals in
$P^+(u)$ and in $u$. Fourier expansion on a cyclic group of
size $\asymp X$ costs $O(m)$ for each since the absolute
coefficients are bounded by $O(1/(1+|j|))$ at signed frequency
$j$ independently of endpoints. Each periodic character of denominator $d\le T$
separates for cost $d$ by fixing $u\bmod d$. On a box of side
scales $U,V$ the squared normalized bound is
$$
             \ll e^{O(J^2)}
             \left(\frac Q{UV}+\frac1U+\frac1V+\frac1Q\right).
$$
Indeed group by both totients modulo $Q$, use their exact
multiplicity bounds and the Fourier norm $\sqrt Q$. This saves a
power after absorbing the record costs for small $c$.

If $P^+(y)>Z^{.7}$, write $y=b p$ with $b\ll Z^{.3}$. The prime is
unique and $\varphi(y)=\varphi(b)(p-1)$. Use the Vaughan identity
at $W_0=Z^\eta$,
$$
 \Lambda=\mu_{\le W_0}*\log-\mu_{\le W_0}*\Lambda_{\le W_0}*1
              +\Lambda_{\le W_0}+\mu_{>W_0}*\Lambda_{>W_0}*1 ,
$$
extending the totient as $\varphi(b)(de-1)$
when the prime variable becomes $de$. Use the actual packet filters
on $b$. The prime powers removed cost
$O(m^2\sqrt{Z}\sum_{b\ll Z^{.3}}b^{-1/2})=O(m^2 Z^{.65})$.
The first two convolutions give Type I with short index
$d\le W_0^2$ and coefficients bounded by $1+\ln d$. The third
term vanishes. The last gives Type II with $d,e>W_0$ and
coefficients $\mu(d)$ and $\sum_{f\mid e,\ f>W_0}\Lambda(f)$,
bounded in modulus by $1$ and $\ln e$. Log weights on the
prime variable or the long Type I index can be removed by
partial summation, since all bounds are uniform on subintervals.

Write $B_1,D_1,E_1$ for the dyadic scales of $b,d,e$ with
$B_1D_1E_1\asymp Z$. In Type II both $D_1,E_1\gg Z^\eta$.
At fixed $b$ separate record frequencies as above. Cauchy in $e$
and a geometric sum give, before
record costs, the following bound for the squared normalized box
sum averaged over $b$, suppressing powers of $m$.
$$
 D_1^{-1}+e^{O(J^2)}Z^{o(1)}
       \left(\frac1{B_1D_1}+\frac1Q\right)
                       \left(1+\frac{Qm}{E_1}\right)
$$
Indeed nonzero differences involve
$\varphi(b)l$ with $1\le l\ll D_1$. Each product occurs at most
$e^{O(J^2)} Z^{o(1)}$ times by multiplicity and the divisor bound,
and summing $\min(1,(E_1\|a\varphi(b)l/Q\|)^{-1})$ in a complete
period of the product gives $O(1+Qm/E_1)$.

In Type I, $D_1\ll Z^{2\eta}$. Split $e$ into classes modulo the
record denominator $d'\le T$. The geometric sum divided by $E_1$
is bounded up to log factors by
$$
          \min(1,d'/(E_1\|a d'\varphi(b)d/Q\|)).
$$
For $B_1D_1\ge Z^\eta$ sum over $\varphi(b)d$ with the preceding
multiplicity bound to get the same second term as in Type II up to
$T^{O(1)}$, since $(d',Q)\le T$. Otherwise $d'\varphi(b)d<Q$
for small $c$, so use $O(TQ/E_1)$ directly. All terms save a power
by $Q\le Z^{1-\epsilon/2}$ and the stated bounds on the side lengths.
Summing polynomially many boxes and absorbing the record costs
proves (3).

## 3. One site with arbitrary additive twist

Take $C\ln m\le W\le J$, with $C$ large enough, and mark primes
$e^W<p\le X^\eta$. Call $z\in[X,5X]$ regular if either

1. it has at least two distinct marked prime factors of exponent one, or
2. it has exactly one marked prime factor $p$, with exponent one,
   $p\le X^{\eta/20}$, and its largest prime $\ell>X^\eta$ also
   has exponent one.

On every subinterval of length $H_1\ge X/K$ the number excluded is
$$
                          O(H_1 W/m).                          \tag{4}
$$
Indeed the [upper sieve](paired-gap-correlation.md#6-removing-the-restriction-on-the-marked-argument)
for no mark through $X^{\eta/20}$ gives this bound. At level
$X^{.04}$ its normalizer before truncation is
$\prod_{e^W<p\le X^{\eta/20}}(1-1/p)^{-1}\asymp m/W$ by Mertens,
and the mean log of an index is $\sum_p(\ln p)/p\le .002\ln X$
on this range. Thus a constant fraction survives truncation.
Rounding costs $O(X^{.16})$, independently of interval length.
Repeats of primes above $e^W$ cost
$O(H_1 e^{-W}+\sqrt X)$ by square counting.
In the remaining excluded case $z/p$ is smooth through $e^W$.
Rankin's bound with exponent $1-1/W$ gives at most
$$
         O((X/p)\exp(O(\ln m)-\ln(X/p)/W))
$$
such cofactors since the log of the Euler product is $O(\ln m)$.
Sum over $p$ at cost $O(\ln m)$ in the reciprocal sum. This is
negligible even on these intervals for $c,\nu$ small.

Let $H$ be any record test from §2 in the variable $z$.
It may also depend on a cell index from partitioning $[X,5X]$
into $\le e^{bJ}$ intervals, for sufficiently small fixed $b>0$.
For any interval in that range, arbitrary real $\alpha,\beta,\gamma$,
interior $n$ and
$$
      k=k_0+2^{n-s}j,\qquad 1\le |k_0|\le X^{\epsilon/8},
          \qquad k_0,j\in\mathbb Z,
$$
we claim for a constant $c_2>0$ that
$$
 \boxed{\displaystyle
 \frac1X\left|\sum_{z\ {\rm regular}}
   H(z)e\big(\alpha z+\beta z F_P(z)+\gamma\chi(z)
                         +k\varphi(z)/2^n\big)\right|
                       \le e^{-c_2W}.}                        \tag{5}
$$
In particular the tested function can be $V$ itself, with
arbitrary extra twists by the low bits of $V$ and $\varphi$.

### Two simple marked factors

Let $j(z)$ count simple marked prime factors. Represent each
input in the first class by all ordered pairs of distinct simple marked
factors $p,q$ with weight $1/(j(z)(j(z)-1))$. Write $z=pqy$.
The weight becomes $1/((j(y)+1)(j(y)+2))$, independent of
$p,q$. The phase is
$$
             pq\,u(y)+(p+q)x(y)+c(y),\quad
                    x(y)=-k\varphi(y)/2^n ,
$$
since $\varphi(pqy)=(p-1)(q-1)\varphi(y)$ and the other
arithmetic terms are $\beta pqyF_P(y)+\gamma\chi(y)$. The coefficient $u(y)$
includes the arbitrary additive twist. Extend this expression
and the new weight to $p\mid y$ or $q\mid y$, dropping the
coprimality at cost $O(X e^{-W}\ln m)$ by counting multiples
of $p^2 q$ or $p q^2$. Keep $p\ne q$.

Use dyadic boxes $p\asymp P_1$, $q\asymp Q_1$, $P_1\le Q_1$
by symmetry, and write $Z=X/(P_1Q_1)$. Drop the $y$-weight
and $c(y)$ outside an absolute value. The normalized contribution
is bounded by
$$
 \frac1Z\sum_{y\asymp Z}
  \sup_{u\in\mathbb R}
  \left|\frac1{P_1Q_1}
       \sum_{p,q} H(pqy)\mathbf1_{pqy\ {\rm in\ interval}}
                    e(pqu+(p+q)x(y))\right|.                 \tag{6}
$$
For a trigonometric polynomial $P(u)$ with frequencies between
0 and $4P_1Q_1$, Cauchy on the coefficients of $P^2$ gives
$\sup |P|^4\ll P_1Q_1\int_0^1|P|^4$. Thus the fourth power
of (6) is bounded, up to constants, by the sum over
$$
                    p_1q_1+p_2q_2=p_3q_3+p_4q_4               \tag{7}
$$
of the normalized $y$ correlations with absolute values and
prefactor $(P_1Q_1)^{-3}$. If the same equality for the four
sums $p_i+q_i$ fails, (3) gives $e^{-\Omega(J)}$ on this
correlation. The other factors are four record tests on $O(J)$
affine labels with the required caps. Indeed the new numerator is $k$
times a nonzero integer of size $\le16X^\eta$. Its 2-adic
valuation is $\le(\epsilon/8+\eta)m+O(1)$, so the reduced
denominator is in the range of (3). Split at all cell endpoints,
using $O(e^{bJ})$ intervals. This cost is absorbed for small $b$.
There are $O((P_1Q_1)^3)$ tuples by
fixing three pairs and factoring the fourth product into two
primes.

For the remaining tuples fix the first two pairs and $p_4$.
Eliminating $q_4$ gives
$$
 (p_3-p_4)(q_3-p_4)=
   (p_1-p_4)(q_1-p_4)+(p_2-p_4)(q_2-p_4).                   \tag{8}
$$
If the right hand side is nonzero there are $O(Q_1^{1/2})$
possibilities for the third pair by the divisor bound, and
$q_4$ is determined. If zero there are at most two choices
of $p_4$ for the fixed first two pairs and $O(Q_1)$ possibilities
for the third. Their normalized cost in the fourth moment
is $O(Q_1^{-1/2}+P_1^{-1})$. Since $P_1,Q_1\gg e^W$
and there are only $O(m^2)$ boxes, this proves the required
bound on this class for $C$ sufficiently large.

### Exactly one marked prime

For $L_1\ge X^\eta/2$, $L_1\le5X$,
an interval of primes $\ell\in[L_1,2L_1)$ satisfies
$$
   \left|\sum_{\ell} e(\xi\ell)\right|\ll L_1 X^{-\tau/10}
$$
unless some $1\le d\le X^\tau$ satisfies
$\|d\xi\|\le 2X^\tau/L_1$.

Here is a proof to specify all constants. Under failure of that
approximation, Dirichlet with order $\lfloor L_1 X^{-\tau}\rfloor$
gives a reduced fraction $a/q$ with
$X^\tau<q\le L_1 X^{-\tau}$ and $|\xi-a/q|\le1/q^2$.
Use the Vaughan identity in §2 at cutoff $X^{\tau/4}$.
Type I sums have short index $\le X^{\tau/2}$, and for each
index the geometric bound is $O(L_1 X^{-\tau})$ before log costs.
For Type II on a box of side lengths $D,E\gg X^{\tau/4}$,
$DE\asymp L_1$, the squared normalized estimate, up to polynomial
log costs, is
$$
           \ll D^{-1}+(D^{-1}+q^{-1})(1+qm/E)
           \ll m X^{-\tau/4}.
$$
Indeed Cauchy in the second variable gives intervals for the
inner sum at each pair of first indices, with length $O(E)$.
Use the geometric bound and sum over their differences in blocks
of $\lfloor q/2\rfloor$, with frequencies separated by $1/(2q)$
inside each block. The coefficients before Cauchy cost at most
logarithms, by the convolution formulas. Summing boxes, removing
prime powers and partial summation give the assertion.

Write $z=p\ell y$ and take dyadic sizes $P_1,L_1,Y$ respectively
with $P_1L_1Y\asymp X$. The remaining integer $y$ has no marked
prime factor, and $\ell>P^+(y)$ is a single interval condition,
with $P^+(1)=1$.
Use the multiplicity filters of §2 on $y$
at cost $\exp(-\Omega(J))$ times $X$, by the good-divisor
argument there. At fixed $p,y$ expand the record on the affine forms in
$\ell$ by §2 on each cell. In particular both the
denominators and the coefficient sum per cell are $\le X^\rho$.
The summed record error is negligible. On each fixed $p,y$
interval of length at most $L_1$ the bound is
$O(L_1 e^{-\Omega(J)}+e^{bJ}X^\rho)$ and $L_1\gg X^\eta$.

As in the two-mark proof the phase at fixed $y$ is
$$
                p\ell u(y)+(p+\ell)x(y)+v(y),
                    \qquad x(y)=-k\varphi(y)/2^n.
$$
This includes any additive twist at $z$ and either choice of
$\varphi$ or $V$ as the tested arithmetic function. The frequency
in $\ell$ after expansion is $p u(y)+x(y)+\gamma'$ with a
rational $\gamma'$ of denominator $\le X^\rho$. Unless
$$
        \exists\,1\le d_p\le X^{2\tau},\qquad
        \|d_p(pu(y)+x(y))\|\le X^{2\tau}/L_1 ,
$$
the prime-sum bound applies to every term by clearing that
denominator. The total expansion cost $e^{bJ}X^\rho$ is absorbed.

For any $y$ with two distinct exceptional $p,p'$ in the box,
eliminate $u(y)$ by multiplying by $p'd_{p'}$ and $p d_p$ and
subtracting. Thus, on putting $D_* = X^{5\tau}P_1$,
$$
           \exists\,1\le d\le D_*,\qquad
                \|d k\varphi(y)/2^n\|\le D_*/L_1 .
$$
In particular $D_*\le X^{.055\eta}$. Write $\eta_1=D_*/L_1$.
For $Y\ge X^{\eta/2}$ and each $d$, write $R$ for the reduced
denominator of $dk/2^n$. We have
$X^{\epsilon/2}<R\ll X^{1-\epsilon}$, since
$v_2(k)=v_2(k_0)\le\epsilon m/8$. Count residues of the ordinary integers
$\varphi(y)\le 2Y$ in each period, and multiply by the multiplicity
bound. Dividing the resulting count by $Y$ and summing over $d$
costs at most
$$
        O\left(D_* X^\rho\max_R
             (\eta_1+1/Y+1/R+\eta_1 R/Y)\right)
                         \ll X^{-\eta/3}.
$$
Indeed $\eta_1 R/Y\ll D_*P_1 X^{-\epsilon}$ and
$\eta_1\ll X^{-.94\eta}$. If $Y<X^{\eta/2}$, then
$0<|dk_0|\varphi(y)/2^n<X^{-\epsilon/2}$.
The contribution $dj\varphi(y)/K$ is either integral or at
distance at least $1/K$ from the integers. In the latter case
the resulting norm exceeds $\eta_1$. In the former it is
$\gg Y/(m2^n)\gg X^\epsilon/(mP_1L_1)>\eta_1$ by the elementary
Euler product bound. Thus there are no such $y$ in that case.

For every other $y$ the single exceptional $p$ costs at most
$O(L_1)$ using the original bounded weight without expansion.
This costs $O(1/P_1)$ on the normalized box. Summing the
polynomially many boxes proves (5) on this enlarged regular set,
for large enough $C$ and small enough $c_2$.

## 4. Transfer to the strict gaps

The [majorant for strict gaps](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
gives a positive measure $\lambda$ on $\mathbb Z/M\mathbb Z$,
$M=16X$, of mass $m^{O(1)}$. Each selected occurrence in a supply
of at least $Xm^{-O(1)}$ strict pairs gets mass at least $1/X$
at its physical difference $G$, counting repetitions. The
[multiplicity bound](paired-gap-correlation.md#number-of-distinct-gaps)
is $X^{1/2-\delta+o(1)}$ per difference. For
$m^{C_*}\le T_*\le X^\delta$ with $C_*$ sufficiently large,
$$
       \left|\sum_G\lambda(G)e(jG/M)\right|
             \le m^{O(1)} T_*^{-1/2}
$$
except at $O(T_*^2)$ frequencies $j\bmod M$. The cited proof
states a larger lower threshold. In (5) there its only use is
to exceed twice the polynomial bound on the inactive steps
when $Z=1$. Hence this version follows as well.

Normalize Fourier coefficients of functions by $1/M$.
For $|f|,|g|\le1$ with $\|\widehat f\|_\infty\le e^{-c_2W}$,
take the normalized correlation
$$
       R_G=M^{-1}\sum_a f(a)g(a\pm G)=\sum_j u_j e(\pm jG/M).
$$
Then $\sum|u_j|\le1$ by Parseval and $\max|u_j|\le e^{-c_2W}$.
Group the terms of $|R_G|^2$ by frequency difference. For each
exceptional difference the sum of absolute coefficients is
at most $\sum_j|u_j|^2\le e^{-2c_2W}$ by Parseval on $g$. Thus
$$
      \sum_G\lambda(G)|R_G|^2\le
       m^{O(1)}(T_*^{-1/2}+T_*^2 e^{-2c_2W}).
$$
Take $T_*=\exp(c_2 W/2)$, increasing $C$ if necessary.

For sufficiently small $\kappa>0$ this gives the following useful
version. For each row prescribe at most $e^{\kappa W}$ pairs
$f,g$ satisfying the hypotheses, independently of $G$. Apart
from $O(Xe^{-\kappa W})$ pair occurrences we have
$$
 \mathbb E_r\max_{f,g,\pm,I',d,l}
 \frac1M\left|\sum_{\substack{a\in I'\\a\equiv l\bmod d}}
                   f(a)g(a\pm G)\right|\le e^{-\kappa W},
 \qquad d\le e^{\kappa W}.                                    \tag{9}
$$
Here $I'$ ranges over arbitrary intervals of integer
representatives. If the prescribed family is independent of the
row, (9) also holds without the row average. Indeed each additive
twist $e(ja/M)$ on $f$ preserves its Fourier bound. The transform
of the interval times a residue class has a common envelope of
sum $O(m)$ for each $d$, by the geometric sum with step $d$.
Explicitly it is bounded by a constant times
$\min(1/d,1/(M\|jd/M\|))$ at frequency $j$. Summing over $d$
and over the functions, then using Cauchy–Schwarz on the measure,
bounds the $\lambda$ integral of the left hand side by
$m^{O(1)}e^{2\kappa W-c_2 W/8}$. Take $\kappa<c_2/50$ and $C$
large, and apply Markov. This proves (9) including the maximum
inside the row average. We will use only a bounded number of
these estimates for $W=C\ln m$ or $J$, so the discarded
occurrences leave the asserted supply and count of distinct gaps.

## 5. Signed phases

Orient (9) from the side carrying the specified restoration.
Use $a=t+vG$ on that side. At fixed row every address there is
$a$ plus a shift independent of $G$. The opposite side depends
on $a\pm G$. Extend by zero outside $[2X,3X]$ in each base,
which contains all trial bases since $G\le .075X$. All relevant
sites through $m+20J$ lie in $[X,5X]$. There is no cyclic wrap
on a trial interval. The function on the opposite side can be
taken exactly.

On the first side restrict the restored site to regular inputs
and use (5) there, translating to its argument $z$. Its nonzero
harmonic multiplies $V(z)/2^n$ with the appropriate sign.
All other factors can be put in $H$ up to error $e^{-\Omega(J)}$
uniformly, as follows.

* Keep low lists through the first $20J$ slots. Their values
  are exact record functions through $D^4$, including the
  cofactor restriction, since $d\le D$ and $P\le D$. Their
  geometric tail costs $O(D^{-18})$ before harmonics by
  $V_{\le D}\le D^2$. The separate restored site is well
  beyond those slots.
* Keep full terminal slots and true omitted slots through
  $m+20J$. Since $m-L=O(\ln m)<s$, their weights all have
  $j\ge m-s$. At each retained argument $y$ replace $V(y)$ by
  $y(F_P(y)-F_{D^4}(y))-\chi(y)$. The error is $O(Xm/D^4)$
  by summing the reciprocals of the remaining prime factors.
  Freeze $y$ in this expression to a cell endpoint, at additional
  cost $O(Xe^{-bJ})$ per argument using equal cells as in §3.
  The later tail costs $O(2^{-20J})$ before harmonics by
  $V(y)\le y$.

There are $O(J)$ labels. Including harmonics, all these errors
are $O(m^{O(1)} K^2(D^{-4}+e^{-bJ}+2^{-18J}))$, exponentially
small in $J$ for small $\nu$. This uses only the permitted
records and cells. Use the approximated bounded factor in (9)
and restore the errors once on the actual interval.

Take $W=C\ln m$ in the first line of (1), then $W=J$ in the
second. The required trial counts per row are $m^{O_A(1)}$
or $m^{O(1)}K^{O(1)}$, within (9) for large $C$ and small $\nu$.
Passing from normalization by $M$ to $|I|$ costs at most
$16m^A$ or $16K$. Finally remove the regular restriction by
(4), at cost $O(W/m)$ on each interval. This proves (1).

## 6. Conditional distribution of the two blocks

Take $W=J$ and $R=\lfloor e^{\kappa J/20}\rfloor$.
Restrict to both sites regular while retaining the original
normalization. Under this subprobability measure we test the
two turns $F(z)/2^n,F'(z')/2^{n'}$ by all frequencies
$|l_1|,|l_2|\le R$, not both zero, also multiplying by any
additive character of the four low residues of $V,\varphi$.

If $l_1\ne0$, use $a=z$ in (9), making the second function
a translate by $a_2(r)-a_1(r)$ of the second site test on
$[X,5X]$, with its regular restriction. At the first site the
numerator of the $\varphi$ term with denominator $2^n$ is
$\pm l_1+2^{n-s}j$ for some integer $j$, and the other terms
are allowed by (5). If $l_1=0$, use $a=z'$ and reverse the
roles. These functions are prescribed without $G$. There
are $m^{O(1)}(2R+1)^2 K^4$ choices, within the allowance of (9).
Intervals and classes of $t$ become intervals and classes of
$a$. Thus, with normalization by $M$, the maximum absolute
correlation on intervals and classes of modulus $\le e^{\kappa J}$
is bounded by a number $\xi_r$ with
$\mathbb E_r\xi_r\le e^{-\kappa J}$. When both sites are on
the same arm, their relative shift is independent of $r$.
Use (9) also on that family to get $\xi_r\le e^{-\kappa J}$
for every row there.

This argument already gives the individual signed estimates
in §1. Use $W=C\ln m$ or $J$, drop the residue twists, take
the corresponding harmonics of (1), and restore both
regular complements by (4).

By duality test against any function of the data and both
blocks bounded in modulus by one, subtracting its average over
two independent uniform blocks at each data value. Work with
this centered test under the restriction. To smooth it, add
independent noises with Fejér density of order $R$ on the
circle to the two turns before taking their blocks. Each noise
exceeds $R^{-1/2}$ in circle distance with probability
$O(R^{-1/2})$ by the geometric sum bound. Otherwise a change
requires the smoothed coordinate to be within $R^{-1/2}$ of a
block boundary. At each row, each smoothed marginal has density
bounded above by $1+O(KR\xi_r)$ since its nonconstant Fourier
coefficients have magnitude at most $16K\xi_r$ and vanish
outside $[-R,R]$. Thus smoothing costs
$O(KR^{-1/2}(1+KR e^{-\kappa J}))$ on average, exponentially
small in $J$ for small $\nu$.

Use the record expansion in §2 at size $J_0$ and at fixed row,
leaving both block indices, the cell and all residues as formal
arguments. The mean error on $I$ is
$O(e^{-\Omega(J_0)}+T_0/|I|)$ with
$T_0=\exp(C_0 J_0^2)\le e^{\kappa J/40}$ for small $\nu$.
One can expand before taking the independent noises and
recenter each coefficient in the block indices. This costs
only a factor two by the sup norm bound. After smoothing each
coefficient has only the indicated nonzero Fourier pairs in
the turns since the uniform block average is zero.

Expand the four arithmetic residues in characters at cost
$K^4$, split into $O(K)$ cell intervals and $K$ classes of
$t\bmod K$, and split each record character into at most
$T_0$ classes. Intersections of classes use modulus at most
$K T_0$. Including the coefficient sum, the two turn
frequencies and $M/|I|\le16K$, the average absolute cost
is bounded by
$$
            O(T_0^2 K^7(2R+1)^2 e^{-\kappa J}).
$$
This is exponentially small in $J$. All bounds apply at
every row in the same-arm case. Restore the complement of
the regular restrictions once at cost $O(J/m)$ by (4).
This proves (2). The centering uses exactly the same data
values on the two sides of the comparison throughout.

For the version with an extra message, center and smooth only
the first tested coordinate, orienting from the remaining
undisclosed site. Take a nonzero frequency there in (9) and
include on the other side any indicator specifying the other
block and the message. These are prescribed functions on that
translated side, costing at most $K^2$ choices. Use the constant
indicator too for the smoothed marginal. The same proof with
$2R+1$ in place of $(2R+1)^2$ and an extra factor $K^2$ for
the indicator choices still gives exponential savings before
restoring the regular complements.
