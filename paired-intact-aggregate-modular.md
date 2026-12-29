# Modular energy when the logarithmic frequency grows like a power

We extend [Large §6](paired-intact-aggregate-large.md#6-modular-energy-at-every-cutoff)
to much wider frequency ranges for the true signed Möbius
residuals. All eight shifts of the original odd pairing are
allowed at every cutoff.

## 1. Result

Use $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$X^\delta\le D\le X^{1-\delta}$ and $U=X/D$, with
$\delta>0$ fixed. Put
$$
       c_0=1/\ln2,\qquad z=c_0/2,\qquad
       \delta_0=1-(1+\ln\ln2)/\ln2 .
$$
We use $I,\sigma_\nu$ and the shifts of
[Large §1](paired-intact-aggregate-large.md#1-result),
with
$$
  r_D(n)=\sum_{\substack{d\mid n\\ d>D}}\mu(d)n/d,
 \quad R_D(t)=\sum_\nu\sigma_\nu r_D(t+\nu),\quad
  Z_D(t)=\sum_{j\ge1}2^{-j} R_D(t+j).
$$
For $Z_D$ use the genuine eight shifts as there.
Write $\|\cdot\|$ for distance to integers.

Take any fixed $0<\kappa<1$, $\alpha=1-\kappa$.
Uniformly for all real $\theta$ with
$H=\ln(|\theta|U)\asymp m^\kappa$,
$$
 \boxed{\displaystyle
  X^{-1}\sum_{t\in I}\|\theta R_D(t)\|^2
                           =m^{-\alpha\delta_0+o(1)}.}           \tag{1}
$$
For $\kappa<\delta_0/(1+\delta_0)$ also
$$
 \boxed{\displaystyle
  X^{-1}\sum_{t\in I}\|\theta Z_D(t+5m)\|^2
                           =m^{\kappa-\alpha\delta_0+o(1)}.}    \tag{2}
$$
The variation comes from individually large inputs, with
all others negligible at this resolution. The frequency
$\theta$ still tends to zero, and we do not conclude
separation of the original actual and omitted units.

## 2. Incidence with a wide range of divisors

Set $Y=e^H$ and $\omega_Y(n)=\#\{p\mid n:p>Y\}$,
counting primes. Say $n$ is active if it has a divisor
in $(D,D e^{10H}]$. For every fixed $1<c<c_0$ set
$I(c)=c\ln c-c+1$. We claim uniformly for any nonzero
integer $a$ with $|a|\le3X$ that
$$
 \begin{aligned}
  \#\{n\in[X,4X]:n\text{ active}\}
          &\le X m^{-\alpha\delta_0+o(1)},\\
  \#\{n,n+a\in[X,4X]:\omega_Y(n)\ge c\alpha B,\
                                  n+a\text{ active}\}
          &\le X m^{-\alpha(I(c)+\delta_0)+o(1)}.                \tag{3}
 \end{aligned}
$$
To see this, for $1\le y\le c_0$ we will prove
$$
 \begin{aligned}
 X^{-1}\sum_{n,n+a\in[X,4X]}
          y^{\omega_Y(n)}c_0^{\omega_Y(n+a)}
          &\le m^{\alpha(y-1+c_0-1)+o(1)},\\
 X^{-1}\sum_{\substack{n,n+a\in[X,4X]\\n+a\text{ active}}}
          y^{\omega_Y(n)}z^{\omega_Y(n+a)}
          &\le m^{\alpha(y-1+2z-2)+o(1)}.                      \tag{4}
 \end{aligned}
$$
For $y=1$ omit the condition on $n$.
This implies (3) by using $y=1,c$ and splitting the
active input at $\omega_Y=c_0\alpha B$. Use
$I(c_0)=\delta_0$ and $2z-2-c_0\ln z=-\delta_0$.

Expand the factors with bases $\ge1$ as in
[Large §6](paired-intact-aggregate-large.md#6-modular-energy-at-every-cutoff).
Take $V=X^{1/B^2}$ and $\epsilon=\delta/100$.
Retain primes $Y<p\le V$ not dividing $a$ and restrict to
the inputs with $V$-smooth part at most $X^\epsilon$.
The costs are $m^{o(1)}$ factors and negligible exceptional
terms by exactly the same moment and smooth-part bounds
as there. The expansion for a base $y$ uses squarefree
divisors $q\le X^\epsilon$ with weights $(y-1)^{\omega(q)}$.
Remove the smooth-part restriction by positivity. We have
$$
     \sum_q (y-1)^{\omega(q)}/q
            \le\prod_{Y<p\le V}(1+(y-1)/p)
            \le m^{\alpha(y-1)+o(1)} .
$$
In the first line the two divisors must be coprime and
CRT gives the bound.

For the second line write $n+a=bv$ with $b$ the full
$Y$-smooth part. We may require $b\le\exp(HB^2)$ since
the proportion violating this is at most
$$
   O\left(e^{-B^2}\prod_{p\le Y}(1-p^{-1+1/H})^{-1}\right)
                   \le\exp(-B^2+O(B)).
$$
This cost is negligible even with the expansion weights
by Cauchy and fixed divisor moments. An active input
has a factorization $v=du$ with both factors $Y$-rough
and
$$
                   D e^{-HB^2}\le d\le D e^{10H} .
$$
Indeed strip the small factors off one active divisor.

Fix $q\mid n$, $b$ and $d$ in these ranges. We need
$(bd,q)=1$, since $(q,a)=1$. For $u$ with $bdu\in[X,4X]$
and $bdu\equiv a\bmod q$, use the upper bound
$$
 \begin{aligned}
   &1_{u\text{ is }Y\text{-rough}}\,
          z^{\omega_Y(du)}\\
   &\qquad\le z^{\omega_Y(d)}
       \prod_{p\le Y}(1-1_{p\mid u})
       \prod_{\substack{Y<p\le V\\p\nmid dq}}
                          (1-(1-z)1_{p\mid u}).
 \end{aligned}
$$
The progression has length $\gg X^{\delta/2}$.
Use the even Bonferroni truncation at the first even order
$\ge100B$ as in Large (10).
The rounding cost is $V^{100B+O(1)}=X^{o(1)}$ and the
factorial remainder is $\ll m^{-10}$ on average.
Since all primes of $dq$ exceed $Y$, their reciprocal
sum is negligible, bounded by $O(m/Y)$.
Thus the mean of the two products is bounded above by
$$
        m^{-\kappa+\alpha(z-1)+o(1)}
$$
by Mertens. The same bound holds for the mean of
$1_{d\text{ is }Y\text{-rough}} z^{\omega_Y(d)}$ on
each full dyadic interval in the $d$ range by the same
argument with modulus 1.

After counting $u$, sum the upper bound
$$
   \ll \frac X{bdq} m^{-\kappa+\alpha(z-1)+o(1)}
                     1_{d\text{ is }Y\text{-rough}} z^{\omega_Y(d)}
$$
over the indicated variables with the expansion weights.
The harmonic mass in $b$ is $O(HB^2)$ and $O(HB^2)$
dyadic intervals suffice for $d$. These cost
$m^{2\kappa+o(1)}$, canceling the factor $m^{-2\kappa}$
from the two roughness conditions. This proves (4) and (3).

## 3. Selecting a single active input

For (1) keep the fixed signed shifts. For (2) keep the
slots through $\lceil10H\rceil$ at each of the eight
shifts. In either case all kept physical inputs are distinct
since the genuine shifts differ by more than $m$.
Discard $O(m)$ endpoint starts if needed, keeping all
these inputs and those through $20m$ in $[X,4X]$.
Discard $O(X/m^4)$ further starts to ensure $\tau(n)\le m^6$ through
slot $20m$ on all inputs. This uses the first divisor moment.
Inactive inputs cost $\ll m^6 e^{-9H}$ each after multiplication
by $|\theta|$, before applying geometric weights. The later
slots in (2) cost in total
$O(m^6 e^H 2^{-10H})$ through $20m$, with the remaining
tail negligible by a trivial quadratic bound. These errors
are smaller than any fixed power of $m^{-1}$.
Thus (3) and a union bound give the upper bounds of both
(1) and (2).

For the lower bounds select one distinguished input in
each case. In (1) choose any one of the shifts. In (2)
choose any one of the eight shifts and one slot
$1\le j\le H/4$. Write $n$ for this input, $J\subset[X,4X]$
for its range over the scan, and $\xi$ for its positive
weight $1$ or $2^{-j}$. We will construct many starts where
this input is active, has $\omega_Y(n)\ge c\alpha B$ and
satisfies
$$
                     \|\theta\xi r_D(n)\|\ge c_1              \tag{5}
$$
for a fixed $c_1>0$, with $1<c<c_0$ sufficiently close
to $c_0$. The second bound in (3) will handle the remaining
kept inputs.

### Isolated subsets and a free small factor

Choose $b\le Y$ with $\tau(b)\le m^4$. We have
$\sum_b 1/b\asymp H$ since the discarded harmonic mass
is at most $m^{-4}\sum_{b\le Y}\tau(b)/b\ll m^{-4}H^2$.
Independently take
$$
       k=\lfloor c\alpha B\rfloor,\qquad
       s=\prod_{i=1}^k p_i,\qquad a\mid s,
       \qquad \exp(HB^{12})<p_i\le V
$$
with distinct primes. Here $a$ denotes a divisor.
For all $a'\mid s$ with $a'\ne a$ impose
$$
         |\ln(a'/a)|>100H,\qquad
         |\ln(a'/a)-\ln(U/D)|>100H .                            \tag{6}
$$
As in [Large §3](paired-intact-aggregate-large.md#3-sparse-subset-products),
the resulting pairs have harmonic mass
$$
            \sum_{(s,a)}\frac1s
                    =(1-o(1))\frac{(2L)^k}{k!},
 \qquad
   L=\sum_{\exp(HB^{12})<p\le V}\frac1p
                  =\alpha B+O(\ln B).
$$
Indeed draw independently with probabilities $1/(Lp)$,
and mark each with probability $1/2$. Repeated labels are
negligible. Take $c<c'<c_0$. In ascending order the $i$th
draw has log at least $R_i=H B^5 e^{i/c'}$ simultaneously
outside probability $o(1)$. The expected count below $R_i$
in log coordinates is at most $(c/c'+o(1))i$ by Mertens
when $i>7c'\ln B$ and zero before that, so use the binomial
tail. If (6) fails, expose all marks and all but the
largest differing label.
For each initial draw and any
prescribed rank $i$ for it, the event including this rank
requires its log in one of $O(2^i)$ intervals of length
$200H$ above $R_i$. Its probability is
$O(2^i H/(L R_i))$ before conditioning on the rank by
the prime counting upper bound. The union cost is at most
$$
        O\left(\frac{k}{L B^5}
                   \sum_{i\ge1}(2 e^{-1/c'})^i\right)=o(1).
$$
Counting the $k!$ orders proves the harmonic estimate.

### Two large primes

For each retained $b,s,a$ take distinct primes $P,Q$
satisfying
$$
         d=aP\in[D e^{.1H},D e^{.2H}],\qquad n=b s P Q\in J .
$$
Both exceed $V$ since $bs=X^{o(1)}$.
Here $n$ is active and $\omega_Y(n)=k+2\ge c\alpha B$.
Any divisor in $(D,D e^{10H}]$ contains exactly one of
$P,Q$, so by (6) has the form
$$
                     db'\quad\text{or}\quad(s/a)Q b',
                        \qquad b'\mid b .
$$
Indeed in the first family a different $a'$ would require
$|\ln(a'/a)|\le12H$. In the second, if the factor from $s$
is $s/a'$, use $(s/a')Q b'=n b'/(a'Pb)$ to see that
$|\ln(a'/a)-\ln(U/D)|\le12H$. Every divisor of the first
family lies in the active range, so summing the Möbius
signs gives the exact factor
$\sum_{b'\mid b}\mu(b')b/b'=\varphi(b)$.
Thus
$$
 r_D(n)= \mu(d)(s/a)\varphi(b)Q
       -\sum_{\substack{b'\mid b\\(s/a)Q b'>D}}
                \mu((s/a)b') d\,b/b'
       +O(U \tau(n)e^{-10H}).                                   \tag{7}
$$
This includes every term of the second family above $D$,
even terms beyond $D e^{10H}$. In the construction
$\tau(n)=4\tau(b)2^k\ll m^5$.

At fixed $b,s,a,P$ vary $Q$ over its interval, of length
$W\asymp X/(bsP)\ge X^{\delta/2}$. The main part of (7)
after multiplying by $\theta\xi$ is piecewise affine with
at most $1+\tau(b)$ pieces. The absolute slope times $W$
is
$$
       \Lambda\asymp e^H \xi\frac Dd\frac{\varphi(b)}b,
             \qquad e^{.59H}\le\Lambda\ll e^H .
$$
For the lower bound use $\xi\ge2^{-H/4}$ and
$\varphi(b)/b\gg1/(1+B)$ by Mertens through $H^2$ and counting larger prime divisors of $b$.
Thus the preimages on these pieces of the arcs of radius
$2c_1$ about integers are covered by
$O(\Lambda+1+\tau(b))=O(\Lambda)$ intervals of length
$4c_1 W/\Lambda$ each. These have length $\ge X^{\delta/3}$
eventually. The elementary upper sieve as in Large §6
bounds the number of primes in their union by
$O_\delta(c_1 W/m)$. As the prime number theorem supplies
$\gg W/m$ choices with $Q\ne P$, a sufficiently small
$c_1>0$ ensures at least half the choices satisfy (5).

## 4. Counting and combining the slots

The reciprocal prime sum for $P$ at fixed $s,a$ is
$\gg H/m$ by the prime number theorem over the
$\gg H$ dyadic intervals available. Thus there are
$\gg X H/(bs m^2)$ prime pairs at fixed $b,s,a$ giving
(5). Each $n$ occurs at most twice. The factors $b,s$
are determined by their prime ranges, there are at most
two orders of $P,Q$ and at most one $a$ in each order
by (6). Multiplying the harmonic sums, we obtain at
least a constant times
$$
       \frac{X H^2}{m^2}\frac{(2L)^k}{k!}
              =X m^{-\alpha(2-c(1+\ln(2/c)))+o(1)}
$$
starts at the distinguished input. The exponent in the
parentheses tends to $\delta_0$ as $c$ increases to $c_0$.

By (3) the cost of excluding any other active kept input
is at most
$$
   X m^{-\alpha(I(c)+\delta_0)+o(1)}
      \begin{cases}
          O(1),&\text{in (1)},\\
          O(m^\kappa),&\text{in (2)} .
      \end{cases}
$$
This is negligible for $c$ close enough to $c_0$
since $I(c_0)=\delta_0$ and (2) assumes
$\kappa<\alpha\delta_0$. The earlier divisor-count
exceptions are also negligible. The surviving starts
therefore have modular distance at least $c_1/2$ in
the full sum by (5). In (2) the sets of starts obtained
for different distinguished slots are disjoint since
exactly one kept input is active. Sum over the
$\lfloor H/4\rfloor$ slots and let $c$ approach $c_0$.
This proves (1) and (2).

## 5. Uniform estimates up to fixed power frequencies

For the raw signed residual (1) one can go further.
Take any
$$
       H=\ln(|\theta|U)\ge(\ln m)^2,\qquad
       T=\frac{\ln X}{H}.
$$
In the limit $T\to\infty$ the full range satisfies
$$
    X^{-1}\sum_{t\in I}\|\theta R_D(t)\|^2
                         = T^{-\delta_0+o(1)},                   \tag{8}
$$
uniformly in $X$ subject to these conditions at large scales.
Thus for every sufficiently large **fixed** $T$ and
$|\theta|U=X^{1/T}$ the raw residual has modular energy
bounded below by a positive constant depending only on
$T$ and the fixed size parameters. Indeed the bound
$T^{-2\delta_0}$ in (8) from below holds for all large
enough $T$, uniformly at sufficiently large $X$.
The same gives an interval of frequencies by taking $T$
in any fixed compact interval above this threshold.

Here are the modifications for that uniformity.
In §§2–4 use $B_*=\ln T$ in place of $B$ in all prime counts,
truncation thresholds and label choices. In particular set
$$
          Y=e^H,\qquad V=X^{1/B_*^2},\qquad
          k=\lfloor c B_*\rfloor .
$$
Replace $\alpha B$ by $B_*$ and $m^\alpha$ by $T$.
Keep the bounds $m^4,m^6$ on divisor counts and the
$O(X/m^4)$ discarded starts as before, since $T\le m$.
We prove the uniform form of (3) with these substitutions.

For the full $A$-smooth part $b_A(n)$ with $A=Y$ or $V$,
we have the absolute mean bound
$$
    \frac1X\sum_{n\le4X} b_A(n)^{1/\ln A}
        \ll \prod_{p\le A}
                \frac{1-1/p}{1-p^{-1+1/\ln A}}\ll1.
$$
Indeed the function being summed is a convolution of 1
with a nonnegative function by taking first differences
at prime powers. The log product is
$O(\sum_{p\le A}(\ln p)/(p\ln A))=O(1)$.
Thus the cost of the exceptions $b_V>X^\epsilon$ or
$b_Y>\exp(HB_*^2)$ is $O(\exp(-\epsilon B_*^2))$ as a
proportion. These are negligible even with the weights
in (4) since
$$
       X^{-1}\sum_{n\le4X} r^{\omega_Y(n)}\ll_r T^{r-1}
$$
for any fixed $r>1$ by squarefree expansion.
The omitted primes above $V$ have reciprocal sum
$O(1+\ln B_*)$, and those above $Y$ dividing $a$ cost
$O(m/Y)=o(1)$. Therefore the reduction to small $q$
costs only $T^{o(1)}$ as in §2. Apply these omissions
and the smooth-part restriction before majorizing the
activity indicator by counts of pairs $d,u$.
The expansion weights have harmonic sum $\ll T^{y-1}$.

Replace the Bonferroni step by an upper sieve.
On an interval or progression of length $L_1\gg X^{\delta/2}$
in §2 we need an upper bound for the mean of
$\prod_{p\le V}(1-\rho_p1_{p\mid u})$, with
$\rho_p=1$ for $p\le Y$ and $1-z$ for the remaining
tested primes. Untested primes, including all divisors of
the progression modulus, have $\rho_p=0$.
Independently select primes with probabilities $\rho_p$.
For each selected set $\mathcal S$ apply the elementary
Selberg upper sieve from
[Literal Incidence §2](paired-intact-literal-incidence.md#2-a-single-physical-input)
to avoid multiples of those primes, with support
$W=X^{\delta/24}$. Use the squarefree integers supported
on $\mathcal S$ in the weight construction. The mean is
at most
$$
   \left(\sum_{\substack{d\le W\\p\mid d\Rightarrow p\in\mathcal S}}
                 \frac{\mu^2(d)}{\varphi(d)}\right)^{-1}
                                       +O(W^4/L_1).
$$
Without the cutoff the sum is
$\prod_{p\in\mathcal S}(1-1/p)^{-1}$.
Normalized by this mass, the mean $\ln d$ is at most
$\sum_{p\le V}\ln p/p\ll\ln V=o(\ln W)$ as $T$ increases.
So the truncated sum keeps at least half the mass.
Taking expectations gives the desired mean bound
$$
    \ll \prod_{p\le V}(1-\rho_p/p)+X^{-\delta/3}
    \le H^{-1}T^{z-1+o(1)}.
$$
The same argument applies to the $d$ variable.
Thus the $O(H B_*^2)$ cost in each of the $b,d$ sums
is absorbed apart from $T^{o(1)}$, as required.

For the construction use $\exp(H B_*^{12})<p_i\le V$.
Their reciprocal mass is $L=B_*+O(\ln B_*)$.
The same sorted-label proof uses $R_i=H B_*^5 e^{i/c'}$.
Here $bs=X^{o(1)}$ uniformly as $T\to\infty$ since
$\ln(bs)\le H+k\ln V$. As $H\ge(\ln m)^2$, the slope
lower bound $e^{.59H}$ still dominates the number of
affine pieces, and the prime-counting intervals still
have length at least $X^{\delta/3}$ for sufficiently
large $T$. The count of the desired starts is at least
a constant times
$$
       \frac{X H^2}{m^2}\frac{(2L)^k}{k!}
                   =X T^{-(2-c(1+\ln(2/c)))+o(1)} .
$$
The overlap bound from the uniform form of (3) for the
fixed number of other shifts is
$X T^{-I(c)-\delta_0+o(1)}$. Thus the lower bound
in (8) follows by $c\uparrow c_0$, and the upper bound
was immediate from the same incidence estimate.

## 6. Consequences for the aggregate at every cutoff

The modular lower bound in §5 gives an unconditional
Fourier estimate with a short congruence length even
after keeping some exact observations of the original
starts. Take the fixed legal trial, interval $I$ and
eight shifts of [Aggregate Law](paired-intact-aggregate-law.md).
Use any $X^\delta\le D\le X^{1-\delta}$ as before. Put
$$
    K=\lfloor\log_2 U\rfloor,\quad Q=2^K,\qquad
    c_t=\sum_{j=1}^K2^{K-j}R_D(t+j).
$$
With independent fair bits $\xi_t$ form
$$
  \begin{aligned}
    B_*&=\sum_{t\in I}\xi_t2^{t-\min I},
       &C_*&=\sum_{t\in I}\xi_t c_t/Q,\\
    Z_*&=\sum_{t\in I}\xi_t Z_D(t+K)/Q,
       &S_*&=\sum_{t\in I}\xi_t Z_D(t)=C_*+Z_* .
  \end{aligned}
$$
The normalization by $Q$ in the delayed tail $Z_*$ is
essential. Write $e(u)=\exp(2\pi\mathrm i u)$.

Give the exact record
$$
     \mathcal R=\left(B_*\bmod M,\
            \left(\sum_{t\in I:\ t\equiv j\bmod L}\xi_t
                                   \right)_{j\bmod L}\right)
$$
for any positive integers $L\le X/m^{1.2}$ and
$\ln M\le X/m^{.11}$.
There exists a constant $\gamma>0$ such that for
**every** record atom of probability at least
$\exp(-X/m^{.095})$,
$$
 \left|\mathbb E\big(e(k C_*+\ell Z_*+\beta B_*)\mid\mathcal R\big)\right|
             \le \exp(-X/m^{.09})                              \tag{9}
$$
uniformly for arbitrary real $\beta$ and integers $k,\ell$
with $1\le|k-\ell|\le X^\gamma$.
At $k=\ell$ the two readings combine to $kS_*$ exactly.
Thus (9) gives the same Fourier tests in the indicated
range as splitting $S_*$ into two angles by assigning one
an independent Haar rotation and making the other complete
the prescribed sum. In particular, by Erdős–Turán the
conditional distributions modulo one of $C_*,Z_*$ each
have interval discrepancy $O(X^{-\gamma})$.
The record has at most
$$
             M (1+|I|)^L \le \exp(O(X/m^{.11}))
$$
values. Hence the excluded atoms have total probability
$\le\exp(-X/(2m^{.095}))$.

### Proof of (9)

From (8) and Large (6), there is $\gamma>0$ small enough
that whenever $1\le|\theta|U\le 2X^\gamma$,
$$
         \sum_{t\in I}\|\theta R_D(t)\|^2
                                      \ge X m^{-.088}           \tag{10}
$$
for all large $X$, also on any interval and bounded number
of shifts in §1 with fixed bounds. Indeed for
$\ln(|\theta|U)\ge B^2$ use $T^{-.087}$ in (8) from
below and $T\le m$. For smaller arguments apply Large (6)
with its parameter $H=B^2$.

Apply any character of the record to the Fourier test in
(9), interpreting the exact counts as residues modulo
$1+|I|$. The coefficient of $\xi_t$ has form
$$
          f_t=k c_t/Q+\ell Z_D(t+K)/Q+
                         \beta'2^{t-\min I}+u_{t\bmod L}.
$$
The two exact recurrences give
$$
        f_{t+1}-2 f_t
          \equiv ((k-\ell)/Q)R_D(t+K+1)+v_{t\bmod L}\pmod1 .
$$
Subtract this identity from its shift by $h=jL$, choosing
$1\le j\le65$ so that no original shift coincides with any
of the eight translated ones. The periodic error cancels.
Since $h=o(X)$, on the common subinterval of starts the
result is a signed sum on 16 distinct inputs as in §1.
Use (10) with $\theta=(k-\ell)/Q$, noting $1\le U/Q<2$.
The triangle inequality for the circular distances and
then for the Euclidean norm gives
$$
                    36\sum_{t\in I}\|f_t\|^2\ge X m^{-.088}.
$$
Consequently the mean character over the bits has modulus
at most $\prod_t|\cos(\pi f_t)|\le\exp(-2\sum_t\|f_t\|^2)$.
Fourier inversion of the record costs no factor for the
unnormalized expectation on one atom, since the absolute
coefficient sum of its indicator is one. Divide by the
stated probability threshold to get (9).

### Observations included in the record

One may choose $M$ to include the product of
$(2^d-1)^2$ over $d\le \sqrt X/m^{.06}$ and of
$2^{\Pi d}-1$ over $d\le\sqrt{X/\Pi}/m^{.06}$
simultaneously, by summing the logarithms.
Here $\Pi$ is the original primorial of Aggregate Law.
The former determines modulo one the individual aggregate
contributions of the complete small-divisor Möbius terms
in Aggregate Law through that bound. The latter determines
modulo one the individual complete contributions of the
actual small proper-divisor summands at all original shifts
through the second bound. Indeed for each such $d>1$ the
indicator
$\mathbf1_{d\mid n}\mathbf1_{(n/d,\Pi)=1}$
has period $\Pi d$, so its complete geometric sum has
denominator dividing $2^{\Pi d}-1$ and doubles modulo one
with the start. All inputs exceed $d$.

In addition $\beta B_*$ allows any integral harmonic
of the actual aggregate discrepancy $\sum_t\xi_t Y_t$,
because $Y_t$ doubles modulo one. This leaves the diagonal
$k=\ell$ unconstrained. In particular (9) does not show
that a genuine discrepancy occurs.

## 7. Multiple translated readings, including adjacent starts

Use the same bits and record as in §6. For each integer
$u\in[0,.005X]$ let $C_*(u),Z_*(u)$ denote the two
normalized readings defined there with $c_t,Z_D(t+K)$
replaced by $c_{t+u},Z_D(t+u+K)$. These are translates
of one trial. Choose distinct $u_1,\ldots,u_s$ arbitrarily
in that range and integers $k_j,\ell_j$. Put
$$
            A=\max_{j\le s}|k_j-\ell_j|.
$$
The conditional bound (9) holds with the new character
$$
      e\left(\beta B_*+
                 \sum_{j\le s}\big(k_j C_*(u_j)+\ell_j Z_*(u_j)\big)\right)
                                                                  \tag{11}
$$
in either of the following ranges.

* For bounded $s$, take $1\le A\le X^\gamma$ with
  $\gamma>0$ sufficiently small in terms of the fixed
  parameters including the bound on $s$.
* For fixed $0<b<1$ and $0<c<(1-b)\delta_0$, take
  $s\le m^c$ and $1\le A\le\exp(4m^b)$.

In particular in the second range the first $\lfloor m^b\rfloor$
fractional bits of the vector $(C_*(u_j))_j$ have conditional
law at total variation $o(1)$ from the uniform product
law, uniformly at each retained atom. The same holds for
the vector of $Z_*(u_j)$. One can translate the individual
grids arbitrarily using the record.

### Proof

In the proof of (9) now take $h=L$ directly. After the two
differences the resulting expression is a linear combination
of $r_D(t+K+1+v)/Q$ with integer coefficients from
$$
    (T^L-1)\mathcal B(T)\sum_{j=1}^s(k_j-\ell_j)T^{u_j},
$$
where $T$ is the formal shift here and $\mathcal B$ the
original eight-term polynomial of Aggregate Law.
This polynomial is nonzero even when shifts overlap. It
has at most $16s$ terms, with coefficients of maximum
modulus $A_0$ between 1 and $16s A$. All physical inputs
remain in $[X,4X]$ on the common subinterval of starts.
Choose one input with coefficient of modulus $A_0$.

Use the proofs of (8) and Large (6) with
$|\theta|=A_0/Q$ on this distinguished input. All other
inputs have multipliers of modulus at most $|\theta|$
and are required to be inactive. Their combined normalized
errors are still negligible since $s$ grows polynomially
in $m$ at most and the widths in both proofs are at least
$(\ln m)^2$. In the bounded case the original proof applies
unchanged after reducing $\gamma$ to absorb the fixed
factor in $A_0$.

For the growing case, if $H=\ln(|\theta|U)\ge B^2$ the
parameter $T$ of §5 is now $\gg m^{1-b}$.
The overlap bound there costs at most
$$
        X\, T^{-I(c')-\delta_0+c/(1-b)+o(1)}
$$
for any fixed $1<c'<c_0$ used as label parameter instead
of $c$. This is negligible compared with the construction
count at $c'$ near enough to $c_0$, since
$c/(1-b)<\delta_0=I(c_0)$. For $H<B^2$ the same conclusion
uses Large §6 directly with overlap cost
$X m^{-I(c')-\delta_0+c+o(1)}$.
In both cases take $c'$ so close that
$2-c'(1+\ln(2/c'))<.087$. As $T\le m$ the resulting
modular sum of squares is at least $X m^{-.088}$ for
all large $X$. The remainder of the argument proving
(9) then gives (11).

Finally test any bounded function of the word cells, of
modulus at most one, by convolution with product Fejér
kernels of degree $\lfloor\exp(4m^b)\rfloor$. Its Fourier
coefficient sum is at most $\exp(O(s m^b))$, negligible
against the error in (9). Off boundary strips of width
$e^{-2m^b}$ the convolution error is $O(s e^{-2m^b})$
by the one-dimensional Fejér tail bound and a union bound.
All strips together have vanishing measure under the
uniform product law, and also under the tested law by
the one-coordinate Erdős–Turán bound at this same degree.
This proves the assertion on words. The two vectors need
not be independent of each other, because (11) still
leaves the diagonal $k_j=\ell_j$ for every $j$ unrestricted.
