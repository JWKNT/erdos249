# A common test for every single interior input

At every legal gap, step and start, a single linear statistic
of bounded second moment separates the true omission at frequency
one from every product retaining both outer blocks and **one**
further input. The input can be anywhere in any of the four columns.
The statistic is independent of that choice and uses every row
with its original sampling probability.

This gives a necessary response of the remaining inputs for
agreement and a lower bound on the two original signed gains from
the full response. We cannot yet control that full response.

## 1. Statement

Use the [original trial](paired-intact-routes.md#1-result-at-the-original-cutoffs).
With the legal step prime $p_*\asymp m^3$ write
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad H=2h=4p_*\Pi,\quad N=\lfloor X^{.8}\rfloor,\\
 \Sigma=\{0,h,G,G+h\},\quad x=t+Hr,\quad N\le r<2N,\quad
 L=\left\lfloor\log_2\frac X{m\exp(\sqrt B/4)}\right\rfloor,\quad
 Y=X2^{-L},\\
 V(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),\qquad
 D_j(x)=\sum_{s=1}^j2^{-s}\Delta_h\Delta_G V(x+s),\\
 e(y)=\exp(2\pi i y),\quad f_t=e(D_L(x)),\quad
 w_t=e(D_L(x)-D_\infty(x)).
 \end{gathered}
$$
Here $p,q$ are primes. Average uniformly over the integer rows $r$.

Use primes
$$
             m e^{.125\sqrt B}<p\le m e^{.15\sqrt B}
$$
coprime to $H$, with each of $0,5m$ at circular distance
at least $B^4$ modulo $p$ from every **different** member
of $\Sigma$. These exclusions cost $O(m B^4)$ primes by
[Oriented Contrast §1](paired-intact-oriented-contrast.md#1-statements).
Set
$$
 \begin{aligned}
   J'&=\lfloor.05\sqrt B\rfloor,\qquad
    z_j=x+L+j,\qquad
   A_j=2\pi\,2^{-L-j}(t+HN+L+j)
                \prod_{\substack{q\mid H\\q\mid t+L+j}}(1-1/q),\\
    J_{p,j}&=p(\mathbf1_{p\mid z_j}-\mathbf1_{p\mid z_j+5m}),
       \qquad w_{j,p}=\sin^{200}(A_j/(2p)),\\
   D&=\sum_{1\le j\le J'}\sum_p w_{j,p}J_{p,j}/p,\qquad
   c_*=\frac{.00125}{4^{100}}\binom{200}{100},\qquad
       \mathcal B(a;t)=c_*^{-1}\mathbb E_r Da .
 \end{aligned}
$$

Take
$$
         J=\lfloor2B-\sqrt{6B\ln B}\rfloor,\qquad
         W=\lfloor .05 B^{3/4}\rfloor .
$$
Consider products $FMU$ of the following factors.

* $F$ is any function of modulus at most one of the vector
  $(D_j(x)\bmod1)_{1\le j\le J}$.
* $M=e(l2^{-s}V(x+\sigma+s))$ for any real $l$,
  $\sigma\in\Sigma$ and $1\le s\le L$.
* $U$ is any product
  $$
     e\left(\sum_{\sigma'\in\Sigma}\sum_{L-W\le j\le L}
             c_{\sigma',j}2^{-j}V(x+\sigma'+j)\right)
                         \qquad (c_{\sigma',j}\in[-1,1]).
  $$

**Theorem.** At every sufficiently large scale, uniformly in all
the above choices,
$$
 \boxed{\displaystyle -\Re\mathcal B(w_t;t)\ge1.661,\qquad
                      |\mathcal B(FMU;t)|\le1.560 .}             \tag{1}
$$
Also $\mathbb E_r D^2\le 2c_*+o(1)$.

For the actual complete product put
$\delta(t)=(1.661-|\mathcal B(f_t;t)|)_+$.
With the original discrepancies, signed gains, weight and taper
of [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs),
at **both** references $i=0,1$ we have
$$
 \begin{aligned}
 H_i(t)&\ge(c_*/40)\delta(t)^2,\\
 \sum_{t\in I}\lambda(t)\omega(t)g_i(t)
    &\ge(1.508 c_*/40)\sum_{t\in I}\lambda(t)\delta(t)^2
                            -O(Nh e^{-R_0/(C_0 Nh)}).
 \end{aligned}                                                  \tag{2}
$$
Indeed by (1) and Cauchy,
$$
 c_*\delta(t)\le
   |\mathbb E_r D(f_t-e(D_\infty(t+ih))w_t)|
          \le\sqrt{(2c_*+o(1))\,2\pi^2 H_i(t)}
$$
since $|e(y)-1|^2\le2\pi^2\|y\|$.
Use $4\pi^2<40$ and Routes (1).

For example take $F=e(D_J(x))$, the original four signs in $U$,
and one additional actual input between these blocks with its
original sign. If $H_i(t)=o(1)$ then (1) requires
$$
               |\mathcal B(f_t-FMU;t)|\ge .101-o(1)
$$
for every such choice. The other inputs in **all four columns**
strictly between the two blocks are still missing in $FMU$.
Their joint effect could give precisely this response.

## 2. Weights and the omission

The total reciprocal weight satisfies
$J'\sum_p1/p=.00125+o(1)$ by Mertens. For each fixed nonzero
integer $v$, uniformly for $1\le j\le J'$,
$$
                  \sum_p \exp(i v A_j/p)/p=O_v(1/B).
$$
Indeed $e^{.06\sqrt B}\ll A_j/p\ll e^{.125\sqrt B}$ by
Mertens. The [prime count and partial summation in Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
give error $o(1/B)$ on the full interval. The integral after
substitution $y=A_j/p$ is $O_v(1/B)$ and the exclusions cost
$o(1/B)$. Hence by the constant Fourier coefficients,
$$
 \sum_{j,p} w_{j,p}/p=c_*+o(1),\qquad
 \sum_{j,p} w_{j,p}(1-\cos(A_j/p))/p=(2-1/101)c_*+o(1).
                                                               \tag{3}
$$
The second uses twice the mean of $\sin^{202}(\pi x)$.
The $2J'$ residues are distinct at each prime. Thus CRT for
distinct primes and $w_{j,p}^2\le w_{j,p}$ prove the claimed
second moment. All CRT rounding costs here are $m^{O(1)}/N$.

### Prime divisibility data

Use the identity
$$
 V(n)=nF_P(n)\left(1-\prod_{q>P,\ q\mid n}(1-1/q)\right)
       -\mathbf1_{(n,\Pi)=1},\qquad F_P(n)=\prod_{q\le P,\ q\mid n}(1-1/q).
$$
For fixed $p,j$ record at each prime $P<q\le Z=m\exp(2W)$,
$q\ne p$, the divisibilities at all four columns in slots
$L-W$ through $L+W$. Eventually $Z<p_*$. The factors at primes
of $H$ are determined by $t$. Freeze explicit linear factors $n$
at $r=N$, costing $O(Y2^W HN/X)=o(1)$ in the units.
Dropping primes $q>Z$ other than $p_*$ costs in mean
$$
                   O(Y2^W(1/Z+Bp/N))=o(1)
$$
on the unrestricted rows and each of the two progressions
in $J_{p,j}$. Indeed $q$ hits with probability
$1/q+O(p/N)$ by CRT. In $w_t$ the later omitted slots cost
$O(Y2^{-W}(1/P+1/p_*+1/p+Bp/N))=o(1)$ in the same means,
by the same count through slot $L+3m$ and the geometric bound
beyond it.

On the two progressions the prime $p$ misses all retained
inputs except $z_j$ on the positive progression, by the pool
exclusions and $W\ll B^4$. Thus $U$ is approximated by the
same bounded function of the recorded data on both progressions.
For $w_t$, denote the analogous suppressed-prime approximation
by $w^\circ$. On the positive progression an additional factor
$\exp(-i A_j/p)$ is needed.

The actual angular increment differs from $-A_j/p$ by $o(1)$
in mean, since the other Euler factors above $P$ and outside
$H$ change the coefficient relatively by $O(1/P+Bp/N)$ in
mean. On unrestricted rows ignoring $p$ in $w^\circ$ costs
$O(W/p+W/N)=o(1)$ by the probability of any hit. Hence
$\mathbb E_r w^\circ=\rho+o(1)$ by
[Poisson §1](paired-poisson.md#1-statements), with
$\rho=\exp(-1/(8\ln 2))$.

### Expanding a bounded function of the data

Let $b_q$ count the possible nonempty residue classes at prime
$q$, including $p$ for the count only. By Mertens,
$$
      \lambda_0=\sum_{P<q\le Z} b_q/q
         \le (8W+4)(2W+O(1))/B\le .041\sqrt B .
$$
Expand any function bounded by one in modulus by successive
differences from the empty state at each prime, keeping terms
supported on at most $k_0=\lceil B\rceil$ primes. A term on $k$
primes specifies one nonempty residue per prime and costs at
most $2^k$ in absolute coefficient. It gives a row class modulo
the product $E$ of those primes. All expansions use one catalogue
of classes, omitting terms with $p\mid E$ for the tested prime.
The common coefficient bounds $c_{\mathfrak a}$ satisfy
$$
  \sum_{\mathfrak a} c_{\mathfrak a}/E_{\mathfrak a}
      \le e^{2\lambda_0},\qquad
  \sum_{\mathfrak a} c_{\mathfrak a}\le e^{O(B^2)},\qquad
  E_{\mathfrak a}\le e^{O(B^2)} .                              \tag{4}
$$

With $n$ hit primes excluding $p$, the error is at most
$(1+3^{k_0+1})\binom n{k_0+1}$ by exactness for $n\le k_0$
and summing the retained majorants otherwise. The expected
binomial is at most
$\lambda_0^{k_0+1}/(k_0+1)!+e^{O(B^2)}p/N$ in all three
means by CRT. Hence the error is $o(1)$. On every retained
class the conditional and unrestricted probabilities differ
by $O(p/N)$ as $p\nmid E$. Applied to $w^\circ$ this proves
$$
        \mathbb E_r J_{p,j}w_t
           =\rho(\exp(-i A_j/p)-1)+o(1).
$$
Thus $-\Re\mathcal B(w_t;t)=(2-1/101)\rho+o(1)>1.661$
by (3).

## 3. Two factors of the chosen input

Put $z=x+\sigma+s$. Let $k$ be the number of its distinct
prime divisors in
$$
               X^a<q\le X^b,\qquad a=.2001,\quad b=.7999.
$$
On each of the two progressions of $J_{p,j}$, uniformly,
$$
                           \Pr(k\ge2)\ge .2201.                \tag{5}
$$
Indeed the mean of $k$ is $\ln(b/a)+o(1)$ by CRT and Mertens
since $X^b p/N=o(1)$. We have $k\le4$. With $v_q=\log_X q$,
$$
  \mathbf1_{k\ge2}\ \ge\
    k-1-\sum_{q_1<q_2}\frac{(b-v_{q_1}-v_{q_2})_+}{.399},
$$
summing over pairs of the counted factors.

For $k=3,4$ the sum of the numerators is at least
$\binom{k}2 b-(k-1)(1+o(1))$, greater than $.399(k-2)$.
The other cases are immediate. The nonzero terms have
$q_1q_2\le X^b$, so CRT again has total error $o(1)$.
By Mertens the pair cost tends to
$$
           \int_a^b\int_a^b
             \frac{(b-u-v)_+}{.798uv}\,du\,dv < .165 .
$$
For a reproducible upper bound take the decreasing integrand
at lower left corners of squares of side $(b-2a)/1000$ and
round up each contribution to units of $10^{-12}$. The integer
upper bound is

~~~python
assert sum(1 + 10**12 * 3997**3 * (1000-i-j) //
           (7980000 * (2001000+3997*i) * (2001000+3997*j))
           for i in range(1000) for j in range(1000-i)) == 164899190594
~~~

Now $\ln(b/a)>1.3856$, proving (5).

By [Active Clock §2](paired-intact-active-clock.md#2-prefix-consistency-at-smaller-cutoffs),
at every start all the prefix turns in $F$ are row-independent
constants outside a common $o(1)$ fraction of rows. Replace $F$
by a scalar, at $o(1)$ cost by Cauchy and the second moment.
For $k<2$, absolute values, (3) and (5) bound the contribution
to $|\mathcal B(FMU;t)|$ by $2(1-.2201)+o(1)$. We will prove
$$
                  |\mathcal B(\mathbf1_{k\ge2} M U;t)|=o(1).
                                                               \tag{6}
$$
This finishes (1).

## 4. Reduction to a bilinear estimate

Fix $j$. Discard primes dividing
$(\sigma+s-L-j)(\sigma+s-L-j-5m)$, both factors nonzero.
This costs $o(1)$ in the final sum even for all $j$, since
each integer excludes $O(m)$ primes. Now $J_{p,j}$ compares
two fixed distinct unit classes of $z$ modulo $p$.
Split the pool into dyadic bands, merging the last short
band with its neighbor. Each band has size $\mathcal L$
comparable to its left endpoint divided by $B$ by prime
counting and the bounds on exclusions.

For (6) replace $U$ and use (4), uniformly on both
progressions. For a class $r_0\bmod E$ in the catalogue put
$$
  g=(t+\sigma+s+Hr_0,HE),\qquad D_0=HE/g,\qquad
  \tau=HN/X .
$$
Open $\mathbf1_{k\ge2}$ by averaging the ordered pairs of
distinct counted factors with weight $1/(k(k-1))$. Write
$z=u q_1 q_2$. We may assume neither prime divides $u$
and replace $k$ by two plus the count on $u$, making
the weight depend only on $u$. In fact all occurrences of
repeated factors cost at most
$O(X^{-a}+\sqrt X/N)$ in unrestricted row probability by
counting prime squares through $5X$. The bounded number
of ordered representations, $|J_{p,j}|\le m^{O(1)}$ and the
expansion cost $e^{O(B^2)}$ leave this power small.
Thus we may drop the coprimality conditions and include
$q_1=q_2$ after writing the phase in separated form.

For distinct primes prime to $u$ that form follows from
$$
  V(z)=(uF_P(u)-\varphi(u))q_1 q_2+\varphi(u)(q_1+q_2)
                               -\varphi(u)-\mathbf1_{(u,\Pi)=1}.
$$

Both primes are coprime to $HE$. Thus $(u,HE)=g$ and
$q_1 q_2$ lies in one unit class modulo $D_0$. For fixed
$u$ use dyadic boxes $q_i\asymp A_i$, $u A_1 A_2\asymp X$.
Write $\mathcal D$ for the prime restrictions of §3 allowing
equality, these box and congruence restrictions, and
$t+\sigma+s+HN\le u q_1 q_2<t+\sigma+s+2HN$.
We claim for every real $\alpha$ and all sequences of
modulus at most one independent of $p$,
$$
  \frac1{\mathcal L}\sum_{p\nmid E}
   \left|\sum_{\mathcal D} a_1(q_1)a_2(q_2)
                    e(\alpha q_1 q_2) J_{p,j}\right|
 \ll \frac{\tau A_1 A_2}{D_0}
         \left(\frac1{m\mathcal L}+X^{-c}\right)              \tag{7}
$$
for some absolute $c>0$. The sum is over one retained band
and $J_{p,j}$ is evaluated at $z=u q_1 q_2$.

To deduce (6) apply (7) with
$\alpha=l2^{-s}(uF_P(u)-\varphi(u))$, putting the linear
terms in $a_i$. Divide by $N$ and sum $O(m)$ boxes per
$u$, using
$$
           \frac{\tau X}{ND_0}
                  \sum_{u\ll X,\ g\mid u}1/u\ll m/E .
$$

The bound on the mean absolute test per class is
$\ll m/(E\mathcal L)+X^{-c'}$ for fixed $c'>0$.
After summing with (4) it is
$$
       \ll m e^{.082\sqrt B}/\mathcal L+o(1)=o(1)
$$
uniformly since $\mathcal L\gg m e^{.125\sqrt B}/B$.
The weights $w_{j,p}/p$ are bounded by a constant times
the band mean of $1/p$. Sum with the bounded total
reciprocal weight to prove (6).

## 5. Geometric sums

To prove (7) partition into at most $D_0$ pairs of
classes modulo $D_0$. In one pair write $q_i=d_i+D_0 n_i$.
Set
$$
       L_i=A_i/D_0,\qquad R_i=\tau L_i\ge X^{.00009},
       \qquad \beta=\alpha D_0^2,\quad K=X^{.000001}.
$$
The lower bound uses $\tau/D_0\ge X^{-.2-o(1)}$ by (4).
Each $n_i$ ranges over an interval of length $O(L_i)$
and, with the other fixed, an interval of length $O(R_i)$
by the product restriction. The joint phase becomes
$e(\beta n_1 n_2)$ up to separate factors.

First suppose no coprime integers $h_1,b_1$ satisfy
$$
     1\le b_1\le K^2,\qquad
           |\beta-h_1/b_1|\le K^5/(R_1 R_2).                 \tag{8}
$$
Primes $p\mid u$ give zero. For either congruence in
$J_{p,j}$ split into at most $p$ further class pairs
modulo $p$. On one such pair apply Cauchy to remove
the first-side coefficients and primality. The expanded
square uses $O(L_2/p)$ choices of the second variable
and differences $p k$, $|k|\ll R_2/p$.

The common interval for the first variable gives a
geometric sum. Thus the squared modulus, before the
factor $p$ from $J_{p,j}$, is
$$
    \ll\frac{L_1 L_2 R_1}{p^3}
        \sum_{|k|\ll R_2/p}\min(1,p/(R_1\|p^2\beta k\|)).
$$
The last sum is $O(R_2/(pK))$. Indeed otherwise a
proportion $\gg1/K$ of the indices satisfies
$\|p^2\beta k\|\le W_0=Kp/R_1$. Two such indices
differ by a positive integer $q\ll K$. Writing
$\theta=\|p^2\beta q\|\le2W_0$, we must have
$$
                      \theta\ll K^3 p^2/(R_1 R_2).
$$
For $\theta>0$, partition by residues modulo $q$
and use the monotone progression of step $\theta$
before reduction modulo one. The proportion passing
the test is at most
$O((qp/R_2+\theta)(1+W_0/\theta))$ by counting
integer crossings and including both endpoints.
This gives the bound as $W_0+qp/R_2=o(1/K)$.
Reducing a fraction with denominator $p^2 q$ now
gives (8), a contradiction.

Thus the sum on one class pair modulo $pD_0$ is
$O(\tau L_1 L_2/(p^2\sqrt K))$. Sum the pairs and
include the factor $p$ from $J_{p,j}$ to get (7).

## 6. A nearby rational

Fix one witness to (8) independent of the test prime.
For exceptional primes $p\mid b_1$, $p\nmid u$ the
box sum for that prime is
$$
                     \ll \frac{B\tau A_1 A_2}{D_0 m^2}.
$$

Count all primes $q_1$ in the dyadic box. For each there
are at most two classes of $q_2$ modulo $pD_0$ in an
interval of length $O(\tau A_2)$. Use Brun–Titchmarsh
on a containing interval of that scale, since
$\tau A_2/(pD_0)\ge X^{.00007}$ and
$pD_0/\varphi(pD_0)\ll B$ by Mertens. As $O(m/B)$ primes
are exceptional this suffices for (7).

For the remaining primes $(p,b_1D_0)=1$. Partition the
$n_i$ ranges into intervals of lengths $\asymp R_i/K^4$,
clipping separate size cutoffs. Replace the product interval
by all rectangles meeting it. The error at the two boundaries
is $\ll m^{O(1)}\tau L_1L_2/K^4$ per class pair, by counting
integers and using $|J_{p,j}|\le m^{O(1)}$. Indeed at fixed
$n_1$ each boundary region has width $O(R_2/K^4)$ in $n_2$
by the size of the rectangles and $q_i\asymp A_i$.

Next split each $n_i$ into classes modulo $b_1$. The rational
phase is constant. In the residual phase with coefficient
$\theta'=\beta-h_1/b_1$ center each variable at the left
end of its interval, absorbing the linear terms into separate
coefficients. Expand the remaining exponential by Taylor's
formula. Since
$|\theta'|(R_1/K^4)(R_2/K^4)\le K^{-3}$, this represents
the weight as a sum of products of separate factors of
modulus at most one with total coefficient cost $O(1)$.

For one such product on one rectangle and class pair, let
$T_i=R_i/(K^4 b_1)\ge X^{.00007}$ and let $n_i^*$ be the
number of eligible primes on side $i$.

The sum of absolute contrasts over all remaining $p$ is
$$
                       \ll \sqrt{T_1 T_2 n_1^* n_2^*}.          \tag{9}
$$
Indeed for $p\nmid u$ the contrast expands on units
$q_1 q_2\bmod p$ in nonprincipal multiplicative characters
with coefficients of modulus at most $2p/(p-1)$.
Apply Cauchy over the primes and characters. The squared sums
on side $i$ total $O(T_i n_i^*)$. To see this, parametrize
the side by consecutive integers on a progression of stride
$b_1D_0$. For each $p$ the nonprincipal characters of this
linear form are orthogonal in the uniform measure on one
period, have norm at most one and have mean zero. Their
squared correlation sum with the side coefficients is
bounded by the sum for the nonconstant additive frequencies
$a'/p$. Over all primes these frequencies are distinct.
Their Gram matrix on the interval has diagonal $O(T_i)$
and off-diagonal row sums $m^{O(1)}$ by separation. This
proves the bound.

Sum (9) by Cauchy over all class pairs and rectangles, using
$$
     \sum n_1^* T_2\ll\frac{A_1}m R_2,\qquad
     \sum n_2^* T_1\ll\frac{A_2}m R_1.
$$
For each prime on the first side its class modulo $D_0$
fixes the opposite one. It appears in one first-side interval
and class modulo $b_1$, paired to $O(K^4)$ possible second-side
intervals by the product restriction and all $b_1$ classes
there. The other bound is identical. This proves (7) and
completes the proof.
