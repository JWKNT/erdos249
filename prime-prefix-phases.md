# A prime correlation bound forced by rationality

Use $e(t)=\exp(2\pi i t)$,
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ and $F_n=\sum_{j=1}^n2^{n-j}\varphi(j)$.
In the [difference test](ternary-differences.md) take $r=2$.
Its approximate linear phases would have very restricted slopes.
In particular, at prime arguments and distinct dilations, those slopes
must jointly equidistribute even against oscillations involving the
actual neighboring totient ratios in an entire logarithmic block.
[Section 6](#6-single-prefixes-even-for-a-modulus-below-the-size-of-the-arguments)
gives a related test on the undifferenced integer prefixes.
Both conclusions are conditional on rationality.

## 1. A consequence for the actual coefficients

Fix $1<\lambda<2$, take integer $a\to\infty$ and write
$$
 X=\lfloor3^{\lambda a}\rfloor,\qquad L=\ln X,\qquad
 M=3^{2a},\qquad g=2\cdot3^a\lfloor a^{1/3}\rfloor!,
 \qquad Y(n)=\frac{F_{n+g}-F_n}{M}.
$$
Fix distinct positive integers $d_1,\ldots,d_k$.
If $S$ is rational then there is $\eta>0$ such that
$$
 \left|\frac1X\sum_{X<p\le2X}(\ln p)
    e\left(\sum_{i=1}^k h_iY(d_i p)+\alpha p+Z(p)\right)\right|
                   \ll X^{-\eta}.                              \tag{1}
$$
Here $p$ runs over primes, $\alpha$ is any real number, and
$\mathbf h\in\mathbb Z^k$ satisfies $0<\max_i|h_i|\le X^\eta$.
For example, we allow
$$
 Z(p)=\sum_{j=1}^{\lceil2L\rceil}
              \theta_j\frac{\varphi(p+j+1)}{\varphi(p+j)},
            \qquad |\theta_j|\le L^{1-\epsilon}
$$
for any fixed $0<\epsilon<1$, with $\eta$ allowed to depend on
$\epsilon$. The coefficients $\theta_j$ are real. We also allow
$Z=0$, arbitrary subintervals of $(X,2X]$, and a restriction of
$p$ to any residue class with the same normalization by $X$.

More generally fix $1\le\beta<2$ and $0\le\tau<2-\beta$. Allow
a bounded number of rows of arguments
$$
       c p+t+j,\qquad 1\le j\le J=\lceil L^\beta\rceil,
$$
where $c$ is a fixed positive integer and $t$ may depend on $X$.
All arguments must remain in $[X/C,CX]$ for some fixed $C$.
Allow $Z(p)$ to sum $\theta\varphi(u)/\varphi(v)$ over pairs
of entries of the rows, each entry used a bounded number of times,
with $|\theta|\le L^\tau$. This includes shifts by $g$ and comparing
different dilations. Constants and savings may depend on these fixed
parameters. The estimates are uniform in the remaining choices.

With $Z=\alpha=0$ this gives joint uniform distribution of
$(Y(d_i p))_{i=1}^k$ modulo one by the prime number theorem and
Weyl's criterion. It even gives a power saving in box discrepancy
relative to the actual total prime weight, by the usual Fourier
discrepancy inequality. At the same time all second differences
$Y(n+g)-Y(n)$ would be $O(X/M)$ from integers for $n\asymp X$.
A correlation in (1) of size $X^{-o(1)}$ at unbounded scales with
$\max_i|h_i|=X^{o(1)}$ would prove irrationality. No such correlation
is established here. The analytic estimates below for exponential
phases are unconditional. The step replacing the observed first
differences by those phases uses rationality.

## 2. The forced phases

If $S$ is rational, the odd part of its denominator eventually
divides $2^g-1$, since the fixed order of two modulo that part
divides the factorial. Put
$$
     b=v_3(S)+1+v_3(g)=a+o(a),\qquad Q=3^{2a-b}=3^s.
$$
Here $s=a+o(a)$, so $Q=X^{1/\lambda+o(1)}$.
The number $S(2^g-1)/3^b$ has denominator a power of two and
is a unit at three, by $v_3(2^g-1)=1+v_3(g)$. Let $A$ be its
residue modulo $Q$, inverting that power of two. Since
$0<2^nS-F_n\le n+2$, uniformly for $n\asymp X$,
$$
          Y(n)\equiv A2^n/Q+O(X/M)\pmod1 .                    \tag{2}
$$
In fact $2^n$ clears the power of two in the denominator.
For $\max_i|h_i|\le X^\eta$ and $\eta$ sufficiently small the
error introduced in (1) by this replacement saves a power of $X$.
We now prove the needed cancellation uniformly for **every** unit
$A$ modulo any $Q=3^s=X^{1/\lambda+o(1)}$.

## 3. An incomplete sum estimate for growing exponents

Write $v=v_3$ with $v(0)=+\infty$. Suppose $m\ge1$ is fixed,
$u_i$ are positive integers and $c_i$ integers such that
$$
 v(c_1)+2v(u_1)+
     \sum_{i=2}^m(1+v(u_i-u_1))\le s/100 .                     \tag{3}
$$
For $N\ge Q^{1/2+\xi}$ with fixed $\xi>0$, any interval $I$ of at
most $N$ positive integers and any real $\theta$, we have
$$
 \left|\sum_{n\in I} e\left(\theta n+
          Q^{-1}\sum_{i=1}^m c_i2^{u_i n}\right)\right|
                     \ll_{m,\xi} N Q^{-\delta}                 \tag{4}
$$
for some $\delta=\delta(m,\xi)>0$. There is no upper bound on the
exponents $u_i$. The separation requirement is only from $u_1$. All claims here are for sufficiently large $s$.

**Few high valuations.** Put $w=\lfloor s/8\rfloor$.
For either $r\in\{0,1\}$ take
$$
   D(x)=\sum_i c_i u_i^2 2^{u_i r}4^{u_i x}.
$$
The proportion of $x\bmod3^w$ for which $3^w\mid D(x)$ is
$O_m(Q^{-\delta_0})$ for some $\delta_0>0$. Indeed these
sequences are periodic modulo $3^w$ with period dividing $3^w$.
If a sum $V(x)$ of exponentials vanishes with probability $P$,
then $V(x+t)-4^{u_i t}V(x)$ vanishes with probability at least
$P^2$ over independent uniform $x,t\bmod3^w$, killing the term
indexed by $i$. Apply this successively to $i=2,\ldots,m$,
conditioning on previous shifts and using Jensen's inequality.
Thus $P^{2^{m-1}}$ for the original probability is at most the
probability that
$$
 v(c_1)+2v(u_1)+
   \sum_{i=2}^m(1+v(u_1-u_i)+v(t_i))\ge w
$$
for independent shifts $0\le t_i<3^w$. This follows by factoring
the surviving coefficient and using $v(4^j-1)=1+v(j)$ for $j>0$.
For $m=1$ the probability is zero. Otherwise some $v(t_i)$ must
be at least $(w-s/100)/(m-1)$, giving the claim.

**Linearization on progressions.** Set
$B=\lceil s/2\rceil$, $\Delta=2\cdot3^B$, $q=3^{s-B-1}$.
Write $n=2x+r+\Delta t$ with $0\le x<3^B$. Since
$4^{3^B}=1+3^{B+1}c$ for a unit $c$, the phase is affine in
$t$ modulo one, with frequency
$$
        \theta\Delta+cG(x)/q,\qquad
        G(x)=\sum_i c_i u_i 2^{u_i r}4^{u_i x}.
$$
This uses $2(B+1)\ge s$ in the binomial expansion.
Exclude $x$ with $v(D(x))\ge w$, at the cost already bounded.
In any remaining class of $x\bmod3^w$ we have $v(D(x))=z<w$
constant. For two members $x'>x$ of this class,
$$
        v(G(x')-G(x))=1+v(x'-x)+z .
$$
Indeed expand in $4^{x'-x}-1$. The first term has this valuation
by the formula for $D(x)$, and the terms of order at least two
have strictly greater valuation. Consequently $G(x)\bmod q$
is uniform on one class modulo $3^{1+w+z}$ as $x$ runs through
the given class modulo $3^w$ up to $3^B$. To see this, equality
modulo $q$ is precisely equality of $x$ modulo $3^{s-B-2-z}$,
and this exponent lies between $w$ and $B$. The output count
equals the entire size of the class in $\mathbb Z/q\mathbb Z$.

Thus the frequencies, modulo one, run over an equally spaced grid
of size $q/3^{1+w+z}\ge Q^{1/5}$ for large $s$. For
$T=1+N/\Delta$ the geometric sum bound
$\min(T,1/(2\|y\|))$ at frequency $y$ averages
$O(T Q^{-1/5}+\ln Q)$ on any such translated grid, by sorting
distances to the nearest integer. The convention at zero is $T$.
Summing over the two parities and all classes proves (4), since
$\Delta\ln Q\ll_\xi NQ^{-\xi/2}$.

## 4. Prime arguments and linear twists

Put $\nu=1/(1000(k+1))$. Uniformly for a unit $A$ and
$0<\max_i|h_i|\le X^\nu$, we first show that
$$
 \sum_{p\in I}(\ln p)e\left(\alpha p+
             Q^{-1}A\sum_i h_i2^{d_i p}\right)\ll X^{1-\sigma}       \tag{5}
$$
for some $\sigma>0$ and every subinterval $I\subseteq(X,2X]$.
An arbitrary extra condition $p\equiv b\bmod m$ costs no loss
by expanding the indicator in additive characters. Reorder to have
$h_1\ne0$, so $v(h_1)\le(2\nu+o(1))s$. Put
$D_0=3^{\lfloor\nu s\rfloor}$ and choose $0<\xi<(\lambda-1)/2$.

Replace the prime weights by the von Mangoldt function $\Lambda$
at cost $O(\sqrt X\ln^2 X)$ for prime powers. For $U=X^{1/8}$
write $f_{\le U}$ for cutoff to arguments at most $U$ and
$f_{>U}=f-f_{\le U}$. Use the convolution identity
$$
 \Lambda=\mu_{\le U}*\ln+\Lambda_{\le U}
 -\mu_{\le U}*1*\Lambda_{\le U}
 +(\mu_{>U}*1)*\Lambda_{>U},
$$
obtained from $\ln=1*\Lambda$ and $\mu*1$ being the convolution
identity. The second term is zero in the interval.

For the first and third terms, fix the product $m\le U^2$ of the
short factors. Their coefficients have magnitude $X^{o(1)}$ by
the divisor bound. Discard $D_0\mid m$ at total cost
$O(X^{1+o(1)}/D_0)$ by summing $X/m$. The inner variable $n$
in $mn\in I$ has ambient length $O(X/m)$, larger than
$Q^{1/2+\xi}$. Apply (4) with $u_i=md_i$, $c_i=Ah_i$ and linear
twist $\alpha m$, removing a possible $\ln n$ by partial summation.
Condition (3) holds since all $d_i$ and their nonzero differences
are fixed, and $v(m)\le\nu s$. Summing gives a power saving.

For the last term split into dyadic boxes $m\asymp R$, $n\asymp N$
with $U\ll R\le N$ and $RN\asymp X$, exchanging the variables as
necessary. Both weights are bounded by $X^{o(1)}$. Apply
Cauchy–Schwarz in $n$ to remove its weight and expand in $m,m'$.
There are
$$
             O_k(R^2/D_0+R)
$$
exceptional pairs, with constants also depending on the dilations,
where $D_0$ divides $m$ or $m'$ or any $md_i-m'd_j$. Indeed for
fixed $m$ the latter condition fixes $m'$ in one class modulo
$D_0/(D_0,d_j)$ when compatible. For the other pairs use (4) with
the $2k$ exponents $md_i,m'd_i$, coefficients $Ah_i,-Ah_i$ and
twist $\alpha(m-m')$. The interval for $n$ is the intersection of
the box and both product constraints. We have $N\gg\sqrt X$
and (3) follows since its left side is at most
$(2k+4)\nu s+O(1)+o(s)$. Thus the squared sum in a box is at most
$$
          X^{2+o(1)}(D_0^{-1}+R^{-1}+Q^{-\delta}).
$$
This proves (5) after summing the boxes and decreasing $\sigma$.

## 5. A logarithmic block of actual neighboring ratios

We transfer (5) through $e(Z(p))$. The same argument applies on
any subinterval, with any additional single residue class.
Put $\kappa=(2-\beta-\tau)/4>0$ and $z=L^{1-\kappa}$.
First freeze the factor $u/v$ in every ratio
$$
    \frac{\varphi(u)}{\varphi(v)}
      =\frac uv\frac{\varphi(u)}u\frac v{\varphi(v)}
$$
by partitioning $(X,2X]$ into $O(X^\rho)$ intervals of length
at most $X^{1-\rho}$ for small fixed $\rho>0$. Since
$|(u/v)'|\ll1/X$ and $n/\varphi(n)\ll\ln L$ for $n\asymp X$,
the total pointwise change is $O(X^{-\rho}L^{\beta+\tau}\ln L)$.
The bound for $n/\varphi(n)$ follows by Mertens through $L$ and
counting the prime divisors above $L$.

On each interval split into the $\exp(O(z))=X^{o(1)}$ residue
classes modulo $\prod_{\ell\le z}\ell$ over primes.
The Euler factors through $z$ are now constant. Write the resulting
real phase $Z_0+V(p)$, where $Z_0$ uses only those small factors.
The total reciprocal sum over all occurrences of larger primes
in a row is at most
$$
   \sum_{z<\ell\le CX}\frac1\ell\left(\frac J\ell+1\right)
            \ll J/z+\ln L
$$
by consecutive spacing, with prime $\ell$. Deleting the large
factors in each of the two Euler products defining a ratio costs
at most $O(\ln L)$ times the sum of the omitted reciprocals in
that pair, by telescoping the factors and bounding partial products.
The bounded multiplicities therefore give
$$
       |V(p)|\ll L^\tau(\ln L)(J/z+\ln L)
                       \le L^{1-2\kappa}                     \tag{6}
$$
eventually. This estimate is deterministic.

Also $V$ has an exact expansion in residue-class indicators with
sum of absolute coefficient values $\le L^7$ for large $X$.
For the remaining factors at $u$ use the sum of $\mu(d)/d$
over $d\mid u$ supported on primes above $z$. At $v$ use the
sum of $\mu^2(d)/\varphi(d)$ over such divisors of $v$.
Both series truncated at $CX$ have absolute sums $O(L\ln L)$
even without the divisibility restriction. Each requirement
$d\mid u$ or $d\mid v$ is a residue class in $p$ or impossible,
and their intersections are again single classes or empty.
The claimed bound follows by summing over $O(J)$ pairs and
subtracting the constant.

Approximate $e(V)$ by its Taylor polynomial of degree
$D=\lfloor cL/\ln L\rfloor$ with a sufficiently small fixed $c>0$.
By (6) and the factorial bound the uniform error is at most
$X^{-c\kappa}$ eventually. The sum of absolute coefficients in the
expanded polynomial of residue indicators is bounded by
$$
          \sum_{j=0}^D(2\pi L^7)^j/j!\le X^{7c+o(1)}.
$$
Apply (5) to each term, including the small residue constraint.
Summing over the intervals and small classes costs $X^{\rho+o(1)}$.
Choosing $7c+\rho<\sigma$ gives a power saving. The pointwise
errors need be counted only once at each prime since the pieces are
disjoint. Together with (2), taking $\eta$ small enough relative
to all savings, $\nu$, and $2/\lambda-1$, this proves (1).

## 6. Single prefixes, even for a modulus below the size of the arguments

A variant dispenses with the step $g$ altogether. Fix $0<\epsilon<1$,
put $L=\ln X$ and take **any** power of three $M$ satisfying
$$
              X L^{-1+\epsilon}\le M\le X^{5/4}.
$$
If $S$ is rational, some $\eta>0$ gives
$$
 \left|\frac1X\sum_{p\in I}(\ln p)
    e\left(\sum_{i=1}^k h_i F_{d_i p}/M+\alpha p+Z(p)\right)\right|
                   \ll X^{-\eta}                              \tag{7}
$$
on every subinterval $I$ of $(X,2X]$. Allow the same residue
restriction, any linear twist, and any $Z$ as in Section 1 with
$\beta=1$, $\tau=1-\epsilon$. This time the integer frequencies must
satisfy
$$
          0<\max_i|h_i|\le\min(X^\eta, M L^{1-\epsilon}/X).
$$
In particular $h_1=1$, $k=1$ works in the entire range. When
$M\asymp X$ even the first harmonic has a real tail correction of
order one, so replacing the prefixes by powers of two without
accounting for the actual totients would be insufficient.

**Extending (5).** We claim that (5) applies for
$Q=3^s$ between $X^{0.9}$ and $X^{1.26}$. The proof uses (4)
only on intervals with ambient length $N\gg\sqrt X$, hence
$N\ge Q^{0.38}$. The good tuples of exponents from Section 4
satisfy the stronger bounds
$$
 v(c_1)+2v(u_1)+\sum_{i=2}^m(1+v(u_i-u_1))\le0.0035s,
 \qquad v(u_1)\le0.0006s .
$$
Indeed $v(h_1)\le(1/0.9)\nu s$, $v(u_1)\le\nu s+O(1)$,
and the same last bound holds for each nonzero difference from
$u_1$. There are at most $2k$ exponents.

Use a single differencing step for these tuples. Write $z_n$ for
the phase exponential in (4), put $b_0=\lfloor s/3\rfloor$,
$D=2\cdot3^{b_0}$ and $J_0=\lfloor Q^{0.001}\rfloor$.
Replacing the sum over $I$ by the average over $1\le t\le J_0$
of $\sum_{n\in I}z_{n+Dt}$ costs $O(DJ_0)=O(NQ^{-0.04})$.
Apply Cauchy–Schwarz over $n$ and expand in $t,t'$.
The diagonal costs $O(N^2/J_0)$ in the squared bound.
For $t>t'$ the phase of $z_{n+Dt}\overline{z_{n+Dt'}}$
has a constant from the linear twist and an exponential sum as
in (4) with denominator $Q'=3^{s-b_0-1}$ and coefficients
$$
       c'_i=c_i 2^{u_iDt'}
           \frac{4^{u_i3^{b_0}(t-t')}-1}{3^{b_0+1}} .
$$
These are integers and $v(c'_1)=v(c_1)+v(u_1)+v(t-t')$.
The increase is at most $0.0016s$, leaving (3) valid for $Q'$.
Also $N\ge(Q')^{1/2+0.03}$ eventually. Now (4) saves a power
on every off-diagonal term. Taking the square root proves the
needed extension of (4) on these tuples, and Section 4 gives (5)
in the new range.

**Separating the fixed denominator.** Under rationality write
$S=3^w A_0/(2^t q)$ with $w\in\mathbb Z$, $t\ge0$, $q$ coprime
to six and $3\nmid A_0$. Put $Q=M/3^w$, which is eventually in
the extended range. By the Chinese remainder theorem,
$2^n S/M\bmod1$ is the sum of $A2^n/Q$ with $A$ a unit modulo
$Q$ and a periodic term in $n$ of fixed period dividing
$\operatorname{ord}_q(2)$ for $n\ge t$. Indeed invert $2^tq$
modulo $Q$ and $2^tQ$ modulo $q$ in the two terms respectively.
The second term is omitted for $q=1$. For $n=d_i p$ all these
periodic terms are constant on each of a fixed number of
progressions of $p$. Thus (5) applies.

**Keeping the real corrections.** For $n=d_i p$ we have
$$
  \frac{h_i F_n}{M}=
  \frac{h_i2^n S}{M}
  -\sum_{j=1}^{\lceil2L\rceil} 2^{-j}\frac{h_i(n+j)}M
                   \frac{\varphi(n+j)}{n+j}
    +O(L^{1-\epsilon}2^{-2L}).
$$
The displayed multipliers of $\varphi(n+j)/(n+j)$ have size
$O(L^{1-\epsilon})$ and derivative in $p$ bounded by
$O(L^{1-\epsilon}/X)$. They can be frozen on the same intervals
as in Section 5 with a power-saving error. All remaining steps
there apply unchanged. Indeed a single normalized Euler factor
uses just the numerator divisor sum in that proof, and the extra
rows have length $O(L)$ and bounded multiplicity. This proves (7).
