# Shrinking windows along powers of a fixed base

Use a fixed base $b=2,27$ or a prime at least five and a fixed
positive integer $c$. Put
$$
 f(n)=\frac{\varphi(n)}n,\qquad s_n=\sum_{i\ge1}2^{-i}\frac{\varphi(n+i)}2,
 \qquad V_n=\frac{2s_n}n,\qquad
 U_c=\sum_{i\ge1}2^{-i} f(cb+i),\qquad W_c=2^{-c}f(c(b+1)).
$$
The [sparse refinement](power-adjustment.md) improves the
rate below to $O(\ln\ln R/(R\ln R))$ for $R\asymp\ln P$.

In [the interval theorem](power-limits.md) each fixed
neighborhood of each value in $[U_c-W_c,U_c]$ is visited by
$V_{cb^j}$ on a set of positive lower density.

**Quantitative theorem.** Fix $0<\alpha<1/4$, $0<\eta<1$,
$\gamma>0$, a compact set $\mathcal K\subset(U_c-W_c,U_c)$
and a positive integer $H$. For every sufficiently large $N$,
in **every** interval of $P$ consecutive integers in $[N,2N]$
with $P\ge(\ln\ln N)^{1+\gamma}$, there are at least
$P^{1-\eta}$ exponents $j$ satisfying
$$
        j\equiv1\pmod H,\qquad
                0<\pm(V_{cb^j}-\rho)<(\ln P)^{-\alpha} .        \tag{1}
$$
This holds uniformly for $\rho\in\mathcal K$ and either sign.
There is also a limiting distribution for uniform exponents
on these intervals, with an error $O(\ln\ln P/\ln P)$ on
Lipschitz test functions as specified in §5. Section 6 proves
anti-concentration for a projection of two adjacent tails.

For example take $b=31$, $H=120$ and $n=31^j$. By
[the explicit base check](prime-power-units.md#4-explicit-bases-for-the-separate-windows),
$T_b=(1-1/b)/2$ is strictly interior for both $c=1$ and $c=2$.
On the indicated progression $a_n=a_{2n}$ is odd and
$a_{n-1},a_{2n-1}$ are even, where $a_i=\varphi(i)/2$.
The two differences
$$
         3s_n-2s_{n-1}=n(V_n-T_b),\qquad
         s_{2n}-s_{2n-1}=n(V_{2n}-T_b)/2
$$
therefore give exact one-bit midpoints. Each difference
**separately** enters either strict signed window of width
$n/(\ln P)^\alpha$ at the stated number of exponents. The second
uses unit coefficients. All the fixed bases and prescribed
midpoints in that table work the same way. For $P\asymp N$ the
relative error is $O((\ln\ln n)^{-\alpha})$. Absolute error
still grows in this bound.

## 1. Retaining the primes with fully prescribed order

Choose a sufficiently small constant $\theta>0$ and put
$$
             R=\lfloor\theta\ln P\rfloor,\qquad
             D=\operatorname{lcm}(1,\ldots,R)^6 .
$$
By Chebyshev's bound $\ln D=O(R)$. We choose $\theta$ so that
$D\le P^\delta$ for fixed
$0<\delta<\min(\eta,\gamma/(1+\gamma))$.
For $r\nmid b$ prime let $d_r=\operatorname{ord}_r b$.
Retain all primes dividing $b$ and **all** primes with
$d_r\mid D$. This is a finite set since the latter divide
$b^D-1$. It includes every prime through $R$.
For a residue $u\bmod D$ write
$$
 V_{c,D}(u)=\sum_{i\ge1}2^{-i}
     \prod_{\substack{r\text{ retained}\\r\mid cb^u+i}}(1-1/r),
$$
using a positive representative of $u$.

Uniformly over all classes $u\bmod D$, the mean over exponents
$j$ in the given interval and class satisfies
$$
             \mathbb E|V_{cb^j}-V_{c,D}(u)|\ll_{b,c}
                         \frac{\ln R}{R}.                       \tag{2}
$$
Indeed it suffices to consider $i\le R$ by geometric decay and
$V_n=\sum_i 2^{-i} f(n+i)+O(1/n)$. For each $i$ we bound
the loss by the reciprocal sum of omitted primes dividing
$cb^j+i$. Above $N^2$ it is $O_{b,c}(1/N)$ by counting prime
factors. For any other omitted prime put
$g=d_r/\gcd(d_r,D)>1$. The hit occupies at most one class of
the progression parameter modulo $g$, so the frequency is at
most $1/g+O(D/P)$. The rounding cost summed with weight $1/r$
is $O(D\ln\ln N/P)=o(1/R)$.

To bound the sum with $1/g$, first work above $\exp(C R)$
for a sufficiently large fixed $C$. For $d_r>r^{1/3}$ we have
$1/g\le D/r^{1/3}\le r^{-1/6}$. The primes with
$d_r\le r^{1/3}$ have exponentially small reciprocal tail:
on $x<r\le2x$ they divide the product of $b^t-1$ for
$t\le(2x)^{1/3}$, of logarithm $O_b(x^{2/3})$.
Through $\exp(CR)$ the primes with $g>R$ cost $O(\ln R/R)$
by Mertens' theorem. If $1<g\le R$, some prime $\ell\le R$
divides $g$, hence
$$
           r\equiv1\pmod{\ell^{6\lfloor\log_\ell R\rfloor+1}} .
$$
This modulus exceeds $R^{7/2}$ since $(6k+1)/(k+1)\ge7/2$
for $k=\lfloor\log_\ell R\rfloor\ge1$. Summing reciprocals
even over all integers greater than one in each such progression
through $\exp(CR)$ costs $O(R^{-5/2})$ per $\ell$.
There are at most $R$ choices of $\ell$. This proves (2).

## 2. A uniform bound for changing a single prime coordinate

Let $Z$ be a subset of the odd primes through $R$.
Use the residue $u=e_Z(D)$ which is zero at the prime powers
of $D$ supported on $Z$, one at all other prime powers.
Write $V(Z)=V_{c,D}(u)$. For the empty set,
$V(\varnothing)=U_c+O_{b,c}(2^{-R/2})$, since for
$i\le R/2$ all prime divisors of $cb+i$ are retained.

We first bound the loss at large primes when $Z$ is supported
through $M\ge8$. For $Y$ sufficiently large and $i\le Y/2$
we may ignore $r\mid bci$ when considering $r>Y$.
For $i=cb$, no such prime is hit since
$b^{u-1}$ has odd order modulo each retained $r$.
For $i\ne cb$ the rational $a=-i/(cb)$ is different from
$\pm1$. At a hit $r$, the order of $a=b^{u-1}\bmod r$ is
supported on $Z$. The sum of $1/r$ at these hits for $r>Y$ is
$$
 \ll_{b,c}
       (1+\ln(2i))Y^{-1/3}
        +(\ln M)^{C_0}\exp\left(-\frac{\ln Y}{6\ln M}\right)  \tag{3}
$$
for an absolute $C_0$. For orders through $r^{1/3}$
use the integer product argument of §1 with the numerator and
denominator of $a$, gaining the factor $O_{b,c}(1+\ln(2i))$.
For an order $d>r^{1/3}$ write $r=kd+1$ with $k\le d^2$.
Thus it remains to bound the sum of $(1+2\ln d)/d$ over
$M$-smooth $d>Y^{1/3}$. With $\sigma=1/\ln M$ use
$(1+2\ln d)d^{-\sigma/2}\ll1/\sigma$,
$d^{-\sigma/2}\le Y^{-\sigma/6}$, and
$$
          \sum_{d\ M\text{-smooth}}d^{-1+\sigma}
            =\prod_{p\le M}(1-p^{-1+\sigma})^{-1}
            \ll(\ln M)^{O(1)}
$$
by Mertens and $p^\sigma\le\mathrm e$. This proves (3)
for $M\ge8$, the only case we will use. It also gives (3) for
the weighted total loss over shifts, since the sum of
$2^{-i}(1+\ln(2i))$ converges and the shifts above $Y/2$ cost
$O(2^{-Y/2})$.

Suppose we add a prime $\ell\ge11$ larger than every member
of $Z$. Then
$$
             |V(Z\cup\{\ell\})-V(Z)|
                              \ll_{b,c} (\ln\ell)^2/\ell .     \tag{4}
$$
Only $r\equiv1\bmod\ell$ can change. Through
$Y=\exp(60(\ln\ell)^2)$ these primes have reciprocal sum
$O((\ln\ell)^2/\ell)$ by summing over the progression.
Beyond $Y$ use (3) twice with $M=\ell$. This proves (4).

## 3. The motion within a block

We prove (1) for the range of exponents stated above.
Fix any $B>4$ with $\alpha B<1$. Suppose a stage starts with
$Z$ supported through $M$ and
$$
          \ln M\le B(\ln Y)^{1/3},\qquad
          Y^B\le R .
$$
Append all primes in $(Y,Y^B]$, one by one in increasing order.
As long as the starting value exceeds a target lying in a fixed
compact subinterval of $(U_c-W_c,U_c)$, the **net decrease**
over the complete stage is at least
$$
                             c_0/\ln Y                         \tag{5}
$$
for a fixed $c_0>0$ and all large $Y$. Here and below no prime
through a sufficiently large fixed $Y_0$ is ever appended.

To prove this, the first point is that the exceptional shift
$i=c$ still has weight bounded below at the start. Indeed all
terms other than this one have sum at most
$U_c-W_c+O_{b,c}(2^{-Y_0/2})$, as the divisors of $cb+i$
for $i\le Y_0/2$ still occur. Next at this shift no original
hit can be lost: the residue $b^{e_Z(D)}$ is $-1$ at an odd
retained prime $r\nmid bc$ exactly when $d_r$ is twice an
odd number supported on $Z$. The order of this residue is
the factor of $d_r$ left after deleting all its prime factors
in $Z$, with multiplicity. This proves the assertion, including
monotonicity at this particular shift.

There are primes $Y<r\le Y^B$ of reciprocal sum $\gg1/\ln Y$
with $d_r=2u$, $u>1$ supported on primes in $(Y,Y^B]$.
For the fixed progression take $r=3\bmod8$ for $b=2$,
$r=7\bmod36$ for $b=27$, or for prime $b\ge5$ take
$r=3\bmod4$ and a unit modulo $b$ other than one, a nonresidue
if $b=1\bmod4$ and a residue if $b=3\bmod4$.
In all cases $b$ is a nonresidue modulo $r$ and $r-1$ has only
one factor of two. Require $r-1$ to have no odd prime divisor
through $Y$, excluding three in the case $b=27$. In that case
$v_3(r-1)=1$ and $d_r\mid(r-1)/3$. This gives the desired
order once $r>b+1$.

For the count, take $4<B'<B$ and dyadic intervals
$[x,2x]\subset[Y^{B'},Y^B]$. Use the
[lower linear sieve on a shifted prime](one-bit-unit.md#1-a-short-interval-of-rough-shifted-primes)
in the indicated fixed progression. The forbidden density at each
odd prime $p\le Y$ outside its modulus is $1/(p-1)$.
At level $(Y+1)^s$ with $2<s<\min(3,B'/2)$ the total absolute
remainder is $O_A(x/(\ln x)^A)$ by Bombieri–Vinogradov in
these intervals, since the progression modulus is fixed.
The positive lower sieve factor gives $\gg x/(\ln x\ln Y)$
primes per interval. Taking $\gg\ln Y$ disjoint such intervals
proves the reciprocal sum estimate. Each of these primes is
retained since $r\le R$, and each becomes a new hit at $i=c$.
Thus the loss from this shift alone is $\gg1/\ln Y$. The gain
from other shifts cannot exceed the weighted sum of reciprocals
of old hits at $r>Y$, which is $o(1/\ln Y)$ by (3). This
proves (5).

## 4. Reaching the target

Fix the target temporarily in a slightly enlarged compact interval
inside $(U_c-W_c,U_c)$. Start by appending all primes above
a sufficiently large fixed $Y_0>H$ in increasing order until
the value is at or below the target. This takes at most a fixed
finite range independent of $R$ for large $R$. Indeed use just
primes $r$ in the fixed progression of §3, requiring also
$r=2\bmod p$ for the odd primes $p\le Y_0$ outside its modulus.
By the prime number theorem for fixed progressions their reciprocal
sum diverges. Each $r>b+1$ in this class becomes an exceptional
hit as soon as every prime in $(Y_0,r]$ has been appended, and
a fixed finite initial part suffices to make the exceptional term
smaller than the lower target margin. The other terms are bounded
as in §3. The starting value exceeds the upper target by §2.

Keep the state immediately **before** the crossing, and denote
the crossing prime by $\ell_0$. The remaining positive distance
to target is $O((\ln\ell_0)^2/\ell_0)$ by (4). In particular
$\ell_0>Y_0$, and $\ell_0$ is bounded independently of $R$.
For later stages choose successively larger $Y$ ending at
$Y=R^{1/B}$. More precisely start with $a_*=(\ln R)/B$ and
take successive cube roots until the resulting number lies in
$[(\ln\ell_0)^3,(\ln\ell_0)^9]$. Reverse this list and use
$Y=\exp(a)$ for its entries. Such a list exists for all large
$R$ uniformly in the target.

The first stage can cross by (5), because
$(\ln\ell_0)^2/\ell_0=o((\ln\ell_0)^{-9})$ as $Y_0$ grows.
Stop again just before crossing, with error
$O((\ln Y)^2/Y)$ by (4). At each subsequent stage the next
logarithm is $(\ln Y)^3$, so the support condition in §3
holds and the error is smaller than the next guaranteed motion
(5). Thus at the end some class $u=e_Z(D)$ has
$$
                     |V_{c,D}(u)-\rho|\ll (\ln R)^2 R^{-1/B}.
$$
It satisfies $u=1\bmod H$ because $H\mid D$ and all appended
primes exceed $H$.

Apply the construction at $\rho\pm\tfrac12(\ln P)^{-\alpha}$
instead. The deterministic error is $o((\ln P)^{-\alpha})$
since $\alpha<1/B$. By (2) and Markov's inequality a proportion
$1-o(1)$ of the exponents in the class in the prescribed interval
satisfy (1). There are $(1+o(1))P/D\ge(1+o(1))P^{1-\delta}$
such exponents before this final deletion, proving the claim.

## 5. A law for uniform exponents

Let $U$ be a random compatible collection of residues modulo
all positive integers, each uniform at its modulus. Define
$$
         Z_c=\sum_{i\ge1}2^{-i}
             \prod_{r:\ cb^U+i=0\bmod r}(1-1/r)
$$
where $b^U$ modulo $r\nmid b$ uses the residue modulo $d_r$
and is zero when $r\mid b$. The Euler products are decreasing
limits. Each is almost surely positive since
$\sum_{r\nmid b}1/(rd_r)<\infty$ by the order argument in §1.
Primes dividing $c$ need only be treated separately as a finite set.

For any fixed list of $c$ and any one-Lipschitz function $G$
on the resulting real coordinate space in the sum norm,
$$
 \left|\frac1P\sum_{j\text{ in the interval}}
                   G((V_{cb^j})_c)-\mathbb E G((Z_c)_c)\right|
                         \ll\frac{\ln\ln P}{\ln P}.
$$
Indeed (2) holds also for the random law conditioned on $U\bmod D$,
without a rounding term or large-prime cutoff. Apply this and
(2) in each coordinate, then compare the frequencies of the
classes modulo $D$, whose total variation error is $O(D/P)$.
One can subtract $G(0)$ to make the functions uniformly bounded
on the relevant compact box. The same proof works conditional
on $j=1\bmod H$ and $U=1\bmod H$ with the average normalized
by the number of eligible exponents.

## 6. Anti-concentration of the first forward Euler factor

One particular projection of the adjacent normalized tails has
an atomless law. Put
$$
      L(U)=\prod_{r:\ b^U+1=0\bmod r}(1-1/r).
$$
Uniformly in real intervals $I$ of length $\epsilon$ as
$\epsilon\to0$,
$$
        \Pr(L(U)\in I)\ll_b
                 (\ln\ln\ln(1/\epsilon))^{-1/2}.              \tag{6}
$$
The same estimate holds conditionally on $U=1\bmod H$ with an
additional factor $H$. In particular, on the exponent intervals
of the theorem and $n=b^j$, the proportion satisfying
$$
           2V_n-V_{n+1}\in I,\qquad |I|=(\ln P)^{-1/2}
$$
is $O_b((\ln\ln\ln\ln P)^{-1/2})$ uniformly in $I$, also
conditionally on $j=1\bmod H$ with a constant depending on $H$.
This controls a projection of two adjacent tails, leaving
atomlessness of the individual tail law open here.

To prove (6), fix $e=v_2(U)$, which is finite almost surely.
At odd $r\nmid b$ the hit $b^U=-1\bmod r$ is exactly the event
$$
                d_r=2^{e+1}m,\qquad m\text{ odd},\qquad m\mid U .
$$
Thus $L(U)$ can only decrease when one raises any odd-prime
valuation of $U$. For each prime $\ell\ge5$ there exists an
odd prime $r$ of order $2^{e+1}\ell$ for $b$. Indeed put
$B=b^{2^e}$. The odd quotient $(B^\ell+1)/(B+1)$ exceeds
$\ell$ since $B\ge2$ and $\ell\ge5$. A prime dividing both
this quotient and $B+1$ can only be $\ell$, by substitution
of $B=-1$. When $\ell\mid B+1$ the binomial theorem gives
quotient $\ell\bmod\ell^2$. Thus some odd prime factor $r$
of the quotient does not divide $B+1$, forcing
$\operatorname{ord}_r B=2\ell$ and the asserted order of $b$.

Write $T=\ln(1/\epsilon)$. Exclude $2^e>T^{1/4}$ at cost
$O(T^{-1/4})$. For every prime $5\le\ell\le T^{1/2}$, the
prime $r$ just provided has $r\le b^{T^{3/4}}+1<\epsilon^{-1/2}$
for large $T$. Also exclude $L(U)<\epsilon^{1/4}$ at cost
$O_b(1/T)$ by Markov's inequality and
$\mathbb E[-\ln L(U)]<\infty$ from §5. On the other outcomes,
turning on divisibility by any one of these $\ell$ while only
increasing the other odd-prime valuations causes a decrease of
at least $\epsilon^{3/4}$, since the corresponding factor
$1-1/r$ becomes newly present.

By CRT the odd-prime valuations are independent. For each
selected $\ell$ sample the indicator of positive valuation as
the product of two independent Bernoulli variables with
parameters $2/\ell$ and $1/2$. Sample the size when positive
independently with the requisite conditional law. Freeze all
random choices except the fair coins with first indicator one.
Their number $k$ has mean $2\ln\ln T+O(1)$ by Mertens' theorem
and variance at most the mean, so $k\ge\ln\ln T$ outside a set
of probability $O(1/\ln\ln T)$. Among the fair coin outcomes
the event $L(U)\in I$, restricted to the nonexcluded outcomes,
is an antichain by the strict decrease above. A uniform random
maximal chain through the $k$-cube meets the antichain at most
once, and visits each given vertex of weight $a$ with probability
$1/\binom{k}a$. Thus the antichain has size at most
$\binom{k}{\lfloor k/2\rfloor}=O(2^k/\sqrt{k})$, proving (6).

Finally $2V_n=(1+1/n)(f(n+1)+V_{n+1})$ exactly, and the
Lipschitz comparison of §5 applies to $f(b^j+1)$ and $L(U)$
alone by the same argument with just $i=1$. Use a Lipschitz
majorant equal to one on the interval enlarged by $\epsilon$
on either side, falling linearly to zero over another
$\epsilon$ on each side. The transfer costs
$O_b((\ln\ln P)/(\epsilon\ln P))$ for $\epsilon=(\ln P)^{-1/2}$,
and (6) on the enlarged interval proves the empirical estimate.
