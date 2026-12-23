# Fixed adjacent coefficients and a large prime factor at the same endpoint

The [two-sided scan](experiments/adjacent/factor/README.md)
minimizes the height of $+A,-B$ on $p,p+\sigma$ with $p$ prime,
$\sigma=\pm1$, a prescribed bit and a large prime factor of $p-1$.
We recover all 18 reported minima with the same side, weights and
bit, and a weaker bound on the real error. We retain the factor
that permits the [absolute error bound with variable weights](adjacent-shifted.md).

Write $a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$.
Fix coprime positive integers $A,B$ with $A$ odd. Use either row.

| Side $\sigma$ | Sufficient condition |
|:---|:---|
| $-1$ | $B<2A$ and $B/(2A-B)<664591/1182720$ |
| $+1$ | $A<2B$ |

**Theorem.** Fix $1/2<\alpha<1-\tfrac12 e^{-1/4}$ and $\eta>0$.
For a sufficiently small constant $c>0$, at every sufficiently
large $X$, put $d=\lfloor c\sqrt{\ln X}\rfloor$. For **each**
$1\le m\le d$ and either chosen sign there are at least
$X^{1-\eta}$ primes $p\in[2.46X,2.51X]$ such that
$$
 \begin{gathered}
 q\mid p-1,\quad q>p^\alpha\quad(q\text{ prime}),\qquad
                        2^m\Vert p-1,\\
       2^d\mid a_{p+j}\quad (j=1,-1,-2,\ldots,-d),\\
 A A_m(p)-B A_m(p+\sigma)\equiv 2^{m-1}\pmod{2^m},
 \qquad 0<\pm(A s_p-B s_{p+\sigma})\le X2^{-d}.                 \tag{1}
 \end{gathered}
$$
Since the labels at $p-1,p,p+1$ are $0,2^{m-1},0$ modulo
$2^m$, the midpoint holds automatically. The
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ legal depths with odd current pairing,
using a prime $3\bmod4$ at $p-K$.

At each of these same $p$ one also has a pair with error below
$\tfrac12p^{1-\alpha}$ and height below $p^\alpha$ by the
[large-factor transfer](adjacent-shifted.md#1-passing-from-a-large-factor-to-an-adjacent-pair).
The latter can change the coefficients, the side and the bit.
In particular this does not give a vanishing error divided by
$2^m$ with the observed coefficients. The
[integer check](experiments/adjacent/factor/scan.py) verifies
the sufficient conditions at the reported minima.

The orientation on the right is not forced by multiplicativity.
For instance $(A,B)=(1,2)$ also works. Conversely if $A\ge2B$
on the right then $(A-2B)s_p+B a_{p+1}\gg p/\ln\ln p$
by the prime-power formula and Mertens, precluding this window.

## 1. Two real targets

Write $F_j(p)=\varphi(p+j)/(p+j)$ for $j\ge1$.
Put $V=2s_p/p$ and $Z=V-F_1(p)(1+1/p)/2$.
The recurrences give
$$
 \begin{aligned}
 \frac{4(A s_p-B s_{p-1})}{p}
        &=(2A-B)V-B(1-1/p),\\
 \frac{2(A s_p-B s_{p+1})}{p}
        &=(A-2B) Z+\tfrac{A}{2}F_1(p)(1+1/p).
 \end{aligned}                                                  \tag{2}
$$
For the limiting model take $u_r$ independently uniform on
nonzero residues at the primes $r$. Put
$$
        F_j=\prod_{r:\ u_r=-j\bmod r}(1-1/r),\qquad
        V_*=\sum_{j\ge1}2^{-j}F_j,\qquad Z_*=V_*-F_1/2 .
$$
The products are positive almost surely since the expected
reciprocal sum at a fixed shift is finite.
Let $D_*$ denote the model expression on the chosen line of
(2), with $V,Z,F_1(p)$ replaced by $V_*,Z_*,F_1$ and $1/p$
removed.

We will use that $D_*$ has a continuous density $g$ with
$g(0)>0$. Here are details including the changes from
[the rough prime law](rough-transfer.md#2-a-uniform-twist-bound).
Use $L=\ln X$, $T=2^{2d}$, $Y=T^{12}$, $J=24d$.
Write $D_0$ for the model expression cut at $J$ shifts and
primes through $Y$. Regard it also as a function of any
unit residue modulo the product of the odd primes through
$Y$, setting $u_2=1$. For actual primes in our range
the error between $D_0(p)$ and the relevant line in (2)
is $O_{A,B}(1/X+2^{-J}+L/Y)=o(2^{-d})$ by counting
the prime factors of each argument.

For the uniform unit law, and any multiplicative character
$\chi$ on the odd prime residues through $Y$,
$$
       |\mathbb E D_\xi\overline\chi|
               \ll (1+|\xi|)^{-4},\qquad
       D_\xi=e^{2\pi i\xi D_0},\quad |\xi|\le T .              \tag{3}
$$
Apply the [marked prime calculation](rough-transfer.md#2-a-uniform-twist-bound)
with the following changes. At a large frequency $t=|\xi|$
the secondary truncation uses $\lceil12\log_2 t\rceil$ shifts
and primes through $t^{12}$. Each specified hit now has
probability $1/(r-1)$ at a large band prime, the blank
weight denominator is $r-1-\lceil12\log_2 t\rceil$ and
the bound at a twisted band prime is at most
$2\lceil12\log_2 t\rceil/(r-1)$. All follow by restoring the
previously excluded residue one. Never mark shift one. At
each other shift the coefficient multiplying $2^{-j}F_j$
is the fixed nonzero number $2A-B$ or $A-2B$. This only
changes constants in the bounds for the reciprocal prime sum.
Omitting any further fixed number of early shifts works too.
Thus (3) holds, and the same proof without the outer truncation
gives the claimed continuity. As in the
[positivity argument](rough-transfer.md#3-positivity-on-the-full-open-interval)
the density bound is uniform when we multiply finitely many
early terms by constants in $[0,1]$ or condition on finitely
many intervals of large primes of bounded total reciprocal sum.

On the left take $u_3=u_5=1$, $u_7=u_{11}=u_{13}=2$.
Summing the first ten terms with primes through 13 gives
exactly $664591/1182720$. At larger primes we may avoid
the first ten shifts through an arbitrarily large fixed cutoff.
The expected loss from remaining primes tends to zero.
Hence $V_*>B/(2A-B)$ with positive probability.
Multiplying sufficiently many initial terms by a common number
decreasing from one to zero crosses the desired value on that event.

On the right put $\rho=A/(2(2B-A))>0$. With positive probability
$0<Z_*<\rho F_1$. To see this, choose $N$ with
$2^{-N}<\rho/16$. Prescribe $u_r=1$ at odd primes through
a sufficiently large fixed cutoff exceeding $N$. At distinct
consecutive intervals of still larger primes prescribe
$u_r=-j$ for each $2\le j\le N$ to make the sum from those
shifts below $\rho/16$ by divergence of the prime reciprocal
sum. None of these prescriptions hits the first shift.
The expected loss at that shift from unassigned primes is
arbitrarily small, so $F_1>1/4$ with positive probability.
Multiplying just $F_1$ by a number decreasing from one to zero
now crosses the target $Z_*=\rho F_1$.

In either case average the density at zero over the multiplier.
On the indicated event the affine function of the multiplier
has an interior zero with nonzero slope. Fatou's lemma on
the normalized interval probabilities gives a strictly positive
average, using the uniform density bound. Realize a fixed
interior multiplier giving positive density by prescribing a
separate interval of large primes for each modified shift.
Take the product of $1-1/r$ there just below that multiplier.
As the intervals go to infinity the conditional laws converge
to the modified law, since they eventually miss every other
fixed shift and the old factors removed have expected loss
tending to zero. The uniform Fourier bound gives convergence
of the densities by inversion. One such finite prescription
has positive density at zero, so the original density there
is positive by continuity and positive probability of the
prescription. This proves the claim.

## 2. The window as a weight on primes

Choose $\epsilon<\min(1/1000,\eta/2)$ small, put
$\beta=1/2-8\epsilon$, $\ell=0.05$, and take smooth
$0\le w\le1$ supported in $(2.46,2.51)$ with $W=\int w$
close enough to $\ell$ that
$$
     \epsilon+\beta+
         \frac{2\ell}{W}\ln\frac{1-8\epsilon-\beta}{1-8\epsilon-\alpha}
                                      <1 .                     \tag{4}
$$
This is possible by the upper limit on $\alpha$.
Use the [progression construction](adjacent-shifted.md#2-a-progression-for-the-low-bits)
for all $d$ negative shifts and the positive shift one, using
$2^{m+1}$ as the two-part, $p\equiv1+2^m\bmod 2^{m+1}$.
The auxiliary primes are all $1\bmod2^{d+1}$ and larger than
$Y$, and the condition $p\equiv1+r_1\bmod r_1^2$ is retained.
This specifies a unit class $b\bmod R$ with $R\le X^\epsilon$
on decreasing $c$. It gives all divisibilities in (1) except
for the large factor. Define
$$
      I=\varphi(R)\mathbf1_{p\equiv b\bmod R},\qquad
      \mathcal P(H)=X^{-1}\sum_{p\ {\rm prime}}(\ln p)w(p/X)H(p).
$$

Put $\Delta=2^{-d}$ and let $0\le f\le1$ be smooth, nonzero
and supported inside $(1/8,1/4)$ or $(-1/4,-1/8)$ according
to the sign. Use $G=f(D_0/\Delta)$. Its support on primes in
the interval ensures the strict sign and error in (1) by (2)
and the uniform truncation error. Write $\mu=\mathbb E G$
under the uniform small-prime unit law. We need
$$
          \mu\sim \Delta g(0)\int f,\qquad
          \mathcal P(IG)=(W+o(1))\mu .                         \tag{5}
$$

For clarity, [the record polynomial construction](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
supplies, for each function $|H|\le1$ of these records,
polynomials $P_H,B_H$ satisfying
$$
       |H-P_H|\le B_H,\quad \mathbb E B_H\ll e^{-2J},\qquad
            \text{conductors}\le\exp(O(J\ln Y))\le X^\epsilon . \tag{6}
$$
Take $c$ sufficiently small. The records retain all small
residues and hits of the shifts $1,\ldots,J$ at larger primes.
Multiplication by $I$ preserves the maximum Fourier coefficient
since the odd recording modulus is coprime to $R$. The resulting
conductors are at most $X^{2\epsilon}$, so primitive summability
gives
$$
     |\mathcal P(IH)|\ll e^{-2J}+\max_\chi|\mathbb E H\overline\chi|.
$$
For $H=D_\xi$ use (3), noting $e^{-2J}\ll T^{-4}$.
For fixed $\xi$, we have
$\mathcal P(I D_\xi)\to W\mathbb E e^{2\pi i\xi D_*}$.
Indeed the limit for any fixed list of odd residues is the
[conditional progression argument](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit)
with just $2^{m+1}$ and the fixed list after the auxiliary
primes have been removed by their charge bounds. The square
in $R$ does not change that argument. Truncation to any fixed
$k$ shifts and fixed primes through $Z$ has mean absolute
error $O_{A,B}(2^{-k}+1/Z)$ in the unit law and the same bound
plus $O_{A,B}(e^{-2J})$ in the prime average, by applying the
last display to the nonnegative truncation error after scaling.

Now apply Fourier inversion to $f$ in both averages, exactly
as in [the shrinking-window calculation](rough-transfer.md#4-the-prime-average-in-the-shrinking-window).
The bound through $T$ is integrable, and after dividing by
$\Delta$ the part above $T=\Delta^{-2}$ costs
$O(\Delta^{-1}(\Delta T)^{-3})=o(1)$. This proves (5).

## 3. The contribution of small factors of $p-1$

The total weight to be accounted for is
$$
              \mathcal P(IG\ln(p-1))=(W+o(1))\mu L.             \tag{7}
$$
The primes of $R$ contribute $o(\mu L)$ by the exact
exponents $m,1$ at two and $r_1$. For the remaining primes
through $Y$ let $a$ be the part of $p-1$ supported on them.
The contribution from $a\le X^\epsilon$ is at most
$\epsilon L\mathcal P(IG)$.

If $a>X^\epsilon$, it has a divisor $h$ supported on odd
primes through $Y$ with $X^\epsilon<h\le X^\epsilon Y$,
by multiplying its factors successively. Since $(R,h)=1$
and $Rh=o(X)$, counting integers in the two progressions
bounds the normalized prime weight $\mathcal P(IG)$ of
these exceptions by
$$
 \ll L\sum_h\frac1h\ll L\exp(-\epsilon L/\ln Y)
                 \prod_{r\le Y}(1-r^{-1+1/\ln Y})^{-1}
       \ll L(\ln Y)\exp(-\epsilon L/\ln Y)=o(\mu).
$$
The product runs over primes. Dividing by the ordinary
Mertens product costs $O(1)$ since
$\sum_{r\le Y}(\ln r)/r\ll\ln Y$. The last estimate holds
after decreasing $c$, since $\ln Y=24d\ln2$.

Higher powers $r^k\mid p-1$ with $r>Y$, $r\nmid R$, $k\ge2$
cost $o(\mu L)$ as well. For $r^k\le X^{1/5}$ use the
[progression bound of Section 3](adjacent-shifted.md#3-counting-prime-factors-through-the-distribution-level)
without $G$ and sum $(\ln r)/\varphi(r^k)$ to get
$O((\ln Y)/Y)$. Above this cutoff the power saving there
is sufficient.

For $Y<r\le X^\beta$ prime, $r\nmid R$, we have
$$
 \sum_r\left|\mathcal P(IG\mathbf1_{r\mid p-1})
             -\frac{\mathcal P(IG)}{r-1}\right|=o(\mu).         \tag{8}
$$
Here is the check with both the real window and the progression.
For $H=P_G,B_G$ in (6) expand the extra congruence in
characters. The principal term gives $\mathcal P(IH)/(r-1)$.
Every other term has primitive conductor $ur$, where $u$
divides the product of $R$ and the small recording modulus,
and $u\le X^{2\epsilon}$. The prime $r$ is uniquely determined
as the prime outside that product. Each primitive twist
therefore has total coefficient in absolute value at most
$2/(r-1)$, by (6) and the unit coefficients of $I$. Through
conductor $X^{1/100}$ this costs $O(1/Y)$ by primitive
summability. In dyadic ranges $U<ur\le2U$ above that bound,
apply [the Vaughan estimate](scaled-anchors.md#12-sieve-errors-in-the-progression)
with weight $O(X^{2\epsilon}/U)$. Since
$U\le X^{\beta+2\epsilon}=X^{1/2-6\epsilon}$ the result is
$O(X^{-\tau})$ in total for a fixed $\tau>0$.
Finally $\mathcal P(I B_G)\ll e^{-2J}$ by (6).
Positivity bounds the cost of replacing $P_G$ by $G$ in
the sum by $O(L e^{-2J}+1/Y+X^{-\tau})$, proving (8).
Hence these first powers contribute at most
$(\beta W+o(1))\mu L$ to (7).

## 4. A Brun–Titchmarsh bound relative to the real window

For each prime $X^\beta<r\le(3X)^\alpha$, we claim
$$
 \sum_{\substack{2.46X\le p\le2.51X,\ p\ {\rm prime}\\
                  p\equiv b\bmod R,\ p\equiv1\bmod r}}G(p)
 \ \le\ (2+o(1))\frac{\ell X\mu}
                 {\varphi(R)r\ln(X^{1-8\epsilon}/r)}.          \tag{9}
$$
The factor $\mu$ is essential. The ordinary inequality just
counting primes in the progression would lose it.

Use the uniform law on **all** residues at odd primes through
$Y$, and let $\widetilde G$ equal $G$ on units and zero on
nonunits. Its mean is
$\nu\mu$ with $\nu=\prod_{2<l\le Y}(1-1/l)$ over primes.
Include the zero residue as an extra hit in the records.
The polynomial construction of (6) applies with the same bounds
to this law. Indeed the local hit probabilities at large primes
are now at most $(J+1)/l$, still independent and below $1/2$.
It gives a nonnegative majorant $U=P_{\widetilde G}+B_{\widetilde G}$
(taking real parts) of mean
$$
                     \overline U=\nu\mu+O(e^{-2J})\sim\nu\mu .
$$
In the **additive** expansion, $U$ uses only frequencies of
reduced denominator at most $X^\epsilon$. This follows directly
from the construction since every term involves a product of
prime moduli at most $\exp(O(J\ln Y))$. Each coefficient is
bounded by $\overline U$ by positivity.

Put $D=X^{1-8\epsilon}/r$, $z=D^{1/2}$. On the integers $n$
in the interval in (9) satisfying both progressions, use the
nonnegative weight $U(n)$. Sieve out divisibility of $n$ by
primes $Y<l<z$ not dividing $Rr$. For squarefree $h\le D$
supported on those primes the weighted sum with $h\mid n$ is
$$
           \frac{\ell X}{Rrh}\overline U
                    +O(\overline U X^{3\epsilon}).
$$
In fact the step $Rrh$ is coprime to every frequency denominator.
Each nonconstant frequency of denominator $b'$ therefore
costs at most $b'$ by summing complete periods and a remainder.
There are at most $b'$ frequencies of that denominator, giving
the stated bound by summation. The constant term costs only
$O(\overline U)$ in rounding. The total remainder over $h$
is $O(\overline U D X^{3\epsilon})$, negligible compared with
$X\mu/(Rr L)$.

Use Friedlander and Iwaniec, *Opera de Cribro*, Theorem 11.12,
in the [upper linear sieve formulation of Tao, Theorem 2](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
at $s=2$, with local densities $1/l$ on the sieving primes
and zero elsewhere. The dimension-one product upper bound
holds by Mertens. Its leading factor is $F(2)=e^\gamma$.
The survival product multiplied by $\nu$ is
$(2+o(1))e^{-\gamma}/\ln z$, since the prime two has been
omitted and the primes of $Rr$ above $Y$ cost $1+o(1)$.
As $\varphi(R)/R=(1+o(1))/2$ and $\ln z=(\ln D)/2$, this
gives (9). Every prime counted on the left survives and has
$\widetilde G(p)=G(p)$.

## 5. Finishing the count

Multiply (9) by $\varphi(R)(L+O(1))(\ln r)/X$ and sum.
Partial summation of $\sum_{r\le y}(\ln r)/r=\ln y+O(1)$
over primes shows that these first powers contribute at most
$$
        \left(2\ell\ln\frac{1-8\epsilon-\beta}{1-8\epsilon-\alpha}
                        +o(1)\right)\mu L
$$
to (7). Together with Section 3, inequality (4) leaves
$\gg\mu L$ for primes $q>(3X)^\alpha$. Each $p$ contributes
at most $O(R L^2/X)$, giving $\gg \mu X/(R L)$ primes as
required. This is at least $X^{1-\eta}$ eventually by the
choice of $\epsilon$ and $\mu\asymp2^{-d}$.
