# A logarithmic window along powers of one fixed base

[Subtracting the weighted mean of omitted factors](power-trimming.md)
improves the relative error here to $(\ln P)^{-\alpha}$ for every
$0<\alpha<3/2$.

Use [the exponent interval setup](power-rate.md). In particular
$b=2,27$ or a fixed prime at least five, $c,H$ are fixed positive
integers and
$$
  V_n=\frac{2s_n}{n},\qquad f(n)=\frac{\varphi(n)}n,\qquad
  U_c=\sum_{i\ge1}2^{-i}f(cb+i),\qquad W_c=2^{-c}f(c(b+1)).
$$
Fix $\gamma,\eta>0$ and a compact subset of $(U_c-W_c,U_c)$.

**Theorem.** In every interval of $P\ge(\ln\ln N)^{1+\gamma}$
consecutive exponents in $[N,2N]$, $N$ sufficiently large,
at least $P^{1-\eta}$ integers $j$ satisfy
$$
 j\equiv1\bmod H,\qquad
   0<\pm(V_{cb^j}-\rho)
          \ll \frac{\ln\ln\ln P}{(\ln P)\ln\ln P} .             \tag{1}
$$
The target $\rho$ can be any point of the compact set and either
sign can be prescribed. The constants may depend on the fixed
data. In particular the bound is $o(1/\ln P)$.

Take $b=31$, $H=120$, $n=31^j$ and $\rho=15/31$.
The errors $3s_n-2s_{n-1}$ and $s_{2n}-s_{2n-1}$, each divided
by $n$, satisfy this rate **separately** by
[the fixed-base certificates](prime-power-units.md#4-explicit-bases-for-the-separate-windows).
The second test has unit weights. Both have the one-bit midpoint
and odd current pairing. All six tabulated bases have the analogous
conclusion at their own bit. The absolute error bound still grows.

The proof uses three further adjustments of the finite exponent
model. A few prime factors of the exponent modulus can exceed
$\ln P$ without making the modulus too large. To use them,
we select smaller factors with probabilities that depend on
their size. This separates the intended change at shift $c$
from the possible loss of earlier congruences at other shifts.

## 1. A supply of shifted primes

Use the fixed progression for $r$ in
[the ordinary adjustment](power-rate.md#3-the-motion-within-a-block).
Write $k$ for its modulus, $d_r=\operatorname{ord}_r b$ and
$m_r=(r-1)/u$ with $u=6$ for $b=27$, $u=2$ otherwise.
Thus $(k,m_r)=1$ and $d_r$ is twice a divisor of $m_r$.
For some fixed $\delta>0$, at every large $x$ there are
$\gg x/(\ln x)^2$ primes $x/2<r\le x$ in this progression with
$$
   m_r\ \text{squarefree, free of primes through }x^\delta,
    \qquad q\mid d_r,\qquad q>x^{3/5}\quad(q\text{ prime}).     \tag{2}
$$
Here is a proof keeping the roughness condition in the
[logarithmic large-factor argument](factor-ratios.md#4-a-bruntitchmarsh-bound-relative-to-the-real-window).

Write $y=x^\delta$, $L_x=\ln x$, $\beta=1/2-2\xi$.
Take $\tau,\xi>0$ so small that
$$
 (1+\tau)\left(\beta+2\ln\frac{1-3\xi-\beta}{1-3\xi-3/5}\right)
                <1-\tau .                                    \tag{3}
$$
This is possible since $1/2+2\ln(5/4)<1$. We take $\delta$
small compared with $\tau,\xi$.

For sifting at primes $p\le y$, $p\nmid k$, we use upper and
lower weights supported on squarefree $d\le x^\xi$. Under
independent local hits of probabilities $1/(p-1)$ or $2/p$
their means are within relative error $\tau$ of the survival
product. For completeness split the primes into blocks
$y^{2^{-j-1}}<p\le y^{2^{-j}}$, $j\ge0$. Each block has bounded
expected hits and survival bounded below by a positive constant,
by Mertens' theorem since two is omitted. Use the even Bonferroni
truncation at $2(J+j)$ for the upper weight $U_j$, and the next
odd truncation for $L_j$. The product of $U_j$ is a nonnegative
majorant. Subtracting
$\sum_j(U_j-L_j)\prod_{i\ne j} U_i$ gives a minorant by
telescoping. The expected differences per block are bounded by
$C^{2(J+j)+1}/(2(J+j)+1)!$, so large fixed $J$ suffices.
The support is bounded by $y^{O(J)}$ and the coefficients
by $O(1+\ln\ln x)$, which proves the weight claim.

Put
$$
 V=\prod_{p\le y,\ p\nmid k}(1-1/(p-1)),\qquad
 T=\frac{xV}{2\varphi(k)L_x}.
$$
For prime $r$ sift $r-1$ with these weights. By
[Bombieri–Vinogradov](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
the surviving count is at least $(1-\tau-o(1))T$.
Their combined $\ln m_r$ is at least $(1-\tau-o(1))TL_x$.
The first powers of primes $y<l\le x^\beta$ contribute at most
$((1+\tau)\beta+o(1))TL_x$. Indeed use the upper weights with
the added class $r=1\bmod l$, of local density $1/(l-1)$,
and sum with weight $\ln l$. Each modulus $kdl$ determines $l$
by its size relative to $y$ and the moduli are $\ll x^{1/2-\xi}$.
Higher powers contribute $o(TL_x)$ since the number of integers
in the interval with a repeated prime factor above $y$ in $r-1$
is $O(x/y+\sqrt x)$.

For $x^\beta<l\le x^{3/5}$ count integers in the fixed class
and $1\bmod l$. Impose the small-prime upper weight now on
the two forbidden residues $0,1$ at each $p\le y$ outside $k$.
Its uniform mean is at most
$$
                (1+\tau)V\prod_{p\le y,\ p\nmid k}(1-1/p).
$$
Sieve these weighted integers for primality at primes
$y<p<\sqrt D$ outside $kl$ with $D=x^{1-3\xi}/l$.
For each squarefree sieving divisor $h\le D$ the weighted count
is the uniform mean times $x/(2klh)$ with error
$O(x^{\xi+o(1)})$, by expanding the small-prime weight
and counting the $2^{\omega(d)}=x^{o(1)}$ residue classes
for each $d$ in its support.
The total error over $h$ is negligible compared with
$xV/(l L_x)$. The [upper linear sieve at parameter two](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
has factor $e^{\gamma_E}+o(1)$ with Euler's constant $\gamma_E$.
To apply the cited formulation with density $1/p$ at every prime,
give each integer independent artificial hits of probability $1/p$
at the omitted primes below $\sqrt D$. This can be done by splitting
its weight among all finite patterns according to their probabilities.
For a divisor $ah$ with $a$ supported on artificial primes the
remainder is divided by $a$, so summing over $a$ costs at most
a logarithm. Divide the sifted bound by the exact artificial
survival product, losing at most another logarithm in the error.
Multiplying out the Mertens products as in the large-factor
argument gives an upper bound
$$
            (2(1+\tau)+o(1))\frac{xV}{2\varphi(k)l\ln D}.
$$
Summation against $\ln l$ gives at most
$$
    \left(2(1+\tau)\ln\frac{1-3\xi-\beta}{1-3\xi-3/5}
                   +o(1)\right) T L_x
$$
by partial summation. By (3) a positive proportion of $T$
remain with a factor $q>x^{3/5}$, even after discarding the
repeated factors. If $q\nmid d_r$ then $d_r\le 2x^{2/5}$,
which costs $O_b(x^{4/5})$ primes by the product of $b^i-1$
for $i\le 2x^{2/5}$. This proves (2).

## 2. Choosing the exponent modulus

Put $R=\lfloor\theta\ln P\rfloor$, $L=\ln R$ and
$D_0=\operatorname{lcm}(1,\ldots,R)^6$. The modulus $D$
will be a multiple of $D_0$ with $\ln D\le\ln D_0+R$
and all prime factors at most $R^2$. Choose $\theta>0$
sufficiently small that
$$
      D\le P^\sigma,\qquad 0<\sigma<\min(\eta,\gamma/(1+\gamma)).
$$
Use the finite model $V_{c,D}$ of
[the exponent comparison](power-rate.md#1-retaining-the-primes-with-fully-prescribed-order):
retain primes dividing $b$ and primes $r$ with $d_r\mid D$.
Write $V(Z)$ for this model on the class zero modulo the
prime-power factors of $D$ supported on $Z$, one on the rest.
We use sets $Z$ of odd primes. The order arguments for the
[large-prime loss bound (3)](power-rate.md#2-a-uniform-bound-for-changing-a-single-prime-coordinate)
are unchanged for this $D$.

For three stages $s=1,2,3$ use
$$
  \beta_s=1,\ 1.45,\ 1.72\quad\text{respectively},\qquad
  a_s=0.60\beta_s,\qquad \lambda_s=R^{1-\beta_s}.
$$
Choose a fixed $K$ so large that $K\delta>20$ and $K>200$,
decreasing $\delta$ in (2) to be below $1/10$ if necessary.
Independently at each prime $l$, assign it to at most one of
four sets, leaving it unused otherwise. With
$w_l=l^{-K\ln L/L}$ the probabilities are

| Set | Range | Probability in range |
|:--|:--|:--|
| $E$ | $R^\delta<l\le R^{0.70}$ | $w_l$ |
| $B_s$ | $R^{a_s}<l\le R^{\beta_s}$ | $\lambda_s w_l$ |

These probabilities sum to less than one at each prime for
large $R$. Append to $D_0$ one factor of each chosen prime
above $R$, obtaining $D$. The expected logarithmic cost is
$\ll\sum_s\lambda_s L^{-K a_s}R^{\beta_s}=o(R)$
by Chebyshev, so the modulus bound holds with probability $1-o(1)$.

In (2) use $x=R^{\beta_s}$ and keep $r$ if $q\in B_s$
and every other odd prime of $d_r$ is in $E$. These other
primes are eligible since their product is at most
$R^{0.4\beta_s}<R^{0.70}$ and each exceeds $R^\delta$.
The order $d_r$ of every kept $r$ divides $D$ by squarefreeness.
With probability $1-o(1)$ at each stage the kept primes have
reciprocal sum
$$
                        \gg \lambda_s L^{-K\beta_s-2}.          \tag{4}
$$
Indeed each retention probability is at least
$\lambda_s L^{-K\beta_s}$ by multiplying the weights, giving
this lower bound in expectation. In the variance only pairs
sharing a prime in their required lists can contribute.
For a given $l$ the reciprocal mass of candidates with
$l\mid r-1$ in this dyadic interval is $O(1/l)$ by counting
integers. Pairs sharing $q$ thus cost
$O(\lambda_s R^{-a_s})$. Pairs with different large primes
sharing another factor cost $O(\lambda_s^2 R^{-\delta})$.
Both are little-oh of the squared lower bound since
$a_s>\beta_s-1$. This proves (4).

## 3. Controlling the other shifts

Use
$$
         M=L^{10(K+10)},\qquad Q=\exp(600L^2).
$$
For any state supported through $R^2$, the weighted contribution
of hits at primes $r>Q$ to the possible change is $O(R^{-20})$
by the large-prime loss bound with smoothness parameter $R^2$.
Thus changing one prime $l$ in the state costs at most
$$
                      O(L^2/l+R^{-20})                         \tag{5}
$$
since only $r\equiv1\bmod l$ can change. With probability
$1-o(1)$ adding $E$ to **any** set supported through $M$
changes its value by at most $L^{-2}$. Indeed for $r\le Q$
bound by the reciprocal sum over $r$ with a prime of $E$ in
$r-1$. Its expectation is $O(L^{-K\delta} L\ln L)$ by Mertens
since $r-1$ has $O_\delta(L)$ eligible divisors that are prime.

Consider a stage $s$ beginning with $E$, some set through $M$,
and any subsets of the earlier $B_i$. Suppose no prime through
the fixed cutoff $Y_0>H$ of [the initial crossing](power-rate.md#4-reaching-the-target)
has been used. Suppose the value is above the target in a fixed
compact interior interval. Appending all of $B_s$ gives a
**net decrease** $\gg\lambda_s L^{-K\beta_s-2}$ with probability
$1-o(1)$, uniformly over these starting states. For shift $c$
the product still has weight bounded below by a fixed positive
constant, as in the ordinary adjustment. No hit is lost there
and all primes counted in (4) become new hits. We bound possible
gains elsewhere.

Write $a=a_s$, $\lambda=\lambda_s$. For $r\le Q$ a change
requires some prime of $B_s$ in $r-1$. This has probability
$O_\delta(L\lambda)$, so shifts $i>L^2$ cost negligibly,
even by the deterministic geometric tail. Every changed $r$
exceeds $R^a$. For $1\le i\le L^2$, $i\ne c,cb$, put
$$
     d_0=\operatorname{ord}_r(-i/(cb)),\qquad
     d_1=\operatorname{ord}_r(-i/c).
$$
At an old hit, $d_0$ is exactly the part of $d_r$ supported
on the old state, since $b^{u-1}=-i/(cb)\bmod r$ at the old
idempotent exponent $u$. The complementary factor is $d_1$,
which must contain a prime of $B_s$. At $i=cb$ an old hit at
these primes is impossible since $d_0$ would be two.

We give a single random upper bound on the old hits that can
be lost, regardless of which earlier subsets were used.
For a small fixed $\xi>0$, primes with either order below
$r^{1/2-\xi}$ have reciprocal sum
$O_{b,c}((1+\ln(2i))R^{-2a\xi})$ by the dyadic product argument
in the large-prime loss bound. Multiply by $O_\delta(L\lambda)$
for the change probability. Otherwise $d_1\le r^{1/2+\xi}$
and $d_1>R^a$, so $d_0\ge R^{a-0.01}$ by choosing $\xi$ small.

Discard $r$ with any repeated prime factor above $R^\delta$
in $r-1$, costing $O(L^2 R^{-\delta})$ in reciprocal sum by
counting $r=1\bmod l^2$ through $Q$. Also discard $r$ where
$r-1$ has a divisor $w\ge R^{0.01}$ supported through $M$.
The cost is
$$
        \ll L^2\sum_{\substack{w\ge R^{0.01}\\
                          w\ M\text{-smooth}}}1/w
                          \ll_D L^{-D}
$$
for every fixed $D>0$, by Rankin's bound with exponent
$1/\ln M$. Both costs again receive the $O_\delta(L\lambda)$
probability factor.

At a remaining old hit every factor of $d_0$ above $M$ must
be in $E$ or an earlier $B_i$. Their product is at least
$R^{a-0.02}$, all are distinct, and each inclusion probability
is at most $4w_l\le l^{-(K-1)\ln L/L}$ for large $R$.
Consequently this event has probability at most
$L^{-(K-1)(a-0.02)}$. We can assume $d_0,d_1$ coprime since
this is necessary at an old hit. Thus the choice of a stage
prime dividing $d_1$ is independent of these inclusions and
has probability at most $O_\delta(L\lambda L^{-Ka})$.
Sum over $r\le Q$ with weight $1/r$, costing $O(\ln L)$,
and over shifts with weight $2^{-i}$. The expected total gain
is $o(\lambda L^{-K\beta_s-2})$, since
$2a-0.02-\beta_s\ge0.18$ and $K>200$. Markov's inequality
proves the net decrease claim simultaneously at the three stages.
Fix a choice having all the stated properties.

## 4. Reaching the target

First use the procedure of [Sections 3–4](power-rate.md#4-reaching-the-target)
with $B=5$ and endpoint $Y=M^{1/5}$ in place of $R^{1/B}$,
keeping $E$ included throughout. All primes needed for its
ordinary adjustments are at most $M<R$, hence retained.
Its net decreases change by at most $2L^{-2}=o(1/\ln M)$
from adding $E$. The unperturbed starting values may be below
the target by $L^{-2}$, for which the same lower bound on the
exceptional product holds by enlarging the compact interval
slightly. The initial crossing still takes place in a bounded
range by the fixed margins there. The jump estimate in the
successive stages gains an additive $2L^{-2}$, smaller than
the next guaranteed motion. Thus stop just before the last
crossing. At this point (5) with $l>M^{1/5}$ gives the sharper
error $o(L^{-K-2})$.

Now append the primes of $B_1$ one by one until the first
crossing, which must occur by Section 3. Stop immediately before
it, leaving positive error $O(L^2 R^{-a_1})$ by (5).
Repeat with $B_2$ and $B_3$. These stages can cross since
$a_1=0.60>\beta_2-1$ and $a_2=0.87>\beta_3-1$.
The final error is $O(L^2 R^{-1.032})$. The resulting residue
$u$ modulo $D$ still satisfies $u=1\bmod H$.

## 5. Cost of omitted primes

We sharpen the [mean comparison](power-rate.md#1-retaining-the-primes-with-fully-prescribed-order)
on the exponent class $j=u\bmod D$ to
$$
                  \mathbb E|V_{cb^j}-V_{c,D}(u)|
                           \ll\frac{\ln L}{RL}.                 \tag{6}
$$
As there, take shifts $i\le R$. The geometric tail, the primes
above $N^2$, and the rounding cost $O(D\ln\ln N/P)$ are all
negligible. For each omitted prime put $g=d_r/(d_r,D)>1$.
Its remaining expected cost is at most $1/(rg)$. Above
$\exp(CR)$ use the same negligible estimate as there, since
$\ln D=O(R)$.

Through $\exp(CR)$, $g>R^2$ costs $O(L/R^2)$ by Mertens.
For $g\le R^2$ the order $d_r$ is supported through $R^2$,
so primes $r>Q$ in this range have reciprocal sum $O(R^{-20})$
by the proof of the large-prime loss bound with the rational
number there replaced by $b$. For $r\le Q$, if some prime
$l\le R$ divides $g$ then $r=1\bmod l^{6\lfloor\log_l R\rfloor+1}$
since $D_0\mid D$. As the modulus exceeds $R^{7/2}$ this costs
$O(L^2 R^{-5/2})$ in total.

Otherwise some $l>R$ divides $g$, and the remaining sum is at most
$$
    \sum_{l>R,\ l\ \mathrm{prime}}\frac1l
      \sum_{\substack{r\le Q,\ r\ \mathrm{prime}\\r=1\bmod l}}\frac1r
       \ll (\ln L)\sum_{l>R,\ l\ \mathrm{prime}}\frac1{l^2}
       \ll\frac{\ln L}{RL}.
$$
Indeed the inner sum through $2l$ is $O(1/l)$ and the subsequent
dyadic intervals cost $O(1/(jl))$ on $[2^j l,2^{j+1}l]$ by
[Brun–Titchmarsh](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44).
There are $O(L^2)$ intervals. This proves (6).

Apply the construction at a target shifted to the desired side
by a sufficiently large fixed multiple of $(\ln L)/(RL)$.
The deterministic error from Section 4 is little-oh of this.
By (6) at least half the exponents in the class give strict
inequalities on the desired side at the stated order of error.
Since $D\le P^\sigma$ with $\sigma<\eta$, this proves (1).
