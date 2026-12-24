# More gains with prime predecessors and exponentially closer tails

We strengthen the [packing argument](tie-density.md) in three ways.
The first level reaches the square-root logarithmic scale up to
a log factor, the choice of gains is longer, and the real error
has a saving exponential in a power of that level. We keep both
prime predecessors, exact incoming equality and odd pairing.
The new ingredient is a second moment bound when the prime
hits must pass a rare test on the **entire forward interval**.

The [finite partner search](experiments/adjacent/tie_partners.md)
checks the residue choice directly and records all four gains
on a common anchor in an example below $2^{26}$.

## 1. Result

Let $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. Put
$$
 L=\ln X,\qquad B=\lceil\ln L\rceil,\qquad
 h=\lfloor\sqrt L/B\rfloor,\qquad s=\lfloor h^{.62}\rfloor,\qquad
                   G=\lfloor\log_2(h/B^4)\rfloor .
$$
At every sufficiently large scale there are $\gg h/B^3$ possible
first levels $h/4<m<2h/3$. For each separately, at $\gg X/L$
common depths $K\in[X,1.03X]$ we can take $X^{1-o(1)}$ disjoint
sets $n,v_1,\ldots,v_G$ in $[2.4X,2.7X]$ satisfying the following.
All centers in each set have the same totient, with prime
predecessors. For $v=v_r$, $1\le r\le G$, write
$\Delta f_j=f_{n+j}-f_{v+j}$ and $\nu=v_2$. Then
$$
 \begin{gathered}
   a_{n-1-K}\text{ odd},\qquad a_{v-1-K}\text{ even},\qquad
   \nu(n-v)=m,\qquad \nu(\varphi(n+1))=m+2<\nu(\varphi(v+1)),\\
   (1+\nu(\Delta P_{-1}),1+\nu(\Delta P_0),1+\nu(\Delta P_1))
                           =(m,m+1,m+2+r),\\
   |n-v|\ll Xe^{-3h},\qquad
   \max_{-1\le j\le1}|\Delta s_j|\ll X2^{-s}.                  \tag{1}
 \end{gathered}
$$
The same two positions with coefficients $+1,-1$ work at the
three consecutive depths. The first step doubles both differences
exactly, the next gains $r$ extra bits. Here
$G=(1/2-o(1))\log_2\ln X$. Even at the largest gain, the bound
on $|\Delta s_1|/2^{m+2+r}$ still grows. Getting this normalized
error to tend to zero on a sequence would settle irrationality.

### Plan

Use the $J\asymp h/B^3$ ordered bands with base valuations $d_j$,
the intervals $I_j$ and the $D=2^{h-l_0}$ leaves with
$l_0=\lfloor h/5\rfloor$ from
[the packing bound](tie-density.md#2-ordered-valuation-ranges-and-a-packing-bound).
Use the new $h,G$. A leaf records one possible class of a center
modulo $2^{h+1}$, in a fixed class modulo $2^{l_0+1}$. For each
band and each leaf we want many choices of a multiplier $c$ in
$n=cu$. The variable $u$ will be common to an entire set.
We separate the construction into a product that supplies all
binary classes and another product that fills the desired odd
congruences. This avoids paying for the odd modulus once per
binary digit.

In the forward interval of length $s+1$ we exclude prime divisors
between $z=L/B$ and $Y=e^{2h}$ unless they divide the slope.
The retained proportion can be as small as $\exp(-O(hB))$.
We need a positive proportion of **occupied cells** after this
test. The two sets of forbidden classes coming from distinct
multipliers can overlap at many primes. Section 4 bounds the
cost of such overlaps on average.

## 2. Binary classes and the common odd modulus

At scale $X$ take the [uniform progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
with exponent $1/3$ for fixed proportional prime intervals.
Choose an odd prime divisor from each exceptional modulus,
forming a bounded set $\mathcal B$. All multiplier factors
and final progression moduli at scale $X$ will avoid these primes. Let $D_0$ be
the product of the members through $z$, so $D_0\le L^{O(1)}$.

**Binary choices.** Use just the bit switches of
[the full-residue construction](tie-density.md#3-multipliers-with-a-full-range-of-bits),
with its $M$ replaced by $D_0$, its prime scale replaced by
$Z_0=e^{200h}$ and its parameter interval starting at
$T=\lceil e^{Ch}\rceil$ for sufficiently large fixed $C$.
Require every $b_i\equiv1\bmod D_0$. The needed classes modulo
$2^{h+1}D_0$ still have the uniform prime bound at scale $Z_0$.
Indeed the argument for powers of two there applies to each
divisor of this modulus. In [Iwaniec's region as stated by
Thorner and Zaman, (3.1)](https://arxiv.org/pdf/2108.10878#page=6)
the log radical is $O(\ln h)$, giving width
$\gg(h\ln h)^{-3/4}$ at bounded height apart from a possible
real zero. A primitive real conductor divides $8D_0=h^{O(1)}$
in size, so Siegel's bound excludes a zero within $O(1/h)$ of one.
Thus none of these divisors are exceptional.

For clarity, the choices use $Q=\prod_i b_i$ and two prime hits
among $1+(2QD_0/b_i)t$ on $[T,2T)$. At the primes of $D_0$
the slopes are allowed to have common factors with listed
conductors. Their product $D_0=(\ln T)^{O(1)}$ still leaves
the required quotient above every fixed power of $\ln T$,
since all $b_i$ avoid the [conductor list](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at $T$. The slopes are $\le T^{.003}$ and the forms admissible
as in the linked construction. The two choices
$Q(2QD_0t+b_i)$ have equal totients, ratio $1+O(1/T)$
and difference of valuation $\nu(b_i-b_{i'})$. All prime factors
exceed $e^{100h}$ and can avoid $\mathcal B$ and previously used
primes. For each $l_0\le l<h$ put
$s_0=\lceil\log_2(k+1)\rceil$ and $b_i\equiv1+i2^{l-s_0}\bmod2^{h+1}$,
where $k$ is the fixed tuple size. Of $2^{2s_0+2}$ independent
choices at least $2^{s_0}$ have the same switch ratio modulo
$2^{l+1}$. If that ratio differs from one first at weight $2^j$,
$l-s_0\le j\le l$, switch $2^{l-j}$ together to change first
at weight $2^l$. Thus we get products $b$ of one totient,
one class modulo $D_0$, representing each of the desired $D$
classes modulo $2^h$ once. Their sizes are $\exp(O(h^2))$
and the ratio of largest to smallest is $1+O(e^{-4h})$.

**Odd auxiliary primes.** Fix $E=10^7$, $R=e^{Eh}$. Independently
of the binary choices, apart from exclusions, take distinct primes
in $[R,2R]$ of the following types:
$$
 \begin{aligned}
 p_l&\equiv1\pmod{2^{h+1}} &&(2\le l\le h+1),\\
 q_j&\equiv1+2^{d_j}\pmod{2^{d_j+1}} &&(1\le j\le J).
 \end{aligned}
$$
Avoid every binary factor and $\mathcal B$. Write $M$ for their
product. Choose uniformly without replacement within each pool.
The pools for distinct exponents are disjoint, and each has
at least $R^{.98}$ primes by the power-of-two progression estimate.
Thus $\Pr(s\mid M)\le s^{-.96}$ for every squarefree $s\ge1$.
We have $\ln M\le3Eh^2$. We fix the choice after Section 3.

## 3. Filling the odd congruences

Use two disjoint chains of the
[product blocks](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound)
with cumulative budgets $h(1.05)^i$, ending at the first
budget exceeding $8Eh^2$. Exclude $\mathcal B$. All primes
here are $L^{O(1)}$ and above $z$ since even the smallest
block has budget $\gg h$ and uses primes of order $h^{3.25}$.
The products $a$ in the resulting set $\mathcal A$ have a
common totient, log size $O_E(h^2)$, and
$\sum_{p\mid a}1/p\ll h^{-2.25}$. The set size $N$ is at least
$\exp(2\cdot .68\cdot 8Eh^2)$. All products are coprime
to $M$ and to the binary factors.

Choose a smooth weight $0\le g\le1$ supported on an interval
of length $e^{-3h}$ in log size with mean at least $e^{-4h}$
on $\ln a$. Partitioning into half-length intervals and using
a translated, scaled fixed bump gives this, with Fourier
transform of bounded integral norm. Fix one class
$a\equiv a_0\bmod A$, $A=2^h D_0$, carrying weighted mass
at least $Ne^{-5h}$.

We require one choice of $M$ for which, for **all** its unit
classes $w$, imposing $a=w\bmod M$ preserves this weighted
count after division by $\varphi(M)$ with relative error $o(1)$.
We also need a uniform bound in further classes. If $a$ is
drawn with these weights on the two specified classes, then for
any odd squarefree $d$ supported on $z<p\le L^4$ with
$e^{1500h}\le d\le e^{10000h}$ and any unit class $x$,
$$
                   \Pr(a=x\bmod d)\ll e^{5h} d^{-.64}.          \tag{2}
$$

Here are the details. For $\psi$ any character modulo $Ad$
(allow also $d=1$) use
$$
        S(\chi,\psi)=N^{-1}\sum_{a\in\mathcal A}
                            g(\ln a)\chi(a)\psi(a).
$$
For $R\le Q\le2(2R)^{2h}$ the
[two-prefix estimate with a smooth weight](marker-replacements.md#2-small-multipliers-with-prime-placements-fixed-in-advance)
gives
$$
               \sum_{s\le Q}^{\rm sf}\sum_{\chi\bmod s}^*
                           |S(\chi,\psi)|\ll Q^{.672}.
$$
Indeed for each Fourier frequency the extra twist has modulus
at most one and is completely multiplicative. In either chain
the first prefix reaching $2\ln Q$ has budget at most
$2.10\ln Q$ and mass at least the exponential of $.68$ times
the budget. Cauchy–Schwarz and the multiplicative large sieve
give the bound after integration. In particular the zeros of
$\psi$ at nonunits cause no difficulty.
By the inclusion probabilities in Section 2 and dyadic summation,
the expected sum over nonprincipal characters modulo $M$
is $O(R^{-.288})$ for each $\psi$, using primitive representatives.
There are at most $e^{20002h}$ choices of $d,\psi$ in total.
We can therefore fix $M$ with each such sum at most $e^{-50000h}$.

By character inversion, multiplying counts normalized by $N$
on the specified class modulo $M$ by $\varphi(M)$ leaves the
same counts without that class up to additive $O(e^{-50000h})$,
also after imposing the class modulo $A$ and any further
unit class modulo $d$. For the latter count before imposing $M$,
fix everything except the longest prefix of one chain of budget
at most $\ln d$. This prefix has at least $d^{.68/1.05}$
distinct products at most $d$. At most one choice attains the
residue since the target is a unit. Discarding the weight and
the $A$ restriction gives the bound $d^{-.64}$ on normalized
mass. Division by the lower bound at $d=1$ proves (2).

**Cells.** For each binary choice $b$ and band $j$ take
$c=ba$, choosing the class $w$ by the Chinese remainder theorem
so that
$$
 c\equiv1\bmod p_l\quad\text{for all }l,\qquad
 c\equiv1\bmod q_j,\qquad c\equiv2\bmod q_i\quad(i\ne j).
$$
All these products have one common totient, ratio of extreme
sizes $1+O(e^{-3h})$ and log size $O(h^2)$. Their classes
modulo $D_0$ agree, and modulo $2^h$ we still get the full
set of leaves in a common low class, since multiplication
by $a_0$ permutes the odd classes. Each cell has a probability
law on its multipliers given by the normalized weights above.
Every individual probability is $\le\exp(-Eh^2)$ by the lower
bound on $N$ and the upper bound on $M$. The bound (2) holds
for $c$ as well since $b$ is a unit at the indicated primes.

## 4. Overlaps of the forbidden classes

Fix one cell and a multiplier $c$ in it. Draw $c'$ independently
in the same cell. Use the shift set
$\mathcal J=\{-1,1,\ldots,s+1\}$. At a prime $z<p\le Y$
write $R_p=0$ if $p\mid cc'$. Otherwise let
$$
 R_p=\#\{(i,j)\in\mathcal J^2:i c'\equiv j c\bmod p\},
 \qquad V=\sum_{z<p\le Y}R_p/p .
$$
These are exactly the coincidences of excluded roots in the
variable $u$ for $cu+i,c'u+j$ at primes not dividing $cc'$.
We claim
$$
                   \mathbb E_{c'}[1_{c'\ne c}e^V]\ll1.          \tag{3}
$$

If $c'\ne c$, all $ic'-jc$ are nonzero by the ratio bound,
and have log absolute value $O(h^2)$. Thus the contribution
from $p>L^4$ is $O(h^4/L^4)=o(1)$. The remaining sum $V_0$
through $L^4$ is at most $4h$ by $R_p\le s+2$ and Mertens'
estimate. We prove $\Pr(V_0\ge1)\le e^{-20h}$.
Take $t=\lceil1000h/\ln h\rceil$. On $V_0\ge1$ the sum
of products of $t$ distinct weights $R_p/p$, over unordered
subsets, is at least $2^{-t}/t!$. Indeed each step in an
ordered selection leaves weight at least $1-t(s+2)/z>1/2$.
The product $d$ of those $t$ primes lies in the range in (2),
since $\ln z\sim2\ln h$ and $4\ln L\sim8\ln h$.
For each prime, choosing a contributing pair of shifts specifies
a unit class of $c'$. By (2), the Chinese remainder theorem and
expanding the products, the expected subset sum is at most
$$
       \frac{O(e^{5h})}{t!}
       \left((s+2)^2\sum_{p>z}p^{-1-.64}\right)^t .
$$
It follows that
$$
   \Pr(V_0\ge1)\ll e^{5h}
         \left(O((s+2)^2 z^{-.64})\right)^t
        \le e^{5h} h^{(-.04+o(1))t}\le e^{-20h}.
$$
This proves (3). The restriction on the forward length enters
here, since $(s+2)^2$ counts the possible coincidences of two
lists of shifts.

## 5. Retaining the prime hits

Take $W=4M\prod_{2<p\le z,\ p\notin\mathcal B}p$ and let $u$
run through a single class modulo $W$. Impose
$$
 u\equiv2\bmod4,\qquad u\equiv l\bmod p_l,\qquad
 u\equiv-1\bmod q_j,\qquad
 u\equiv0\bmod p\quad(2<p\le z,\ p\notin\mathcal B).
$$
Use $2.49X\le c_*u\le2.51X$ where $c_*$ is the least multiplier.
The progression parameter ranges over $N_0\asymp X/(W c_*)$
consecutive integers, with $N_0=X^{1-o(1)}$ and $W=X^{o(1)}$.
The form $cu-1$ is a unit at every slope prime by construction.
Only $q_j$ among the slope primes divides $cu+1$ in band $j$.

For $z<p\le Y$ outside $c$ require
$$
                p\nmid cu+i\qquad(1\le i\le s+1).                \tag{4}
$$
Define $\mu=\prod_{z<p\le Y}(1-(s+1)/(p-1))\ge e^{-O(s B)}$.
Primes dividing $c$ can be omitted from the product at relative
cost $1+o(1)$ since $\sum_{p\mid c}1/p\ll h^{-2.25}$.
We claim that each $c$ has
$$
                   \gg N_0\mu B/L                                \tag{5}
$$
parameters with $cu-1$ prime and (4).

Here is a direct transfer of the sieve, using the
[sharp-interval primitive character estimate (4)](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
For $p'=cu-1$ write $a=cW$, and let $b$ be its prescribed class
modulo $a$. On the interval of these $p'$ the sum of absolute
prime sums over primitive characters of conductor at most
$X^{.01}$ is $O(X/L)$, restoring the principal integral.
The proof there applies uniformly to these proportional endpoints
in $[2X,3X]$, with exactly the same smooth cutoff bounds.
The count in the class $b$ alone is $\gg X/(\varphi(a)L)$
by the [progression lower bound](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
and avoidance of $\mathcal B$.

Consider independent uniform unit residues of $p'$ at the primes
of (4). The indicator $F$ of the event has mean $\mu_c\sim\mu$
and every nonconstant multiplicative Fourier coefficient is
$O(\mu_c(s+1)/z)$ by complementing the excluded classes at one
nontrivial prime. Sandwich $F$ between consecutive Bonferroni
polynomials through orders near $C s B$ for a sufficiently large
absolute $C$. Their difference has mean at most
$(O(sB))^l/l!=o(\mu/L^2)$ for the larger order $l$, by independence
and the bound on the sum of the excluded probabilities.
Every Fourier coefficient therefore differs from that of $F$
by $o(\mu/L^2)$. All polynomial characters have conductor
at most $Y^{O(sB)}=X^{o(1)}$.

Expand the lower polynomial and the progression class by
characters. The constant polynomial coefficient times the
progression count is $\gg\mu X/(\varphi(a)L)$. For the remaining
terms, the characters modulo $a$ and the model characters have
coprime conductors, so the products have distinct primitive
representatives at most $X^{.01}$. No prime being counted divides
any of these moduli. Thus the error is
$o(\mu X/(\varphi(a)L))$ by the displayed coefficient bounds
and summability. Since $a/\varphi(a)\asymp B$ by Mertens,
this proves (5).

**Coprimality and the residual valuations.** Before restricting
to prime hits, the count satisfying (4) in any one extra class
of the parameter modulo $d\le X^{.6}$ coprime to the sieving
primes is $O(N_0\mu/d)$. Indeed use the same upper polynomial
with uniform integer residues. Its mean is comparable to $\mu$
because $\sum_{p>z}(s+1)/p^2=o(1)$. The rounding error is
$\le(1+(s+1)Y)^{O(sB)}=X^{o(1)}$. Thus the loss to $(c,u)>1$
is $O(N_0\mu h^{-2.25})=o(N_0\mu B/L)$.

For $A'=cu+1$ in band $j$ keep
$$
          d_j\le\nu(\varphi(A'))\le d_j+\lfloor B^3/2\rfloor .    \tag{6}
$$
The contribution from $q_j$ is exactly $d_j$. Among the remaining
prime divisors at most $z$, only the bounded set $\mathcal B$
can occur since all other such primes divide $u$. These omitted
primes add $O(B)$ bits altogether. The intermediate primes
through $Y$ are excluded by (4) or divide $c$ and hence miss
$A'$.

For primes above $Y$ outside the slope, repeat the
[uncontrolled-factor argument](two-position-drops.md#4-the-uncontrolled-factors-cost-few-bits)
with the preceding progression count. If there are $4l$ such
primes, the smallest $l$ have product at most $(3X)^{1/4}$,
so the loss is $O(N_0\mu (O(B))^l/l!)=o(N_0\mu/L)$ with
$l=\lceil C' B\rceil$ for large fixed $C'$. Primes up to
$\sqrt X$ with $\nu(p-1)\ge t=\lceil20B\rceil$ above $Y$
cost $O(N_0\mu L2^{-t})$. For larger primes write $A'=pw$,
$w\le3\sqrt X$. Here $w$ has no factor among the sieving primes,
and $q_j\mid w$, $(a,w)=q_j$. The congruence
$A'\equiv w\bmod 2^t w$ therefore specifies, if soluble, a
progression of step at least $2^t w/(4q_j)$ and at most
$2^t w<X^{.6}$, coprime to the sieve. Summing over multiples
of $q_j$ costs $O(N_0\mu L2^{-t})$. Thus all but a negligible
part of (5) have at most $O(B^2)$ additional bits. This gives
(6), since the omitted odd primes have bounded count and
individual valuations $O(B)$, even in higher powers.

## 6. Occupancy and selection

For two distinct $c,c'$ in one cell the joint count of prime
hits satisfying (4) is at most
$$
                     O(N_0\mu^2 (B/L)^2 \exp(V)).              \tag{7}
$$
Indeed at $z<p\le Y$ first forbid all classes in $\mathcal J$
for both multipliers, since a predecessor prime is larger than
$Y$. For an upper bound omit primes dividing $cc'$ at relative
cost $1+o(1)$ as in Section 5. The remaining local factors
are $1-(2s+4-R_p)/p$. Their product is
$$
 \ll \mu^2 \exp(V)\prod_{z<p\le Y}(1-1/p)^2
                   \ll\mu^2\exp(V)(B/\ln Y)^2 .
$$
Use the logarithm expansion and $\sum_{p>z}(s+2)^2/p^2=o(1)$.
The same Bonferroni upper polynomial as in Section 5 for
these restrictions is nonnegative everywhere and has mean
at most twice this product bound. It is a signed sum of
$X^{o(1)}$ progression indicators with absolute coefficients
one on moduli at most $X^{o(1)}$.

For $Y<p\le N_0^\epsilon$ omit the primes of
$Wcc'(c-c')$ and sieve the two distinct predecessor roots,
where $\epsilon>0$ is a sufficiently small absolute constant.
The omitted primes cost $1+o(1)$ since their reciprocal sum
above $Y$ is $O(L/Y)$. Multiply the preceding polynomial by
the nonnegative [Selberg upper square](odd-valuations.md#11-a-sieve-in-one-progression)
for these latter primes. Its mean on independent residues is
$O((\ln Y/L)^2)$ by that calculation and Mertens. The two
means multiply by disjointness of the prime sets. Rounding
after expansion costs at most $X^{o(1)}N_0^{.06}$ by the same
absolute coefficient bound for the square as there. This is
negligible, proving (7).

For fixed band and binary choice let $N(u)$ be the conditional
weight of multipliers giving retained hits at $u$. By (5), (6),
(7) and (3),
$$
       \sum_u N(u)\gg N_0\mu B/L,\qquad
       \sum_u N(u)^2\ll N_0\mu^2 B^2/L^2.
$$
The diagonal costs at most $N_0\exp(-Eh^2)$ by Section 3.
Cauchy–Schwarz gives $\gg N_0$ parameters with a hit in
this cell. At each $u$, multiplication by $u/2$ permutes
the odd classes modulo $2^h$, so passing from multiplier
classes to leaves of the centers preserves the total occupied
count. It is $\gg N_0 J D$ over the parameters.

All centers at the same parameter have the same totient by
coprimality. Also their Euler factors through $Y$ coincide at
each offset $1,\ldots,s+1$. Indeed the small omitted primes
are covered by the common class modulo $D_0$, and the other
small primes by $W$. At primes above $z$ through $Y$ use (4),
including the fact that a prime dividing $c$ cannot divide
$cu+i$ for $1\le i\le s+1$. Larger primes have reciprocal sum
$O(L/Y)$ per argument, and the centers differ by $O(Xe^{-3h})$.
Summing with geometric weights gives (1)'s real bounds at
zero and one, as $L/Y=o(2^{-s})$, and equality of incoming
totients gives the bound at $-1$.

Take one representative of each occupied cell. For a representative
$n$ in band $j$ set $m=\nu(\varphi(n+1))-2\in I_j$ by (6).
Apply the [packing bound](tie-density.md#2-ordered-valuation-ranges-and-a-packing-bound)
at each $u$, losing at most $N_0 2^{G+1}D=o(N_0 J D)$
representatives. Each remaining anchor has partners in higher
bands with
$$
                 v_r\equiv n+\varphi(n+1)/4-2^{m+r}
                               \pmod {2^{m+r+1}}\quad(1\le r\le G).
$$
Thus $\gg J$ bands have $\gg N_0D$ successful anchors each.
In each such band at least one value of $m$ occurs at
$\gg N_0/B^3$ parameters. These values are distinct across bands.
Select one set per such parameter for that $m$.
As in [the level check](tie-density.md#5-checking-the-three-levels),
$p_l\mid cu-l$ gives $P_{cu-2}\equiv0\bmod2^h$, and the
congruences give
$$
       2\Delta P_1\equiv 4(n-v_r)+\varphi(n+1)
                      \equiv2^{m+2+r}\pmod{2^{m+3+r}} .
$$
This proves all three levels. Greedy matching loses at most
$X^{o(1)}$ by the divisor bound on the number of possible $u$
at an endpoint. The same translated-prime sieve and incidence
count as in the level check give the stated common depths
since $G=O(B)$. This completes the proof.
