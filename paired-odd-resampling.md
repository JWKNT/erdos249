# Uniform odd parts at a site selected by prime divisibilities

For a single proper-divisor sum we can specify the argument modulo a
large power of two, reveal the exact valuation of its totient, then
read **every bit above the forced bits**, up to any sublinear depth.
The bits have mean conditional total variation $o(1)$ from independent
fair bits. The argument can be selected using the divisibility data
of many sites. The same method reads all the available low bits of a
signed sum up to the second recorded score.

The main step is to vary two prime factors with different valuations
of $p-1$ while fixing their product modulo a power of two.
Parseval's identity and a large sieve on each prime interval
control the cost of keeping the full record. The entire remaining
cofactor can be revealed.

## 1. The conditional law

Let $m$ be the bit length of $X$, $B=\ln m$, $T=m^{1/2-\epsilon}$
for fixed $0<\epsilon<1/2$, and $Z=X^{1/B^{24}}$. Take $t$ uniform
on an integer interval $I$ of length $\asymp X$. This includes the
consecutive scan of the [original odd pairing](paired-disjoint.md#1-the-statistic).
The following data may all be in the record $\mathcal R$.

* Keep the cell of a prescribed partition of $I$ into $\exp(o(m))$
  intervals, and $t\bmod 2^H D$ for $0\le H=o(m)$ and odd $D\le Z$.
* Test divisibility by all primes through $\exp(4T)$ at $O(T)$
  fixed translates of $t$, and through $Z$ at $O(B)$ fixed translates.

Select any $c=c(\mathcal R)$ from a fixed list of $O(T)$ offsets with
$t+c\in[X,4X]$. Put
$$
 n=t+c,\qquad v=v_2(\varphi(n)),\qquad u=2^{-v}\varphi(n).
$$
The choice may use all the record, including the dyadic input.
Reveal $v$ after selection. For $1\le J=o(m)$ let $\mathcal U_J$
denote uniform measure on the odd residues modulo $2^J$.

**Theorem.** For every such family, uniformly in the selection rule,
$$
 \mathbb E_{\mathcal R,v}\,
 d_{\rm TV}\big(\mathcal L(u\bmod 2^J\mid\mathcal R,v),\mathcal U_J\big)
       =o(1).                                                   \tag{1}
$$
One may also reveal the cofactor, the two prime intervals and the other
dyadic residues specified in Section 3. Equivalently, replacing $u$
modulo $2^J$ by a fresh uniform odd residue changes the joint law of
the output and the retained data by $o(1)$ in total variation. We
make no assertion about jointly replacing the totients at two sites.

Here is a quantitative version. Write $M$ for the number of cells,
$$
 W=\max(T,\ln M),\qquad
 \gamma=\max\left(B^{-10},100(J+H)/m,400W/m\right),
 \qquad \beta=.04 .
$$
Whenever $\gamma<\beta$, the left side of (1) is $O(\sqrt\gamma)$,
even allowing $J,H,\ln M$ of linear size subject to this inequality.
Thus the error can be made arbitrarily small at a sufficiently small
fixed positive fraction of the bit length. The vanishing error in
(1) applies to sublinear depths.

## 2. Finding both primes after selection

Use primes in $(X^\gamma,X^\beta]$ in two groups, those congruent
to three and one modulo four, respectively. For each group the
reciprocal sum is $\frac12\ln(\beta/\gamma)+o(1)$ by Mertens'
theorem in fixed progressions.

Let $\pi_c$ be the probability of choosing $c$ in the model with the
true cell probabilities and independent uniform start residue modulo
the least common multiple of $2^H D$ and all tested primes. Extend the
rule to choose a single label on every formal record.
For $d$ a squarefree product of band primes with $d\le X^{.32}$,
$$
 \Pr(c(\mathcal R)=c,\ d\mid t+c)
   =\pi_c/d+O(e^{-B^3}/d+X^{-.99}).                         \tag{2}
$$
Indeed use the [two-group expansion](paired-dyadic-bits.md#4-expanding-the-record)
at orders $d_1=\lceil TB^3\rceil$ through $\exp(4T)$ and
$d_2=\lceil B^4\rceil$ above. Keep the cell and start residue modulo
$2^H D$ separate, removing tests at primes dividing this modulus.
Each other prime either gives a blank or a hit specifying one
residue and hence every test there. The two model means of hit
counts $n_i$ are $O(TB)$ and $O(B^2)$, respectively.

For clarity, expanding a function bounded by one in subsets of
hits about the blank record and stopping at $d_i$ incurs pointwise
error at most $E_1+E_2+E_1 E_2$ with
$E_i=2^{d_i+1}\binom{n_i}{d_i+1}$, by the alternating binomial sum
in the linked expansion. Each mean $\mathbb E E_i$ is at most
$(2e\,\mathbb E n_i/(d_i+1))^{d_i+1}$, and the groups are independent.
Thus the error majorant has mean $O(e^{-B^3})$. The additional
condition modulo $d$ is independent in the model. For the actual
scan each retained prescription, including those in the majorant,
has rounding error $O(1)$ on a cell by the Chinese remainder theorem.
The total cost before normalization is at most
$$
 M\,2^H D\,\exp\big(O(T^2 B^3+B^4\ln Z+B^5)\big)\le X^{.01}
$$
including absolute coefficients. This proves (2).

We bound the chance that the selected $n$ has no prime in one
of the groups. Split the exponent range $(\gamma,\beta]$ into
pieces $(\beta/2^{j+1},\beta/2^j]$ for $j\ge0$, clipping at
$\gamma$ and omitting empty pieces. If $N_j$ counts the distinct
prime divisors of $n$ in this group and piece, use the bound
$$
 \mathbf1_{\{\text{group absent}\}}
   \le \prod_j\left(\sum_{l=0}^{2j+2}(-1)^l\binom{N_j}{l}\right).
$$
Each factor is a nonnegative upper bound for absence in its piece
by Bonferroni. On expansion each squarefree product occurs at most
once and has exponent at most
$\beta\sum_{j\ge0}(2j+2)2^{-j}=.32$. By (2) the expectation equals
that in the independent model of divisibility probabilities $1/p$
up to
$$
 \ll T\left(X^{.32-.99}+e^{-B^3}\prod_{p\ \mathrm{in\ group}}(1+1/p)\right)
     =o(B^{-10}).
$$
Here $\sum_c\pi_c=1$, so no label count enters the main term.

In the model each piece has reciprocal mass $\mu_j\le1$ eventually
by the same Mertens estimate, uniformly as $X^\gamma\to\infty$.
The mean of its upper bound exceeds its absence probability by
at most $\mu_j^{2j+3}/(2j+3)!$, using the next odd order. Each
absence probability is bounded below by an absolute positive
constant. The product of the factors $1+O(1/(2j+3)!)$ is bounded,
so the total is $\ll\prod_{p\ \mathrm{in\ group}}(1-1/p)\ll\sqrt\gamma$.
This proves the required coverage for both groups.

## 3. Product intervals and retained data

Select the largest prime of each group and write
$n=a p_1p_2$. Set $\tau=e^{-10W}$. Take full grid intervals
$(P_i,(1+\tau)P_i]$ within the band, starting at the lower endpoint.
Require that all band primes of group $i$ dividing $a$ be at most
$P_i$. Thus each $p_i$ occurs once, the representation is unique
and $v=v_2(\varphi(a))+1+b$ for $b=v_2(p_2-1)\ge2$.
Require $b\le b_0=\lceil10B\rceil$. Losing a prime congruent to one
modulo $2^{b_0}$ costs at most
$O(T(\ln X)/2^{b_0})=o(B^{-10})$ even by summing reciprocals over
all integers in this progression above $X^\gamma$.
For a fixed candidate, the loss from
a partial end interval or a repeated prime is $O(\tau+X^{-\gamma})$,
and two primes in the same interval cost at most
$$
 \ll\sum_{X^\gamma<p\le X^\beta}\frac{\tau p+1}{p^2}
 \ll \tau(1+\ln B)+X^{-\gamma}.
$$
These follow by counting multiples, and sum to $o(B^{-10})$ over the
candidates. Only ties involving a selected prime need be discarded.

Require that the full real range from $a\prod_i P_i-c$ to
$a(1+\tau)^2\prod_i P_i-c$ lie in one cell, using half-integral
boundaries including the ends of $I$. Points lost are within
$O(\tau X)$ of some boundary, of total probability
$O(M(\tau+1/X))=o(B^{-10})$. For fixed $a,c$ and retained grid intervals
the restrictions now apply separately to each prime, apart from
the record and the choice of $c$.

Put
$$
 L=\max(J+b_0,H,5),\qquad U=(\mathbb Z/2^L)^\times,\qquad
 x_i=p_i\bmod 2^L,\qquad M_i=\tau P_i/\ln P_i .
$$
The optional extra data in (1) are $a$, both $P_i$, $b$ and
$x_1x_2$ in $U$. Give a single failure symbol on the
discarded set. Throughout the grid,
$$
 D_*=X^{1/B^{18}}=P_i^{o(1)},\qquad
 \tau^{-1}\le P_i^{.04},\qquad 2^L\le P_i^{.02}.                 \tag{3}
$$
In particular $W/(\gamma m)\le1/400$.

## 4. The two prime estimates

For primitive characters $\chi$ of odd conductor $f\le D_*$ define
$$
 A_{i,\chi}(x)=\frac{|U|}{M_i}
   \sum_{\substack{P_i<p\le (1+\tau)P_i\\p\equiv x\bmod 2^L}}
                     \chi(p),\qquad x\in U.
$$
We apply the type restrictions separately. First, pointwise in $x$,
$$
                        \sum_\chi |A_{i,\chi}(x)|^2\ll1.        \tag{4}
$$
Use the [dual sieve inequality (9)](paired-dyadic-bits.md#5-a-large-sieve-on-each-prime-box)
for this fixed $x$. Its dual bounds the unnormalized square sum by
$O(M_i/|U|)$ times the number of primes in the class, itself
$O(M_i/|U|)$ by the same sieve. To check the enlarged two-part in
that proof, the error with $z=P_i^{.05}$ is
$O(z^4D_*^4)=o(M_i/|U|)$ by (3). The same prime upper bound with
modulus $f\le D_*$ is $O(M_i/\varphi(f))$ in any unit class.

Second, for $i=1,2$ we have constants ${b}_{i,\chi}(x\bmod8)$ of bounded size
such that
$$
       A_{i,\chi}(x)=b_{i,\chi}(x\bmod8)+O(e^{-B^3}).                \tag{5}
$$
We take $b_{i,\chi}$ to be the average of $A_{i,\chi}$ in each
class modulo eight, so (4) holds also for these constants.
Use [Thorner and Zaman, Corollary 3.1](https://arxiv.org/pdf/2108.10878v2#page=6)
on each unit class $(x,y)$ modulo $q=2^L f$, where $y$ is the
odd-modulus coordinate. Write $s=(1+\tau)P_i$ and $h=\tau P_i$.
By [their (1.2), (1.3) and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=1)
the main factor satisfies $q^{-1/2}\ll\lambda\le2$, even with an exceptional zero. Thus $q\le P_i^{.03}$ gives
$\lambda h/\varphi(q)\ge s^{.90}$ eventually, sufficient since
$\theta\le32/37$. In their exponential error the denominator is
$$
 \ll \ln(2D_*)+(\ln s)^{3/4}(\ln\ln s)^{3/4}
                  +(\ln s)^{3/7}(\ln\ln s)^{3/7}
 \ll (\ln s)/B^{8}
$$
because $\operatorname{rad}(q)\le2D_*$ and $\ln s\ge(\ln X)/B^{10}$.
After removing $\ln p$ at relative cost $O(\tau/\ln P_i)$, the
prime count in this class is therefore
$$
 \frac{M_i}{|U|\varphi(f)}
 \left(1-\kappa_i\chi_{\rm exc}(x,y)+O(e^{-B^3})\right).
$$
The secondary term is absent or has
$\kappa_i=h^{-1}\int_{s-h}^s z^{\beta_1-1}\,dz$ for the exceptional
real character of this modulus. Its dyadic character depends only
on the class modulo eight since every unit one modulo eight is a
square modulo $2^L$. Multiplying by $\chi(y)$ and summing over
$y$ gives a constant on each class modulo eight up to the claimed
error, uniformly in $f$. Averaging on that class proves (5).

## 5. Centering before the prime sum

Test (1) against any function of the retained data and an output
$u'\bmod 2^J$, bounded by two and centered in $u'$ on the odd
residues at each possible value of the data. Such tests include
centered indicators of arbitrary sets chosen separately at each
record. Extend by zero on inconsistent conditioning data.

Fix $c,a,b$ and grid intervals as in Section 3. Include the
indicator that the selector chooses $c$ in the test. Write $Q$
for the lcm of $D$ and the odd tested primes. For fixed $r=x_1x_2$
the remaining record inputs depend only on $y=p_1p_2\bmod Q$ in
the unit group. Indeed $t=a p_1p_2-c$. Tests at prime divisors
of $a$ are deterministic, and otherwise each possible hit prescribes
one residue of $y$ at its prime. Remove deterministic tests, merge
repetitions and disregard impossible hits.

Keep $y\bmod D$ as a parameter and apply the expansion from Section 2
to the other odd primes, **before** inserting the actual output.
The mean squared error over uniform units $y$ is $O(e^{-B^3})$,
since hit probabilities now use $1/(\ell-1)$ in place of $1/\ell$
at prime $\ell$ and the same orders suffice. Indeed for a group
with hit count $N$, mean $\mu$ and order $d$,
$$
 4^{d+1}\mathbb E\binom{N}{d+1}^2
 \le 4^{d+1}\mathbb E\,4^N\mathbf1_{N>d}
 \le 2^{-d-1}\mathbb E\,32^N\le 2^{-d-1} e^{31\mu}.
$$
The two groups are independent. The pointwise absolute error
majorant from Section 2 is independent of the output and the $x_i$.
Its actual sum over tuples of primes is $O(e^{-B^3}M_1 M_2)$.
In fact every prescription in the majorant uses a product $f$ of
tested primes with
$$
          D\exp(4T(d_1+1)) Z^{d_2+1}\le D_* .
$$
Fixing $p_2$ leaves $p_1$ in a unit class modulo $f$, of size
$O(M_1/\varphi(f))$ by Section 4. There are $O(M_2)$ choices of
$p_2$. This gives the same first-moment factorial bound as in
Section 2 up to an absolute factor.

In the Fourier expansion on the units modulo $Q$ each retained
term factors through a divisor at most $D_*$. Hence only characters
induced by distinct primitive $\chi$ as in Section 4 occur. Their
coefficients satisfy
$$
                  \sum_\chi |F_\chi(r,u')|^2\ll1               \tag{6}
$$
uniformly by Parseval and the mean squared error. Each is still
centered in $u'$ since truncation and Fourier expansion are linear
and do not use the output.

Insert the actual residue
$$
 u'=\frac{\varphi(a)}{2^{v_2(\varphi(a))}}
                    \frac{x_1-1}{2}\frac{x_2-1}{2^b}
                    \pmod{2^J}.
$$
It is well defined on the type restrictions since $L\ge J+b$.
Dividing by $M_1 M_2$, the truncated sum is exactly
$$
 \sum_\chi\mathbb E_{x_1,x_2\in U}\,
 \mathbf1_{v_2(x_1-1)=1}\mathbf1_{v_2(x_2-1)=b}
          F_\chi(x_1x_2,u') A_{1,\chi}(x_1) A_{2,\chi}(x_2)    \tag{7}
$$
with independent uniform inputs and zero integrand off the indicated
types. Replace the two prime weights successively by (5), retaining
the type restrictions. Each replacement costs $O(e^{-B^3})$ in
total, by Cauchy–Schwarz between (6) and (4) for the other prime.
This works pointwise in $x_1,x_2$.

## 6. An exact permutation

Fix $r=x_1x_2$. For admissible $r$ we have $r\equiv3\bmod4$.
Every $x_2=1+2^b z$ with $z$ odd modulo $2^{L-b}$ gives an
admissible $x_1=r/x_2$, and these $z$ are uniform. The residue
$x_2\bmod8$ is fixed by $b\ge2$, hence $x_1\bmod8$ is fixed too.
Thus both replacement weights are constant on this set.
With $d=(r-1)/2$ odd,
$$
       \frac{x_1-1}{2}\frac{x_2-1}{2^b}
              =\frac{z(d-2^{b-1}z)}{1+2^b z}\pmod{2^J}.
$$
At $z,z'$ the difference of the right sides is
$$
 (z-z')\frac{d-2^{b-1}(z+z')-2^{2b-1}zz'}{(1+2^b z)(1+2^b z')}.
$$
The fractional factor is odd. Thus the map permutes the odd
residues modulo $2^J$ and the remaining factor in the output is
a fixed odd unit. This proves exact cancellation of each centered
coefficient after the two replacements in (7). An
[integer check](experiments/paired_odd_resampling.py) enumerates
small cases directly with both type restrictions.

Finally there are at most $4X/(P_1P_2)$ cofactors for fixed
intervals and candidate, counting all cells together. For each
prime the grid satisfies $\sum_P \tau/\ln P\ll 1+\ln B$ by
integration on the logarithmic scale. After division by $|I|$
the errors from all the boxes cost
$O(T b_0(1+\ln B)^2 e^{-B^3})=o(B^{-10})$.
The discarded starts cost $O(\sqrt\gamma)$ once for the bounded
test. Taking the sets of positive conditional excess proves (1).

## 7. What the bits say about proper divisors

Include the primes through $P=m/10$ at each candidate and take
$H\ge J+\lceil B^2\rceil+1$. With probability $1-o(1)$ we have
$v\le B^2$. Indeed the squarefree expansion of
$\prod_{2<p\mid n}2^{v_2(p-1)/4}$, counting multiples by $O(1/d)$
and using the [weighted prime sums](prime-poisson.md#1-weighted-prime-sums),
gives mean $\exp(O(B))$ at each fixed candidate. The power of two
in $n$ has a geometric upper tail. A union bound over $O(T)$
candidates suffices.

For the [original sum](paired-disjoint.md#1-the-statistic),
$$
 V(n)=n\prod_{\substack{p\mid n\\p\le P}}(1-1/p)
                   -\mathbf1_{(n,\Pi)=1}-2^v u .
$$
The first two terms are known modulo $2^{v+J}$ since division by
two loses at most one bit. Thus the bottom $v+1$ bits are fixed,
and the next $J-1$ bits of **the full $V(n)$** are uniform in
the sense of (1). This uses no removal of a divisor from $V$.
For example the corresponding factor $e(V(n)/2^{v+J})$ has
vanishing mean conditional bias for $J\ge2$ and $J,H=o(m)$, even
after any rotation from the retained data.

For the [signed label $2^m A$](paired-dyadic-bits.md#2-one-site-supplies-the-bits)
let $r$ be the minimum recorded score and $k$ the smaller of
the second score and $\lfloor3B\rfloor$. Use the selected site
$n=t+c-j$ attaining $r$ and put $w=j+v$. Here the record cutoff
can use $B=\ln\ln X$ as in that note, changing only bounded
factors in the estimates. With probability $1-o(1)$ the winner
is unique, $w-r=O(\ln B)$ and $k-w\to\infty$ in probability by
the cited score and gap estimates. All other terms vanish modulo
$2^k$ deterministically. Hence
$$
                  2^m A/2^w\equiv-\epsilon_c u\bmod 2^{k-w}.
$$
Apply (1) with $J=\lceil3B\rceil$ and reduce at the recorded
depth after revealing $v$. This reads the entire odd residue of
the signed label up to $k$ in mean conditional total variation.
The [loss of bits at a level defined from $r$ alone](paired-dyadic-bits.md#8-why-some-bits-must-be-lost)
concerns the unrecorded factor $2^{w-r}$, which is now revealed.
The argument preserves the original signs and pairing. It does
not read through the second contributing site or establish a
gap at the ordinary first harmonic.
