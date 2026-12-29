# Unweighted joint activation of the actual and Möbius remainder prefixes

At every fixed original trial the large-divisor remainder prefix
and the proper-divisor phase become jointly uniform on their
first active slot, simultaneously for **every** natural cutoff
in the band of [Aggregate Law](paired-intact-aggregate-law.md).
This is a one-start marginal without random coefficients.
The result allows accurate reports on both genuine omissions
and the actual terminal slots. The intervening contribution
is uncontrolled, so equality of the intact actual and omitted
units remains possible.

## 1. Statement

Fix any legal step, gap, row and reference of Aggregate Law.
Average the start $t$ uniformly over $I=[2.56X,2.60X]\cap\mathbb Z$.
Use $e(y)=\exp(2\pi\mathrm i y)$. Let
$m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $M=\sqrt X$,
$.01M\le D\le.011M$, and
$$
 \begin{aligned}
 \mathcal B(T)&=(T^h-1)(T^G-1)(T^{2rh}-T^{ih}),\\
 r_D(n)&=\sum_{d\mid n,\ d>D}\mu(d)n/d,\qquad
 R_D=\mathcal B(T)r_D,\\
 L_{D,K}(t)&=\sum_{v=1}^K2^{-v}R_D(t+v),\\
 A_K(t)&=\sum_{v=1}^K2^{-v}\mathcal B(T)V(t+v)
       =-\sum_{v=1}^K2^{-v}\mathcal B(T)\varphi(t+v).
 \end{aligned}
$$
Here $V,\Pi$ and the original remote depth $L$ are as in
[Disjoint §1](paired-disjoint.md). The last identity
holds exactly by [Disjoint (2)](paired-disjoint.md), since
$\mathcal B$ has two differences of multiples of $h$ which
annihilate the affine function on each class modulo $\Pi$.
In particular $A_K$ is the genuine equal-depth prefix of the
actual odd comparison. The turn $L_{D,K}$ is its signed
large-divisor component up to a minus sign.

For the eight exponents $\nu$ of $\mathcal B$ and slots
$1\le v\le3B$ write $n_{\nu,v}=t+\nu+v$. All addresses are
distinct by legality. Call an address active if
$\nu_2(\varphi(n_{\nu,v}))<v$ and let $N_K$ count the active
ones through depth $K$. Write $s$ for the first active depth.
Put
$$
 \beta=\sqrt{6B/\ln B},\qquad
 \alpha=2B-\beta(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)).
$$
For any fixed $x\in\mathbb R$ and
$K=\lfloor\alpha+\beta x\rfloor$, $\lambda=8e^x$, we have

1. $N_K\Rightarrow{\rm Pois}(\lambda)$. With probability
   $1-o(1)$, $s$ exists below $3B$, its first active
   address is unique, and simultaneously at every address with
   $v\le K$ and at $s$, activity is unchanged if $\varphi$
   is replaced by $r_D$ for **any** $D$ in the band. In fact
   the $r_D(n_{\nu,v})$ all coincide across $D$.
2. Given $N_K=1$, the pair $(A_K,L_{D,K})$ converges modulo
   one to independent Haar turns. Thus for fixed integers
   $(k,l)\ne(0,0)$, uniformly in the trial and cutoff,
   $$
    \limsup |\mathbb E_t e(kL_{D,K}+lA_K)|
                        \le 1-\lambda e^{-\lambda}.
   $$
   At $\lambda=1$ this is $1-1/e$.
3. The pair $(A_s,L_{D,s})$ has the same joint Haar limit
   unconditionally, independent in the limit of
   $(s-\alpha)/\beta$, whose survival function is
   $\exp(-8e^x)$.

### More cutoffs and conditioning

Fix $0<\delta<1/2$. Prescribe $d_0\ge1$ bands $[D_a,2D_a]$
with $X^\delta\le D_a\le X^{1-\delta}$. In each use any
integer cutoff $D'_a$ in the band, even chosen after observing
the outcome. Take word length $w\ge1$ with
$$
          (d_0+1)(w+\ln B)\ln B=o(\beta)
$$
and put $[z]_w=\lfloor2^w\{z\}\rfloor$.
Use either $J=s$, or $J=K$ given $N_K=1$.
Then $[A_J]_w$ is uniform up to $o(1)$ mean conditional
total variation given

* the first active address and the report below,
* the vector $([L_{D'_a,J}]_w)_{a\le d_0}$.

For one band the two words are jointly uniform to the same
accuracy given the address and report. These assertions also
allow rotations computed from the address and report before
taking the words. No additional information about an adaptive
choice of the cutoffs is given.

Set
$$
 R=\lfloor \sqrt m/B^{600}\rfloor,\qquad
 Y=X^{1/B^{1000}},\qquad Z=X^{1/B^{1100}} .
$$
The report includes $\lfloor2^{10R}t/X\rfloor$, the parity
of $t$ and, at the first active argument $n$, the exact
cofactor $u=n/p$ of the largest prime $p\mid n$ in
$(X^{1/B^{1040}},Y]$. Give also $p\bmod8$. Use arbitrary
defaults when the site or prime is missing or ambiguous.
For odd primes one may report individual indicators of
membership of $t$ in prescribed residue classes with bounds
per prime given by
$$
 \begin{array}{c|ccc}
       q & \le m^{10} & (m^{10},2^{10R}] & (2^{10R},Z]\\ \hline
    \text{number} & O(m/B^{1200}) & O(R)& O(B^{10}).
 \end{array}
$$

In particular we can report approximations to **both true
omissions** at the original depths $(L,m)$ and all actual
last $R$ slots at those depths, with summed mean absolute
error $O(2^{-R/2})$ in real turns. Indeed include all hits
of primes through $2^{10R}$ on the last $R$ slots and
first $R$ omitted slots of each column. At such an input $n$
use $\widetilde n(F_{m/10}(n)-F_{2^{10R}}(n))-\chi(n)$
for $V(n)$ in the notation of Disjoint (2), rounding $t$
down by the coarse report in $\widetilde n$.
At every slot through $3m$ we have
$\mathbb E\sum_{q\mid n,\ q>z}1/q\ll1/z$ over primes by
counting multiples. The total weighted approximation error
on these labels is $O(X2^{R-L}2^{-10R})$. The more distant
omitted terms cost $O(X2^{-L-R}/m)=O(2^{-R/2})$ through $3m$
and $O(X2^{-3m})$ beyond, by $V(n)\le n$. This does not
condition on the exact infinite tails.

## 2. Simultaneous factorization across each cutoff band

Use
$$
     Y=X^{1/B^{1000}},\qquad S=n_{\le Y},\qquad b=n/S ,
$$
where $S$ includes full prime powers. For a uniform integer
$n$ in any interval of length $\asymp X$ within $[X,4X]$, off
probability $O(B^{-6})$ we have

* $S\le Y^{B^6}$ and $b$ squarefree with
  $\omega(b)\le 1300\ln B$,
* $b$ has no divisor in $[D_a/Y^{B^6},2D_a]$ for every $a$.

Indeed $\mathbb E\ln S\ll\ln Y$ by summing prime powers
and $\Pr(b\text{ nonsquarefree})\ll1/Y$. For the count use
$$
  \mathbb E 1.3^{\omega(b)}
     \ll\prod_{Y<p\le4X}(1+.3/p)\ll B^{300}
$$
by divisor expansion and $\Pr(d\mid n)\ll1/d$. The tail
bound follows since $1300\ln1.3>340$.

To prove the second bullet subject to the first, choose
$z=.65,\ U=X^{1/B^4}$, and
$f(a)=z^{\#\{Y<p\le U:p\mid a\}}$.
Over $[V,2V]$ with $X^{\delta/2}\le V\le X^{1-\delta/2}$,
the mean of $f$ is $O(B^{-996(1-z)})$. Including the condition of
having no prime factor $\le Y$ gives the same bound times
$1/\ln Y$. Indeed these are avoidance probabilities,
testing primes through $Y$ with probability one when
required and the others independently with probability
$1-z$. Even Bonferroni truncation through $2\lfloor B^2\rfloor$
costs $X^{o(1)}$ integer rounding plus independent model
error $O((CB)^{2\lfloor B^2\rfloor+1}/(2\lfloor B^2\rfloor+1)!)$
in the mean. The products give these bounds by Mertens.

Group possible divisors $d$ of $b$ in a given forbidden
band into $O(B^6\ln Y)$ dyadic intervals. Write $n=du$.
Under the first bullet $f(d)f(u)\ge z^{1300\ln B}$ by
squarefreeness of $b$. Apply the rough bound to $d$ and
ordinary bound to $u$ at reciprocal dyadic scales, using
$X\le du\le4X$. This bounds the probability by
$$
     O\left(B^{6-2\cdot996(1-z)} z^{-1300\ln B}\right)
                                          \ll B^{-100}.
$$
Sum over $d_0\le B$ bands. Thus simultaneously throughout
each band $[D_a,2D_a]$ we have
$$
  r_D(n)=\varphi(S)r_{D_*}(b),\qquad
  \varphi(n)=\varphi(S)\varphi(b),\qquad D_*=\lfloor D_a\rfloor.
                                                               \tag{1}
$$
Indeed the classification of a divisor $d_1d_2$ of $n$,
with $d_1\mid S$ and $d_2\mid b$, depends only on whether
$d_2>D_*$.

## 3. Dyadic orders of mixed combinations

Write $W=\lceil10(w+\log_2 B)\rceil$ and
$E=C(d_0+1)W\ln B$ for a sufficiently large absolute
$C$. For integers $|k_a|,|l|\le 2^W$ require either
$l\ne0$, or $l=0$ with exactly one $k_a\ne0$.
Outside probability $O(B^{-6})$ we have **simultaneously**
$$
  \nu_2\left(\sum_a k_a r_{\lfloor D_a\rfloor}(b)
                    -l\varphi(b)\right)\le E.                 \tag{2}
$$
Use $\nu_2(0)=+\infty$. On the good set of §2 write
$b=p_1\cdots p_r$ in increasing order. The expression inside
$\nu_2$ is
$$
    F_0=\sum_{d\mid b}\mu(d)\left(\sum_a k_a
                           \mathbf1_{d>D_a}-l\right)b/d .
$$
If $l\ne0$, let $F_j$ retain the terms with $p_1,\ldots,p_j$
absent from $d$, dividing by $p_1\cdots p_j$. Then
$F_r=-l$ and $F_{j-1}=p_jF_j+G_j$.
If $l=0$, instead retain the terms with $p_1,\ldots,p_j$
all present in $d$, with no division. Then
$F_r=\pm k_a$ for the sole active coefficient, since
$b>2D_a$, and $F_{j-1}=F_j+p_jG_j$.

Put $T_0=\lceil10^4(d_0+1)W\rceil$.
If (2) fails there must be some $j$ with
$\nu_2(F_j)$ finite and
$\nu_2(F_{j-1})>\nu_2(F_j)+T_0$, by descending from $r$
and using $W+rT_0\le E$. Write $n=p_j u_0$ and fix $u_0,j$.
Varying $p_j$ over its allowed range involves at most
$d_0 2^r$ threshold comparisons, so $F_j,G_j$ are both
constant on each of $O(d_0 2^r)$ intervals. The valuation
jump restricts $p_j$ to at most one odd residue modulo
$2^{T_0}$. Indeed in the second case cancellation requires
$\nu_2(G_j)=\nu_2(F_j)$, and in both cases division by
$2^{\nu_2(F_j)}$ leaves an invertible slope.
Since $4X/u_0\ge Y$ and $T_0=o(\ln Y)$, Brun–Titchmarsh
up to $4X/u_0$ bounds the excluded count per vector by
$$
 \ll d_0(\ln B)2^{1300\ln B}
    \sum_{u_0\le4X/Y}\frac{X}{u_0\,2^{T_0}\ln Y}
    \ll X B^{2000}2^{-T_0}.
$$
Summing over $\le 2^{(W+2)(d_0+1)}$ vectors proves (2).

## 4. The score approximation

Use the set of primes
$m^{10}<q\le Z$ omitting divisors of all nonzero differences
of the addresses. From here on $i$ indexes a site
$(\nu,v)$, with the original reference already fixed. Write
$$
       a_i=\sum_{q\ \mathrm{kept},\ q\mid n_i} \nu_2(q-1).
$$
The scores can be coupled with independent compound Poisson
variables of parameter $B$ and marks of law $2^{-l}$ at
$l\ge1$, with maximum error $O(\ln B)$ except on probability
$O(B^{-C})$ for any fixed $C$, with constants depending on
$C$. More precisely their entire joint law differs from that
of the independent model with intensities
$\lambda_l=\sum_{q\ \mathrm{kept},\nu_2(q-1)=l}1/q$
by $O_C(B^{-C})$ in total variation.

For details, at each retained $q$ there are $O(B)$ distinct
classes, each of probability $1/q$ in the independent prime
model. For any test $F$ of the recorded hits bounded by one,
expand it at the empty set by finite differences on subsets
of the actual hits. The coefficient at size $j$ is bounded
by $2^j$. Truncate before $J=\lceil B^3\rceil$. For $H$
actual hits the error is zero when $H<J$, and otherwise at
most $2\cdot3^J\binom HJ$ by
$\binom Hj\le\binom HJ\binom Jj$ for $j\le J$.
The independent factorial moment is bounded by
$(O(B^2))^J/J!$, and the true one differs by $X^{-1+o(1)}$
by CRT since $(O(B)Z)^J=X^{o(1)}$. The same CRT comparison
for the truncated polynomial applies with the coefficient
bounds. Independent Poisson replacement now costs
$O(B^2\sum_{q>m^{10}}q^{-2})$. Finally by
[weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
$$
        \sum_l2^{l/4}|\lambda_l-B2^{-l}|\ll\ln B .
$$
Omitted difference-primes cost
$O(B^2 m (m^{10})^{-3/4})$ using the log product and
$2^{\nu_2(q-1)/4}\le q^{1/4}$. Couple common Poisson parts
and use the exponential moment at $2^{1/4}$ on the unmatched
marks for the stated maximum error.

Moreover $\nu_2(\varphi(S))=a_i+O(\ln B)$ simultaneously
at all sites with probability $1-o(1)$. Odd omitted primes
through $Y$ have
$\sum 2^{\nu_2(q-1)/4}/q\ll\ln B$ by the same prime sums.
Their total marks at each site have exponential moment
at $2^{1/4}$ bounded by $B^{O(1)}$, by expanding over
squarefree divisors with $\Pr(d\mid n)\ll1/d$. The two-part
has a geometric tail.

Combine with (1)–(2). With probability $1-o(1)$, simultaneously
at all sites, all indicated cutoffs and all listed vectors,
$$
 a_i\le \nu_2\left(\sum_a k_a r_{D'_a}(n_i)-l\varphi(n_i)\right)
      \le a_i+2E.                                              \tag{3}
$$
Mark site $i$ if $a_i<v_i-4E$, where $v_i$ denotes its
slot. Include all score classes in the report by adding
$O(B)$ classes per prime. By
[Poisson Extremes (3),(5)](poisson-extremes.md), through
$K$ the probability that any $a_i$ is within $5E$ of
$v_i$ is $O_x(E/\beta)+o(1)=o(1)$. Thus markings
coincide with all activation tests of (3) through $K$
with probability $1-o(1)$.
The ideal independent model gives a Poisson limit of mean
$\lambda$ for the count by (5) there and maximal probability
$O_x(1/\beta)$. A double marking at any one slot has
probability $o(1)$ even summed through $K$ by independence
and the same bounds. Letting $x$ increase proves the first
claim of §1 and the limiting law of $s$.

## 5. The fine dyadic residue given the report

At any candidate site $i$, take the largest pool prime $p$
from §1. With probability $1-o(1)$ this exists and has
exponent one at **every** site. Indeed the no-hit bound at
one site is $O(B^{-40})$ by even Bonferroni through
$2\lfloor B^2\rfloor$ terms and Mertens as in §2.
Repeated primes cost $o(1)$ even summed over all sites.

**Resampling.** Write $n_i=up$ and $D_2=3\lceil B\rceil$.
On the subprobability law where $p$ exists with exponent
one, keep the report and cofactor for this candidate site.
Replacing $p\bmod2^{D_2}$ by a uniform lift of its
residue modulo eight costs $o(B^{-2})$ in joint total
variation. In this assertion the site is fixed in advance,
and the report includes the score classes for all sites.
The first active site will be selected using the marks
in §6.

Take any test bounded by one in modulus of the report and
fine residue. Holding $u$, the coarse cell of $t$ and all
odd prime records fixed, subtract its mean over the fine
residues in each class modulo eight. Parity of $t$ is fixed
by $u$ since $p$ is odd. Extend the test to unused combinations
of data by zero before centering.

### Truncating the report

At an odd prime $q$ dividing $u$, the answer is constant in
$p$. Otherwise the specified classes for $t$ give classes
for $p$ since $n_i=t+\nu+v=up$. Discard the zero class as
$p>Z$. Treat each prime as contributing no hit or a single
labeled hit, merging repeated classes. Expand as in §4
in each of the three disjoint prime groups of the report.
Truncate before degrees
$$
 J_1=\lceil m/B^{1198}\rceil,\qquad
 J_2=\lceil B^2R\rceil,\qquad J_3=\lceil B^{12}\rceil
$$
respectively. The centered polynomial still has zero mean
over every dyadic class modulo eight, since the expansion
is linear in the test.

For hit counts $H_j$ in the three groups put
$E_j=2\cdot3^{J_j}\binom{H_j}{J_j}$. The truncation error
is bounded by $2(\prod_j(1+E_j)-1)$, by writing each
truncation operator as identity minus its error operator
with norm at most $E_j$ at the indicated record.
We need two bounds.

* On the original uniform $t$ law one may bound $H_j$ by
  the total hit count of the prescribed odd classes before
  removing any constant answers. Their independent uniform
  model means are respectively
  $O(m\ln B/B^{1200}), O(BR), O(B^{11})$ by Mertens.
  In each case with mean $\Lambda_j$ the factorial bound
  $\mathbb E E_j\le 2(3\Lambda_j)^{J_j}/J_j!$ is
  $o(B^{-10})$. Products factor in the model. Transfer to
  the uniform $t$ law costs $X^{-1+o(1)}$ by CRT, since
  the sum of the logarithms of the group endpoints times
  their degree bounds is $O(m/B^{1088})$ and even including
  all labels the number of terms is $X^{o(1)}$.
  Thus the expected error is $o(B^{-10})$, also on the
  specified subprobability law.
* At each fixed $u$ and coarse cell, consider the polynomial
  on the full product of unit groups at the odd report
  primes and modulo $2^{D_2}$. Under uniform measure the
  same bounds on $\Lambda_j$ hold, using $1/(q-1)$ in
  place of $1/q$. Thus the polynomial has $L^1$ norm at
  most three, uniformly. This will bound the character
  coefficients after all terms giving the same character
  are combined.

### The prime estimate

Expand that polynomial in multiplicative characters on
the full product of unit groups. Every coefficient has
modulus at most three. Each monomial involves only the
primes selected in its term and the dyadic residue. Thus
every character with nonzero coefficient has primitive
conductor at most
$$
  2^{D_2}(m^{10})^{J_1}(2^{10R})^{J_2}Z^{J_3}
              \le Q:=X^{1/B^{1080}} .
$$
Its dyadic conductor is greater than eight by centering,
so the character is nonreal. Distinct characters on the
fixed product have distinct primitive inducers. At primes
in the pool their values equal those of the inducers,
since the pool is above all report primes.

Fix $u$ and one dyadic piece $[P,2P]$ of the pool. The
allowed $p$ form an interval of primes, since $up$ must
lie in the given start interval after translation and $p$
must exceed all pool primes dividing $u$. Each coarse
cell of $t$ cuts out a subinterval, and these are disjoint.

Use [Gallagher's estimate as stated by Zaccagnini,
Lemma 6.3](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=14)
with upper parameter $2P$ and conductor bound $Q$.
We have $\exp\sqrt{\ln(2P)}\le Q\le(2P)^{c_3}$ and
$\ln(2P)/\ln Q\gg B^{40}$. In particular for any interval
$\mathcal J\subset[P,2P]$,
$$
 \sum_{\substack{\chi\ \mathrm{primitive\ nonreal}\\
                         \operatorname{cond}\chi\le Q}}
       \left|\sum_{p\in\mathcal J}\chi(p)\right|
       \ll (|\mathcal J|+2P/Q)\exp(-c B^{40}) .                \tag{4}
$$
Indeed no principal or exceptional character is used.
The factor $G(Q)$ there is bounded as in
[Prime Rotation §3](paired-intact-prime-rotation.md).
Partial summation removes the logarithm on the primes,
using the same upper bound for subintervals.

Sum (4) over the $O(2^{10R})$ coarse cells, using
$2^{10R}=o(Q)$ and the uniform coefficient bound.
The cost is $O(P\exp(-cB^{40}))$. There are $O(X/P)$
choices of $u$ and $O(m)$ dyadic pieces. Dividing by
$|I|$ proves the resampling assertion.

## 6. Reading the words

Through $K$ use the unique marked site in case $N_K=1$,
or the first marked site if unique at its depth in the
test with $s\le K$. By §4 these selections can use only
the score classes, up to error $o(1)$ in probability.
The resampling errors sum to $o(1)$ over all $O(B)$ sites.

At the selected site $i$ write $S'=u_{\le Y}$,
$b'=u/S'$. Up to the sign of its coefficient in $\mathcal B$,
the vector of prefix turns agrees modulo one, outside
probability $o(1)$, with
$$
 \frac{(p-1)\varphi(S')}{2^{v_i}}
       \left(-\varphi(b'),(r_{\lfloor D_a\rfloor}(b'))_a\right).
$$
This follows by (1), (3) and $p\nmid u$. For all frequency
vectors $(l,(k_a))$ of §3 the valuation of the combination
of the integer coordinates including the factor
$\varphi(S')$ is at most $v_i-4$ by (3) and the marking
margin. This last condition on $u$ alone can be imposed
before resampling.

Under resampling all these Fourier modes vanish exactly
on each retained record, since $p$ varies in increments
of eight and the remaining dyadic denominator is at
least two. This still holds after the reported rotations.
Smooth each coordinate by independent Fejér noise of order
$2^W$ and density
$$
     2^{-W}\left|\sum_{0\le j<2^W}e(jx)\right|^2 .
$$
By Fourier expansion the smoothed first coordinate is
Haar and independent of all the others. Every other
marginal is Haar as well. The probability smoothing
changes any of the $w$-bit words is bounded by
$$
     O\big((d_0+1)(2^{-W/2}+2^{w-W/2})\big)=o(1).
$$
Indeed the noise exceeds $2^{-W/2}$ with probability
$O(2^{-W/2})$ by geometric summation. A smoothed marginal
lies within that distance of a bin boundary with probability
$O(2^{w-W/2})$.

This proves the word assertion by joint total variation
and the triangle inequality, using $\Pr(N_K=1)\to
\lambda e^{-\lambda}$ to condition in the fixed-depth case.
For the first-site version let $x\to\infty$ after applying
the estimate on $s\le K$. Taking a single band and
$w\to\infty$ sufficiently slowly gives both joint Haar
limits in §1. The claimed harmonic bound follows by the
trivial bound one on the complement of $N_K=1$.
