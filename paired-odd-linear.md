# Linear depth for the odd part at one selected site

For the [prime-divisibility record](paired-odd-resampling.md),
one may take
$$
                          1\le J\le (1-\varepsilon)m            \tag{1}
$$
for every fixed $0<\varepsilon<1$, still with mean conditional total
variation $o(1)$ on the **whole scan**. Here the number of recorded
dyadic input bits is $H=o(m)$ and the number of cells is $\exp(o(m))$.
The true valuation of the selected totient is revealed as before.
When $J$ has linear size we do not reveal the prime product
modulo $2^{J+O(1)}$. Section 6 specifies the extra data allowed.

The idea is to use multiplicative characters of the odd **output**.
Small conductors reduce to the prime progression estimate.
For large conductors a single shifted prime gives power cancellation
by differencing. All remaining large prime factors together absorb
the cost of the output characters by the elementary divisor bound.

## 1. Statement and inputs

Let $t$ run over the same consecutive interval, $c=c(\mathcal R)$
be any one of the allowed selectors, $n=t+c$, $v=v_2(\varphi(n))$
and $u=2^{-v}\varphi(n)$. Use the record from
[Section 1 of the two-prime proof](paired-odd-resampling.md#1-the-conditional-law),
with $H=o(m)$ and $W=\max(T,\ln M)=o(m)$ for $M$ cells. The exponent
in $T=m^{1/2-\epsilon_0}$ can use any fixed $0<\epsilon_0<1/2$,
independently of $\varepsilon$ in (1).

**Theorem.** Throughout (1),
$$
 \mathbb E_{\mathcal R,v}
    d_{\rm TV}\big(\mathcal L(u\bmod 2^J\mid\mathcal R,v),
                       \operatorname{Unif}((\mathbb Z/2^J)^\times)\big)
       =o(1).
$$
This allows checking an arbitrary subset of the odd residues
chosen after observing the data. The estimates are uniform for
fixed $\varepsilon$ and the given record sizes.

We use the [two prime estimates](paired-odd-resampling.md#4-the-two-prime-estimates)
and the [centered record expansion](paired-odd-resampling.md#5-centering-before-the-prime-sum).
In particular, with prime intervals $(P,(1+\tau)P]$,
$P\ge X^\delta$ for fixed $\delta>0$, $\tau=e^{-10W}=X^{-o(1)}$,
odd conductor at most $D_*=X^{1/B^{18}}$ and two-part at most
$P^{.02}$, the normalized prime sum differs by $O(e^{-B^3})$
from its average on each class modulo eight. This follows there
from [Thorner and Zaman, Corollary 3.1](https://arxiv.org/pdf/2108.10878v2#page=6),
including the possible exceptional real character. The sum of
squares over the odd characters at fixed dyadic input is bounded,
as is that of the truncated record coefficients at fixed formal
output. Each bound applies before summing over the individual
dyadic classes.

## 2. A shifted-prime estimate at high conductor

Write $e(x)=\exp(2\pi i x)$ and let $0<\eta<\delta/10$ be fixed.
Take
$$
 X^\delta\le P\le 4X,\qquad \eta m\le j\le m,\qquad
 5\le h_0=o(m),\qquad v_2(y-1)=4.
$$
Let $\rho$ be a primitive character modulo $2^j$ and $\chi$ any
Dirichlet character of odd modulus $f=X^{o(1)}$. There is
$c=c(\delta,\eta)>0$ such that uniformly for every subinterval
$\mathcal I$ of $(P,2P]$,
$$
 \left|\sum_{\substack{p\in\mathcal I\\p\equiv y\bmod 2^{h_0}}}
                  \chi(p)\rho((p-1)/16)\right|\ll P X^{-c}.
                                                               \tag{2}
$$
Here all $p$ are primes. We give details because the available
dyadic conductor can be much larger than $P$.

### A polynomial phase on each progression

For $z\in4\mathbb Z_2$ the convergent series
$\log(1+z)=\sum_{\ell\ge1}(-1)^{\ell-1}z^\ell/\ell$
gives an isomorphism from $1+4\mathbb Z_2$ modulo $2^j$
to the additive multiples of four modulo $2^j$. Indeed the
formal product identity converges here, and the first term alone
has least valuation, giving injectivity and then bijectivity.
Consequently
$$
           \rho(1+z)=e(c_0\log(1+z)/2^j)
$$
for some odd $c_0$, taking the numerator modulo $2^j$.
Primitivity gives oddness by evaluation at $1+2^{j-1}$.

Take $r$ to be the least odd integer above $1000/\delta$. Let $N\ge X^{\delta/7}$
and consider a sum over $n$ in an arbitrary interval of length
at most $2N$ with a prescribed residue modulo $2^{h_0}d$, where
$d=X^{o(1)}$ is odd. Use either of the phases
$$
  \rho((an-1)/16),\qquad
  \rho((an-1)/16)\overline{\rho((a'n-1)/16)} .                 \tag{3}
$$
Here $a,a'$ are odd, and the class ensures every displayed
argument is an odd integer. For the second phase assume
$h_0\le v_2(a-a')<\eta m/2$. Put $s=0$ in the first case and
$s=v_2(a-a')-4$ in the second. Choose
$$
             t=\left\lfloor\frac{j-s}{r+1/2}\right\rfloor,
              \qquad H'=4+t.
$$
In particular $H'>h_0$ for large $X$. Split into residue classes
modulo $2^{H'}d$ writing $n=n_0+2^{H'}d z$. Put
$A=(an_0-1)/16$ and $u=ad/A$, an odd two-adic unit, and
define $A',u'$ similarly when present. Then
$$
 (an-1)/16=A(1+2^t u z),\qquad v_2(u-u')=s
$$
in the two-factor case, by direct subtraction.

Up to a constant phase, the exponent is a polynomial in $z$
modulo one with coefficient at $\ell\ge1$ given by
$$
  \frac{c_0(-1)^{\ell-1}2^{t\ell}}{2^j\ell}
             (u^\ell-(u')^\ell),
$$
omitting the second term for the first phase. Interpret the
two-adic numerator before division by $2^j$ by its residue as
above. The difference in parentheses has valuation at least $s$,
with equality at every odd $\ell$. All terms beyond $r$ vanish,
since $(r+1)t-\log_2(r+1)>j-s$ eventually and
$\ell t-\log_2\ell$ increases. The leading coefficient has
reduced denominator
$$
        Q=2^{j-s-rt},\qquad \log_2 Q=(j-s)/(2r+1)+O(r).
$$
In particular $X^{\eta/(5r+5)}\le Q\le X^{2/r}$ eventually.

Set $L_0=\lceil 3N/(2^{H'}d)\rceil\ge X^{\delta/8}$. The
sum of a degree-$r$ phase on this subinterval, divided by
$L_0$, has absolute value $\ll X^{-c'}$ with $c'>0$ depending
only on $\delta,\eta$. To see this, square the sum and group by
the difference of the two indices. Repeating this and applying
Cauchy over the previous differences gives a bound for its
normalized $2^{r-1}$-st power of
$$
 \ll_r L_0^{-r}\!
   \sum_{|h_i|\le L_0,\ 1\le i<r}
     \min\left(L_0,
       \left\|\frac{a_0 r! h_1\cdots h_{r-1}}{Q}\right\|^{-1}\right),
$$
where $a_0$ is odd and the last linear sum is over an interval.
The proportion of tuples having any $h_i$ divisible by
$2^{\lfloor(\log_2 Q)/(2r)\rfloor}$ is
$\ll_r Q^{-1/(2r)}+L_0^{-1}$. On every other tuple the frequency
is nonintegral since $v_2(r!\prod h_i)<r+(\log_2 Q)/2<\log_2 Q$.
The minimum is then at most $Q$.
This proves the claim, since $Q/L_0$ is power small.
Since $2^{H'}d L_0\ll N$, summing over the subclasses modulo
$2^{H'}d$ proves the bound
$\ll N X^{-c'}$ for either sum in (3), uniformly in the original
interval and residue class.

### From intervals to primes

Use the convolution identity
$$
 \Lambda=\Lambda_{\le V}+\mu_{\le V}*\log
   -\mu_{\le V}*\Lambda_{\le V}*1
   +\mu_{>V}*\Lambda_{>V}*1,\qquad V=X^{\delta/6}.
$$
This follows from $\Lambda*1=\log$ and $\mu*1=\mathbf1_{\{1\}}$.
The first term is absent. In the middle two terms combine the
short factors as $a\le V^2$, with coefficient bounded by
$1+\ln a$, using $\sum_{d\mid a}\Lambda(d)=\ln a$.
For fixed odd $a$, the long variable $n$ has size
$N=P/a\ge X^{2\delta/3}$. The congruence $an\equiv y\bmod 2^{h_0}$
fixes its dyadic class. Split into residues modulo $f$ to fix
$\chi(n)$, and use the first phase of (3) with $d=f$,
using partial summation for the possible factor $\ln n$.
The total is $\ll P X^{-c'+o(1)}$.

For the last term group $\mu_{>V}(a)$ and
$(\Lambda_{>V}*1)(n)$ into dyads $a\asymp A_0$, $n\asymp N$
with $A_0N\asymp P$, $A_0,N\gg V$. Absorb the two $\chi$
factors into the separate weights, bounded by $O(\ln X)$.
Cauchy in $n$ removes its weight and costs $O(N\ln^2 X)$
in the square. On expanding, only odd $a,a'$ congruent modulo
$2^{h_0}$ occur. For each such pair the allowed $n$ form one
dyadic class in one interval, from the intersection of the two
product restrictions. The pairs with $v_2(a-a')\ge\eta m/2$,
including equality $a=a'$, number
$O(A_0+A_0^2 2^{-\eta m/2})$. Bound these trivially.
For all others use the second phase of (3) with $d=1$.
Thus the square in each dyad is
$$
 \ll P^2(\ln X)^4\left(A_0^{-1}+2^{-\eta m/2}+X^{-c'}\right).
$$
Summing dyads leaves a power saving. Removing higher prime powers
costs $O(\sqrt P\,(\ln P)^2)$. Partial summation on the interval
removes the logarithmic weights. This proves (2).

## 3. Exposing the large primes

Fix $\varepsilon$ in (1), put $\beta=\varepsilon/20$, and fix
$0<\delta<\beta$ for now. All estimates below first let $X$ grow
and then let $\delta$ decrease to zero. Keep the two-prime
record and cell assumptions with $H=o(m)$, $D\le Z$ odd, and
$W=\max(T,\ln(\#\text{cells}))=o(m)$.

At the selected site $n=t+c(\mathcal R)$, require two distinguished
primes $p_1,p_2$ of valuations $v_2(p_i-1)=3,4$, respectively,
in $(X^\delta,X^\beta]$, choosing the largest of each type.
The probability of failing this requirement is
$O(1/\ln(\beta/\delta))+o_\delta(1)$. Indeed the transfer of the
selection indicator against divisibility by a prime or pair of
primes in this band is
$$
 \Pr(c(\mathcal R)=c,\ d\mid t+c)
       =\pi_c/d+O(e^{-B^3}/d+X^{-1+o(1)}),
$$
as in the record expansion, with $\sum_c\pi_c=1$. The added
primes exceed $Z$, the number of pairs is $\le X^{2\beta}$,
and no extra factor from the number of possible labels affects
the main terms. Thus the two counts have means
$\mu_i+o(1)$ and variances $\le\mu_i+o(1)$ with
$\mu_i=2^{-v_2(p_i-1)}\ln(\beta/\delta)+o(1)$.

Also require that the full part $a$ of $n$ supported on primes
$\le X^\delta$ satisfy $a\le X^{\varepsilon/4}$. For the part
through $Z$, let $\sigma=1/\ln Z$. At any one candidate the
expected $\sigma$-th power of that part is $O(1)$. Indeed expand
in divisors with nonnegative prime-power coefficients
$p^{j\sigma}-p^{(j-1)\sigma}$, using the bound $O(1/d)$ on
divisibility by $d\le4X$ and summing the Euler product. Its
logarithm is $O(\sum_{p\le Z}\sigma\ln p/p)=O(1)$.
The probability that this part exceeds $X^{\varepsilon/8}$
is $O(\exp(-\varepsilon B^{24}/8))$ per candidate, sufficient
even after a union bound over $O(T)$ sites.

Above $Z$ prime squares cost $O(T/Z)=o(1)$. The expected
logarithmic mass of distinct divisors in $(Z,X^\delta]$ at the
selected site is at most $(\delta+o(1))\ln X$ by the same
single-prime transfer. Thus the total extra probability loss
is $O(\delta/\varepsilon)+o(1)$ by Markov's inequality.

List **all** prime divisors above $X^\delta$ after the first
two, in increasing order. Thus
$$
 n=a\prod_{i=1}^k p_i,\qquad k\le 2/\delta,\qquad
       \prod_{i\ge3}p_i\ge X^{1-\varepsilon/4-2\beta}.
                                                               \tag{4}
$$
Repeated large factors, incomplete grid intervals, same-interval
ties and straddling cell boundaries cost $o(1)$ as in the
resampling argument. Use a grid of ratio $1+\tau$,
$\tau=e^{-10W}$, on each side of $X^\beta$ separately, through
$4X$. Requiring all the selected prime intervals to be distinct
makes the ordering restrictions separate prime weights, including
the maximality of $p_1,p_2$ among their respective types. Write
$P_i$ for the lower endpoints and $M_i=\tau P_i/\ln P_i$.
We may discard any prime with $v_2(p_i-1)\ge\lceil10B\rceil$,
at cost $o(1)$ even on all candidate sites, by summing the
reciprocals of the integers $1\bmod 2^{\lceil10B\rceil}$
above $X^\delta$ through $4X$. Their reciprocal sum is
$O(2^{-\lceil10B\rceil}\ln X)$. Split by the exact valuations
$b_i=v_2(p_i-1)$ in the boxes. The revealed valuation is now
$v_2(\varphi(a))+\sum_i b_i$. All conditions beyond the start
record and the chosen label are separate restrictions on the
cofactor, boxes or individual primes. In particular a tuple
with nonempty support satisfies
$$
               \prod_{i\ne2} P_i\gg X^{1-\varepsilon/4-2\beta}.
                                                               \tag{5}
$$

## 4. Separating the output conductors

For each record and valuation take any test $F$ bounded by two,
centered in the output $u$ on the odd residues modulo $2^J$.
This includes the centered indicator of any set chosen separately
at each record and valuation. Extend by zero at unused conditioning
data before applying either projection. Put
$$
             \eta=\delta/1000,\qquad J_0=\lfloor\eta m\rfloor .
$$
The low part of $F$ is its average over odd residues having the
same reduction modulo $2^{\min(J,J_0)}$. The remaining high part
has zero average on each such class. Multiply each by the
indicator of selecting the current label $c$.

For the low part one only needs the two-prime replacement of
Section 1 on $p_1,p_2$, with all remaining primes held fixed.
Indeed the dyadic group used there has exponent
$\max(H,\min(J,J_0)+4,5)$, hence the total modulus with
$f\le D_*$ is below $P_i^{.03}$ and $\tau=P_i^{-o(1)}$.
With the valuations $3,4$ the two main terms are constant on
their masks. At fixed product $1+8d$ in this group the
variable $z=(p_2-1)/16$ ranges uniformly over the odd classes
at the output depth, and the odd part of $(p_1-1)(p_2-1)$ is
$z(d-2z)/(1+16z)$. The difference quotient has odd numerator
$d-2(z+z')-32zz'$, so this is a permutation. Multiplication by
the fixed remaining odd parts preserves centering. The resulting
bound per tuple of boxes and fixed $a$ is
$$
                         O_\delta\left(e^{-B^3}\prod_i M_i\right).
                                                               \tag{6}
$$
The fixed primes have been summed by the elementary upper count
$O(M_i)$ per box. Only $p_1,p_2$ were averaged in the replacement.

Suppose $J>J_0$ and turn to the high part. Split the primes by
individual unit classes $y_i$ modulo $2^{h_0}$ with
$h_0=\max(H,\lceil10B\rceil+1)=o(m)$. The number of splits
is $X^{o_\delta(1)}$. These classes fix the dyadic input to the
record and all the separate valuation constraints. The cell
has already been fixed by the boxes. For each formal output $u$
expand the remaining record function in the odd prime hits
of the product $\prod_i p_i$ at the usual cutoffs
$\lceil TB^3\rceil,\lceil B^4\rceil$. The odd modulus $D$
is included as a separate residue parameter. The pointwise
truncation majorant is independent of $u$ and of the chosen
dyadic classes. Thus its cost on the actual primes is
$O_\delta(e^{-B^3}\prod_i M_i)$ **before** summing bounds for
the different dyadic classes. This follows by fixing all but
one prime and counting each factorial prescription on the
last prime in a unit class modulo its selected prime product,
as in [the record expansion](paired-dyadic-bits.md#4-expanding-the-record).
All the prime variables exceed every tested prime.

For the truncated function use multiplicative Fourier expansion
on the odd-modulus unit variable and the output unit variable
jointly. Write the expansion as
$$
          \sum_{\chi,\rho} C_{\chi,\rho}
                       \chi\left(\prod_i p_i\right)\rho(u).
$$
Here $\chi$ runs over distinct primitive characters of odd
conductor $\le D_*$, because every retained monomial depends
only on such a modulus. The character $\rho$ runs over the
characters of the odd units modulo $2^J$ of conductor $2^j$
with $J_0<j\le J$. Indeed the high-part centering survives
truncation, which acts only on record variables. The coefficients
depend on the fixed data, including the individual $y_i$.
Their squared sum is $O(1)$ by Parseval and the model squared
truncation bound of Section 1.

Let
$$
 B_i(\chi,\rho)=\frac1{M_i}
     \sum_{\substack{P_i<p\le(1+\tau)P_i\\p\equiv y_i\bmod 2^{h_0}}}
             \chi(p)\rho((p-1)/2^{b_i}).
$$
We use only splits compatible with the fixed valuations and
box restrictions. On the support of the sum the odd output is
$\operatorname{odd}(\varphi(a))\prod_i ((p_i-1)/2^{b_i})$.
Thus the normalized truncated sum is
$$
        \sum_{\chi,\rho} C_{\chi,\rho}
                \rho(\operatorname{odd}(\varphi(a)))\prod_i B_i(\chi,\rho).
$$
By (2), $\sup_{\chi,\rho}|B_2|\ll X^{-c+o(1)}$.
For the remaining factors we claim
$$
                  \sum_{\chi,\rho}\left|\prod_{i\ne2}B_i(\chi,\rho)\right|^2
                        \le X^{o_\delta(1)} .                  \tag{7}
$$

To prove (7) fix $\chi$ and put $P_*=\prod_{i\ne2}P_i$.
A tuple of the remaining primes yields the positive odd integer
$$
                  z=\prod_{i\ne2}((p_i-1)/2^{b_i})\ll_\delta P_* .
$$
For each prescribed $z$ there are at most $X^{o_\delta(1)}$
tuples. Each ordered factorization into the fixed number of
positive factors determines the primes, and the divisor bound
applies. Explicitly the number is at most $\tau_0(z)^k$ with
$\tau_0$ the ordinary divisor function, and
$\tau_0(z)\ll_a z^a$ for every fixed $a>0$ by bounding the
prime-power factors separately. Thus each residue modulo $2^J$
has at most
$$
               (1+P_*/2^J)X^{o_\delta(1)}
                      \ll (P_*/2^J)X^{o_\delta(1)}
$$
tuples by (1) and (5). Expand the square and sum over all
output characters using orthogonality. There are
$O_\delta(P_*)$ choices for one tuple, the above number of
choices for a matching tuple, and an orthogonality factor
at most $2^J$. The normalization is
$\prod_{i\ne2}M_i^2=P_*^2 X^{-o_\delta(1)}$. This proves the
bound at fixed $\chi$. Summation over at most $O(D_*^2)$ odd
characters costs only $X^{o(1)}$, proving (7).

Cauchy with (7) and the coefficient square sum proves
$O_\delta(X^{-c+o_\delta(1)})$ in the normalization even after
summing the dyadic splits. Together with (6) and the truncation
errors this proves the same $O_\delta(e^{-B^3})$ normalized
bound for the full test.

## 5. Summing the estimates

At each possible label and tuple of boxes the cofactor count
is $\le4X/\prod_i P_i$. Since $\sum_P\tau/\ln P=O_\delta(1)$
over the full grid, summation over boxes and cofactors costs
$O_\delta(X)$ in the normalization. There are at most $O(T)$
labels and $O_\delta(B^{2/\delta})$ valuation and factor-count
choices. After dividing by $|I|\asymp X$ these factors leave
$o_\delta(1)$. Restoring the discarded sets gives the bound
$$
        |\mathbb E F|\ll \frac1{\ln(\beta/\delta)}
                     +\frac{\delta}{\varepsilon}+o_\delta(1).
$$
Let $\delta$ decrease to zero. Taking the conditional excess
sets in the centered test proves the desired mean total
variation bound for (1). The result concerns the odd part of
a single totient and makes no assumption about other totients
beyond the specified record.

## 6. Additional data after selection

In the proof with fixed $\delta$ we may also retain $a$, $k$, all
the prime intervals and $b_i$, the product $p_1p_2\bmod 2^{H_1}$
for $H_1=o(m)$, and any prescribed statistic of $(p_i)_{i\ge3}$
with $X^{o(1)}$ values. Use a single failure symbol on discarded
starts. In the low projection enlarge the input exponent to
include $H_1$. All the additional data stay fixed in the
permutation. In the high projection enlarge $h_0$ likewise
and split by the statistic after charging the actual truncation
error. In place of the product in (7), take the normalized sum
over the remaining tuples with this restriction. Its squared
norm has the identical bound since the proof only used an upper
count of matching tuples. The number of possible values is
absorbed by the power saving in (2).

For instance one can specify the first $o(m)$ low bits of each of
the remaining primes at fixed $\delta$. For a version of the
theorem including such data, choose $\delta$ tending to zero
sufficiently slowly by diagonalization, so that the error tends
to zero and the total number of extra prescribed bits is $o(m)$.

The [finite verification](experiments/paired_odd_linear.py)
checks the truncated polynomial phases in Section 2 against the
full logarithm and tests known powers of five. Neither that
calculation nor the theorem gives the joint law of the large
blocks of two neighboring totients. Also, reading $J$ bits of
the proper-divisor sum by subtracting the known affine part as
in [the earlier result](paired-odd-resampling.md#7-what-the-bits-say-about-proper-divisors)
requires knowing roughly $J$ input bits. That deduction alone
is limited here by $H=o(m)$.
