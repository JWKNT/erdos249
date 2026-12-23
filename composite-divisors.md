# Removing composite divisors in the affine identities

Put $a_m=\varphi(m)/2$ for $m\ge3$, and let $\gamma$ be Euler's
constant. The leading constant in the [prime-product construction](prime-products.md)
can be reduced from $1$ to
$$
                  c=e^{-\gamma}=0.56145\ldots .
$$
The gain comes from using the full common divisor of a slope and
a shifted offset. Several small primes can supply the same
compression as one large prime.

**Theorem.** Fix $0<\eta<1/2$. For every sufficiently large
integer $d$ there is a nonempty set $\mathcal C$ of distinct pairs
$(A,b)$ with $R\le A\le(1+\eta)R$, $R\ge2$, $0\le b<A-d$,
and signs $y_{A,b}=\pm1$, such that on one fixed progression of
positive integers $n$,
$$
             \sum_{(A,b)\in\mathcal C} y_{A,b}\,a_{An+b+j}=0
                  \qquad (1\le j\le d).                     \tag{1}
$$
The number of terms, largest slope and progression modulus are
each at most
$$
               \exp\big(\exp(c d+O_\eta(\sqrt d\ln d))\big). \tag{2}
$$
On the same progression, any one of the occupied arguments at
shift zero can be made prime $3\bmod4$ with all the other current
$a$-values even, for $\gg X/\ln X$ choices of $n$ in any fixed
interval $[\alpha X,\beta X]$, $0<\alpha<\beta$, as $X\to\infty$.
This last estimate is for fixed $d$ and the chosen construction.

## 1. Slopes and prime products

Take $cd\le T\le d$, to be chosen later. Set
$$
 Z=d^4,\quad I=\lfloor (T-\ln Z)/\ln 2\rfloor,\quad U=2^I Z,
 \quad L=\sqrt d\ln d,\quad Y=e^L,\quad J=\lceil20\ln d\rceil .
$$
In particular $\ln U=T+O(1)$. All estimates through Section 4
are uniform in $T$ in this range.

Let $P$ be the product of the primes in $[Z,U)$. In each band
$[2^i Z,2^{i+1}Z)$, $0\le i<I$, let $N_i$ be the number of
primes and $t_i=\lfloor(1-1/d)N_i\rfloor$. Take as candidate
slopes all divisors of $P$ with exactly $t_i$ primes from each
band. Retain a maximal count $m$ of these in an interval
$[R,(1+\eta)R]$, with $R$ the least retained slope. Call this
set $\mathcal A$. Already the first band gives $\ln R\gg Z$
by the [prime number theorem](https://dlmf.nist.gov/27.12).

For every candidate slope $A$ the missing primes satisfy
$$
 \sum_{\substack{p\mid P\\p\nmid A}}\frac1p
 \le\sum_{i<I}\frac{N_i/d+1}{2^i Z}
 \le\frac2d\sum_{p\mid P}\frac1p+\frac2Z
 \ll\frac{\ln d}{d}.
$$
Use [Mertens' estimates](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf?rev=1548106616#page=2),
in particular
$\prod_{p<t}(1-1/p)=(c/\ln t)(1+O(1/\ln t))$.
With $S_Z=\prod_{p<Z}(1-1/p)^{-1}\asymp\ln Z$, we get
$$
       V_A=\prod_{p\mid A}(1-1/p)
       =\frac{c S_Z}{T}\left(1+O\left(\frac{\ln d}{d}\right)\right).
                                                               \tag{3}
$$
Keeping $S_Z$ exact will avoid needing a small relative error at $Z$.

## 2. The lower tail of the common divisor

For a fixed slope $A$, take independent Bernoulli variables
indexed by its prime divisors, with success probabilities $1/p$.
Let $h$ be the product of the successful primes, including $h=1$
if there are none. We claim
$$
             \Pr(h<Y)\le \frac{c L}{T}+O\left(\frac{\ln d}{d}\right).
                                                               \tag{4}
$$
Indeed its exact probability is
$V_A\sum_{h\mid A,\ h<Y}1/\varphi(h)$. For these $h$,
$h/\varphi(h)\le\exp(O(L/(Z\ln Z)))$ since all prime factors
are at least $Z$ and there are at most $L/\ln Z$ of them.

Write $F(t)$ for the sum of $1/h$ over all positive integers
$h\le t$ with no prime factor below $Z$, setting $F(t)=0$ if
$t<1$. We have the elementary estimate
$$
                        S_Z F(Y)=L+O(S_Z).                 \tag{5}
$$
To see this, let $\mathcal M$ be the set of positive integers
with all prime factors below $Z$, including $1$. Unique
factorization gives
$$
 \sum_{m\in\mathcal M}\frac{F(Y/m)}m
     =\sum_{n\le Y}\frac1n=L+O(1).
$$
For any $m\ge1$,
$$
            (F(Y)-F(Y/m))\sum_{1\le r<Z}\frac1r
                   \le 1+\ln(Zm).
$$
Indeed products $hr$ with $Y/m<h\le Y$ counted on the left
are distinct and lie in $(Y/m,YZ]$. The indicated bound for
their reciprocal sum works also if $m>Y$. Finally
$$
 \sum_{m\in\mathcal M}\frac1m=S_Z,\qquad
 \sum_{m\in\mathcal M}\frac{\ln m}{m}
            =S_Z\sum_{p<Z}\frac{\ln p}{p-1}\ll S_Z\ln Z.
$$
These follow by the Euler product and the prime sum estimate.
Replacing $F(Y/m)$ by $F(Y)$ therefore costs $O(S_Z)$, proving
(5). Combining (3) and (5), with $S_Z\ll\ln d$, proves (4).

Also $\mathbb E\,2^{\omega(h)}=\prod_{p\mid A}(1+1/p)\ll d$,
where $\omega$ counts distinct prime factors. Thus
$\Pr(\omega(h)>J)\ll d^{-10}$. The cap on the number of factors
will control how many different quotient slopes we need.

## 3. Simultaneous conditions on the offsets

For each $A\in\mathcal A$ retain offsets $0\le b<A-d$ with
$$
          (A,b)=1,\qquad h_j=(A,b+j)\ge Y,\qquad
          \omega(h_j)\le J\quad (1\le j\le d).               \tag{6}
$$
We bound the proportion among all residues modulo $A$ from
below, with a relative comparison to independent shifts.

First take $d+1$ independent copies of the product in Section 2,
one for each shift $0,\ldots,d$. Require product $1$ at shift zero
and product at least $Y$ with at most $J$ factors at each other
shift. The probability is at least
$$
  V_A\left(1-\frac{cL}{T}-O\left(\frac{\ln d}{d}\right)\right)^d
   \ \ge\ \exp\left(-\frac{cd}{T}L-O((\ln d)^2)\right),      \tag{7}
$$
using $L^2/d=(\ln d)^2$ and $\ln V_A=O(\ln d)$.
Conditional on these requirements the shifts are still independent.
For each $p\mid A$, the conditional probability of a hit at any
one shift is at most $2/p$, since at zero it is zero and at the
other shifts the individual success probability exceeds $1/2$.
The conditional probability that some prime hits two or more
shifts is therefore $O(d^2\sum_{p\ge Z}p^{-2})=O(d^2/Z)$.

For uniform $b\bmod A$ the patterns at different primes are
independent by the Chinese remainder theorem. A single prime
hits at most one shift, since $p>d$. Compared with the preceding
independent model, the probability ratio for a hit at just one
specified shift is $(1-1/p)^{-d}\ge1$. For no hit the ratio is
$$
               \frac{1-(d+1)/p}{(1-1/p)^{d+1}}
                         \ge \exp(-O(d^2/p^2)).
$$
Thus each pattern with no double hits has actual probability
at least $\exp(-O(d^2/Z))$ times its model probability. Together
with the conditional bound, this preserves (7) with the same
order of error in the exponent. Excluding the last $d$ offsets
costs at most $d/A$, negligible since $\ln A\gg Z$.

Choose a common residue $n_0\bmod 4P$ and retain only columns
with
$$
           (An_0+b,P)=1,\qquad An_0+b\equiv3\pmod4.       \tag{8}
$$
Averaging over the residue, the retention probability for each
column is $\frac14\prod_{p\mid P,\ p\nmid A}(1-1/p)\gg1$,
by (6), oddness of $A$ and the missing-prime estimate. Hence
for some $n_0$ the number of surviving columns is at least
$$
                  mR\exp\left(-\frac{cd}{T}L-O((\ln d)^2)\right).
                                                               \tag{9}
$$

## 4. Counting the quotient labels

Fix this residue class for $n$. For each column and shift $j$,
put $h=h_j$, $D=A/h$ and $k=(b+j)/h$. Then $0\le k<D$,
$Y\le h\le U^J$, and $D\ge3$ for large $d$ since
$\ln R\gg Z$ while $J\ln U=O(d\ln d)$. As $h$ is squarefree,
$$
       a_{An+b+j}=w\,a_{Dn+k},\qquad
       w=\prod_{p\mid h}\left(p-1+\mathbf1_{p\mid Dn_0+k}\right).
                                                               \tag{10}
$$
Each prime in $h$ contributes its own factor regardless of the
others, by the totient formula. The factors are fixed in this
progression since $h\mid P$. Assign the integer label $w$ in
coordinate $(j,D,k)$, with no other nonzero label at shift $j$.

We bound the number of quotient slopes $D$. Fix the counts
$r_i$ of primes deleted from each band and put $r=\sum_i r_i\le J$.
Such a $D$ has exactly $t_i-r_i$ prime factors there. It extends
to a candidate slope in
$\prod_i\binom{N_i-t_i+r_i}{r_i}$ ways. Every extension lies in
$$
                     [2^{-r}R,2^r(1+\eta)R],
$$
because the original deleted product and its replacement differ
by a factor at most $2^r$ in either direction. This interval can
be covered by $O_\eta(1+r)$ intervals of ratio $1+\eta$, each
containing at most $m$ candidate slopes. Any one candidate gives
at most $\prod_i\binom{t_i}{r_i}$ such deletions. Double counting
bounds the number of $D$ for these counts by
$$
       O_\eta((1+r)m)
       \prod_i\frac{\binom{t_i}{r_i}}{\binom{N_i-t_i+r_i}{r_i}}
       \ \le\ O_\eta((1+J)m)d^J ,
$$
since $N_i-t_i\ge N_i/d$ and empty bands contribute $1$.
The number of possible count vectors is at most $(I+1)^J$,
by listing the bands and padding to length $J$. Since $I=O(d)$,
the total number of quotient slopes is $m\exp(O_\eta((\ln d)^2))$
at most.

Each $D\le(1+\eta)R/Y$ admits at most $D$ values of $k$. At a
fixed coordinate a choice of $h$ determines $A=hD,b=hk-j$.
As $1\le w\le h\le U^J$, any subset has label sum at that
coordinate in $[0,U^{2J}]$. The logarithm of the total number
of possible subset label vectors is at most
$$
  d\,m\exp(O_\eta((\ln d)^2))\frac{(1+\eta)R}{Y}
              \ln(1+U^{2J})
          \ \le\ mR\exp(-L+O_\eta((\ln d)^2)).                \tag{11}
$$
Here $\ln(1+U^{2J})=O(d\ln d)$, so this cost is absorbed.

## 5. Choosing the cutoff and forcing odd pairing

Set $T=cd+C_\eta\sqrt d\ln d$ with a sufficiently large fixed
constant $C_\eta$. This lies in $[cd,d]$ eventually, and
$$
               (1-cd/T)L=C_\eta(d/T)(\ln d)^2
                             \ge C_\eta(\ln d)^2.
$$
Thus (9) times $\ln2$ exceeds (11). Two different subsets have
identical label vectors. Subtracting their indicators yields a
nonempty ternary support $\mathcal C$, and (10) proves (1)
throughout the progression. The number of available primitive
columns is at most $\sum_{A\mid P}\varphi(A)=P$. Each slope is
at most $P$ and the progression modulus is $4P$. Since
$\ln P\ll U\le e^T$, this proves (2).

Finally each affine form at shift zero, restricted by
$n=n_0+4Pt$, is a reduced progression by (6) and (8), always
$3\bmod4$. Distinct columns have distinct rational roots since
$(A,b)=1$, so any two forms in $t$ have nonzero cross determinant.
On the stated proportional interval the
[prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html)
gives $\gg X/\ln X$ prime values of the chosen form. Every other
form can have odd normalized totient only at an odd prime power.
Proper powers cost $O(\sqrt X\ln X)$ exceptions per form.
Simultaneous prime values with the chosen form cost
$O(X/(\ln X)^2)$ by the [two-residue sieve](seven.md#1-prime-endpoints-with-even-current-entries).
At every prime except the finitely many dividing the slopes
or the determinant, the two forbidden classes are distinct.
The number of forms is fixed as $X$ grows, so the discarded
parameters are $o(X/\ln X)$. This proves the odd-pairing
assertion without enlarging the progression modulus.
