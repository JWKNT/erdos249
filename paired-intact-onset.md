# The first nonintegral totient terms at every start and slot

At a prescribed input of the [original trial](paired-disjoint.md),
the turn $\varphi(z)/2^n$ is zero whenever the totient contains
at least $n$ factors of two. On the other rows we compare the
angle with the uniform law, even after disclosing the exact
number of factors of two and the row modulo $2^n$. The mean
conditional discrepancy, weighted by the proportion of these
rows, tends to zero at **every** physical start and prescribed
slot $n=o(m)$. This includes the transition where the
nonintegral rows first have positive limiting density.

We prove a binary word version. From the surviving digits one can
give away a low word and read a high word, leaving any diverging
number of digits between them. The observations may also include
all the competing prime scores and the data predicting the true
omission in the [activation test](paired-intact-activation.md).
The result concerns one nonlinear input. Several simultaneously
active totients can still interact.

## 1. The words and the observations

Use the [early input notation](paired-intact-early.md).
Write $e(t)=\exp(2\pi i t)$.
Write $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$,
$N=\lfloor X^{.8}\rfloor$, and let $r$ be uniform on
$N\le r<2N$. At any one of the four remote inputs write
$$
 \begin{gathered}
 z=z_*+d_0 r=gW\in[X,5X],\qquad
 g=(z_*,d_0),\quad H=d_0/g=2^{h_0}H_o,\quad
 x=z_*/g,\quad W=x+Hr,\\
 \tau=d_0N/X,\qquad \delta=\varphi(H_o)/H_o .
 \end{gathered}
$$
Here $(x,H)=1$, $d_0=2h=X^{.1/\ln2+o(1)}$ for the step $h$,
$h_0\le3$, and $H_o$ is odd and squarefree. All primes of
$d_0$ are at most $2m^3$. In particular
$\tau=X^{-.055730\ldots+o(1)}$, $\tau/H=gN/X$ and
$\delta^{-1}\ll B$. Put
$$
 \begin{gathered}
 s_g=v_2(\varphi(g)),\quad \sigma=\varphi(g)/2^{s_g},
 \qquad f(w)=\varphi(gw)/\varphi(g),\\
 d=n-s_g,\qquad a=n-v_2(\varphi(z))=d-v_2(f(W)),\qquad
 T=\varphi(z)/2^{v_2(\varphi(z))}.
 \end{gathered}
$$
Thus $T$ is odd and the turn is $T/2^a$ when $a>0$.

Take $1\le n=o(m)$ and $n\le L_0=o(m)$. The record
$\mathcal R$ gives $r\bmod 2^{L_0}$ and the following
odd-prime observations $\mathcal O$.

* Give $r$ modulo any prescribed odd positive integer $D_0$.
* In a fixed number of families indexed by $i$, at each odd
  prime $p\le Y_i$ give the valuations of at most $s_i$
  prescribed integer affine forms of $r$, with arbitrary
  finite caps. The forms may vary with the prime. Take the
  valuation of zero to be infinite before capping.

Assume $Y_i\ge2$ and
$$
            \ln D_0+\sum_i(s_i+B^2)\ln(2Y_i)=o(m).             \tag{1}
$$
Let $\mathcal D=(\mathcal R,v_2(\varphi(z)))$.

**Theorem.** Let $s$ be any positive integer tending to infinity.
For each $a\ge s$ choose nonnegative integers $k_a,b_a$ with
$k_a+b_a\le a-s$, and an arbitrary odd integer $l_a$. Give
also $T\bmod 2^{b_a}$, obtaining $\mathcal D'$. For any
rotation depending on this record let
$$
       U=\left\lfloor 2^{k_a}
          \{l_a\varphi(z)/2^n+\theta(\mathcal D')\}\right\rfloor ,
$$
where braces denote fractional part. Then
$$
 \boxed{\displaystyle
   \mathbb E\,\mathbf1_{a\ge s}
     \left\|\mathcal L(U\mid\mathcal D')
            -\operatorname{Unif}\{0,\ldots,2^{k_a}-1\}
     \right\|_{\rm TV}=o(1).}                                 \tag{2}
$$
Total variation is the supremum over events. The choices off
$a\ge s$ are immaterial. The estimate is uniform along all
sequences in the stated ranges, including all legal gaps,
steps and physical starts. It averages over the disclosed
values, so it need not hold on an individual rare record.

The word in (2) may equally be read from $l_a V(z)/2^n$,
with $T$ still defined from the totient. Indeed by the
[divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
 V(z)=gF_P(g)W-\chi(g)-\varphi(z),\quad
 F_P(g)=\prod_{p\le m/10,\ p\mid g}(1-1/p),\quad
 \chi(g)=\mathbf1_{(g,\prod_{p\le m/10}p)=1}.
$$
The affine term modulo $2^n$ is known from $\mathcal R$.
Absorb it into the rotation and change the sign of $l_a$.

We prove (2) in §§3–10. The two main cases depend on the
largest prime factor of $W$. In the first, we use a positive
enlargement as in the [twisted estimate](paired-intact-twisted.md).
We retain the prime densities in both factors, and average
the dyadic labels of just two marked primes on one side.
In the second, the cofactor of a very large prime supplies
two useful residues. We keep one convolution variable common
across the cofactors and apply a sieve with relative error.
In both cases it is important to sum over exact valuations
without a loss growing with $m$.

## 2. Activation and the four competing inputs

Put $Z=X^{1/B^5}$. At an input $z$ define the score
$$
             S_z=\sum_{m^{10}<p\le Z,\ p\mid z}v_2(p-1)
$$
over primes. Uniformly,
$$
 0\le v_2(f(W))-S_z=o_{\Pr}(B^{1/4}),\qquad
          \frac{v_2(f(W))-2B}{\sqrt{6B}}
                           \ \Longrightarrow\ \mathcal N(0,1).
                                                               \tag{3}
$$
Indeed all score primes are coprime to $d_0$, so each hit
contributes its full mark. The score has the asserted normal
limit by [the score calculation](paired-intact-slot-word.md#2-the-score-and-the-fourier-test).
The valuation of $W$ at two has a geometric tail up to
rounding if $H$ is odd, and otherwise vanishes. The other
odd primes through $X^{.3}$ contribute in expectation at
most $O(\ln B)$ by [the weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
with rounding cost $O(m X^{.3}/N)$. Odd primes already in
$g$ supply no new powers of two.

For a fixed positive integer $T_0$ the probability of any
prime $p>X^{.3}$ in $W$ with $v_2(p-1)>T_0$ is $O(2^{-T_0})$
for sufficiently large $X$. Write $W=up$, so $u\le5X^{.7}/g$.
For fixed $u$ the prime is in one class modulo $H_o2^{T_0}$
and an interval of length $O(HN/u)$. Enlarge to this nominal
length, which divided by the modulus is $\gg X^{.09}$.
Brun–Titchmarsh bounds the count by
$O(N/(u m\delta 2^{T_0}))$. We use repeatedly
$$
           \sum_{u\le5X,\ (u,H_o)=1}\frac1u\ll m\delta         \tag{4}
$$
by the Euler product through $5X$ and Mertens. There are
at most four such large prime factors. This proves (3).

Consequently $\Pr(0<a\le o(\sqrt B))=o(1)$ uniformly by
continuity of the normal limit. If
$d=2B+y\sqrt{6B}+o(\sqrt B)$ with $y$ fixed, the proportion
of nonintegral turns is $\Phi(y)+o(1)$, with $\Phi$ the
standard normal distribution function. These statements
apply for every start, including when $s_g$ shifts the
transition appreciably.

**Conditional angles.** On $a>0$ the mean conditional arc
discrepancy of $\varphi(z)/2^n$ given $\mathcal D$, weighted
by $\mathbf1_{a>0}$, is $o(1)$. Indeed choose
$s=\lceil B^{1/4}\rceil$ in (2), take $k_a=s$ on $a\ge2s$
and give no low bits. Unions of bins approximate every arc
from either side with measure error $O(2^{-s})$, and the
remaining positive $a$ have probability $o(1)$ by (3).
This also works for any odd multiplier depending on $a$.
In particular
$$
     \mathbb E\,\mathbf1_{a>0}
       \left|\mathbb E[e(l\varphi(z)/2^n)\mid\mathcal D]\right|
                                  =o(1)                      \tag{5}
$$
for every fixed nonzero $l$, and uniformly for all odd $l$.
The same conclusions hold with $V(z)$ in the angle.

**One common slot.** In the [activation test](paired-intact-activation.md#2-when-a-totient-term-can-contribute)
fix the start $t$ and any slot $j=o(m)$. Write
$$
 z_{uv}=t+(2r+u)h+vG+j,\qquad
 W_j=e\left(2^{-j}\sum_{u,v=0}^1(-1)^{u+v}\varphi(z_{uv})\right).
$$
For each input let $s_{uv}=v_2(\varphi((z_{uv},d_0)))$.
Call it active when $S_{z_{uv}}<j-s_{uv}$. On its complement
the corresponding turn is integral. By (3) this condition
differs from actual nonintegrality on $o(1)$ of the rows.
The four active indicators have the law of independent
Bernoulli variables up to $o(1)$ in total variation, with
parameters
$$
                p_{uv}=\Phi((j-s_{uv}-2B)/\sqrt{6B}).
$$
The same holds jointly for any bounded number of distinct
slots by the [joint score law](paired-intact-activation.md#2-when-a-totient-term-can-contribute)
and uniform convergence to a continuous distribution function.

Include all score-prime hits at these and any $O(B^2)$
competing inputs in $\mathcal R$. Condition (1) allows
this many labels through $Z$. Include also all hits through
$m^4$ at the first $\lceil5\log_2 m\rceil$ omitted positions
in the four remote columns. The latter data determine the
true omitted turn $U_i=A_i^\varnothing-F_i^\varnothing$
at either reference to $o(1)$ uniformly, by
[the incoming label estimate](paired-intact-activation.md#2-when-a-totient-term-can-contribute).
Here $A_i^\varnothing$ and $F_i^\varnothing$ are the actual
finite and complete comparisons. In particular multiplication
by $e(lU_i)$ for fixed $l$ is allowed in (5) up to $o(1)$.

Let $E_1$ denote the event of exactly one active input.
Then
$$
           \mathbb E\,\mathbf1_{E_1}
                |\mathbb E[W_j^l\mid\mathcal R]|=o(1)
                        \qquad(l\ne0\text{ fixed}).           \tag{6}
$$
Indeed split according to the unique active input, apply
(5) there and use conditional Jensen. The other three turns
are integral. Thus the type-one conclusion of the activation
test holds at the prescribed start and slot with these
corrected scores. The probabilities need not be identical
at all four inputs.

For example, let $a_0,a_1,a_2$ be the probabilities of zero,
one and at least two successes for the four independent
variables above. Then
$$
 \begin{aligned}
       |\mathbb E W_j| &\le 1-a_1+o(1),\\
       |\mathbb E e(U_i)W_j| &\le \rho a_0+a_2+o(1),
             \qquad \rho=\exp(-1/(8\ln2)).
 \end{aligned}
$$
For the second inequality the zero-active event factors
from the omission to $o(1)$ by the disjoint prime ranges
and the joint residue approximation in the score proof.
Use the [true omission mean](paired-poisson.md#1-statements)
and the [reference tail estimate](paired-disjoint.md#2-disjointness-and-exact-cancellation).
The case of two or more active inputs costs its full mass.

## 3. A Fourier test and two elementary estimates

Increase $L_0$ to at least $n+\lceil B\rceil$ if necessary.
Proving the result with extra information suffices by
conditional Jensen. Put $M=2^{L_0+3}=X^{o(1)}$. Set the
test to zero at unused formal records. If $d<s$ the event
in (2) is empty, so assume $d\ge s$.

For each value of $\mathcal D'$ take any union of the rotated word
intervals in (2). Enlarge both ends of each interval by
$2^{-k_a-s/6}$ and convolve the indicator of the enlarged
union with the Fejér kernel of degree
$M_a=\lceil2^{k_a+s/3}\rceil$. This is at least
$1-O(2^{-s/6})$ on the original union by the kernel tail
bound, and its integral exceeds the original measure by at
most $O(2^{-s/6})$. Subtract its integral. It suffices to
show the resulting centered test has mean $o(1)$ on
$a\ge s$. Indeed the maximizing union can be chosen separately
on each record, giving expected total variation.

At each such $a$ put $q=2^a$. Expand simultaneously in
the angle and the disclosed low word of $T$. This gives
$$
         G_a(\mathcal R,T)=\sum_{\nu\in I_a}
                       c_\nu(\mathcal R)e(\nu T/q),\qquad
               \sum_{\nu\in I_a}|c_\nu(\mathcal R)|^2\le1.    \tag{7}
$$
The test has modulus at most one on all substituted data.
The coefficient bound is Parseval in both variables.
The frequencies modulo $q$ are
$$
     \nu=l_a i+j' q/2^{b_a},\quad
        0<|i|\le M_a,\quad 0\le j'<2^{b_a}.
$$
They are distinct since $l_a$ is odd and $2M_a<q/2^{b_a}$
eventually. None is zero and $v_2(\nu)=v_2(i)$.
The useful frequency bound is
$$
 \mathcal E=\sup_{a\ge s}\ \max_{h'\ge0}
     \sum_{\nu\in I_a,\ v_2(\nu)=h'}\frac{(\nu,q)}q
                \ll \sup_{a\ge s}M_a 2^{b_a}/q
                \ll 2^{-2s/3}.                               \tag{8}
$$
The supremum is over possible values of $a$, and we take
the test to be zero elsewhere. We use the maximum over
valuations to keep the bound independent of the word length.

**Odd records.** By [the block expansion](paired-intact-slot-word.md#3-odd-records-and-rough-integers),
a bounded test of any records in (1) evaluated along
an integer affine substitution admits an expansion into
residue indicators of odd moduli $X^{o(1)}$ with total
absolute coefficient cost $X^{o(1)}$. Its pointwise error
is bounded by a common positive majorant independent of
the test and any additional parameters held fixed.
For each moment through four the majorant costs
$e^{-\Omega(B^2)}$ in the model of a uniform residue
on a common odd period, and
$T' e^{-\Omega(B^2)}+X^{o(1)}$ summed over an interval
of $T'$ indices. The subpower costs follow from (1)
in the complexity bound of that proof. One may combine
a fixed number of records and invert powers of two in
their odd coordinates. The common period itself can be
large. All its prime factors are below $X^\alpha$ for
any fixed $\alpha>0$ at sufficiently large scales.

**Two marked factors.** If $p_i\equiv3\bmod4$, put
$y_i=(p_i-1)/2$ for $i=1,2$. With one prime $3\bmod8$
and the other $7\bmod8$, $v_2(y_1-y_2)=1$.
For any power of two $K$, fixing $y_1 y_2\bmod K$ and
$p_1p_2\bmod K$ leaves $O(1)$ possible ordered pairs
$(y_1,y_2)\bmod K$. Indeed $p_1p_2=1+2(y_1+y_2)+4y_1y_2$
fixes the sum modulo $K/2$ when $K\ge2$. For each lift
of the sum modulo $K$ with a solution $y_1,y_2$, any
possible first component $c$ satisfies
$(c-y_1)(c-y_2)=0\bmod K$. Thus $c$ lies in one of
two classes modulo $K/2$, and the sum determines the
other component. The argument applies equally to integer
substitutes in the indicated residue classes.

## 4. Separating the factors

Fix $0<\eta<.002$, $\alpha=\eta^2$, and call a prime
marked if $X^\alpha<p\le X^\eta$ and $p\equiv3\bmod4$.
Require two marked primes of each class $3,7\bmod8$ and
no repeated prime above $X^\alpha$. For each class the
mean number tends to $\tfrac14\ln(1/\eta)$ by reciprocal
prime summation and the variance is at most the mean
plus $o(1)$ by CRT, with pair rounding $O(X^{2\eta}/N)$.
The square cost is $O(X^{-\alpha}+\sqrt X/N)$. Thus the
limsup loss is $O(1/\ln(1/\eta))$. Also discard
$v_2(W)>T_0$ for large fixed $T_0$, and $v_2(f(W))>3B$
by (3), at cost $O(2^{-T_0})+o(1)$. All preliminary
exclusions are made on the bounded test (7).

Reserve the case $P^+(W)>X^{.735}/g^3$ for §§8–10, where
$P^+$ denotes the largest prime factor. In the other case
use [the separated factorization](paired-intact-early.md#4-two-medium-primes-and-a-separated-factorization)
with the following choices. Give primes above $X^\alpha$
one of $K_0$ colors. Some coloring has repeated colors
on distinct prime divisors of only $O(\alpha^{-2}/K_0)$
of the rows, by independent uniform coloring and the
$O(1/\alpha)$ bound on their number. Discard these rows.

Choose the first marked prime by color for the factor $v$,
leaving at least one of each class for the factor $u$.
Use the first of each class remaining as the two designated
primes of $u$. Independently, order the primes above $X^\eta$
in $W$ with those above $X^{.25}$ first and by color within
each range. Take the shortest initial segment with product
at least $X^{.25}$. Failure costs $O(\eta)+o(1)$, since
then the part through $X^\eta$ exceeds $X^{.1}$ and its
expected log is at most $(\eta+o(1))\ln X$ by the prime
power sum in the cited proof. Multiply this product by
the designated prime of $v$, and put $u=W/v$. Thus
$$
       v\ge X^{.25},\qquad u\gg X^{.265-\eta},\qquad
       (gu,v)=1,\qquad f(W)=f(u)\varphi(v).
$$
Indeed a single prime above $X^{.25}$ is bounded by the
largest-prime cutoff. Otherwise the initial product is
at most $X^{.5}$. All prime factors of $v$ exceed $X^\alpha$.

Specify the colors present, each one's category and the
last color taken in the initial segment. This costs a
bounded number of patterns at fixed $\eta,K_0$. In each
pattern require exactly the assigned simple colored primes
on each side and impose the largest-prime cutoff on both.
On $v$ forbid all other primes and check both the crossing
and its failure before the last prime. These are separate
conditions. Split by
$$
 e_0=v_2(u)\le T_0,\qquad f_1=v_2(f(u)),\quad
 f_2=v_2(\varphi(v)),\qquad f_1+f_2=d-a\le3B .
$$
The sum over $f_1,f_2$ must retain their actual masses.

In a dyadic range $A\le u<2A$ put $A'=X/(gA)$ so
$v\asymp A'$. Divide the $u$ range into intervals of ratio
$1+\xi\tau$, $0<\xi<.1$ fixed. For each retain the common
$v$ interval putting every product in the physical interval
of $W$. Omitted products lie within $O(\xi\tau X/g)$ of
a physical endpoint, costing $O(\xi+1/N)$ in total by
uniqueness. The remaining joint condition is
$uv\equiv x\bmod H$. A cell $C$ consists of one narrow
interval and one compatible pair of unit classes modulo
$H$. The classes match bijectively. Put
$$
             T_1=\tau A/H,\qquad T_2=\tau A'/H .
$$
The two progression lengths are $O(T_1),O(T_2)$ and both
nominal lengths are at least $X^{.049}$ eventually.
Each $v$ belongs to $O_\xi(1)$ cells since its possible
$u$ interval has relative length $O(\tau)$. There are
$O_\xi(\varphi(H_o)/\tau)$ cells and $\tau AA'/H=N$.

## 5. Sums over integer substitutes for the marked primes

Let $[P',2P')$ be a dyadic interval meeting the marked
range. Take the [Selberg square](paired-intact-activation.md#8-a-positive-upper-sieve-and-the-common-records)
$S(t)=(\sum_{j\mid t}\lambda_j)^2$ with indices
$j\le X^{\alpha/100}$ squarefree and coprime to $2H_o$.
We use $\lambda_1=1$, $|\lambda_j|\le1$, and
$$
       \sum_{j,k}\lambda_j\lambda_k/[j,k]
        =\left(\sum_{j\le X^{\alpha/100},\ (j,2H_o)=1}
                      \mu^2(j)/\varphi(j)\right)^{-1}
        \ll_\eta \frac1{m\delta} .                            \tag{9}
$$
Here $[j,k]$ denotes the least common multiple. The full
denominator without coprimality dominates the harmonic
sum up to the cutoff by grouping integers by radical.
Imposing coprimality loses at most $2/\delta$. The square
is nonnegative and equals one on the marked primes.

For a divisor $H_1$ of $H_o$ take $\chi\bmod H_1$ a
multiplicative character. Let $V_2(t)$ be bounded by one
with period a power of two $X^{o(1)}$ and $V_o(t)$ bounded
by one with odd period $X^{o(1)}$ coprime to $H_1$. Put
$$
   P_\chi(\lambda)=
       \sum_{P'\le t<2P'}S(t)\chi(t)V_2(t)V_o(t)t^{i\lambda}.
$$
For $|\lambda|\le X^{.06}$ we need the following estimates
with $c>0$ depending only on $\eta$.

* If $V_2$ has period mean zero then
  $|P_\chi(\lambda)|\ll_\eta P'X^{-c}$.
* For $H_1=H_o$, $V_o=1$, we have
  $$
   |P_\chi(\lambda)|\ll_\eta P'
       \left(X^{-c}+\frac{\mathbf1_{\chi=1}}{m(1+|\lambda|)}
                         |\operatorname{mean} V_2|\right).    \tag{10}
  $$

Here are the details extending
[the short character sum](paired-intact-early.md#2-a-short-sum-for-a-marked-factor).
Expand the square and set $t=[j,k]y$. The length parameter
$U=P'/[j,k]$ is $\gg X^{.98\alpha}$ and the combined weight
on $y$ besides $\chi(y)y^{i\lambda}$ has subpower period
coprime to $H_1$. For conductor of $\chi$ above
$X^{\alpha/20}$ use the large-conductor argument there
with lower exponent $\alpha/2$. It removes this combined
weight as a single period in the differencing. The remaining
character on a factor of the conductor between $X^{\alpha/200}$
and $X^{\alpha/100}$ gives a fixed power saving at
$\lambda=0$ by the complete character bound there. Partial
summation retains a power saving through $|\lambda|\le X^\zeta$
for sufficiently small fixed $\zeta>0$. For larger $\lambda$
the last part of that proof applies for every conductor,
removing all periodic weights before the first derivative
test. A saving $O_\eta(U X^{-c_1})$ here suffices since
$\sum_{j,k}1/[j,k]\ll m^3$ by grouping by the gcd.

For smaller conductor and $|\lambda|\le X^\zeta$ impose
the other unit conditions by inclusion and exclusion over
the remaining prime factors of $H_1$. In $y$ divided by
such a divisor the period is at most $X^{\alpha/20+o(1)}$.
Approximation by the period mean times the integral costs
at most this times $O(1+|\lambda|)$ by partial summation.
There are $X^{o(1)}$ divisors and at most $X^{\alpha/50}$
choices of $j,k$, so the total error saves a power.
The period mean vanishes for nonprincipal $\chi$ or
mean-zero $V_2$, since the substitutions are odd and
the periods are coprime. In the principal case of (10)
the summed main term equals
$$
    \delta\operatorname{mean}(V_2)
         \sum_{j,k}\frac{\lambda_j\lambda_k}{[j,k]}
                 \int_{P'}^{2P'}t^{i\lambda}\,dt .
$$
Use (9) and the integral bound $O(P'/(1+|\lambda|))$.
This gives the stated $1/m$ factor.

### Summation over classes and narrow intervals

Use the nonnegative kernel
$$
   R=\lfloor1/\tau\rfloor,\qquad
   K_R(y)=\sum_{|j|<R}\omega_j e(jy),\qquad
             \omega_j=(1-|j|/R)/R,\quad \lambda_j=2\pi j/C_0 .
$$
It is at least $4/\pi^2$ for $|y|\le1/(2R)$.
Take $C_0$ a sufficiently large fixed constant in its
applications to log ratios below. All $|\lambda_j|\le X^{.06}$.

For any cofactor sum $C_\chi(\lambda)=\sum_{b\asymp Y_0}
c_b\chi(b)b^{i\lambda}$ with $|c_b|\le1$ and
$Y_0\gg X^{.245-o(1)}$,
$$
          \mathbb E_{\chi\bmod H_1}\sum_j\omega_j
                |C_\chi(\lambda_j)|^2\ll \tau Y_0^2/H_1 .     \tag{11}
$$
Indeed orthogonality leaves pairs congruent modulo $H_1$,
with weight $K_R(\ln(b/b')/C_0)$ bounded off the diagonal
by $O(\min(1,(Y_0/(R|b-b'|))^2))$. Sum over multiples of
$H_1$, using $R H_1\ll X^{.2+o(1)}\ll Y_0$ and taking
$C_0$ large enough to keep the kernel arguments in
$[-1/2,1/2]$ on the comparable range.

We will also sum over the narrow intervals of §4. Let
$u_C$ be the center of the interval in a cell $C$, using
the full interval center at a partial end. Suppose
$H_o/H_1=X^{o(1)}$, $c_C$ is the first class reduced
modulo $H_1$, and $P_1,P_2$ are marked dyadic scales
with $Y_0=A/(2^{e_0}P_1P_2)$. If
$|D_{\chi,j}|\le P_1P_2 X^{-c}$ for some $c>0$, then
$$
 \sum_C\left|
  \mathbb E_{\chi\bmod H_1}\overline{\chi(c_C)}
       \sum_j\omega_j e(-j\ln(u_C)/C_0)
                      C_\chi(\lambda_j)D_{\chi,j}
        \right|\ll A X^{-c+o(1)} .                            \tag{12}
$$
All coefficients besides the displayed class and center
dependence are common across cells. Sum the squares over
classes by Parseval, at repetition cost $X^{o(1)}$. The
centers $\ln(u_C)/C_0$ have spacing $\gg_\xi1/R$ modulo
one within the dyad. Thus evaluating a sum of frequencies
$|j|<R$ there costs $O_\xi(R\ln(2R))$ in squared norm,
by bounding the Gram row sums with geometric sums ordered
by distance. Use $\omega_j^2\le\omega_j/R$ and (11).
The sum of squares is $\ll X^{-2c+o(1)}\tau A^2/H$.
Cauchy over the $O_\xi(H/\tau)$ cells proves (12).

## 6. The first mass and the second collision count

Fix a dyadic range, color pattern and $e_0,f_1,f_2$ in
the separated case. Write $q=2^{d-f_1-f_2}$ and take
only $a=d-f_1-f_2\ge s$. We need two estimates with
summable dependence on $f_1,f_2$.

### First factors

For the two designated primes of $u$ choose dyads
$[P_i,2P_i)$ and write
$$
        u=2^{e_0}b t_1t_2,\qquad Y_0=A/(2^{e_0}P_1P_2).
$$
Allow all odd $b\asymp Y_0$ coprime to $H_o$ with
$v_2(f(2^{e_0}b))=f_1-2$, in a fixed comparable range
covering all possibilities. Write $N_{f_1}$ for their
count at this dyad pair. Replace each of the two primes
by integers $t_i\equiv3\bmod4$ in its dyad with weight
$S(t_i)$, requiring units at $H_o$. Sum all these
weights over both dyads, retaining $u$ in the first class
modulo $H_o$ and giving the product the extra weight
$K_R(\ln(u/u_C)/C_0)$. Call the mass $\mu_C$. It bounds
the original count of first factors in the cell up to
a constant, because the marked primes are simple, the
square weights equal one there, and the kernel is bounded
below on the interval. The enlarged products have
$u\asymp A$ and the kernel arguments have modulus below
$1/2$. At any fixed product the kernel sum over interval
centers is $O_\xi(1)$ by spacing and quadratic decay.

Put
$$
          p_{f_1}=\frac1{\delta A}
              \sum_{P_1,P_2}\frac{P_1P_2}{m^2}N_{f_1}.
$$
Then $\sum_{f_1}p_{f_1}\ll1$. The cofactor sets are
disjoint over valuations and the full count of units
at $H_o$ in their range is $O(\delta Y_0)$ by inclusion
and exclusion with $X^{o(1)}$ rounding. There are $O(m^2)$
dyad pairs. For some $c>0$ we have
$$
      \mu_C\ll T_1 p_{f_1}+r_C,\qquad
            r_C\ge0,\qquad \sum_C r_C\ll A X^{-c}.             \tag{13}
$$
Indeed expand the odd class by characters and the kernel
by its frequencies as in (12). The cofactor sum has the
required length since $Y_0\gg X^{.245-o(1)}$. The constant
$2^{e_0}$ in $u$ gives only unit factors in the transform.
The marked sums satisfy (10) with
$V_2(t)=\mathbf1_{t\equiv3\bmod4}$. For principal $\chi$
on indices where both sums are bounded by a sufficiently
large constant times $P_i/(m(1+|j|))$, sum absolutely using
$\sum_j\omega_j/(1+|j|)^2\ll\tau$. This costs
$$
         O\left(\frac{\tau}{\varphi(H_o)}
                 \sum_{P_1,P_2} N_{f_1}P_1P_2/m^2\right)
                             \ll T_1 p_{f_1}.
$$
At every other index at least one marked sum saves a
power by (10). Apply (12) to the product of the two sums
on those indices, zero elsewhere, and sum the dyad pairs.
This proves (13). In particular $\sum_C\mu_C\ll A$.

### Second factors

Put $V_v=\varphi(v)/2^{f_2}$. Let $E_C$ count ordered
pairs of second factors in the cell with $V_v=V_{v'}\bmod q$.
Write $v=b' t$ with $t$ the designated marked prime in
a dyad $[P',2P')$ and $b'\asymp A'/P'$. Enlarge the
cofactor range as before but **retain** roughness through
$X^\alpha$, meaning no prime divisor through that cutoff.
Require $v_2(\varphi(b'))=f_2-1$. With $N'_{f_2}$ the
count at this marked dyad, put
$$
             p'_{f_2}=\frac m{A'}
                        \sum_{P'}\frac{P'}m N'_{f_2}.
$$
Then $\sum_{f_2} p'_{f_2}\ll_\eta1$. Indeed the cofactor
sets are disjoint over valuations, and the rough cofactor
count is $O_\eta(A'/(mP'))$ by
[the elementary upper sieve](paired-intact-slot-rank.md#5-spectral-norm-and-rank-on-a-box).
There are $O(m)$ marked dyads. We claim
$$
       \sum_C E_C\ll
          \frac{\tau (A')^2}{\varphi(H_o) q\,m^2}
                         \big((p'_{f_2})^2+X^{-c}\big)         \tag{14}
$$
for some $c>0$.

Use the triangle inequality on the Euclidean norm of the
counts indexed by cell and residue $V_v\bmod q$ to sum
over the marked dyads. In one dyad replace both marked
primes in the pair count by integers $t\equiv3\bmod4$
with the weights $S(t)$ and use the surrogate
$$
          V_v=\frac{\varphi(b')}{2^{f_2-1}}\frac{t-1}2 .
$$
This gives a positive enlargement. A counted pair is
congruent modulo $H_o$ and has $|\ln(v/v')|\ll\tau$,
with multiplicity $O_\xi(1)$ in cells. Majorize the
closeness by a constant times $K_R(\ln(v/v')/C_0)$.
Character orthogonality bounds the squared norm by a
constant times
$$
       \mathbb E_{\chi\bmod H_o,\ \psi\bmod q}
           \sum_j\omega_j |C_{\chi,\psi}(\lambda_j)|^2
                                      |P_{\chi,\psi}(\lambda_j)|^2 .
$$
Here the cofactor sum in (11) includes the unit weight
$\psi(\varphi(b')/2^{f_2-1})$ on its cofactor set, and the
marked sum uses $V_2(t)=\mathbf1_{t\equiv3\bmod4}
\psi((t-1)/2)$ with $V_o=1$. Its dyadic mean is zero unless
$\psi$ is principal. Thus (10) and (11) give a power-saving
term $O(X^{-c}\tau (A')^2/H)$ and a main bound
$$
             O\left(\frac{\tau}{\varphi(H_o)q}
                         \left(\frac{P'}m N'_{f_2}\right)^2\right).
$$
For the latter use $\varphi(q)\ge q/2$ and the same
summable frequency weights as in (13). Summing the norms
proves (14) since $q=X^{o(1)}$.

## 7. Two uniform dyadic labels in the first factor

Write $S_C$ for the cell sum of (7), with
$T=\sigma(f(u)/2^{f_1}) V_v$. The second-factor set is
fixed in the cell. Cauchy over $u$ and the count in §6 give
$$
             |S_C|^2\ll \mu_C L_C ,
$$
where $L_C$ is the sum with enlarged first weights of §6 of
$$
            \left|\sum_{v\ {\rm in\ cell}}
                          G_a(\mathcal R,T)\right|^2 .         \tag{15}
$$
In this nonnegative enlargement use
$$
      f(u)/2^{f_1}\ \text{replaced by}\
        \frac{f(2^{e_0}b)}{2^{f_1-2}}\,
                            \frac{t_1-1}2\frac{t_2-1}2 .
$$
Require $t_1\equiv3,\ t_2\equiv7\bmod8$ and the two-part
of the first class as indicators on the dyadic data inside
$L_C$. On the original products all these restrictions hold.

**Dyadic substitution.** In (15) and the last indicators
replace the dyadic labels of $t_1,t_2$ by independent
uniform residues modulo $M$ congruent to $3\bmod4$.
Keep the integer restrictions $t_i\equiv3\bmod4$ and
all real and odd data unchanged. In particular the odd
record of $r=(uv-x)/H$ uses the original product, with
$2^{h_0}$ inverted. The dyadic product now supplies the
row label, since $h_0\le3$. Write $L_C^*$ for the new
average. We claim
$$
             \sum_C |L_C-L_C^*|\ll A T_2^2 e^{-c B^2}         \tag{16}
$$
with some $c>0$ at fixed auxiliary parameters.

To prove this, expand the square and fix $v,v'$. Take
$i=(u-u_0)/H_o$ where $u_0$ represents the first class
modulo $H_o$.
The odd record is a record of affine forms of $i$, since
the two row arguments have slopes $v/2^{h_0},v'/2^{h_0}$
in odd residues. Use the truncation of §3 for the bounded
product at fixed dyadic arguments. The error majorant has
second moment summed against the real kernel at most
$O_\xi(T_1 e^{-\Omega(B^2)})$ on the full progression of
$u\asymp A$. Indeed split into intervals of length
$\asymp\tau A$ and sum the kernel suprema by quadratic
decay. The estimate is uniform in the two columns.

At fixed integer $u$ the Selberg-weighted multiplicity
including all marked dyads is at most $\tau_0(u)^6$,
where $\tau_0$ is the divisor count. There are two divisor
choices, with $S(t_i)\le\tau_0(t_i)^2$. Thus by Cauchy
the error in one cell is bounded by a constant times
$$
     T_2^2\sqrt{T_1 e^{-\Omega(B^2)}}
       \left(\sum_{\substack{u\asymp A\\u\equiv u_0\bmod H_o}}
               K_R(\ln(u/u_C)/C_0)\tau_0(u)^{12}\right)^{1/2}.
$$
The inner sums over cells total $O_\xi(A m^{O(1)})$ by
bounded kernel overlap and at most eight repetitions of
the odd class. Here $\tau_0(u)^{12}$ is bounded by the
$2^{12}$-fold divisor function, as follows on prime powers
from $(1+1/j)^{12}\le1+(2^{12}-1)/j$. Sum its harmonic
factors. By Cauchy over $O_\xi(H/\tau)$ cells the errors
on both sides satisfy (16).

A retained term specifies one class of $i$ modulo an odd
$D'=X^{o(1)}$. Put $H_2=(H_o,D')$ and $H_1=H_o/H_2$.
Then $(H_1,H_2D')=1$ by squarefreeness. The combined
condition on $u$ is one class modulo $H_1$ and one
modulo $H_2 D'$. Fix $b,t_1,t_2$ modulo $H_2D'$ to enforce
the second class and any remaining unit restrictions.
Also fix $b\bmod M$, $f(2^{e_0}b)/2^{f_1-2}\bmod q$,
and the two dyadic labels to be tested. The total number
of all these possible indices, including all marked dyads
and all moduli through the common subpower bound, is
$X^{o(1)}$. The coefficients may vary with cell and
column pair but are bounded by $X^{o(1)}$. At fixed
indices the cofactor set and marked sums are common
across the cells.

Telescope the difference of the two dyadic evaluations.
At least one marked sum has the weight
$$
         \mathbf1_{t\equiv c'\bmod M}
                  -(4/M)\mathbf1_{t\equiv3\bmod4},
                              \qquad c'\equiv3\bmod4 .
$$
It has mean zero and the extra odd condition has period
$H_2D'$ coprime to $H_1$. Section 5 saves a fixed power
on that sum. The other marked sum is bounded by its dyad
length times $m^{O(1)}$ by the Selberg expansion. Apply
(12) to their product. This gives a sum of absolute
discrepancies $O(A X^{-c})$ for fixed indices. Multiplying
by the bound $O(T_2^2 X^{o(1)})$ for the column pairs
and all coefficients proves (16).

### Estimating the new square

Fix the real and odd arguments, $b$, and the new dyadic
product $t_1t_2\bmod M$. This fixes $\mathcal R$ at
each $v$. The extra low word of $T$ was already expanded
in (7). The new first odd part modulo $q$, including
the residue indicators without renormalizing, has each
point mass $O(1/q)$. Indeed given the product the first
label is uniform among its classes $3\bmod4$. Prescribing
the odd part fixes $((t_1-1)/2)((t_2-1)/2)\bmod q$.
The count in §3 leaves $O(1)$ choices of the first
label modulo $2q$, which divides $M$.

It suffices therefore to average (15) over all first
residues in $\mathbb Z/q\mathbb Z$ with uniform measure.
For each $\nu$ group the coefficients over the columns
by $V_v\bmod q$. The sum of squared norms of these
vectors over $\nu$ is at most $E_C$ by Cauchy within each
residue and (7). At $\nu$ the Fourier matrix
$e(\sigma\nu ij/q)$ from counting input to uniform output
has norm $\sqrt{(\nu,q)}$ by grouping the repeated
frequencies. For distinct $v_2(\nu)$ the outputs are
orthogonal, since all $V_v$ are odd. Apply Cauchy within
each valuation and sum the squares, using (8). The
resulting mean square is at most $q\mathcal E E_C$.
Consequently $L_C^*\ll\mu_C q\mathcal E E_C$.

Summing the cell bounds gives
$$
     \sum_C|S_C|\ll
        \sqrt{q\mathcal E}\sum_C\mu_C\sqrt{E_C}
                                +O(N e^{-\Omega(B^2)}).
$$
For the error use (16), $\sum_C\mu_C\ll A$ and $A T_2=N$.
The remainder of (13) costs $O(N X^{-c+o(1)})$ by
$\sqrt{E_C}\ll T_2$. For the main term apply Cauchy,
(14) and the count $O_\xi(\varphi(H_o)/\tau)$ of cells.
This gives
$$
   \ll T_1 p_{f_1}\sqrt{\mathcal E}\,
                  (A'/m)(p'_{f_2}+X^{-c/2}).
$$
Summing over both valuation indices costs only a constant
on the main term, and $a$ is already determined by them.
Their $O(B^2)$ choices are harmless on the negligible
terms. Since $T_1 A'=N$, summing $O(m)$ dyads completes
the separated case at cost $O(N\sqrt{\mathcal E})+o(N)$
for each fixed choice of auxiliary parameters.

## 8. A very large prime and two residues of its cofactor

Suppose $W=up$ with $p=P^+(W)>X^{.735}/g^3>X^{.3}$.
Require $p>P^+(u)$ and $t_0=v_2(p-1)\le T_0$ at the
cost bounded in §§2 and 4. All marked primes are in $u$.
Choose one of each class $3,7\bmod8$ there by a fixed
rule, with all simplicity and counting restrictions of §4
on $u$. Fix $e_0=v_2(u)\le T_0$ and $t_0$. The remaining
valuation indices are determined by $u$ and $t_0$.
Put
$$
 f_1=v_2(f(u)),\qquad a=d-f_1-t_0,\qquad
 q=2^a,\qquad K=2^{a+t_0}.
$$
Retain $f_1+t_0\le3B$ and $a\ge s$. We keep the sum over
$u$ together without charging for the number of possible
$a$. Define
$$
   \tilde u=u/2^{e_0},\quad D_u=f(u)/2^{f_1}\bmod K,\qquad
                          A_u=D_u/\tilde u\bmod K .
$$
For fixed $u$, take the prime in the odd class
$up\equiv x\bmod H_o$, leaving the two-part for the
dyadic kernel below. All prime endpoints, including
$p>P^+(u)$, give an interval in $[Y,5Y]$ of length
$O(\tau Y)$, where
$$
 Y=X/(gu)\gg X^{.735}/g^3,\qquad
 R_u=\tau Y/H_o=(H/H_o)N/u\gg X^{.535}/g^2 .
$$
Here $g\le X^{.145}$ eventually. We use
$\sum_u R_u\ll N m\delta$ by (4).

**Residue count.** Write $u=b p_1p_2$ using the two
chosen primes. At fixed $b$, $f_1=v_2(f(b))+2$ and
hence $a,q,K$ are fixed. For every $A_1,D_1\bmod K$,
$$
       \sum_{\substack{p_1,p_2\ \mathrm{chosen\ at}\ b\\
                       (A_u,D_u)=(A_1,D_1)}}
                   \frac1{p_1p_2}\ll_\eta K^{-2}.             \tag{17}
$$
Indeed the two residues determine $p_1p_2\bmod K$
and $((p_1-1)/2)((p_2-1)/2)\bmod K$. Section 3 gives
$O(1)$ pairs of classes modulo $2K$. Each has reciprocal
prime mass $O_\eta(1/K)$ per factor by Brun–Titchmarsh
on dyads, since $K=X^{o(1)}$ and $p_i>X^\alpha$.

### The model on odd and dyadic residues

Choose a large auxiliary constant $R_0$ with
$Z_0=X^{1/R_0^2}<X^\alpha$. In §§8–10 rough means no
prime factor through $Z_0$. Write $\mathscr S(\pi)$ for
the indicator of avoidance of the **odd** primes through
$Z_0$. On a unit progression of step $H_o$, its model
mean is
$$
         \Delta=\prod_{\substack{3\le p\le Z_0\\p\nmid H_o}}
                      (1-1/p)\asymp R_0^2/(m\delta).          \tag{18}
$$
This follows from Mertens, with absolute comparison
constants for large $X$ at each fixed $R_0$.

For the odd model of an integer $\pi$ in a class modulo
$H_o$, write $\pi=\pi_0+H_o i$ with $i$ uniform on a
sufficiently large common odd period. Its primes are all
at most $Z_0$, since the only required coordinates come
from (1), $H_o$ and the sieve through $Z_0$. When
$u\pi\equiv x\bmod H_o$, let $\rho_u(\pi)$ be the odd
record $\mathcal O$ of $(u\pi-x)/H$ with $2^{h_0}$ inverted.
An independent variable $\beta$ is uniform on the units
modulo $M$.

On the dyadic side put $\zeta=\tilde u\beta\bmod M$.
At fixed $e_0$ the compatibility test
$2^{e_0}\zeta\equiv x\bmod 2^{h_0}$ and the row label
$r\bmod2^{L_0}$ are functions of $\zeta$ alone. Let
$c_\nu^*(\zeta,\rho)$ be the coefficients from (7)
at that row label and odd record, zero on incompatible
tags. Define
$$
 F_u(\rho,\beta)=\mathbf1_{\beta\equiv1+2^{t_0}\ (2^{t_0+1})}
       \sum_{\nu\in I_a}c_\nu^*(\zeta,\rho)
                e\big(\sigma\nu(A_u\zeta-D_u)/K\big).
$$
With $\beta=p$ and $\rho=\rho_u(p)$ this gives the
required summand including both dyadic tests. Indeed
$A_u\zeta-D_u=D_u(p-1)\bmod K$ on these arguments.
The formula has modulus at most one on all odd integers
in place of $p$, by the bounded test in (7).

In the next estimates use the change of variables
$$
                \pi'=p_1p_2\pi,\qquad \zeta=\tilde u\beta .
$$
The first map preserves the measure on the corresponding
odd classes, since both primes are units at all model
coordinates. It preserves $\mathscr S$ and changes
$\rho_u(\pi)$ to $\rho_b(\pi')$. The second map permutes
the dyadic units. Group by $\tilde u\bmod 2^{t_0+1}$ at
cost bounded in terms of $T_0$, so the indicator on
$\beta$ is a common function of $\zeta$.

### The mean over the dyadic variable

Put $c_u(\rho)=\mathbb E_\beta F_u(\rho,\beta)$. For
the odd model $u\pi\equiv x\bmod H_o$ we have
$$
     \sum_u\frac1u\,\mathbb E_\pi
             \mathscr S(\pi)|c_u(\rho_u(\pi))|^2
                      \ll_{\eta,T_0} m\delta\Delta\mathcal E . \tag{19}
$$
To see this, fix $b,\pi'$ and use (17). It suffices to
bound the squared dyadic mean averaged over independent
uniform $A_1,D_1$ on **all** residues modulo $K$ in place
of $A_u,D_u$. The coefficients are common across the
chosen primes at $b$. In the square, averaging over $D_1$
forces equal $\nu$ since these are distinct modulo $q$.
Averaging over $A_1$ then forces $K\mid\nu(\zeta-\zeta')$.
For fixed $\zeta$ the proportion of compatible $\zeta'$
is at most $2(\nu,K)/K\le2(\nu,q)/q\le2\mathcal E$.
Use $2|xy|\le |x|^2+|y|^2$ on the two coefficients
and sum their squares by (7). This bounds the averaged
square by $2\mathcal E$. Integrate $\mathscr S(\pi')$
and sum $1/b$ by (4), proving (19). In particular
$$
 \sum_u\frac1u\,\mathbb E_\pi\mathscr S(\pi)
             |c_u(\rho_u(\pi))|\ll_{\eta,T_0}
                               m\delta\Delta\sqrt{\mathcal E} \tag{20}
$$
by Cauchy.

## 9. A relative sieve and the initial convolutions

We record the accuracy needed to use a fixed roughness
cutoff in (18). Let the variable $\pi$ run over an
interval of at most $O(T')$ elements of a unit class
modulo $H_o$, with $T'\ge X^{.04}$. For a bounded test
of a fixed number of records (1) on affine forms in
the progression index and of $\pi\bmod M$ on odd
integers, use the weight
$\mathbf1_{\pi\ {\rm odd}}\mathscr S(\pi)$. Its sum equals
the number of indices times **half** the corresponding
model average with weight $\mathscr S$ on independent
odd coordinates and dyadic units, up to
$$
             O\left(T'(\Delta e^{-cR_0}
                         +e^{-\Omega(B^2)}+X^{-.01})\right) . \tag{21}
$$
The first constant and $c>0$ here are absolute for a test
bounded by one and an interval of at most $T'$ indices.
The same roughness count without the half factor applies
to a prescribed odd class modulo a power of two on this
progression, using its own nominal length at least $X^{.04}$.
In particular the count there is $O(T'\Delta)$ when that
is the nominal length.

Here is a proof. Divide the odd sieve primes not dividing
$H_o$ into blocks $Z_0^{2^{-j-1}}<p\le Z_0^{2^{-j}}$,
$j=0,1,\ldots$. In each block cut inclusion and exclusion
just before order $k_j=\lceil R_0+j\rceil$. With $h_j$
hits, exact avoidance indicator $I_j$ and truncated sum
$P_j$, the error is at most $E_j=\binom{h_j}{k_j}$.
In the model the blocks are independent with uniformly
bounded reciprocal prime mass. Thus
$\mathbb E E_j\le C^{k_j}/k_j!$, $\mathbb E I_j\gg1$ and
$\mathbb E E_j^2\ll e^{-c k_j}$, the last by
$E_j\le2^{h_j}\mathbf1_{h_j\ge k_j}$ and
$\mathbb E8^{h_j}\ll1$. The product error is bounded by
$\prod_j(I_j+E_j)-\prod_j I_j$. Expand this difference
into terms with at least one $E_j$, and replace every
$I_j$ in them by the nonnegative upper bound $P_j+E_j$.
The resulting polynomial majorant has expectation
$O(\Delta e^{-cR_0})$ by the block bounds, since
$\prod_j\mathbb E I_j=\Delta$. Also
$\|\prod_j P_j\|_2\le\prod_j(1+\|E_j\|_2)=O(1)$.

The total residue expansion cost through second moments
is $X^{O(1/R_0)}$, since $\sum_j k_j 2^{-j}=O(R_0)$
and each block polynomial uses lists of at most $k_j$
primes. Choose $R_0$ large enough that this cost is at
most $X^{.001}$. CRT rounding transfers the bounds to
the progression with additive $O(X^{.001})$ errors.
Replace the roughness condition first at this relative
cost. Then truncate the record test under the approximate
weight using §3, with Cauchy and the second moment just
proved on both the actual interval and the model. The joint
residue expansion, including the dyadic data, costs at
most $X^{.002}$, and rounding each class proves (21).
The factor $1/2$ is the oddness condition in the dyadic
coordinate. On a prescribed odd dyadic class the sieve
prime probabilities are unchanged.

### The prime sum

For each $u$ sum with von Mangoldt weight at the variable
$y$ replacing $p$ in §8. Insert roughness through $Z_0$,
which holds on all desired primes, and evaluate
$F_u(\rho_u(y),y)$ also on composite odd arguments.
The possible prime powers cost $O(m^2\sqrt Y)$ per
$u$ and $\sqrt Y/R_u\ll X^{-.1675}g^{1/2}$.
All bounds below hold under arbitrary further truncations
of the prime interval for each $u$. Thus partial summation
removes the logarithmic prime weight at cost $O(1/m)$
times the uniform bound, since $p>X^{.3}$. More explicitly,
one can take the sum over $u$ of absolute partial sums,
with the endpoint optimized separately for every $u$.

Take $U_0=\lfloor X^{.245}/g\rfloor$ and use Vaughan's
identity as in [the full residue proof §7](paired-intact-slot-word.md#7-a-very-large-prime),
$$
   \Lambda=\mu_{\le U_0}*\log-\mu_{\le U_0}*\Lambda_{\le U_0}*1
       +\Lambda_{\le U_0}+\mu_{>U_0}*\Lambda_{>U_0}*1 .
$$
The short term vanishes. Roughness of a product is
equivalent to roughness of both factors.

In the first two terms fix the initial product $d'\le U_0^2$,
rough and coprime to $H_o$, and write $y=d'v$. The fixed
coefficient in the second term is bounded by $\ln d'$,
using $\sum_{j\mid d'}\Lambda(j)=\ln d'$. The first term
allows a weight $\ln v$ removed by partial summation.
Thus together these weights cost $O(m)$, compensated by
the prime weight removal. The free variable $v$ is on
one progression of step $H_o$ with nominal length
$R_u/d'\gg X^{.045}$. Use (21) on $v$. Since $d'$ is
rough, it is a unit at every odd coordinate and at two.
In the model replace $v$ by $y=d'v$ in both coordinates.
This preserves the roughness test and maps the odd class
to $uy\equiv x\bmod H_o$. The model mean is therefore
bounded by $\mathbb E_\pi\mathscr S(\pi)|c_u(\rho_u(\pi))|$,
independently of $d'$.

We have
$$
       \sum_{d'\le U_0^2,\ d'\ {\rm rough}}\frac1{d'}
          \le\prod_{Z_0<p\le5X}(1-1/p)^{-1}\ll R_0^2 .
$$
Apply (20), (21) and $\sum_u R_u\ll N m\delta$. Since
$m\delta\Delta\asymp R_0^2$, the total contribution after
partial summation divided by $N$ is
$$
           \ll_{\eta,T_0} R_0^4
                        (\sqrt{\mathcal E}+e^{-cR_0})+o(1).    \tag{22}
$$

## 10. A common first variable in the bilinear convolution

In the last term write $y=w\pi$ with $w,\pi>U_0$,
both rough. The weights are $\mu(w)$ and
$\sum_{j\mid\pi,\ j>U_0}\Lambda(j)$, the latter of size
$O(m)$. Normalize that weight to have modulus at most one,
compensated by the final partial summation in §9.

Put $\xi'=m^{-10}$ and divide the first variable into
intervals $[A,(1+\xi'\tau)A)$ independently of $u$.
At each $u$ take the common second interval in
$\pi\asymp Y/A$. Lost products lie within $O(\xi'\tau Y)$
of one of a bounded number of endpoints. For a dyad
$w\asymp A_1$ their count is $O(\xi' R_u+A_1)$ by counting
the second variable on one progression of step $H_o$.
Here $A_1\ll Y/U_0$ and $\tau U_0/H_o\gg X^{.045}$.
Thus the boundary loss divided by $N$ after summing
over the dyads and $u$ is $O(m^2(\xi'+X^{-.045}))=o(1)$.

Fix one first interval and one unit class $w\equiv\gamma$
modulo $H_o$. The matching class satisfies
$u\gamma\pi\equiv x\bmod H_o$. Use nominal lengths
$$
          T_1=\xi'\tau A/H_o,\qquad
          T_{2,u}=\tau Y/(A H_o)=(H/H_o)N/(uA).
$$
Both are at least $X^{.044}$ eventually for each nonempty
rectangle. Denote the first weights, including roughness,
by $\alpha_w$. They are common to all $u$. The second
interval and weights may vary with $u$.

By Cauchy against the second weights and their rough
support, the normalized rectangle sum $S_u$ satisfies
$$
 |S_u|^2\ll T_{2,u}\Delta
   \sum_{\substack{\pi\ {\rm in\ second\ interval\ and\ class}\\
                          \pi\ {\rm odd}}}
     \mathscr S(\pi)
       \left|\sum_w \alpha_w F_u(\rho_u(w\pi),w\pi)\right|^2.
$$
Write
$$
   \mathcal M_u=\mathbb E_{\pi,\beta}\mathscr S(\pi)
         \left|\sum_w\alpha_w F_u(\rho_u(w\pi),w\beta)\right|^2
$$
for the independent model of §8, with the indicated
second class in the odd coordinate. Then
$$
 |S_u|^2\ll T_{2,u}^2\Delta
   \left(\mathcal M_u+(T_1\Delta)^2
              (\Delta e^{-cR_0}+e^{-\Omega(B^2)}+X^{-.01})\right).
                                                               \tag{23}
$$
Indeed for each pair $w,w'$ in the square the odd labels
are affine forms in the second progression index. Apply
(21) at this pair. There are $O((T_1\Delta)^2)$ pairs by
the roughness bound. The model square is nonnegative,
so we can use the nominal length even for shorter intervals.

We claim
$$
        \sum_u\frac{\mathcal M_u}{u}\ll_{\eta,T_0}
                     m\delta\Delta (T_1\Delta)^2\mathcal E .   \tag{24}
$$
As in (19), write $u=b p_1p_2$ and change $\pi$ to
$\pi'=p_1p_2\pi$, now with $b\gamma\pi'\equiv x\bmod H_o$.
This keeps $\mathscr S$ fixed and gives
$\rho_u(w\pi)=\rho_b(w\pi')$ simultaneously for every $w$.
Use $\zeta=\tilde u\beta$ and group by
$\tilde u\bmod2^{t_0+1}$. At fixed $b,\pi',\zeta$ the
sum in $\mathcal M_u$ is
$$
       \sum_{w,\nu} d_{w,\nu}
                    e\big(\sigma\nu(A_u w\zeta-D_u)/K\big),
           \qquad \sum_\nu |d_{w,\nu}|^2\le |\alpha_w|^2 .
$$
All coefficients are independent of the chosen primes
at $b$, including the condition
$w\beta\equiv1+2^{t_0}\bmod2^{t_0+1}$ in them.
With (17) average the square over independent uniform
residues in place of $A_u,D_u$. This forces equal $\nu$
and $K\mid\nu(w-w')$. At fixed $w,\nu$ there are
$$
        O\left(T_1\Delta\,(\nu,K)/K\right)
                               \ll T_1\Delta\mathcal E
$$
compatible $w'$ by the roughness count in the prescribed
dyadic class and the same odd progression. Its nominal
length is at least $T_1/K\ge X^{.044-o(1)}$. Apply
$2|xy|\le|x|^2+|y|^2$ to the two coefficients and sum
their squares, using the $O(T_1\Delta)$ allowed $w$.
Thus the averaged square is $O((T_1\Delta)^2\mathcal E)$.
Integrate $\mathscr S(\pi')$ and sum $1/b$ by (4).
This proves (24).

Finally use the formula for $T_{2,u}$ in (23), then
Cauchy with weights $1/u$, (4) and (24). At the fixed
first interval and class this bounds $\sum_u|S_u|$ by
$$
   \ll_{\eta,T_0} (N/A)T_1(m\delta)\Delta^2
        \big(\sqrt{\mathcal E}+e^{-c R_0/2}
                                +e^{-\Omega(B^2)}\big)
$$
for large $X$ at fixed $R_0$. In the last error we have
absorbed factors polynomial in $m$. There are
$\varphi(H_o)$ first classes and $O(m/(\xi'\tau))$
first intervals. Since $T_1/A=\xi'\tau/H_o$ the total
bound divided by $N$ is
$$
 \begin{aligned}
     &\ll_{\eta,T_0} (m\delta)^2\Delta^2
                              (\sqrt{\mathcal E}+e^{-cR_0/2})+o(1)\\
     &\ll_{\eta,T_0} R_0^4
                              (\sqrt{\mathcal E}+e^{-cR_0/2})+o(1).
 \end{aligned}
$$
The two roughness densities have accounted for both the
harmonic sum of the cofactors and the number of first
intervals. We used no separate dyadic grouping of $u$.

Together with (22) and the bound of §7, this makes the
mean of (7) on the retained rows arbitrarily small.
Indeed first let $X$ grow at fixed auxiliary constants,
using (8), then take $R_0\to\infty$. The preliminary
exclusions have limsup
$$
       O\big(\eta+1/\ln(1/\eta)+\eta^{-4}/K_0
                                      +2^{-T_0}+\xi\big).
$$
Take $K_0,T_0\to\infty$ and then $\eta,\xi\downarrow0$.
The approximation of §3 proves (2), and §2 gives the
assertions at the transition.
