# A signed deficit for all but one choice on short blocks of starts

On almost every block of $(\ln m)^2$ consecutive starts, **at most
one** of the intact trial and all the individual interior deletions
has signed reading above $.81368$. All others have signed gain
above $.0213$ against the true omitted mean. The assertion holds
for each reference, using every row of the original odd pairing
at frequency one. On any two prescribed remote inputs the same
conclusion holds among the four choices of deleting neither,
either or both.

As in [Many Cofactors](paired-intact-many-cofactors.md), a deletion
follows a physical input as its slot changes with the start. Here
the inputs can be in any remote columns, with no spacing requirement,
and the assertion is simultaneous over the entire interior. The
argument uses two large prime factors at distinct addresses, with
the averaging on their common progression performed in the **start**
variable. No prime distribution theorem on that progression is
needed. The intact trial can still be the exception.

## 1. Results

Use [Disjoint §1](paired-disjoint.md#1-the-statistic) at any
legal gap $G$ and step $h=2p_*\Pi$. Write
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad Q=2h,\quad N=\lfloor X^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,
 \qquad e(y)=\exp(2\pi\mathrm i y),\qquad c(y)=\Re e(y).
 \end{gathered}
$$
Here $p$ denotes a prime. For $\Delta_a f(y)=f(y+a)-f(y)$ use
$$
 V(y)=\sum_{\substack{1<d<y,\ d\mid y\\ (y/d,\Pi)=1}}\varphi(d),
 \qquad D_J(y)=\Delta_h\Delta_G\sum_{j=1}^J 2^{-j}V(y+j).
$$
Take $t$ uniform on the consecutive starting scan of $3n-3+j_0$
with $4\mid n$, $.852X\le n\le .878X$, $0\le j_0\le11$, omitting
the last $K-1$ starts to use a full block. Assume
$$
                      B=o(K),\qquad K=o(m),
$$
for instance $K=\lceil B^2\rceil$ or the block length of
Many Cofactors. Put $x=t+Qr$. At $0\le k<K$, $i=0,1$, write
$$
 \begin{aligned}
   A_{i,k}&=D_L(x+k)-D_m(t+ih+k),\\
   Y_{i,k}&=D_\infty(x+k)-D_\infty(t+ih+k),\qquad
   U_{i,k}=A_{i,k}-Y_{i,k}.
 \end{aligned}
$$
Use $\langle\cdot\rangle$ for the mean over $k$ and $\mathbb E_r$
for the mean over $N\le r<2N$. The true omission has
$\mathbb E_r e(U_{i,k})=\rho+o(1)$ uniformly, where
$\rho=\exp(-1/(8\ln2))=.83498887\ldots$, by
[Poisson](paired-poisson.md) and
[Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation).

Fix $0<\epsilon<1/2$. Use the addresses
$$
 a=(u,v,j),\qquad u,v\in\{0,1\},\quad \epsilon m\le j\le(1-\epsilon)m,
 \qquad n_a=x+uh+vG+j,\qquad F_a=(-1)^{u+v}2^{-j}V(n_a).
$$
The term at this physical address at start $t+k$ is $2^k F_a$,
in slot $j-k$ of the same column. In particular it is in the
observed list throughout the block. For an integer vector $b$
on the addresses write
$$
           C_i(b)=\left\langle \mathbb E_r
                 c\left(A_{i,k}-2^k\sum_a b_a F_a\right)\right\rangle .
$$
The zero vector is the intact trial. Unit coordinate vectors
delete one complete input each. The signed gain of a choice is
$\langle\mathbb E_r c(U_{i,k})\rangle-C_i(b)$.

**Theorem.** Fix any coefficient bound $D\ge1$ with
$\ln D=o(K)$. On $1-o(1)$ of the block origins $t$, for both
references simultaneously, if $b,b'$ agree except at one or
two addresses and $|b_a-b'_a|\le 2D$ everywhere, then
$$
      \boxed{\displaystyle
             C_i(b)+C_i(b')\le
           \begin{cases}
             1.00372 &\text{at one differing address},\\
             1.62735 &\text{at two differing addresses}.
           \end{cases}}                                        \tag{1}
$$
The choices are independent of $k,r$ but may be made after seeing
the block. All common entries may be arbitrary integers. The
one-address bound allows different references in the two readings.

Consequently for each reference at most one choice exceeds
$.81368$ in either of the following families.

* Use the intact trial and all vectors with a single nonzero
  coordinate bounded by $D$ in absolute value.
* Choose any two addresses and use all vectors on them with
  both coefficients bounded by $D$ in absolute value.

In particular one may remove both opposite signs at a common slot.
If the intact gain is $o(1)$ at either reference then **every**
individual deletion at both references has gain above $.666$.
Indeed $2\rho-1.00372>.666$. These comparisons retain the original
weights on the remaining terms without an extra taper or selection
of rows.

## 2. A common event of rows

Take $\sigma=\min(10^{-6},\epsilon/100)$ and a sufficiently small
fixed $0<\delta<\sigma$. Call an address eligible at $(t,r)$ if
$$
 n_a=A_a p_a,\quad p_a>X^{.5001}\ \text{prime},\qquad
 A_a=a_a R_a,\quad a_a=\prod_{p\le X^\delta}p^{v_p(n_a)}
                                      \le X^\sigma ,
$$
with $R_a$ squarefree and having a prime factor at most $X^\sigma$.
The prime $p_a$ is unique and simple as $n_a\le4X$.

On $1-o(1)$ of the origins $t$, each address has row probability
of eligibility greater than $.687$. Thus each pair has a common
event of probability at least $.374$.

Write $n_a=t+c_a+Qr$. For any prescribed weights $|b_p|\le1$
on $X^\delta<p\le X^{.899}$ we have
$$
      \mathbb E_t\left|\mathbb E_r\sum_p
              b_p(\mathbf1_{p\mid n_a}-1/p)\right|^2
                        \ll X^{-.002+o(1)} .                    \tag{2}
$$
Expand in the nonzero frequencies $s/p$. The coefficients have
size at most $p^{-1}|\mathbb E_r e(Qrs/p)|$. At a fixed prime
the sum over $1\le s<p$ of the squared geometric factors is
at most $p/N$ by counting residues, since $p\nmid Q$. Thus
the squared coefficient sum is $O((\ln\ln X)/N)$. The distinct
frequencies have separation at least $X^{-1.798}$ on the
circle. By the geometric sum bound on the starting interval
and harmonic summation, the absolute row sums of their Gram
matrix are $O(1+X^{.798}\ln X)$. This proves (2). Use it
with the indicator of $p>X^{.5001}$ and with $\ln p/\ln X$.
By Markov both estimates give $o(1)$ errors for all $O(m)$
addresses simultaneously outside $o(1)$ of the origins.

At these typical origins we may also require
$\ln\gcd(n_a,Q)\le\delta\ln X$ for every address. Indeed
the mean of $\gcd(n_a,Q)^{1/2}$ over $t$ is
$\ll\sum_{d\mid Q}d^{-1/2}=X^{o(1)}$ since $Q=o(X)$
and $\ln\tau(Q)=o(\ln X)$, with $\tau$ the divisor count.
Now the expected normalized logarithm $\mathbb E_r\log_X a_a$
is at most $2\delta+o(1)$ by summing prime powers. Beyond the
fixed gcd contribution at each prime the probability of an
extra exponent at least $l$ is at most $1/p^l+1/N$.
The probability of any repeated factor above $X^\delta$ is
$O(X^{-\delta}+\sqrt X/N)$ and the normalized logarithm on
the exceptional set is bounded.

By (2) and Mertens' prime sums, primes between $X^\delta$ and
$X^{.899}$ account for $.899-\delta+o(1)$ of the normalized
logarithm in expectation. Thus the expected part above
$X^{.899}$ is at least $.101-\delta-o(1)$. There is at most
one such prime, with mass at most $1+o(1)$. Combining this
with the count in $(X^{.5001},X^{.899}]$ gives
$$
 \Pr_r(P^+(n_a)>X^{.5001})\ge
                 \ln(.899/.5001)+.101-\delta-o(1),
$$
where $P^+$ denotes the largest prime factor. The two main
terms sum to more than $.68747$. Requiring $a_a\le X^\sigma$
costs at most $2\delta/\sigma+o(1)$. The count of prime
factors in $(X^\delta,X^\sigma]$ has mean
$\ln(\sigma/\delta)+o(1)$ and variance at most the mean
plus $o(1)$ by row counts of products through $X^{2\sigma}$.
Thus the additional cost is at most $1/\ln(\sigma/\delta)+o(1)$.
Taking $\delta$ small enough proves the eligibility claim.

The inputs at distinct addresses are distinct by
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
For any pair, the probability over rows of sharing a prime
above $X^\delta$ is $O(mX^{-\delta}+m/N)$ by listing prime
factors of their nonzero difference. Discard such rows
simultaneously for all pairs, costing $o(1)$. In particular
the two $R_a$ on a retained pair are coprime.

## 3. A bound summed over progressions in the start

Fix any row $r$ and two distinct addresses. Relabel them
by $i=1,2$ in this section only. Thus $n_i=t+c_i+Qr$
and the two slot numbers are $j_i$. At eligible sites with
coprime $R_i$, fix the cofactors $A_1,A_2$. Their divisibility
conditions put $t$ in one class, called a line, of modulus
$$
          M=[A_1,A_2]=l R_1 R_2,\qquad l=[a_1,a_2]
$$
or are incompatible. Here brackets denote lcm. The number
of possible pairs is $O(X^{.9998})$, and
$$
       \sum_{A_1,A_2}1/M\ll (\ln X)^3                          \tag{3}
$$
by writing them as a common gcd times coprime integers and
using harmonic sums.

Put $F_P(y)=\prod_{p\le P,\ p\mid y}(1-1/p)$ and
$\chi_P(y)=\mathbf1_{(y,\Pi)=1}$. On the whole line extend
each input by
$$
     V_i^*=n_i F_P(a_i)-\chi_P(a_i)
                         -\varphi(A_i)(n_i/A_i-1).
$$
This is affine and agrees with $V(n_i)$ at genuine points
by [Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation),
since $p_i>P$ and $p_i\nmid A_i$ there. In particular
the frozen small-prime factors remain fixed when varying
the factors of $R_i$. We do not impose the whole modulus
$\Pi$ on the start.

For any nonzero integer vector $(u_1,u_2)$ of size $X^{o(1)}$
consider $\sum u_i V_i^*/2^{j_i}$. On a subprogression
of step $d=X^{o(1)}$ in the line parameter its exponential
sum on any interval of starts in the scan has modulus
bounded by a constant times
$$
  \min(X/M,\|\alpha\|^{-1}),\qquad
  \alpha=d M\sum_{i=1}^2\frac{u_i}{2^{j_i}}
               \left(F_P(a_i)-\frac{\varphi(A_i)}{A_i}\right),
$$
by geometric summation, with $\|\cdot\|$ the distance
to an integer. For fixed $d$ and vector we claim
$$
     \sum_{A_1,A_2}\min(X/M,\|\alpha\|^{-1})\ll X^{1-c_0}
                        \qquad(c_0>0).                          \tag{4}
$$
The sum ranges over cofactor pairs satisfying the stated
conditions and $A_i\le 4X^{.4999}$. The constant $c_0$ can
depend on $\epsilon,\delta$.

Fix $a_1,a_2$ and dyads for the prime factors of each $R_i$.
There are $O_\delta(1)$ factors, each with dyad scale at
least $X^\delta/2$. Let $U$ denote the product of these
scales and $H=X/(lU)\gg X^{.0002}$. On a nonzero side,
say the first, reserve one prime variable $p$ of scale
at most $X^\sigma$.

Outside $\|\alpha\|\le X^\sigma/H$ we save $X^{-\sigma}$
relative to $H$. Majorize the exceptional indicator by
$$
       4\left|T^{-1}\sum_{z=1}^T e(z\alpha)\right|^2,\qquad
                         T=\lfloor H X^{-2\sigma}\rfloor .
$$
By positivity extend the prime tuples to the whole product
of integer dyads, continuing $\varphi(R_i)$ by
$R_i'=\prod(q-1)$ on the variables $q$ in that group.
Expansion introduces a signed difference variable $z$ of
scale $T$ with triangular weight. The multiaffine phase is
$$
      \lambda zR_1R_2+
         b_1 z(R_1-R_1')R_2+b_2 zR_1(R_2-R_2'),
       \qquad b_i=\frac{d l u_i\varphi(a_i)}{a_i2^{j_i}},
$$
with unrestricted $\lambda$. The reduced denominator $D_1$
of $b_1$ lies between $X^{\epsilon-6\sigma}$ and
$O(X^{1-\epsilon})$, since $a_i\mid l$, $l\le X^{2\sigma}$
and $|u_i|,d\le X^{o(1)}$.

Use the [multiaffine estimate](paired-proper-middle.md#2-a-multilinear-estimate)
with product of scales $UT\gg X^{1-4\sigma}$. Put
$\tau=\delta/20$ and approximate $\lambda$ by a reduced
$A/q$ with $q\le UT X^{-\tau}$ and error at most
$1/(q\lfloor UT X^{-\tau}\rfloor)$. If $q\ge X^\tau$,
(3) of that estimate saves a power. Otherwise fix $p$.
The remaining top coefficient is $p\lambda+b_1$.
Its rational approximation $pA/q+b_1$ has reduced
denominator between $D_1/q$ and $D_1 q$. The remaining
product of scales is $\gg X^{1-5\sigma}$, with at least
two variables including $z$ and a factor on the other side.
The perturbation costs $O_\delta(X^\tau)$ by partial summation
on the powered mean as in the cited estimate. Thus again
one saves a fixed power, since both remaining scales in
(3) there are $\gg X^\delta$ and the ratio of the rational
denominator to their product is $O(X^{-\epsilon+5\sigma+\tau})$.

The normalized Fejér sum therefore saves a fixed power.
This bounds the contribution of the box by $HU$ times
a power saving. Since $HU=X/l$, summing the $X^{o(1)}$
box choices and using $\sum_{a_1,a_2}1/l\ll(\ln X)^3$
proves (4).

## 4. Uniform angles on a single trajectory

For each fixed $r$, outside $o(1)$ of the origins $t$ the
following holds simultaneously at all eligible pairs
$a,a'$ with coprime rough parts, for all nonzero integer
vectors $v$ of size at most $2D$ in each coordinate:
$$
        \left|\left\langle
         e\big(2^k(v_1F_a+v_2F_{a'})\big)
                           \right\rangle\right|=o(1).           \tag{5}
$$
We can increase $2D$ by any fixed factor.

Use the positive product from
[Many Cofactors §4](paired-intact-many-cofactors.md#4-averaging-over-advances).
Fix the pair and vector and write $f=v_1F_a+v_2F_{a'}$,
using the affine extension $f^*$ of §3 on a line. For
$0<\lambda<1/2$ and a unit $\zeta$ form
$$
           \prod_{k<K}(1+\lambda\Re(\zeta e(2^k f^*))).
$$
Its constant term is one. Every other term has nonzero
frequency $\sum_{k\in S}\pm 2^k$ on $f^*$, by reducing
after division by $2^{\min S}$ modulo two. The integers
multiplying $2^{-j_i}V_i^*$ after expansion thus have
size $O(D2^K)=X^{o(1)}$, and the vector is nonzero.
Summing the product over all starts of all lines and dividing
by the scan length gives $O(m^3)$ by (3) and (4) with $d=1$.
The nonconstant cost is $O(3^K X^{-c_0})=o(1)$.

If $\Re\langle\zeta e(2^k f)\rangle>\eta$ at a genuine
point, $0<\eta<1$, the product with $\lambda=\eta/3$
exceeds $\exp(\eta^2 K/5)$, by $\ln(1+y)\ge y-y^2$
for $|y|\le1/2$. Thus the exceptional proportion for that
test is $O(m^3\exp(-\eta^2 K/5))$ by positivity. Four
rotations handle the modulus. There are $\exp(o(K))$
pair and vector choices, and $B=o(K)$, so (5) follows
by taking $\eta$ to zero sufficiently slowly.

By Fubini and Markov, on $1-o(1)$ of the origins $t$,
(5) holds on all but $o(1)$ of the rows, simultaneously
for all eligible pairs and the stated vectors. Intersect
with the typical origins of §2. For any two distinct
addresses take the event of rows where both are eligible
with coprime rough parts. It has probability at least
$.374-o(1)$ and is fixed throughout the block. For
$v$ as in (5) the angle $2^k(v_1 F_a+v_2F_{a'})$ on this
event, averaging over rows and advances, converges in law
to Haar measure on the circle. Indeed (5) applies to each
fixed nonzero multiple of the vector. This holds along any
sequence of choices by using, for example, the coefficient
bound $2mD$ in (5).

## 5. Simultaneous doubling and the two signed readings

First let $b,b'$ differ on two addresses and use the same
reference. On the event of §4 their two angles in (1)
have difference tending to Haar. Both angles double
under $k\mapsto k+1$ up to $o(1)$ in mean chord.
In fact the changes at the fixed physical inputs double
exactly. The reference turn at length $m$ differs uniformly
from its infinite version by $O(1/B)$, and the latter
doubles exactly modulo one by integrality.
For the remote term at length $L$, the only error modulo
one is $2^{-L}\Delta_h\Delta_G V(x+k+L+1)$, up to sign.
Its mean chord is $o(1)$ uniformly by
[Poisson §5](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
Restricting to the event costs at most the reciprocal of
its probability.

Consequently every subsequential weak limit of the joint law
on this event is invariant under simultaneous doubling.
This follows by uniform continuity of each continuous test,
with endpoints costing $O(1/K)$ times its sup norm.
By [Haar Cap (1)](paired-intact-haar-cap.md) the sum of
the expected cosines in the limit is at most $1.0036$.
Bound the sum on the complementary rows by two. This proves
the second part of (1), since
$$
                     2-.9964\cdot .374=1.6273464.
$$

For a difference at one address $a$, use instead the common
selection of [Odd Numerators §1](paired-intact-odd-numerators.md#1-statement).
Its row probability is at least $1-.000109-\eta$ with
$\eta$ arbitrarily small fixed. In that theorem the exponent
of the gcd with the stride is at most $\delta$ by §2 here.
For every fixed nonzero harmonic of $2^k(b_a-b'_a)F_a$,
all $0\le k<K$ are allowed on this selection. Indeed
after removing powers of two from the numerator the depth
is $j-k-O(\ln(2D)+1)$ or larger, and at most $j$.
Use the margin $\zeta=\epsilon/4$ there for $\epsilon<.1$,
and $\zeta=.02$ otherwise. The two references may differ,
since their contribution to the difference angle is constant
in $r$ at each $k$. Hence this difference also tends to Haar.
Repeating the simultaneous doubling argument and sending
$\eta$ to zero gives the upper bound
$1.0036+.9964\cdot .000109<1.00372$, completing (1).

## 6. Keeping a record of the true omissions

Here is a strengthening of (5), for $KB=o(m)$. This includes
both suggested block lengths of §1. As in
[Many Cofactors §1](paired-intact-many-cofactors.md#1-marks-disclosures-and-results)
we can change coefficients at each advance and give a record
sufficient to approximate all the omitted turns.

Fix a row $r$ and divide the starting scan into $O(m^4)$
intervals of length at most $X/m^4$. At each eligible pair
with coprime rough parts disclose the two addresses and
cofactors, the interval containing $t$, and the following data.

* Give $t$ modulo $\prod_{p\le m/B}p$.
* At primes through $m^6$ give the hits on
  $x+uh+vG+L+j$ for the four columns and
  $1\le j\le K+\lceil10B\rceil$.
* Give one message with $\exp(o(K))$ possibilities. It
  may depend on the entire trial.

Fix any functions of this record giving weights $|w_k|\le1$
and integer vectors $v(k)$ of size $X^{o(1)}$ with at least
one odd entry at each $k$. Then on $1-o(1)$ of the origins
at this row, simultaneously for all eligible pairs with
coprime rough parts,
$$
       \left|\left\langle w_k
          e(2^k(v_1(k) F_a+v_2(k) F_{a'}))\right\rangle\right|
                                      =o(1).                    \tag{6}
$$
Either $e(U_{i,k})$ or its conjugate may multiply the
integrand. The estimate is uniform over the functions fixed
before the origin is sampled.

Indeed in each omission, drop the uniformly negligible
reference tail at length $m$ and retain the first $\lceil10B\rceil$
slots of the remote tail. Approximate the totient factor in
$V(y)=yF_P(y)-\chi_P(y)-\varphi(y)$ using only primes
through $m^6$ and freeze the linear size $y$ at the left
endpoint of the reported interval. This gives a record
approximation with error
$$
           O\big(X2^{-L}(2^{-10B}+m/m^6+m^{-4})+1/B\big)
                      =o(1).
$$
So the omission factors can be absorbed in the weights.

Choose $J$ with $K=o(J)$ and $JB=o(m)$. Discard origins
where more than $J$ primes in $(m/B,m^6]$ hit any reported
site. Indeed each prime has $O(K)$ hit classes and their
total independent hit probability is $O(K)$ by Mertens.
The expected binomial moment of order $J$ on the scan is
at most $(CK)^J/J!+X^{-1+o(1)}$, by congruence counts with
at most $(C K m^6)^J=X^{o(1)}$ rounding errors before
normalization.

On each line of §3 impose the exact reported residue of $t$
at the small primes. At primes above $m/B$ ignore constant
outcomes after recording them. Every remaining prime $p$ has
$c_p=O(K)$ hit classes in the new line parameter with
$c_p/p=o(1)$. For each pattern of at most $J$ variable hits
impose those classes exactly and majorize the no-hit condition
at the other primes by even Bonferroni through order $2J$.
This is a nonnegative upper bound. Its density in the
independent congruence model is at most twice the exact
pattern probability. Indeed the truncation error for the
no-hit product is at most $(CK)^{2J+1}/(2J+1)!$ whereas
the product is $\ge\exp(-O(K))$.

Thus on each line the sum of the main densities of the
positive majorants over all patterns and small residues is
at most two. The total absolute expansion cost, including
the small residues and rounding terms, is
$$
       \exp(O(m/B))(1+C K m^6)^{3J+O(1)}=X^{o(1)} .
$$
Each term imposes one congruence in the original line
parameter of modulus $d=X^{o(1)}$. The total cost of the
zero frequency after scan normalization is $O(m^3)+
X^{-.0002+o(1)}$ by (3) and the line count, using the
actual length of each interval in the density term.

For each fixed value of the extra message repeat the
positive product of §4 with the record weights and vectors.
In a nonconstant term the coefficient vector is
$\sum_{k\in S}\pm2^k v(k)$, nonzero by the odd entry at
the first participating index. Despite the dependence
on the record and the line, the total nonconstant cost
is $O(X^{-c_0+o(1)})$. To see this, sum (4) over all
possible moduli $d$ and all possible nonzero vectors,
each family of size $X^{o(1)}$, and allow the maximum
absolute expansion cost per line including the $3^K$
product terms. The geometric bound is independent of the
residue and interval endpoints. Finally the $\exp(o(K))$
message choices and the $O(m^2)$ pairs still allow the
exponential tail argument of §4. This proves (6).
