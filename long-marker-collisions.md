# Exact collisions at a delay beyond the size of the coefficients

In the [short collision](short-marker-collisions.md) a marker
separates two later differences on the real line. Their modulus
is too small to turn that separation into an irrationality test
without further estimates. Here we get **many disjoint exact
collisions at a logarithmic delay**, with modulus larger than
the whole real range. The gaps can vary and we lose the prescribed
later prime. Rationality would force all the later differences in
a collision class to be literally equal.

The supply comes from varying both the multipliers in a totient
fiber and their common factor. Two different uses of typical
divisibility by powers of two keep the count large after imposing
the split and disjointness.

## 1. Result

Let
$$
 \begin{gathered}
 S=\sum_{j\ge1}2^{-j}\varphi(j),\qquad a_j=\varphi(j)/2,\qquad
 P_2=0,\quad P_j=2P_{j-1}+a_j\quad(j\ge3),\\
 s_j=\sum_{l\ge1}2^{-l}a_{j+l},\qquad L=\ln X,\quad G=\ln L,\qquad
 D=\lceil\log_2(8X)\rceil .
 \end{gathered}
$$
For a pair $n<n'$ use differences in that order, so
$\Delta P_b=P_{n+b}-P_{n'+b}$ and likewise for $a,s$. Put
$$
 V_D=\sum_{b=0}^D2^{-b-1}\Delta a_b,\qquad H_D=\Delta s_D.
$$

At every sufficiently large scale there are at least $\sqrt L$
disjoint pairs in $[2.4X,2.7X]$ with one common level
$m\to\infty$, $m\le 2G$, such that
$$
 \begin{aligned}
 &n-1,\ n'-1\text{ are prime},\qquad \varphi(n)=\varphi(n'),\\
 &v_2(\Delta P_{-1})=m-1,\qquad
 \Delta P_0=2\Delta P_{-1},\qquad \Delta s_0=2\Delta s_{-1}.
 \end{aligned}                                                    \tag{1}
$$
Each gap is a multiple of every fixed positive integer eventually.
The pairs have the **same** two data
$$
             \Delta P_D\bmod 2^{D+1+m},\qquad
                     \{-V_D/2^m\}.                              \tag{2}
$$
Braces denote fractional part. Also $|H_D|>Xe^{-C\sqrt L}$ for
an absolute $C$. Both (1) and (2) can be checked on finite blocks,
using the incoming equality for exact doubling.

For any fixed $r\ge2$ we may select $r$ of the pairs with odd
current pairing simultaneously at $\gg_r X/L^{O_r(1)}$ common
depths $K\in[X,1.03X]$. The same positions $n-1-K,n'-1-K$
with signs $+1,-1$ have first differing bits $m,m+1$ at depths
$K,K+1$. The number $r$ may tend to infinity sufficiently slowly
with $X$, retaining $X^{1-o(1)}$ depths.

If $S$ is rational, eventually the entire list must have one
common **nonzero integer** $H_D$. Indeed if $q$ is the odd
denominator part, $q\mid 2^{n'-n}-1$ for every pair eventually.
Thus $\Delta s_{-1-m}$ is integral by
$s_v\equiv2^{v-1}S\bmod1$. The doubling of $P_v+s_v$ gives
$$
             H_D\equiv-\Delta P_D\pmod{2^{D+1+m}} .             \tag{3}
$$
Since $0<s_v\le(v+2)/2$, the entire range of $H_D$ lies in
$[-2X,2X]$. Even the residue of $\Delta P_D$ modulo $2^{D+1}$
already determines $H_D$ under rationality. Moreover
$2^{D+1} V_D=\Delta P_D-2^{D+1}\Delta P_{-1}$, so the second
datum in (2) follows from the first and the split in (1).

## 2. Three blocks of multipliers

Use the product construction of
[the prime fiber argument](prime-fiber-levels.md#1-a-product-with-a-flexible-length)
at a smaller scale. We give the sizes to account for the loss
in extracting disjoint pairs. Take three budgets
$$
 w_1=\sqrt G,\qquad w_2=1.38G-\sqrt G,\qquad w_3=1.42G .
$$
For each budget $w$ put $y=w^{3.4}$. By
[Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
there are $y^{1-o(1)}$ primes in $(y,2y]$ with every prime factor
of $p-1$ at most $y^{.29}$, since $.29>15/(32\sqrt{\mathrm e})$.
Use disjoint pools. The two comparable intervals can share
primes, in which case splitting their intersection in half
costs at most a constant factor in either count.

Form the squarefree products of $\lfloor w/\ln(2y)\rfloor$ primes
in each pool. Their logarithms lie in $[(1-o(1))w,w]$. The
binomial coefficient gives at least
$\exp((1-1/3.4-o(1))w)$ products. Their totients are supported
on primes at most $w^{.986}$, with exponents $O(w)$, so have
$\exp(o(w))$ possible values. Also bin the logarithms in intervals
of length $.001$. In a common bin and at a common totient keep
exactly $\lfloor e^{.70w}\rfloor$ products in that block.

Let $\mathcal C$ consist of all products $c=c_1c_2c_3$ of
one such choice per block. Factorization is unique. They have
a common totient and
$$
       N=|\mathcal C|=L^{1.96+o(1)},\qquad
       B=\min\mathcal C=L^{2.8+o(1)},\qquad B\le c<1.01B.
$$
For the first block alone and the first two blocks together the
respective upper bounds on the products and the counts are
$$
 \begin{array}{c|c|c}
       &\text{upper bound}&\text{number of products}\\ \hline
  c_1 & e^{\sqrt G}&N_1=\lfloor e^{.70\sqrt G}\rfloor\\
  c_1c_2 & L^{1.38}&N_2=L^{.966+o(1)} .
 \end{array}                                                     \tag{4}
$$
In particular the number of ordered pairs of distinct multipliers
congruent modulo a power of two exceeding the upper bound in
row $i$ is at most $N^2/N_i$. For each first multiplier and
each choice of the factors of the second after that row, the
remaining product is specified modulo that power since all
factors are odd. The size bound gives at most one possibility.

## 3. Prime predecessors and two sets of low bits

Set
$$
 V=\operatorname{lcm}(1,\ldots,\lfloor G^{1/4}\rfloor),\qquad
 u=v_2(V),\qquad k=\lfloor 2G-G^{2/3}\rfloor .
$$
Use the integers $t$ in $[2.45X/B,2.55X/B]$ with
$t\equiv V\bmod 2V$. Their count is
$T\asymp X/(BV)=X L^{-2.8+o(1)}$. Keep $t$ coprime to all
pool primes. A center $n=ct$ then determines both $c$ and $t$
by its factors from the pools. All centers lie in the asserted
interval, and at fixed $t$ they have the same totient.

Retain incidences $(t,c)$ with $p=ct-1$ prime and
$$
                     2^k\mid P_{n-2},\qquad 2^k\mid P_{n+D}.    \tag{5}
$$
There are $\gg TN/L$ incidences. For fixed $c$, before the
coprimality condition and (5), $p$ runs over a reduced class
modulo $2Vc\le L^3$ in an interval of length $\asymp X$. By
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
the prime count is $\asymp (T/L)2Vc/\varphi(2Vc)$.
For a pool prime $b$, adding $b\mid t$ enlarges the modulus
by $b$ and costs a proportion $O(1/b)$ by the same estimate,
valid also if $b\mid c$. All the pool primes exceed $G^{1/4}$
and their reciprocal sum is $O(1/\ln G)$ by the prime number
theorem on the three intervals. Thus coprimality costs $o(1)$
in proportion.

It suffices for (5) to have $2^{k+1}\mid\varphi(p+j)$ at
the shifts $-k\le j\le-1$ and $D+2-k\le j\le D+1$.
Use [the lower-tail estimate at primes](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
with its $\ln\ln X$ equal to $G$. The shifts here have
$0<|j|<2L$. To verify uniformity, use the prime cutoffs
$Z=\exp(G^2)$ and $Y=X^{1/(4b_0)}$, with $b_0$ the least even
integer at least $100G$. In the progression parameter for $t$
omit primes dividing $2Vc$ from the sieve of $p$. They already
miss $p$ and are below $Z$. At every remaining prime $b\le Y$
forbid the root of $p$, and for $b>Z$ also forbid the root of
$p+j$ independently with probability $1-e^{-\lambda w_b}$,
where $w_b=\min(v_2(b-1),\lfloor\log_2 G\rfloor)$ and
$\lambda=4\sqrt{\ln G/(2G)}$. The two roots are distinct
since $b>Z>|j|$.

The even Bonferroni bound through $b_0$ terms has total
rounding error $O(X^{1/2})$ and tail error $O(Te^{-10G})$
as in (6) of the linked proof. Each selected prime gives at
most two classes, $(2Y)^{b_0+1}<X^{1/2}$, and the sum of the
excluded proportions is at most $2G+O(1)$.
Multiply by $e^{\lambda(k+1)}$ to majorize one bad shift.
The main term is bounded by a constant times
$$
 \frac{T}{\ln Y}\frac{2Vc}{\varphi(2Vc)}
 \exp\left(\lambda(k+1-A_1)+\lambda^2 A_2/2\right),
$$
where $A_i=\sum_{Z<b\le Y}w_b^i/b$ over primes.
This follows from the product over the first roots by
Mertens and $1-e^{-x}\ge x-x^2/2$ for the second roots.
Equation (5) there gives $A_1=2G+O(\ln G)$ and
$A_2\le6G+O(\ln G)$. Thus the exponential is $O(G^{-40})$
eventually. The sum over $2k$ shifts is negligible relative
to the prime count since $L/\ln Y=O(G)$ and
$e^{\lambda(k+1)}=e^{o(G)}$.

At such a center
$$
       P_{n-1}\equiv (ct-2)/2\pmod{2^k}.
$$
Consequently two centers at the same $t$ split at
$m=u+v_2(c-c')$ whenever this number is at most $k$. This gives
(1) and $m\ge u+1\to\infty$. Also every gap is divisible by $V$.

## 4. Keeping the differences disjoint

For distinct $c,c'$ the number of $t$ with both $ct-1,c't-1$
prime is
$$
                         \ll T(\ln L)^{O(1)}/L^2.               \tag{6}
$$
Indeed outside the prime divisors of $2Vcc'(c-c')$ there are
two distinct roots. Apply the [elementary upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
to these two classes in the progression parameter for $t$.
The singular factor from omitted primes is $(\ln L)^{O(1)}$
by Mertens since $2Vcc'|c-c'|\le L^{O(1)}$, and the rounding
error $O(X^{.06})$ is negligible.

Delete incidences so that at each $t$ all remaining $c$ are
distinct modulo $2^{k-u}$, which exceeds $L^{1.38}$ eventually.
By (4) and (6) the deletion costs at most
$$
              O(TN^2(\ln L)^{O(1)}/(N_2 L^2))=o(TN/L)
$$
since $N/L=L^{.96+o(1)}$ and $N_2=L^{.966+o(1)}$.
All same-$t$ pairs now split by $k$.
We may also delete every pair of incidences at a common $t$
with $|H_D|\le Xe^{-C\sqrt L}$, deleting both endpoints.
Indeed the two delayed indices $v=ct+D,v'=c't+D$ lie on
$c'(v-D)=c(v'-D)$. There are $L^{O(1)}$ such lines, and
[the affine estimate](affine-pairs.md#1-truncation-on-a-line)
with the single coefficient $1$ gives $O(Xe^{-c_0\sqrt L})$
exceptional ordered pairs for suitable absolute $C,c_0>0$.
This is negligible. The uniqueness of $(c,t)$ at a center
makes this a bound on lost incidences.

Give each remaining center its label
$$
                    x(n)=P_{n+D}\bmod 2^{D+1}.
$$
First consider a maximal matching of same-$t$ pairs with
$x(n)=x(n')$. If there are at least $X^{1/4}$ edges, keep
one common $m$ and one value of $\Delta P_D\bmod2^{D+1+m}$.
This costs at most $k2^k$ since the lower $D+1$ bits vanish.
The resulting disjoint list is more than sufficient. In fact
even one such pair already conflicts with (3) by $H_D\ne0$.

Otherwise discard the endpoints of this matching. The number
of incidences is still $\gg TN/L$ and within each $t$ all
labels are distinct. By Cauchy–Schwarz there are now
$\gg T(N/L)^2$ unordered pairs at a common $t$. Take
$$
                 j=u+\lceil2\sqrt G\rceil .
$$
The total number with $m>j$ is at most
$O(TN^2(\ln L)^{O(1)}/(N_1 L^2))$ by the first row of (4)
and (6), negligible since $2^{j-u}>e^{\sqrt G}$.
Orient the remaining pairs by $n<n'$ and group them by
$$
                  \big(m,\ \Delta P_D\bmod 2^{D+1+m}\big).
$$
There are at most $j2^{D+1+j-k}=X L^{-2\ln2+o(1)}$ groups by
(5) and $j=o(G)$. Since
$$
            T(N/L)^2=X L^{-.88+o(1)},
$$
one group contains at least $L^{2\ln2-.88-o(1)}$ pairs.
Its graph has maximum degree two. Indeed each center determines
$t$ and a fixed signed difference of labels specifies the label
of its partner uniquely for each orientation. Within that $t$
a label occurs at most once. A greedy matching keeps at least
one third of the group, more than $\sqrt L$ eventually since
$2\ln2-.88>1/2$. This proves (1)–(2).

## 5. A common odd depth

For fixed $r$ choose a sufficiently large fixed $b$ in terms
of $r$ and take any $b$ disjoint pairs $(n_i,n'_i)$ from the
list. They all have centers divisible by $V$. The following
argument supplies many depths at which at least $r$ of them
work simultaneously.

For each $i$ choose a distinct prime $q_i$ between $L^2$ and
$2L^2$ avoiding all differences $n'_i-n_j$. These are nonzero
and each has $O(L)$ prime factors, so there are enough primes.
Let $W=4\prod_i q_i$ and choose $K_0$ within $W$ of $1.05X$
satisfying
$$
              K_0\equiv0\bmod4,\qquad K_0\equiv n'_i-1\bmod q_i.
$$
Take $x=\lfloor .024 X/W\rfloor$, $x\le v<2x$ and
$K=K_0-Wv$. Then $K\in[X,1.03X]$ and each $n'_i-1-K$ is odd
and divisible by $q_i$. Its half-totient is even except possibly
for powers of $q_i$, costing $O_b(L)$ depths in total.

Use [Maynard, Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
on the $b$ forms
$$
                  Wv+n_i-1-K_0 .
$$
The constants are positive and coprime to $W$ by the choices
above. The forms are admissible since at primes $\le b$ all
$n_i$ agree, and larger primes cannot be covered by $b$ roots.
Take all integers, all primes, coefficient exponent two,
$\theta=1/4$ and Maynard's $B=1$. The integer hypotheses are
immediate. Each prime interval has length $Wx\asymp X$ at size
$\asymp X$. Siegel–Walfisz gives normalized density $1+o(1)$
since $W=L^{O_b(1)}$ and $\ln x\sim L$. For the prime hypothesis
use [Bombieri–Vinogradov in prime-counting form](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at the two endpoints for the moduli $Wq$, $q\le x^{1/4}$,
all below $X^{1/3}$. This gives any fixed logarithmic saving
in the sum of maximum errors. Replacing the integral main term
by the actual count for each form times $\varphi(W)/\varphi(Wq)$
costs an additional factor $O(L)$ on the error at modulus $W$
by $\sum_{q\le x^{1/4}}1/\varphi(q)\ll L$. These estimates
suffice since $b$ is fixed. Thus taking $b$ large enough gives
$\gg_b x/(\ln x)^b$ parameters with at least $r$ prime hits.
Each hit is $3\bmod4$ and gives an odd half-totient.

Pigeonhole on $r$ hits after discarding the prime powers.
This proves the stated common-depth conclusion. The positions
lie in $[K+3,2K+2]$ for large $X$, and their weighted columns
read the respective prefixes modulo $2^K$. The equal incoming
totients in (1) give exact doubling at the next depth. To let
$r$ grow, take the threshold for each fixed $r$ large enough
also to leave at least $X^{1-1/r}$ depths.

The argument produces many exact collisions of the earlier
fractions. It gives no separation between the different $H_D$
in one class. Finding any such separation at unbounded scales
would prove irrationality by (3).
