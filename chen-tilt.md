# Two signed positions beyond the leading term

Write $L=\ln X$, $B=\ln L$, $b=\ln B$, $Q=B^2/b$ and $Q_1=Q/\sqrt b$.
For every fixed $\xi<4\pi^3/9$ we can take
$$
               \mathcal D=\frac{\pi^2}{3}Q+\xi Q_1 .
$$
At every sufficiently large scale there are $X^{1-o(1)}$ disjoint
pairs $2.4X\le v<n\le2.7X$ with **two unit signs**, a strict drop,
exact recovery and normalized endpoint error at most
$$
                         X\exp(-\mathcal D).                     \tag{1}
$$
In fact we can use the full saving on the absolute endpoint errors
or the precision, or divide it as detailed below. This improves the
[previous exponent](chen-precision.md) even at $\xi=0$. The bound
is still $X^{1-o(1)}$, leaving the irrationality question open.

The change is to give extra weight to small prime factors of the
integers just before each center. This lets us take more primes
in the two multipliers while still getting the strict drop.
The cost of selecting those centers enters **once** in the count.
The joint estimate on pairs must recover the weights on both
sides to much higher relative accuracy than the cost of selection.

## 1. Statement

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$s_i=\sum_{h\ge1}2^{-h}a_{i+h}$ and $W(i)=2a_i+a_{i+1}$. Put
$\Delta f_j=f_{n+j}-f_{v+j}$, $M_j=1+v_2(\Delta P_j)$,
$e_j=\Delta s_j/2^{M_j}$. Take
$$
 s=\left\lfloor 2B+\frac{2\pi B}{\sqrt b}\right\rfloor,\qquad
 R_0=s+\lceil 3B^{9/10}\rceil .
$$
Take any $u,w,g_0,h_0\ge0$ summing to $\mathcal D$, and set
$r=R_0+\lceil u/\ln 2\rceil$. The pairs satisfy
$$
 \begin{gathered}
 W(n)=W(v),\quad 0<|\Delta a_0|\ll X e^{-h_0},\quad
 \Delta a_1=-2\Delta a_0,\quad n-v\ll Xe^{-g_0},\\
 M_{-1}>r,\qquad s\le M_0\le r-B^{9/10},\qquad
 M_1=M_{-1}+2=o(X),\\
 \Delta P_1=4\Delta P_{-1},\qquad
 0<|\Delta s_1|=4|\Delta s_{-1}|\le Xe^{-w},\qquad
 e_1=e_{-1}.
 \end{gathered}                                                   \tag{2}
$$
Thus (1) holds when $u+w=\mathcal D$.
For every pair there are $\gg X/L$ depths $K\in[X,1.03X]$
with $a_{n-1-K}$ odd and $a_{v-1-K}$ even. The same two positions
$n-1-K,v-1-K$ give visible levels at $K,K+1,K+2$ with signs
$+1,-1$. There are $\gg X/L$ common depths each supporting
$X^{1-o(1)}$ disjoint pairs.

## 2. Counting multiplier pairs

Take the family of [multipliers with a common totient divisor](chen-divisors.md#5-an-improvement-using-repeated-small-primes)
at the indicated $s$, excluding the possible exceptional prime at
scale $2X$ of the [progression estimate](chen-prog.md).
Use $V$ for the size parameter there, include $2^s$ in $G$, and
write $\varphi(c)=GC$, $\varphi(d)=GD$, with $d$ twice a member.
Retain the $P=(1-o(1))N^2$ pairs of multipliers with
$(c,d)=(C,D)=1$. Here $P$ is a count, distinct from the prefix $P_i$.
These choices satisfy the [variable multiplier hypotheses](chen-variable.md#1-setup-and-supply).
We need the following one-sided refinement of their count,
$$
 \ln\frac{PG}{V^2L^2}
 \ \ge\ \frac{\zeta(2)s^2}{2\ln s}-o(Q_1)
 \ =\ \frac{\pi^2}{3}Q+ \frac{2\pi^3}{3}Q_1+o(Q_1).             \tag{3}
$$
Indeed that construction has losses $O(s(\ln s)^2)$ in the
logarithm, apart from the estimate of the prime sum
$\sum_{j\le\ln s}\int_2^{s^2/j^2}\pi(t)\,dt/t$. The
[prime number theorem with remainder, modulus one](https://kskedlaya.org/ant/chapter-11.html)
gives $\int_2^Y\pi(t)\,dt/t=Y/\ln Y+O(Y/\ln^2 Y)$.
Using $\ln(s^2/j^2)\le2\ln s$ in the main terms and summing
the errors and the omitted $j^{-2}$ tail gives a lower bound
$\zeta(2)s^2/(2\ln s)-O(s^2/\ln^2 s)$. This suffices.
All the construction estimates are uniform here since $s/B\to2$.

## 3. Weights on individual centers

Use the same three auxiliary primes and the same two types of
factorization as in [the supply argument](chen-variable.md#1-setup-and-supply),
so $n=cp$, $n+1=dz_1z_2z_3 w'$ with $p$ prime and $w'$ prime or
a product of two primes. The symbol $w$ in (2) is reserved for
the real window. Let $\mathcal P$ contain all primes
$$
               \exp(B^{14})<\ell\le X^{1/B^{10}},
$$
omitting the possible exceptional prime. For $1\le i\le R_0$ set
$$
 \begin{aligned}
  f_\ell&=\min(v_2(\ell-1),\lceil3\log_2 B\rceil),&
  V_i(n)&=\sum_{\ell\in\mathcal P,\ \ell\mid n-i} f_\ell,\\
  \theta_i&=\frac{(R_0+2-i+3B^{9/10}-2B)_+}{6B},&
  x_{\ell i}&=\exp(\theta_i f_\ell)-1,\qquad
  Z=\prod_{\ell\in\mathcal P}\left(1+\frac{\sum_i x_{\ell i}}\ell\right).
 \end{aligned}
$$
Thus $0\le\theta_i\ll1/\sqrt b$ and $x_{\ell i}\le B^{o(1)}$.

An assignment marks at most $\lfloor B^3\rfloor$ different primes
$\ell$ with one index $i$ apiece. It prescribes $n\equiv i\bmod\ell$.
Write $m$ for their product. Use the nonnegative weight
$$
     \omega(n)=Z^{-1}\sum_{\text{assignments satisfied by }n}
                                   \prod_{(\ell,i)}x_{\ell i}.
$$
In particular $\omega(n)\le Z^{-1}\exp(\sum_i\theta_i V_i(n))$.
For any selected $P_0$ multiplier pairs the supply with these
weights has mass $\gg M=XP_0/(V^2L^2)$ even after imposing
$$
          2^{R_0}\mid P_{n-1},\qquad
          \omega(n)\le \mathcal H=
          \exp\left(\left(\frac{2\pi^3}{9}+o(1)\right)Q_1\right). \tag{4}
$$
Here and below the error in the cap can be chosen uniformly.

To prove this, first allow any number of marks. Give assignments
probability $Z^{-1}\prod_{(\ell,i)}(x_{\ell i}/\ell)$.
The choices are independent over primes. Their expected count is
$O(B^{2+o(1)})$, so the cutoff at $B^3$ loses probability $o(1)$.
The [weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
give, uniformly for $0\le t\le\max_i\theta_i$,
$$
 \sum_\ell \frac{f_\ell}{\ell}=2B+O(b),\qquad
 \sum_\ell \frac{f_\ell^2}{\ell}=6B+O(b),\qquad
 \sum_\ell \frac{f_\ell^3 e^{tf_\ell}}{\ell}=O(B).
$$
Indeed the logarithmic range has length $B-O(b)$ on the
$\ln\ln$ scale, and the geometric tail and the $O(2^{-a/2})$
errors at mark $a$ are summable even with the last weight.
The omitted tail beyond the cap costs $O(1)$ in the first two
formulas. Replacing each local probability denominator
$\ell+\sum_i x_{\ell i}$ by $\ell$ in moment calculations
costs $o(1)$ even after summing over the positions, by the
lower limit on $\ell$.

The sum of the marks $f_\ell$ assigned to index $i$ has mean
$$
                 m_i=\sum_\ell f_\ell x_{\ell i}/\ell+o(1)
                         =6B\theta_i+O(b+B\theta_i^2).
$$
Also $m_i\ge6B\theta_i-O(b)$ by $e^t\ge1+t$. Its variance is
$O(B)$, so with probability $1-o(1)$ all these sums are within
$B^{4/5}$ of their means by Bernstein's inequality, since the
summands are $O(b)$. Keep these assignments with $\le B^3$ marks.

For each retained assignment the [extra progression lemma](chen-prog.md)
gives
$$
              \gg X/(mcdz_1z_2z_3 L^2)
$$
centers with these data. Indeed $m\le X^{1/B^7}$ and the
residues $i,i+1$ are units at each prescribed prime, which exceeds
all multiplier and auxiliary factors. We can further require the
unassigned primes to contribute $2B+O(B^{4/5})$ to every $V_i$.
In the progression parameter at each unassigned prime $\ell$ the
two tests for the prime and rough candidates and the $R_0$
predecessor tests are distinct residues. In the independent
model the probability of avoiding the first two throughout is
$O(B^{48}/L^2)$ by Mertens. Conditional on avoidance each
predecessor has hit probability $1/(\ell-2)$. Removing assigned
primes changes the moment sums by $o(1)$. Bernstein's inequality
gives failure probability $\ll B\exp(-c_1 B^{3/5})$ for some
$c_1>0$. The [finite record transfer](chen-tail.md#2-independence-with-a-sufficiently-small-error)
applies with mean number of hits $O(B^2)$ and truncation
$\lceil B^3\rceil$. Its factorial error is $\exp(-\Omega(B^3\ln B))$
and rounding costs $X^{-1+o(1)}$ in probability, since the
progression has length $X^{1-o(1)}$ and products of twice
the truncation length are $X^{o(1)}$. This removes $o(1)$ of the
lower bound. Summing with the assignment weights gives
the claim on mass by the auxiliary prime reciprocal sums.

Indeed the retained centers have
$V_i(n)=2B+m_i+O(B^{4/5})\ge R_0+2-i$ for every $i$.
Thus $2^{R_0+1-i}\mid a_{n-i}$ as needed. For the cap, Taylor
expansion gives
$$
 \ln Z=\sum_i \big(2B\theta_i+3B\theta_i^2
                  +O(b\theta_i+B\theta_i^3)\big)+o(1).
$$
Consequently
$$
 \ln\omega(n)\le 3B\sum_i\theta_i^2+o(Q_1)
       =\frac{(s-2B)^3}{36 B}+o(Q_1)
       =\frac{2\pi^3}{9}Q_1+o(Q_1).
$$
Only $O(B/\sqrt b)$ terms are active. The errors involving
$B^{4/5}\theta_i$ and $B\theta_i^3$ sum to $o(Q_1)$, and
shifting the endpoint of the quadratic sum by $O(B^{9/10})$
has the same negligible effect. This proves (4).

## 4. Weighted pairs on the common progression

Restrict to either type separately. For $k\ge0$ integral and
$\lambda\ge0$ with $k,\lambda=O(Q)$, take pairs of distinct
centers satisfying (4) and
$$
 W(n)=W(n'),\qquad 2^k\mid C(p-1)-C'(p'-1),\qquad
 |s_{n+1}-s_{n'+1}|\le X e^{-\lambda}.
$$
We claim that
$$
 \sum_{n,n'}\omega(n)\omega(n')
       \ll \frac{XGP_0^2}{V^4L^4}\,2^{-k}
                                \exp(-\lambda+O(\sqrt B)).      \tag{5}
$$
The main issue is the factor $\mathcal H^2$ we would lose by
directly applying the [unweighted count](chen-variable.md#2-a-uniform-collision-bound).

In this section use the notation $j,t,q,u,b,A,H,T,g,J,R,D_0,Z_*$
of that count locally, so in particular $u=dZ_*$,
$b=D\prod_{h\le j}(z_h-1)$, $H=(2Cu+cb)t-cb$ and $g=(H,H')$.
Use the interval bound
$$
       \ll \frac{XG}{V^4 2^k}\frac{gJ}{Z_* Z_*' t t'}           \tag{6}
$$
on each common progression, including the congruence.
The four large prime forms have distinct rational roots on
every contributing line. In all the exceptional cases below
we may charge the cap $\mathcal H^2=\exp(o(Q))$.

* As in [Sections 4 and 5 of the count](chen-variable.md#4-summing-the-progression-weights),
  the cases $R=R'$, length below $X^\delta$ and failure of the
  real window determinant test through $L^2$ are negligible.
  Their respective savings before charging the cap are at least
  $\exp(B^3/2)$, $X^{\delta/2}$ and $\exp(B^{10})$ against the
  right side of (5), by the bounds there. For the remaining lines
  $g\le |D_0|\le\exp(O(B^{2j+1}))$.
* Discard $t=t'$. Indeed $\sum_t 1/t^2$ is $O(\exp(-B^7))$ when
  $j=2$ and $O(X^{-.09})$ when $j=3$. These savings dominate
  the respective bounds on $g$ and all losses including dropping
  $J\le2^k$ into (6) and counting without prime restrictions.
  The sums over auxiliary primes of $1/Z_*$ are bounded.
* Discard any line where $n-i$ or $n'-i$ vanishes identically
  modulo a prime $\ell\in\mathcal P$ for some $1\le i\le R_0$.
  This cannot happen at $j=2$ since all prime divisors of the
  slopes are smaller. For $j=3$ the slope of $n$ has the form
  $cut(H'/g)(2^k/J)$. Thus $\ell\mid H'$ is necessary for
  the first condition, since $t>X^{.09}$ and $cu$ is small.
  It fixes $t'$ modulo $\ell$. The identity
  $A'H'q'=c'A'(T+R')+c'b'H'$ implies $T=-R'\bmod\ell$.
  Substituting in the equation for $p$ gives
  $$
             iH\equiv c\{ut(-R'+2C)+b(t-1)(ut-1)\}\pmod\ell.
  $$
  All fixed coefficients and denominators here have logarithmic
  size $O(B^7)$. The quadratic coefficient $cub$ is a unit, so
  at most two classes of $t$ are possible. The other side has
  the same bound. On dyadic boxes of side lengths $\gg X^{.09}$
  the proportion of integer pairs lost is at most
  $O(B\sum_{\ell\in\mathcal P}1/\ell^2)\ll B\exp(-B^{14})$.
  Even with the $O(L^2)$ boxes, the bound on $g$ and the cap,
  this is negligible in (6).

Now the $2R_0$ predecessor forms $n-i,n'-i$ have pairwise
distinct rational roots. Indeed the root of $n-i$ in $T$ is
$$
           -2C-b(t-1)+\frac{(i+1)b(t-1)}{ut}+\frac{2Ci}{c}.
$$
The prime $t$ exceeds $u,b,c,R_0+1$ on both sides, so survives
in its denominator and cannot occur in the primed denominator
when $t\ne t'$. Substitution of the common progression preserves
distinctness.

Expand the two weights. Each pair of compatible assignments gives
one class modulo the product $m'$ of the distinct marked primes,
since an identically vanishing predecessor has been excluded.
Here $m'\le X^{2/B^7}$. Its interval has length at most twice
the original length divided by $m'$ and at least $X^{\delta/2}$
for large $X$. On this progression the real window test through
$L^2$ is unchanged, since the new step is invertible there.
The [real window proof](chen-windows.md#1-a-window-on-one-line)
with the [enlarged ranges](chen-variable.md#5-the-real-window-on-the-lines)
therefore saves a factor $L^{-4}\exp(-\lambda+O(\sqrt B))$
relative to this length. To see the size of the error explicitly,
the low frequency integral costs $O(\exp(\sqrt B))$ and the
higher frequency integral is bounded. The sieve starting above
$\exp(B^3)$ loses $O(B^{12})$ relative to $L^{-4}$, up to a
bounded factor from exceptional primes there since the slopes
and nonzero determinants are polynomially bounded. Rounding and
the record truncation errors are negligible as in that proof.

For the sum of the factors $1/m'$ with their weights, primes
where two distinct predecessor roots coincide modulo $\ell$
require care. Such primes divide the product of the nonzero
pairwise determinants of the predecessor forms, of log size
$O(B^2 L)$. At every other prime the local sum, ignoring the
assignment cutoffs for an upper bound, is at most
$$
       1+2\sum_i x_{\ell i}/\ell
                     \le (1+\sum_i x_{\ell i}/\ell)^2.
$$
At exceptional primes an additional
$(\sum_i x_{\ell i})^2/\ell$ suffices even allowing every cross
pair. Their total extra cost is $O(B^{4+o(1)}L\exp(-B^{14}))=o(1)$.
Thus the assignment sum is at most $(1+o(1))Z^2$ before
normalization. Finally, [the summation in (9)](chen-variable.md#4-summing-the-progression-weights)
costs only $B^{O(1)}$ since the divisor product and the number of
two-adic levels there are both polynomial in $B$. Summing (6)
now proves (5).

## 5. Matching and the odd pairing

As in [the two-ratio grouping](chen-precision.md#2-supply-and-grouping-by-two-ratios)
bin the approximations to $W(n)/n$ and $a_n/W(n)$ at widths
$e^{-g_0}$ and $e^{-h_0}$. Their errors $O(\exp(-B^3))$ are
negligible. Keep groups of at least $P_0\gg P e^{-g_0-h_0}$
multiplier pairs, retaining at least half the original pairs in
total. In each keep the type of larger mass in (4).

Use the key
$$
 \left(W(n),P_{n-1}\bmod 2^r,
                        \left\lfloor s_{n+1}e^w/X\right\rfloor\right).
$$
There are $O(A_0)$ keys, where $A_0=(X/G)2^{r-R_0}e^w$ by (4).
By (3) and the cap in (4),
$$
 \ln\frac{M}{A_0\mathcal H}
     \ge \left(\frac{4\pi^3}{9}-\xi+o(1)\right)Q_1\to\infty .
$$
Hence any subset with mass at least a fixed positive multiple
of $M$ has ordered off-diagonal matches of total product weight
$\gg M^2/A_0$. Indeed Cauchy–Schwarz gives the square of its
mass divided by the key count, and the diagonal costs at most
$\mathcal H$ times its mass.

Put $k=\lfloor r-s-B^{9/10}\rfloor$. Discard matches with
$2^k\mid C(p-1)-C'(p'-1)$ or with $|\Delta s_1|\le Xe^{-2\mathcal D}$.
Apply (5) at $(k,w)$ and $(0,2\mathcal D)$ respectively.
The total cost divided by $M^2/A_0$ is at most
$$
     2^{r-R_0}\exp(O(\sqrt B))
           \left(2^{-k}+\exp(w-2\mathcal D)\right)=o(1).
$$
Here $R_0-s\ge3B^{9/10}$ is essential. A maximal disjoint matching
therefore has $\gg M/\mathcal H$ pairs, since the remaining mass
must be less than half the original. Factor sizes recover each
representation uniquely, so summing across groups gives
$X^{1-o(1)}$ disjoint pairs.

On these matches $2^r\mid\Delta P_{-1}$ while
$$
             1+v_2(\Delta a_0)
             =s+v_2(C(p-1)-C'(p'-1))\le s+k-1 .
$$
This gives the strict drop by $\Delta P_0=2\Delta P_{-1}+\Delta a_0$.
The equal weighted sums give both factors of four. The two ratio
bins give the stated gap and increment bounds, with the gap also
$\ll X\exp(-c_2 B)$ for some $c_2>0$ by the multiplier sizes.
The [visibility argument](chen-precision.md#4-visibility-and-odd-pairing)
applies with interval length a sufficiently large constant times
$X\min(e^{-g_0},\exp(-c_2 B))$. Indeed the ratio of upper to lower
bounds on $|\Delta s_1|$ is at most $\exp(O(Q))$, so only $O(Q)$
pairs per interval need be removed. This costs $X^{o(1)}$ pairs
and gives $M_1=o(X)$. The [translated-prime argument](two-unit-return.md#6-returning-to-the-two-columns)
then gives the odd pairing and common depths in Section 1.

For the choice of constant in $s$, using $s=2B+dB/\sqrt b+O(1)$
with any fixed $d>0$ gives the second coefficient
$2\zeta(2)d-d^3/36$. It is maximal at $d=2\pi$. This optimizes
that one parameter in this proof. It gives no upper bound on what
is achievable by other ways of matching.
