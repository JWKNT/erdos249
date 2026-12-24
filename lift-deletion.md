# A high-bit test on prime pairs after deleting one middle entry

The [lift comparison](experiments/adjacent/lift_scan.md) asks
whether two rows with the same low residue split at the next bit.
Here we study how much the **actual high word** can concentrate
on prime pairs. We remove one summand from just one of the blocks.
The deleted and intact words cannot both concentrate, even if the
observer gets separate information from the two factors of the
missing argument. Rationality would force almost full entropy on
the deleted side.

The issue with applying the [matrix estimate](marker-matrices.md)
on prime pairs is that the two prime conditions cut out a sparse
subset of a product grid. We put a large factor into each potential
middle entry before applying the prime tuple theorem. We then
average the choices of factors and use a positive Fourier kernel
on a larger grid. The loss relative to this grid is only a power
of $\ln X$ after imposing one congruence.

## 1. High words

Write $L=\ln X$, $D=\lceil\log_2(8X)\rceil$,
$h=\lfloor L^{1/5}\rfloor$, $B=2^{D+1+h}$,
$a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$.
Choose **any one** offset
$$
          \tfrac13\log_2 X\le j\le \tfrac23\log_2 X.
$$
For a pair $(n,v)$ write
$$
 U=\sum_{l=1}^D 2^{D-l}(a_{n+l}-a_{v+l}),\qquad
 Z=\frac{U}{2B},\qquad
 Z'=Z-\frac{\varphi(n+j)}{M},\qquad M=2^{j+h+3}.
$$
Thus $Z'$ omits the one summand from $n+j$. Use the $h$-bit
word $[x]=\lfloor 2^h\{x\}\rfloor$. Its leading bit for $Z$ is
the bit of $U$ at weight $B$ in the lift comparison.

For each sufficiently large $X$ there are $\gg X/L$ depths
$K\in[X,1.03X]$, each with a sample of $X^{1-o(1)}$ disjoint pairs
in $[2.55X,2.58X]$ with the following properties.

* $n-1,v-1$ are prime, $P_{n-2},P_{v-2}$ are zero modulo $2^h$,
  and $n,v$ each have a fixed residue modulo $2^{h+2}$.
* $\varphi(n)=\varphi(v)$ and a common prime $p>D+2$ divides
  $n+D+1$ and $v+D+2$. Every fixed integer eventually divides
  every gap $n-v$.
* The positions $n-1-K,v-1-K$ give odd current pairing, first
  split at a common $m\asymp\ln L$, and exact doubling at the
  next step.
* Each pair is assigned a factorization $n+j=qr$ with
  $q\in[X^\rho,2X^\rho]$ prime and $q\nmid r$, for an absolute
  $\rho>0$.

Use uniform probability on any such constructed sample. Partition
the $(q,r)$ grid into at most $X^{\rho/4}$ rectangles
$\mathcal A\times\mathcal B$ in any way and let $T$ be the
rectangle containing the pair. The index sets of a rectangle
can be arbitrary. This includes the transcripts of deterministic
communication protocols of at most $(\rho/4)\log_2 X$ bits
between observers of $q$ and $r$, since each message just restricts
one of the two index sets along a fixed transcript.

With $H$ denoting entropy in bits, we have **unconditionally**
$$
              H([Z]\mid T)+H([Z']\mid T)\ge h-O(\ln L).          \tag{1}
$$
If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational, then eventually
$$
 H([Z]\mid T)=O(1),\qquad H([Z']\mid T)\ge h-O(\ln L).           \tag{2}
$$
In fact under rationality, for arbitrary real functions $f_T(q)$
and $g_T(r)$, the probability that
$$
                 \|Z'-f_T(q)-g_T(r)\|_{\mathbb R/\mathbb Z}
                              \le 2^{-h}
$$
is $\ll L^{C}2^{-h}$ for an absolute $C$. The same results hold
for deleting from the other side with the corresponding change
of signs and its own factorization. Both choices are available
on the same samples.

In particular rationality would give the following **simultaneous
oscillatory bound** on the remaining sum. With $e(x)=\exp(2\pi i x)$,
$$
 \sum_{1\le t\le 2^{h/2}}\ \sup_{T,F,G}
   \left|\mathbb E\big[e(tZ')F_T(q)G_T(r)\big]\right|^2
                  \ll L^C.                                    \tag{3}
$$
Here $T$ ranges over partitions into at most $X^{\rho/8}$
rectangles, $|F_T|,|G_T|\le1$, and **all** choices may depend on
$t$. We prove this at the end by almost orthogonality. A bias
at even a small fraction of these harmonics would suffice.

There is also a one-bit consequence under rationality.
For all but $o(h)$ values of $t\in[1,h]$, the bit of the
deleted integer sum at weight $2^{D+1+t}$ cannot be predicted
with success above $1/2+o(1)$ from the transcript of **any** deterministic protocol
of at most $(\rho/(4h))\log_2 X$ bits. The guess may additionally
use all bits at weights $2^{D+1+l}$ for $1\le l<t$ after the
protocol. Protocols can be chosen separately for every $t$.
These are precisely the successive lift bits as the parameter
$h$ in the modulus is varied down to one on this fixed sample.
The deleted sum here is $U-2^{D-j}a_{n+j}$ on the first side.

Thus proving that the remaining oscillatory sum after one
deletion has a prediction of this form succeeding on a proportion
$2^{-(1-\epsilon)h}$, for fixed $\epsilon>0$ at unbounded scales,
would suffice for irrationality. We do not obtain such a prediction.
In particular the result does not guarantee a split for intact
blocks within a fixed low residue. The samples fix the gap
contribution modulo $2B$ and do not condition on the low residue
of $U$.

## 2. Prime samples with movable large factors

Take a fixed $k$ large enough for two prime hits at level
$1/500$ and normalized density $1/2$ as in
[the progression argument](gain-scale.md#3-choosing-the-core-progression).
Take $\rho=1/(2000k)$. Apply
[the small multiplier construction](marker-replacements.md#2-small-multipliers-with-prime-placements-fixed-in-advance)
with this $k$ and its own precision $h_0=\lfloor\log_2 L\rfloor$.
It gives distinct odd $c_i\le L^{O_k(1)}$ with common totient,
ratios $1+o(1)$, all prime factors above $\ln h_0$ and
$$
 \lceil h_0/4\rceil\le v_2(c_i-c_b)<h_0\quad(i\ne b).
$$
It also gives distinct primes $p_{ib}>D+2$ of polylogarithmic
size for $i<b$ such that $c_i,c_b$ are $D+1,D+2$ respectively
modulo $p_{ib}$ and every other multiplier is one there.
Use the progression in
[its Section 3](marker-replacements.md#3-pivots-with-prime-predecessors)
for the variable $u$ in $n_i=c_i u$. It sets $u=2\bmod4$,
$u=-1$ modulo all the $p_{ib}$ and $u=0$ at odd prime powers
through $\lfloor\ln h_0\rfloor$. It guarantees $(u,c_i)=1$
and that all $c_i u-1$ are units at the primes of its modulus.
The modulus is $L^{O_k(1)}$. Refine the 2-part to fix
$u=2\bmod 2^{h+2}$.

Use the list $\mathcal D$ in
[the short-interval progression estimate](short-dyadic-collisions.md#2-prime-tuples-in-a-shrinking-interval)
with $H=1000k^2$, $J=10H$. Choose a different prime
$\ell_{il}\in[e^{10h},2e^{10h}]$ equal to one modulo $2^{h+1}$
for each $1\le i\le k$, $2\le l\le h+1$, avoiding all divisors
of the listed conductors. The
[power-of-two progression bound](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
gives exponentially many in $h$, while the list excludes only
$L^{O_k(1)}$ primes. Impose $c_i u=l\bmod\ell_{il}$. The forms
$c_b u-1$ stay units since $lc_b-c_i$ is nonzero and smaller
in absolute value than $\ell_{il}$. The resulting progression
$u=u_*\bmod W$ has $\ln W=O_k(h^2)$. At every prime hit
$c_i u-1$ we have $P_{n_i-2}=0\bmod2^h$ since
$2^h\mid a_{n_i-l}$ for $2\le l\le h+1$.

Now choose ordered distinct primes $q_i\in[X^\rho,2X^\rho]$
also avoiding all divisors of the list. For each choice impose
$$
                        c_i u=-j\bmod q_i .
$$
Again no prime candidate is obstructed since $jc_b+c_i$ is
positive and smaller than $q_i$. The new step is
$W'=W\prod_i q_i$. Use $u=u_0+W'w$ with $u_0$ a representative
of the new class within $W'$ of $2.55X/c_1$ and
$$
 x\le w<2x,\qquad x=\lfloor .008 X/(c_1 W')\rfloor.
$$
The ratio condition puts every $n_i$ in $[2.55X,2.58X]$.
All slopes are below $X^{.003}$ and $x=X^{1-k\rho+o(1)}$.
For each listed $d$ we have $d/(d,c_i W')>L^J$. Indeed the
new odd primes avoid $d$. The small exceptional conductor, if
present, has 2-part at most eight and exceeds every fixed power
of $L$. For all others $\ln d>L^{2/3}$ and the remaining log gcd
is $O_k(\ln L+h)$. Every prime outside the modulus exceeds $k$
eventually, so admissibility follows as well.

The cited short-interval estimate applies with the length
parameter $Y$ replaced by $X$. In its proof the relative lengths
$\tau$ are now bounded above and below by positive constants,
all the prime intervals are still in $[2X,3X]$, and the cost
$\tau^{-1}$ in the error estimates is bounded. The same application
of Maynard's theorem therefore gives $\gg x/L^k$ parameters
with at least two hits for every tuple of $q_i$.

Summing over $\gg (X^\rho/L)^k$ tuples produces
$\gg X/(W L^{C_0})$ different $u$ for some fixed $C_0$.
Indeed each $n_i+j$ has $O_\rho(1)$ prime divisors in that
range. Discard all $u$ with $q^2\mid c_i u+j$ for any such
prime and any $i$, at total cost $O_k(X^{1-\rho}+X^\rho)$
by counting progressions. Fix two hit indices $i<b$ by
pigeonholing, let $(n,v)=(c_i u,c_b u)$ and keep one factorization
on each side. We can retain disjoint pairs at constant cost
since each center occurs at most twice. The claimed marker
is $p_{ib}$ and the totient equality follows by multiplicativity.
At both hits $P_{n-1}=n/2-1\bmod 2^{h+1}$ and likewise for
$v$, giving $m=1+v_2(c_i-c_b)$. The gap assertion follows
from the conditions at the small prime powers.

The [two-position argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices of $K\in[X,1.03X]$ per pair with
$n-1-K$ prime $3\bmod4$ and $a_{v-1-K}$ even. Both positions
are between $K+4$ and $2K+2$ with room for the next step,
where the equal incoming totients double both label and tail
differences exactly. Counting incidences gives $\gg X/L$ depths
with samples of size at least
$$
                            X/(W L^{C_1})                      \tag{4}
$$
for a fixed $C_1$.

## 3. The missing summand on a product grid

For either side take $q$ in the indicated prime range and
$1\le r\le 4X^{1-\rho}$. In the sample $(q,r)$ determines $u$,
and on the first side
$$
 Z-Z'=\frac{(q-1)\varphi(r)}M,\qquad qr=c_i u_*+j\bmod c_i W.
$$
The sign reverses on the other side. We prove for every allowed
partition and functions and every fixed $C_2>0$ that
$$
 \Pr\big(\|Z-Z'-f_T(q)-g_T(r)\|_{\mathbb R/\mathbb Z}
                     \le C_2 2^{-h}\big)\ll_{C_2} L^{C_1}2^{-h}. \tag{5}
$$

By the [inverse totient bound](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
with parameter $L^{.6}$ at a dyadic scale comparable to
$4X^{1-\rho}$, omit $O(X^{1-\rho}e^{-L^{.6}})$ columns to
make the multiplicity of $\varphi(r)$ at most $X^{o(1)}$.
Even counting all rows the loss is negligible compared to
$2^{-h}$ times (4). On the rest, for $1\le |t|\le2^h$ the matrix
$$
                    e(t(q-1)\varphi(r)/M),\qquad
                    e(x)=\exp(2\pi i x)
$$
has Euclidean operator norm at most $X^{(1-\rho)/2+o(1)}$.
In fact reduce the denominator to $M'=M/(t,M)$.
The row frequencies are distinct modulo $M'$ since
$M'\gg X^{1/3}$. Each column frequency has multiplicity at most
$X^{o(1)}(1+4X^{1-\rho}/M')$ and $M'\le X^{2/3+o(1)}$.
The bound follows from the Fourier matrix norm $\sqrt{M'}$.

Retaining only the stated congruence on $qr$ cannot increase
this norm. Each $q$ is a unit modulo $c_i W$, so each row
selects one column class. Grouping rows by the selected class
gives a direct sum of submatrices. On each rectangle the
additional factors $e(-tf_T(q))$ and $e(-tg_T(r))$ just rotate
the rows and columns. Cauchy–Schwarz now bounds the sum on a
rectangle by $X^{1-\rho/2+o(1)}$, hence on the full masked grid
by $X^{1-\rho/4+o(1)}$.

Take $N=\lfloor 2^h/(4+4C_2)\rfloor$ and majorize the target arc
by $4|N^{-1}\sum_{l=0}^{N-1}e(lx)|^2$ at the phase difference.
This works by the sine formula on $\|x\|\le1/(4N)$.
The nonnegative majorant permits enlargement from the sample
to the masked grid. The constant coefficient $4/N$ costs
$O_{C_2}(2^{-h}X/W)$ since each row selects one class. All
nonconstant coefficients together cost $O(X^{1-\rho/4+o(1)})$
by their bounded absolute sum. Dividing by (4) proves (5).

## 4. Entropy and the rationality condition

Choosing in each rectangle a most frequent word of $Z-Z'$ as
the target in (5) shows that the mean conditional maximum word
probability is $\ll L^{C_1}2^{-h}$. By Jensen's inequality
$H([Z-Z']\mid T)\ge h-O(\ln L)$. Given $[Z],[Z']$ there are
at most two choices for $[Z-Z']$ by the possible borrow.
This proves (1).

Finally set $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$. Under rationality,
$s_{n-2-h}-s_{v-2-h}$ is integral eventually, because
$P_l+s_l=2^{l-1}(S-3/4)$ and all gaps are divisible by the
order of two modulo the fixed odd denominator. Iterating gives
$$
  Z\equiv -\frac{n-v}{2^{h+2}}
             -\frac{s_{n+D}-s_{v+D}}{2B} \pmod1 .
$$
Indeed the multiplier from $n-2-h$ to $n+D$ is $2B$, and the
equal incoming terms cancel. The first fraction is fixed modulo
one, while the second is $O(2^{-h})$. This gives (2), and (5)
with shifted centers gives the claimed prediction bound.

For the one-bit assertion take an optimal protocol separately
for each $t$ and refine all their transcript partitions together.
The refinement has at most $X^{\rho/4}$ rectangles, by taking
intersections. Write $b_t$ for the indicated bit. The $b_t$ in
increasing order are exactly $[Z']$ read from low to high.
For the common refinement $T$ we get by (2) and the chain rule
$$
 \sum_{t=1}^h (1-H(b_t\mid T,b_1,\ldots,b_{t-1}))=O(\ln L).
$$
If a bit has conditional probability $p$ of one, its entropy
deficit is at least $2(p-1/2)^2/\ln 2$ by the second derivative
of binary entropy. Averaging and using Cauchy–Schwarz, the sum
of squares of the best success advantages over $1/2$ is therefore
$O(\ln L)$ even with this refinement. Taking advantage threshold
$(\ln L/h)^{1/4}$ gives the assertion.

## 5. Cancellation for many harmonics simultaneously

Independently choose a partition and two weights as in (3)
for every $t$. Work on the congruence grid of Section 3 with
the exceptional columns removed, in Euclidean space with counting
measure. Write $Y(q,r)=(q-1)\varphi(r)/M$ for deletion from the
first side. Use vectors
$$
                v_t(q,r)=e(-tY(q,r))F_{T_t}(q)G_{T_t}(r).
$$
Their squared lengths are $O(X/W)$. For two distinct indices
their inner product uses the nonzero frequency $t-t'$ and the
common refinement of two partitions, with at most $X^{\rho/4}$
rectangles. On each rectangle the product of weights still
factors, with each factor bounded by one. The Fourier matrix
estimate of Section 3 bounds each such inner product by
$X^{1-\rho/4+o(1)}$. Since $2^{h/2}W=X^{o(1)}$, the maximum
absolute row sum of the Gram matrix is $O(X/W)$. In particular
for the sample indicator $I$ on this grid,
$$
              \sum_t |\langle I,v_t\rangle|^2
                       \ll (X/W)\|I\|_2^2 .
$$
Divide by the square of the original sample size and use (4).
Restoring all omitted columns costs $o(2^{-h})$ in each
average. Thus (3) with $-Y$ in place of $Z'$ holds
unconditionally, as the weights for each $t$ could maximize
its summand separately. Under rationality $Z'$ equals a fixed
translation of $-Y$ modulo one to within $O(2^{-h})$. Up to
constant phases this changes the averages by $O(t2^{-h})$
with sum of squared errors $O(2^{-h/2})$, proving (3).
The second side uses the opposite sign throughout.
