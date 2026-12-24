# Equal totients and an exact first split on the same pair

The two unit coefficients are $+1,-1$. We can force the first
differing bit, exact doubling at the next depth and odd pairing
together at every sufficiently large scale. The error estimate
is weaker than the one in [the large fiber argument](equal-fibers.md),
where the split is open. This proof uses only classical inputs.

## 1. Statement

Put $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
Let $L=\ln X$ and $h=\lfloor\sqrt L/\ln L\rfloor$.

For every sufficiently large $X$ there are $X^{1-o(1)}$ disjoint
pairs $n_1<n_2$ in $[2.4X,2.7X]$ with $\varphi(n_1)=\varphi(n_2)$.
There is a **common** level $m=h+O((\ln L)^2)$ for which, writing
$p_i=P_{n_1+i}-P_{n_2+i}$ and $t_i=s_{n_1+i}-s_{n_2+i}$,
$$
 v_2(p_{-1})=m-1,\qquad p_0=2p_{-1},\qquad t_0=2t_{-1},
 \qquad |t_0|\ll X\,2^{-h}.
$$
For $\gg X/L$ common depths $K\in[X,1.05X]$ we can retain
$X^{1-o(1)}$ of the pairs with $a_{n_1-1-K}-a_{n_2-1-K}$ odd.
Each such pair uses the same two positions at $K,K+1$ and gives
the exact midpoints at levels $m,m+1$.

The [normalized error](experiments/adjacent/equal_steps.md)
at both depths is $|t_0|/2^{m+1}\ll X\,2^{-2h}$. This upper
bound grows with $X$. Proving that some actual normalized
errors tend to zero remains open.

## 2. Two close factors of equal totient

Put $Y=h(\ln h)^2$. Use all primes $10h<p\le Y$ with
$p\equiv1\pmod{210}$. By the [prime number theorem in arithmetic
progressions](https://kskedlaya.org/ant/chapter-11.html) their
number is $N\sim Y/(48\ln Y)$. Form all $2^N$ squarefree
products $c$ from this set. Count the possible values of
$\varphi(c)=\prod_{p\mid c}(p-1)$.

* The exponents at primes through $\sqrt Y$ have
  $\exp(O(\sqrt Y\ln Y))=\exp(o(N))$ possible vectors,
  since each exponent is at most $N\log_2 Y$.
* Each $p-1$ has at most one prime divisor above $\sqrt Y$,
  of exponent one. Such a prime is at most $Y/210$ because
  $210\mid p-1$. Thus the large exponents have total at most
  $N$ in $r\le(48/210+o(1))N$ coordinates. The count is at
  most $\binom{N+r}{r}\le\exp(0.61N)$ for large $N$, by
  Stirling's formula.

Bin $\ln c$ in intervals of width $e^{-h}/2$. This adds
$O(1+N\ln Y\,e^h)=\exp(o(N))$ possibilities. Since
$0.61<\ln 2$, two products satisfy
$$
  c_1<c_2<(1+e^{-h})c_1,\qquad \varphi(c_1)=\varphi(c_2).
$$
Both have logarithm $O(Y)=o(L)$. We will use $n_i=c_i u$
with $(u,c_1c_2)=1$. This preserves the equality exactly.

## 3. Forcing one low valuation in the preceding block

Vary $u$ over the interval $2.45X\le c_1u\le2.55X$.
Set $z=e^h$ and write
$$
  F_{i,j}=(c_i u+j)/j\quad(i=1,2,\ 1\le j\le h),
  \qquad A=(c_1 u-h)/h.
$$
We will ensure that none of these $2h+1$ integers has a prime
divisor through $z$. First put $u$ in one residue class modulo $M$.

1. Require $u$ divisible by
   $\operatorname{lcm}(1,\ldots,10h)\prod_{p\le10h}p$.
   All displayed forms are then integers equal to $1$ or $-1$
   modulo every prime through $10h$.
2. At each prime dividing $c_1c_2$ choose a nonzero residue
   for $u$ avoiding all roots of the displayed forms.
   There are at most $2h+2$ forbidden classes.
3. In the list $c_i u-j$ for $1\le j\le2h$, $i=1,2$,
   omit just $c_1 u-h$. For each remaining entry choose $2h+1$
   fresh primes in $(L^3,2L^3]$ and force the entry to vanish
   at those primes. Avoid all primes dividing a nonzero
   determinant of two forms in the combined list $c_i u+b$,
   $-2h\le b\le h$, $b\ne0$. No two distinct forms here
   have zero determinant. For different slopes, two different
   offsets of the same sign have ratios separated from one
   by at least $1/(2h)$, whereas $c_2/c_1-1<e^{-h}$.
   The determinants exclude at most $O(h^2(Y+\ln h))$
   primes by their sizes, leaving more than enough by the
   prime number theorem. These congruences therefore never
   force a zero of any displayed form.

Take $M$ to be the product of the modulus in step 1 and the
distinct primes in steps 2 and 3. Then
$$
 \ln M=O(h\ln h+Y+h^2\ln L)=o(L),\qquad v_2(M)=O(\ln h).
$$
Write $u=u_0+Mb$. The interval for $b$ has length
$T=X^{1-o(1)}$. Every preceding entry except $c_1u-h$
has half-totient divisible by $2^{2h}$ by step 3.
We next bound the valuation of the exceptional entry while
retaining the forward conditions.

## 4. Sifting and bounding the exceptional valuation

For a prime $p\le z$ outside $M$, all the displayed forms
have invertible slope in $b$. Let $\nu(p)\le2h+1$ be the
number of residues excluded by them. Put
$$
  V=\prod_{p\le z,\ p\nmid M}(1-\nu(p)/p).
$$
Since $p>10h$ here, Mertens' estimate gives
$V\ge\exp(-O(h\ln L))=X^{-o(1)}$. In any progression in
$b$ of step coprime to these sieve primes, of length $U\ge X^{1/3}$
in its own parameter, the number surviving is
$(1+o(1))UV$, uniformly. Indeed truncate inclusion-exclusion
at consecutive even and odd orders near $R=C h\ln L$.
For $S=\sum\nu(p)/p=O(h\ln L)$ the omitted main terms are
bounded relatively to $U$ by $\sum_{r\ge R-1}S^r/r!=o(V)$
for a sufficiently large absolute $C$. The total rounding
error is at most $(1+(2h+1)z)^{R+1}=\exp(O(h^2\ln L))=X^{o(1)}$
by the Chinese remainder theorem. This proves both bounds.

Among the survivors, each prime $z<p\le\sqrt X$ divides
$A$ with probability $\le2/p$. The extra congruence cuts
out one progression in $b$ of step $p$, to which the same
estimate applies. (The prime factors of $c_1 M$ are below
$z$ for large $X$.) Thus the mean contribution of these primes
to $v_2(\varphi(A))$ is
$$
 \ll\sum_{p\le\sqrt X}\frac{v_2(p-1)}p\ll (\ln L)^2.
$$
For the last bound count divisibility by $2^k$.
For $k\le 3\log_2 L$ use Mertens' bound at each $k$,
and above that sum over all $1+2^k d$ with $d\ge1$, costing
$O(L\,2^{-k})$ at each $k$.

There is at most one prime factor $p>\sqrt X$ since $A<X$.
For $B=\lceil 5\log_2 L\rceil$ bound the probability that
such a factor has $2^B\mid p-1$. Write $A=pw$.
Then $w\le\sqrt X$ has no prime divisor through $z$,
and $A\equiv w\pmod{2^B w}$. As a function of $b$,
$A$ has slope $c_1M/h$. Its gcd with $2^B w$ is at most
$2^{v_2(M)}\le20h$. Thus for each possible $w$ there is
at most one progression of step between $2^B w/(20h)$ and
$2^B w$, coprime to the sieve primes. Its length is at least
$X^{1/3}$ when compatible. Summing the uniform upper bound
gives probability $O(h L/2^B)=o(1)$.

All prime factors of $A$ are odd, so their multiplicities
do not add to the valuation beyond $v_2(p-1)$ per distinct
prime. By Markov's inequality a positive fraction of the
$X^{1-o(1)}$ survivors have $v_2(\varphi(A))=O((\ln L)^2)$.
Since $(A,h)=1$, these give
$$
  d=v_2(a_{n_1-h})=v_2(\varphi(h))+v_2(\varphi(A))-1
   =O((\ln L)^2).
$$

## 5. Reading off the split and the real error

Modulo $2^{2h}$ only $2^{h-1}a_{n_1-h}$ survives in
$p_{-1}$. Hence $m=h+d$ exactly. Pigeonhole on $d$ to keep
one common level. Equality of the incoming totients gives
$p_0=2p_{-1}$ and $t_0=2t_{-1}$.

For $1\le j\le h$, each $F_{i,j}$ is coprime to $j$ and
has at most $O(L/h)$ prime factors, all above $e^h$. Thus
$$
 \frac{\varphi(n_i+j)}{n_i+j}
   =\frac{\varphi(j)}{j}\big(1+O((L/h)e^{-h})\big).
$$
Since $n_2-n_1\ll Xe^{-h}$, these terms together contribute
$O(X(L/h)e^{-h})$ to $|t_0|$. The remaining geometric tail
is $O(X2^{-h})$ by $a_k\le k/2$, proving the estimate.

Each endpoint can occur in at most two pairs because the
two slopes are fixed, so greedy selection retains a constant
fraction as disjoint pairs. For each pair the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths with odd pairing. Indeed as $K$ varies
in $[X,1.05X]$ the first position $n_1-1-K$ runs over an
interval of length $0.05X+O(1)$, and the other is at a fixed
nonzero shift. Both positions stay in the permitted ranges at
both depths. The columns agree with the prefixes modulo the
required powers of two since $m+1<K$. Counting incidences
gives the asserted common depths.
