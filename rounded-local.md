# A rounded local test and a limit from multiplicativity

All logarithms are base two unless indicated. Write
$S=\sum_{h\ge1}\varphi(h)2^{-h}$. We first give an exact subset
collision test using $(1+o(1))\log n$ neighboring totients. We then
give an obstruction just below $\log n$ in the class of functions
obeying any fixed finite set of prime laws. The obstruction applies
even when testing several fixed dilations at once.

## 1. Fewer totients by rounding each column

Fix a positive integer function $m=m(n)$ tending to infinity with
$m=o(\log n)$ and $m(n+1)-m(n)\in\{0,1\}$ eventually. For example
one may take $m=\lceil\log\log n\rceil$ at $n\ge4$. Put
$$
 \ell=\lceil\log n\rceil,\qquad
 d=m+\lceil\log m\rceil+5,\qquad D=\ell+d .
$$
For $0\le i<m$ form the integer
$$
 X_i=\left\lfloor
       2^{-\ell}\sum_{j=1}^D 2^{D-j}\frac{\varphi(n+i+j)}2
     \right\rfloor .
$$
Test the $2^m$ ordinary subset sums of these integers modulo $2^d$.
This differs from [the unrounded test](experiments/local.md)
by discarding the lowest $\ell$ bits of each column before adding.
The last argument is $n+D+m-1$, using exactly
$$
 D+m-1=\lceil\log n\rceil+2m+\lceil\log m\rceil+4
$$
consecutive positions. The excess over $\log n$ can tend to
infinity arbitrarily slowly.

**Theorem.** The following conditions are equivalent.

1. $S$ is irrational.
2. At unbounded starts $n$ all these subset residues are distinct.
3. At unbounded starts $n$ any two of these subset residues are
   separated on the circle modulo $2^d$ by at least $2^{d-m}/16$.

**Proof.** Put $t_h=\sum_{j\ge1}2^{-j}\varphi(h+j)/2$, so that
$t_h\equiv2^{h-1}S\pmod1$ for $h\ge3$. With $\alpha_n=2^{n-1}S$
we have
$$
 X_i=2^d t_{n+i}-e_i,\qquad
 0\le e_i<1+2^{-\ell}t_{n+i+D}\le2
 \tag{1}
$$
for all sufficiently large $n$, since $t_h\le(h+2)/2$.
If $S$ is rational with odd denominator part $q$, then $qt_{n+i}$
is integral eventually. Thus the subset sums after multiplication
by $q$ are congruent to integers in $[-2qm,0]$ by (1).
Multiplication by $q$ is invertible modulo $2^d$, so there are at
most $2qm+1<2^m$ distinct residues eventually. This proves
$2\Rightarrow1$.

If $S$ is irrational, at unbounded starts
$$
 \|u\alpha_n\|\ge 2^{-m}/8 \qquad (1\le u<2^m),
 \tag{2}
$$
where $\|\cdot\|$ is distance to an integer. Otherwise at every
large $n$ choose a violating multiplier $u_n$ and nearest integer
$h_n$. Write $m'=m(n+1)$. The integer
$2u_{n+1}h_n-u_n h_{n+1}$ has absolute value at most
$(2^{1+m'-m}+2^{m-m'})/8<1$. It therefore vanishes, making
$h_n/(2^{n-1}u_n)$ eventually constant with limit $S$.

At a start satisfying (2), for any nonzero difference $y_i$ of two
binary digit vectors, $U=\sum_{i<m}2^i y_i$ satisfies
$1\le|U|<2^m$. Equation (1) gives
$$
 \operatorname{dist}\left(\sum_i y_iX_i,2^d\mathbb Z\right)
 \ge 2^d\|U\alpha_n\|-2m
 \ge 2^{d-m}/16.
$$
This proves $1\Rightarrow3$, and $3\Rightarrow2$ is immediate.
Nothing here supplies unbounded good starts for the actual totient.

### 1.1. Exactly $\lceil\log n\rceil$ positions with a periodic label

A different criterion can use exactly $\ell=\lceil\log n\rceil$
positions at each start if we test for an eventual periodic fit.
Define
$$
 P_n=\sum_{j=1}^\ell 2^{\ell-j}\varphi(n+j)/2,\qquad
 c=\frac{19}{48}+\frac1{1024}<\frac25 .
$$
Then $S$ is rational if and only if there is a positive integer
$H$ and an assignment of circle points $c_r$ to residues $r\bmod H$
with $c_{r+1}=2c_r\bmod1$ such that eventually
$$
 c_{n\bmod H}-P_n/2^\ell\in[0,c]\pmod1.
 \tag{3a}
$$
For each fixed $H$ there are only $2^H-1$ choices of such a cycle,
since $(2^H-1)c_0\equiv0\pmod1$.

Indeed $t_h\le19h/48+O(1)$. To see this, bound
$\varphi(m)/m\le(1-\mathbf1_{2\mid m}/2)(1-\mathbf1_{3\mid m}/3)$.
After replacing $h+j$ by $h$ at cost $O(1)$, the parity factor
alone gives $h/3$ for odd $h$ and $5h/12$ for even $h$.
For even $h$ the first multiple of three occurs at $j=1,2$ or $3$,
costing at least $h/48$ in each case.
Consequently, for large $n$ we have
$$
 \alpha_n-P_n/2^\ell\equiv 2^{-\ell}t_{n+\ell}\in[0,c]\pmod1 .
$$
If $S$ is rational then $\alpha_n$ is eventually periodic modulo
one and follows the doubling map, giving (3a).

Conversely (3a) implies $d_n=\|\alpha_n-c_{n\bmod H}\|\le c$
eventually, since both points lie in the same arc of length $c$.
These distances obey $d_{n+1}=\min(2d_n,1-2d_n)$. A positive
distance eventually exceeds $c/2$ by doubling. Once $d_n>c/2$,
we must have $d_{n+1}=1-2d_n\ge1-2c>c/2$. The only orbit
bounded forever under this affine map is its fixed point $1/3$,
since deviations multiply by $-2$. Thus $\alpha_n$ is rational
modulo one for large $n$, proving rationality of $S$.

This test quantifies over candidate cycles. It does not give one
single predicate that has to succeed at unbounded individual starts,
as in Section 1.

## 2. What shorter windows cannot certify using fixed prime laws

Fix $P\ge2$, a positive integer $w$, an integer $b\ge2$, and a
nonempty finite set $\mathcal A$ of positive integer dilations.
There is a constant $C$ depending only on these data such that
the following holds. For **any** infinite set of starts $\mathcal N$
and any prescribed prefix length $B_0$, there are an infinite subset
$\mathcal N'\subseteq\mathcal N$ and a single positive integer
function $f$ with the following properties.

* $\varphi(t)\le f(t)\le t$ and $f(t)\equiv\varphi(t)\pmod{2^b}$
  for all positive integers $t$.
* There is equality $f(t)=\varphi(t)$ on the prefix $t\le B_0$,
  on every integer with at most $w$ distinct prime factors,
  and simultaneously on every window
  $$
    t=an+j,\qquad a\in\mathcal A,\quad n\in\mathcal N',\quad
    1\le j\le H(n)=\lfloor\log n\rfloor-C .
    \tag{3}
  $$
* For every prime $p\le P$ and every $t\ge1$,
  $f(pt)=(p-1+\mathbf1_{p\mid t})f(t)$.
* The sum $\sum_{t\ge1}f(t)2^{-t}$ is a dyadic rational.

More generally, there is a nondegenerate interval of attainable
sums for the same starts, with a separate function for each value.
Thus the same windows permit both rational and irrational sums.
For any nonnegative integer lengths $H(n)$ with
$\log n-H(n)\to\infty$ the
relative changes $(f(t)-\varphi(t))/t$ can also be bounded
uniformly by any prescribed positive constant.

Consequently, if a test at a single start uses only the data (3)
and those fixed laws and is claimed to imply irrationality whenever
it succeeds at unbounded starts for **any** function in this class,
it cannot succeed at unbounded starts for $\varphi$. Otherwise use
its successful starts as $\mathcal N$. This statement does not
impose a limit on methods using the full multiplicativity of the
totient, growing sets of prime laws, or comparisons between many
different starts. The proof adapts the [small-prime comparison](comparison.md)
to protect prescribed windows.

## 3. Separating the protected indices

Enlarge $P$ if needed so that every prime divisor of an element of
$\mathcal A$ is at most $P$. A positive integer is smooth if all
its prime factors are $\le P$, and rough if they are $>P$. Write
each $t=sr$ with $s$ smooth and $r$ rough, allowing one in both
roles. We will leave unchanged every rough part $r$ of any argument
in the protected windows. We need two elementary applications of
[Ridout’s theorem, Adamczewski and Bell, Theorem 4.7](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=14).

For any fixed $\epsilon>0$, the pairs of positive integers $x,y$
with smooth parts $s_x,s_y$ and
$$
 \frac{x|x-y|}{s_xs_y}<\max(x,y)^{-\epsilon}
 \tag{4}
$$
have only finitely many ratios $x/y$. We need this only for $x/y\in[1/2,2]$.
Dividing both entries by their gcd cannot increase the left
side of (4), since the smooth part of the gcd is at most the
gcd. For the reduced entries $u,v$ the left side is
$uv |1-u/v|/(s_u s_v)$. Thus
$|1-u/v|/(s_u s_v)\le 2v^{-2-\epsilon}$.
Apply Ridout’s theorem to the algebraic number one with exponent
$\epsilon/2$, allowing the finitely many bounded denominators
separately. Ratios outside this interval cannot occur for large
$\max(x,y)$ in (4), since $s_x\le x$ and $s_y\le y$.

First, among all the $an+j$ of a given large start, at most one
distinct rough part can be $\le n^{1/4}$. For two such arguments
$t=an+j$ and $t'=a'n+j'$, use $x=a't$, $y=at'$. The rough parts
are unchanged, so $s_x,s_y\gg n^{3/4}$, while $x,y\asymp n$ and
$|x-y|=O(\log n)$. Equation (4) with $\epsilon=1/4$ applies.
The ratios tend uniformly to one and belong to a finite set, hence
$x=y$ for large $n$, giving the same rough part.

Second, distinct smooth integers $x,y\le C_1 n$ have
$$
 \frac{|x-y|}{\max(x,y)}\gg_{P,C_1} n^{-1/8}
 \tag{5}
$$
for each fixed $C_1$. Take $x\le y$ and $\epsilon=1/8$ in (4).
Outside the finite ratio set the left side of (5) is at least
$y^{-1/8}$, and within it nonzero gaps are bounded below by a
positive constant.

For the larger rough parts use the label $\lambda=s/a$ of an
argument $t=an+j=sr$. For each label let $s_0$ be the smallest
$s$ among its occurrences with $r>n^{1/4}$. All the corresponding
rough parts lie in
$$
 J_{n,\lambda}=\left[\frac n\lambda,
                \frac n\lambda+\frac{H(n)}{s_0}\right].
 \tag{6}
$$
The left endpoint is at least $n^{1/4}-H(n)$.
Clearing the fixed common denominator $\operatorname{lcm}(\mathcal A)$
in the labels gives smooth integers of size $O_{\mathcal A}(n)$.
For distinct labels the relative difference between the numbers
$n/\lambda$ is the same as that between their labels, measured
relative to the larger number in each pair. Thus (5) separates the
left endpoints by $\gg n^{1/8}$, much larger than $H(n)$.

Pass to an infinite subsequence of starts as follows. If the small
rough part is absent infinitely often, use those starts. If it has
a fixed value infinitely often, use that subsequence and include
the fixed value in the protected prefix. Otherwise the small parts
tend to infinity. In this last case choose successively larger
starts with the new small part above the entire preceding range
by any prescribed fixed margin. In every case also choose each
new start so large that $n^{1/4}-H(n)$ exceeds the preceding
range by that margin. It follows that the intervals (6) can be
made pairwise separated by any fixed margin across and within
starts. The possible one additional small part per start can be
treated as a single forbidden point. It need not be separated
from (6) at its own start.

## 4. A rational completion

Choose $w+1$ distinct primes greater than $P$ and let $Q$ be their
product. The progression
$$
 r=Q(1+k\prod_{p\le P}p),\qquad k\ge0,
$$
has a fixed gap $G=Q\prod_{p\le P}p$. Its terms are rough with
more than $w$ distinct prime divisors, and $r-\varphi(r)\ge r/Q$.
Remove its terms inside the intervals (6) and at the additional
forbidden points. Choose the preceding margins larger than $20G$.
There are infinitely many terms left since the margins between
starts can be increased arbitrarily.

For consecutive surviving terms $r'<r$ the gap is at most $2G$
if no term was removed by an interval (6). Otherwise it is at most
$$
 r-r'\le H(n)/s_0+4G
 \tag{7}
$$
for a single interval (6). Indeed two different intervals have
more than $20G$ of clear space between them except for at most
one extra point at each adjacent start. No gap can cross both.
The last progression point before the interval and the first
one after it cost at most $2G$ in total, and removal of the
extra point costs at most one more step. The larger allowance
in (7) suffices.

For every sufficiently large surviving $r$, the previous gap
$g=r-r'$ satisfies
$$
 2^{b+1+g}\le r/Q .
 \tag{8}
$$
This is immediate for bounded gaps. When $s_0=1$, we have
$r\ge n/\lambda\ge n$, so it follows from (7) by choosing
$C>b+1+4G+\log Q$. For $2\le s_0\le7$ we have $r\ge n/7$
and $H(n)/s_0\le (\log n)/2$. For $s_0\ge8$ we have
$r\ge n^{1/4}-H(n)$ and $H(n)/s_0\le(\log n)/8$.
These cases prove (8). If $\log n-H(n)\to\infty$, the left
side is in fact $o(r)$ in every case.

Choose a tail $r_1<r_2<\cdots$ of these surviving terms beyond
the protected prefix and the threshold in (8). Define
$$
 f(sr)=\varphi(sr)+2^b c_r\varphi(s)
$$
for $s$ smooth and $r$ rough, with nonnegative integer $c_r$
supported on the $r_i$. This preserves the required prime laws
by the formula for $\varphi(ps)$ at $p\le P$. It preserves all
the protected arguments and congruences. By
$\varphi(sr)=\varphi(s)\varphi(r)$, it suffices that $2^b c_r\le r/Q$
to obtain $f(sr)\le sr$.

The change in the series per unit at $r$ is
$$
 w_r=2^b\sum_{s\ \mathrm{smooth}}\varphi(s)2^{-sr},
 \qquad 2^{b-r}\le w_r\le 2^{b+1-r}
$$
for $r$ large, by comparison with $\sum_{s\ge1}s2^{-sr}$.
To attain any increment $\Delta\in[0,w_{r_1})$ take
$c_{r_1}=0$, $e_1=\Delta$ and successively
$$
 c_{r_i}=\lfloor e_{i-1}/w_{r_i}\rfloor,\qquad
 e_i=e_{i-1}-c_{r_i}w_{r_i}\qquad(i\ge2).
$$
Then $0\le e_i<w_{r_i}\to0$ and $c_{r_i}\le2^{1+r_i-r_{i-1}}$,
so (8) suffices. In the shorter-window case this gives
$2^b c_r=o(r)$. Since
$(f(sr)-\varphi(sr))/(sr)\le 2^b c_r/r$, choosing $r_1$
sufficiently large yields the claimed uniform bound. The relative
change tends to zero as the rough part tends to infinity. A fixed
changed rough part can still give a nonvanishing relative change
along its smooth multiples.

Thus a single function realizes any specified sum in
$[S,S+w_{r_1})$, in particular a dyadic rational. This concludes
the obstruction.
