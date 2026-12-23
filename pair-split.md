# Two signed columns with a variable modulus

Let $a_j=\varphi(j)/2$ for $j\ge3$ and
$S=\sum_{j\ge1}\varphi(j)2^{-j}$. At integer scale $X$ put
$$
 \ell=\lfloor\log_2 X\rfloor,\qquad
 H=\lfloor X/\sqrt\ell\rfloor,\quad
 r=\lceil\log_2(X\sqrt\ell)\rceil,\quad D=2H.
$$
For an endpoint $i$ and precision $d$ write
$$
 A_i(d)=\sum_{t=0}^{d-1}2^t a_{i-t}\pmod{2^d}.
$$
Use the $H$ endpoints $2X+3\le i<2X+3+H$.

1. Scan in increasing order for the first repetition of $A_i(r)$.
   Call the two endpoints $i<j$.
2. Increase the precision until $A_i(m)\ne A_j(m)$, stopping at $D$.

**Theorem.** The first step succeeds at every sufficiently large $X$.
The second succeeds at unbounded $X$ if and only if $S$ is irrational.
In fact the same theorem works with **any** rule choosing a pair
in the first step, even if the rule depends on the higher bits.
Under rationality every low-precision equality persists through
precision $X$ at every sufficiently large scale.

Whenever the second step succeeds at large $X$, one can take
$0.95X\le K\le X$ and $K+3\le u<v\le2K+2$ with $v-u<H$ giving
$$
 a_u-a_v\text{ odd},\qquad
 W_K(u)-W_K(v)\equiv 2^{m-1}\pmod{2^m},\qquad
 W_K(n)=\sum_{t=1}^K2^{K-t}a_{n+t}.
$$
These are two nonzero coefficients, $+1,-1$. Relative to
[the prescribed residue test](halfway.md), we are allowing the
precision to vary over $r<m\le D$. In particular $2^m/K\to\infty$.
[First-pair computations](experiments/pair_split.md) find a split
within eight additional bits at the twelve scales tested.

## 1. Why a pair always exists

Write $L=\ln\ln X$ and
$k=\lfloor2L-20\sqrt{2L\ln L}\rfloor$. For all but $o(H)$ of
our endpoints,
$$
           2^k\mid\varphi(i-t)\quad(0\le t<k).
$$
This is the power-of-two part of the
[common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at centers $i+1$. To check the shorter sampling interval, in its
equation (6) take $s=0$ and replace the length $X$ of the interval
by $H$. All prime cutoffs can stay unchanged. In the proof by
inclusion-exclusion only the main count per progression changes,
from $X/d+O(1)$ to $H/d+O(1)$. The total rounding error
$O(X^{1/2})$ is still $o(H e^{-10L})$. Thus the same lower-tail
bound $O(H L^{-40})$ holds at each shift, and summing over $k$
shifts gives the assertion.

Consequently almost all the labels at precision $r$ are multiples
of $2^{k-1}$. They occupy at most
$$
          2^{r-k+1}\ll X(\ln X)^{1/2-2\ln2+o(1)}=o(H)
$$
residues. Pairing within each class even gives
$(1-o(1))H/2$ disjoint pairs. The first repetition might involve
other endpoints, which does not affect the proof below.

## 2. When the equality persists

Take $s_n=\sum_{t\ge1}2^{-t}a_{n+t}$ for $n\ge3$. Then
$$
 A_i(d)\equiv 2^d s_{i-d}-s_i\pmod{2^d},
 \qquad s_n\equiv2^{n-1}S\pmod1 .
$$
Under rationality take $q$ the odd part of the denominator, so
$qs_n$ is integral eventually. For $d\le X$ this gives
$q A_i(d)\equiv-q s_i\pmod{2^d}$ at all our endpoints for
large $X$. A match at precision $r$ implies $q(s_i-s_j)$ is a
multiple of $2^r$. As $s_i\le(i+2)/2$, this multiple has magnitude
$O_q(X)<2^r$. Thus $s_i=s_j$ and the labels agree for every
$d\le X$ because $q$ is odd.

## 3. Simultaneous separation at unbounded scales

Suppose $S$ is irrational. Put $b=2X+3$ and
$$
 h=\left\lfloor\frac{X}{\sqrt{\log_2 X}}\right\rfloor,\quad
 D_*=2h,\quad x_*=2^{b-D_*-1}S,\quad N_*=2^{\lceil3h/2\rceil}.
$$
This choice smooths out the jumps in $H$ at powers of two.
We have $D_*\le D$ and $H\le3h/2$ eventually.
At unbounded integer scales $X$,
$$
        \|u x_*\|_{\mathbb R/\mathbb Z}\ge1/(20N_*)
                 \qquad(1\le u<N_*). \tag{1}
$$
Indeed successive $h$ increments are zero or one, so
$x'_* =c x_*$ with $c=1$ or $4$, and $1\le N'_*/N_*\le4$.
If at all large scales there were a violation
$|u x_*-p|<1/(20N_*)$, then at successive scales
$$
       |cp u'-p'u|<(cN'_*/N_*+N_*/N'_*)/20<1.
$$
This integer would vanish. The rational numbers
$p/(2^{b-D_*-1}u)$ would eventually be identical and converge to
$S$, a contradiction.

At any such scale, for $i<j$ the
integer $u=2^{j-b}-2^{i-b}$ satisfies $1\le u<N_*$. By (1),
$$
 |A_j(D_*)-A_i(D_*)|_{2^{D_*}}
 \ \ge\ 2^{D_*}/(20N_*)-|s_j-s_i|>0
$$
for large $X$, with $|x|_M$ denoting distance to $M\mathbb Z$.
Since $D_*\le D$, this separates the labels at precision $D$ too.

## 4. Obtaining the odd pairing

Take the first differing precision $m$. The difference of the
labels is exactly $2^{m-1}\bmod 2^m$, since the previous labels
agree. This statement uses only the endpoints. For any
$K\in[0.95X,X]$, put $u=i-K$ and $v=j-K$. For large $X$ both
are in the allowed interval, $m\le D<K$, and
$W_K(u)\equiv A_i(m)$, $W_K(v)\equiv A_j(m)$ modulo $2^m$.

As $K$ varies, there are $\gg X/\ln X$ choices with $u$ a
prime congruent to $3\bmod4$. Just as in
[the two-position argument](halfway.md#2-two-positions-within-42k-of-the-target),
only $o(X/\ln X)$ of those have $a_v$ odd by the upper sieve at
the nonzero shift $j-i$. This gives the required odd pairing.

More generally the same proof works with
$H=\lfloor X/\ell^\alpha\rfloor$ and
$r=\lceil\log_2(X\ell^\beta)\rceil$ for any fixed
$\alpha,\beta>0$ with $\alpha+\beta<2\ln2$. The first step uses
exactly this inequality. In the determinant step use
$h=\lfloor X/(\log_2 X)^\alpha\rfloor$.

## 5. Two prime endpoints

One can even restrict both $i+1$ and $j+1$ to primes if
$\alpha,\beta>0$ and $\alpha+\beta<2\ln2-1$ in the generalization
above. For example $\alpha=\beta=1/6$ works.

Indeed the [prime number theorem with a logarithmic
saving](https://kskedlaya.org/ant/chapter-11.html) gives
$(1+o(1))H/\ln X$ candidate endpoints, by subtraction at the
two ends of the interval with error $O(X/(\ln X)^3)$. In Section 1
use the prime-center version of the same sieve ($s=1$). Its
rounding error is unchanged, and the failure bound at one shift
is $O(H L^{-40}/\ln Y)$ with $\ln Y\asymp(\ln X)/L$ as in the
linked proof. Thus all but $o(H/\ln X)$ candidates still have
labels divisible by $2^{k-1}$. Their possible labels number
$O(X(\ln X)^{\beta-2\ln2+o(1)})=o(H/\ln X)$ by the new
condition. All the remaining arguments apply to any such pair.
