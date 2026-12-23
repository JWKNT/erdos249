# A split among binary subsets at any prescribed starting precision

Use the [pair test](pair-split.md) notation
$$
 a_n=\varphi(n)/2\quad(n\ge3),\qquad
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 A_n(d)=\sum_{j=0}^{d-1}2^j a_{n-j}\pmod{2^d}.
$$
There is a version in which the low precision can stay fixed,
even at **one bit**. It uses ternary coefficients on
$(2+o(1))\log_2 X$ consecutive positions and tests at most
$(1+o(1))\log_2 X$ additional bits. More generally we can
trade the number of positions for precision without changing
the interval of sampled totients.

## 1. Test and statement

For a large integer $X$ set
$$
 n=\lceil\log_2 X\rceil,\qquad g=n+2\lceil\log_2 n\rceil.
$$
Choose **any** $1\le r\le g$, independently at each scale, and put
$$
 M=2^{g-r}+1\quad (M=1\text{ if }r=g),\qquad
 h=2g-r+3,\quad D=g+r,\quad b=2X+3+D.
$$
Read exactly the $h+D-1=3g+2$ consecutive totients from $2X+4$
through $b+h-1$. Form $R_0=0$ and $R_{i+1}=2R_i+a_{b+i+1}$
for $0\le i<h-1$.

For every binary mask $\epsilon\in\{0,1\}^h$ write
$$
 U=\sum_{i<h}2^i\epsilon_i,\qquad
 R=\sum_{i<h}\epsilon_i R_i,\qquad
 B_d=\sum_{i<h}\epsilon_i A_{b+i}(d)\pmod{2^d}.
$$
Take any two different masks matching on the three labels
$$
             (U\bmod M,\ R\bmod M,\ B_r).                 \tag{1}
$$
They exist since $M^2 2^r<2^h$. Ask whether their $B_D$ differ.

**Theorem.** There is a split at unbounded $X$ if and only if
$S$ is irrational. This holds for every rule for choosing the
precision and matching masks. Under rationality, every match
persists through precision $X$ at every sufficiently large scale.
Under irrationality, at unbounded scales every pair of masks
matching on the first two labels separates by $D$, simultaneously
for all $1\le r\le g$.

At a split the difference of the masks gives a nonzero ternary
vector. At the first differing precision $m$ its signed sum has
residue $2^{m-1}\bmod 2^m$, and one can choose $0.95X\le K\le X$
giving odd $F_0$ for this same vector. For fixed $r$ the proof
does **not** require $2^m/X\to\infty$. The two extra congruences
in (1) are essential to the argument in this range.

## 2. Division by the common odd modulus

For $s_j=\sum_{t\ge1}2^{-t}a_{j+t}$ the recurrence gives
$$
 \sum_{i<h}\epsilon_i s_{b+i}=U s_b-R,\qquad
 B_d\equiv U A_b(d)+R\pmod{2^d}.
$$
Orient the two masks so that $\Delta U>0$. Since the first two
labels agree, put $V=\Delta U/M$ and $T=\Delta R/M$, both
integers. Then
$$
 \begin{aligned}
  1\le V&<2^h/M\le 2^{g+3}=N,\\
  E:=V s_b-T&=M^{-1}\sum_{i<h}\Delta\epsilon_i s_{b+i},
        &|E|&\ll Xh/M\ll 2^r/n,\\
  \Delta B_d&\equiv M(V A_b(d)+T)\pmod{2^d}.
 \end{aligned}                                                   \tag{2}
$$
Here $0<s_j\le(j+2)/2$ and $2^g\ge Xn^2$.
Thus the initial match gives $V A_b(r)+T\equiv0\pmod{2^r}$
since $M$ is odd.

If $S$ is rational with odd denominator part $q$, then $q s_j$
is integral for large $j$. From $A_b(d)\equiv 2^d s_{b-d}-s_b$
we get
$$
 q(V A_b(d)+T)\equiv-qE\pmod{2^d}\qquad (1\le d\le X).
$$
At $d=r$ the integer $qE$ is a multiple of $2^r$ of magnitude
less than $2^r$ eventually. Hence $E=0$ and (2) gives persistence
for every $d\le X$.

## 3. Simultaneous high precision

Let $S$ be irrational. We used the moving anchor $b$ so that
$$
 x=2^{b-D-1}S=2^{2X+2}S
$$
is independent of $r$. At unbounded scales,
$$
                 \|Vx\|\ge1/(64N)\qquad(1\le V<N).          \tag{3}
$$
Here $\|\cdot\|$ is distance to the nearest integer.
Indeed at successive scales $x'=4x$ and $1\le N'/N\le8$ since
$g$ increases by at most three. If (3) always failed eventually,
take violations $|Vx-p|<1/(64N)$ at each such scale. Then
$$
          |4pV'-p'V|<(4N'/N+N/N')/64<1.
$$
The integer is zero. Thus the rational numbers
$p/(2^{2X+2}V)$ would be eventually constant with limit $S$.

At every large scale satisfying (3), use
$s_{b-D}\equiv x\pmod1$ to get
$$
 |V A_b(D)+T|_{2^D}\ge 2^D/(64N)-|E|
             \ge 2^r/512-O(2^r/n)>0.
$$
The notation $|z|_m$ means distance to $m\mathbb Z$.
As $M$ is odd this is a split by (2). The argument works at
the same scales for every choice of $r$. Taking the first
differing precision gives the halfway residue.

## 4. Odd parity for any nonzero mask difference

For $0.95X\le K\le X$ place the coefficient $y_i=\Delta\epsilon_i$
at column $b+i-K$. Since $h+D=O(\log X)$, for all large $X$
these columns lie in $[K+3,2K+2]$, and $D<K$. The last $m$
terms of each column are precisely its endpoint label modulo
$2^m$, regardless of $K$. We need some $K$ with
$$
             F_0=\sum_{i<h} y_i a_{b+i-K}\equiv1\pmod2 .
$$

Suppose instead all these pairings vanish. Let $l,t$ be the first
and last occupied indices, $d=t-l$. The sequence $a_z\bmod2$
would satisfy a recurrence of order $d$ with both end
coefficients one on the whole segment
$$
        [b-X+l,\ b-\lceil0.95X\rceil+t].
$$
Indeed each possible recurrence equation on this segment
corresponds to one of the tested depths. The segment extends to
a bi-infinite sequence over $\mathbb F_2$ of recurrence order
at most $d$, including the zero sequence if $d=0$.

By the [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html)
choose a prime $p\equiv3\pmod4$ with $1.01X<p^2<1.02X$.
The entire progression
$$
                  p^2+2pj\qquad(0\le j\le d)
$$
lies in the segment and below $p^3$. Among positive odd multiples
of $p$, only powers of $p$ have odd $a_z$, by the totient
formula. Thus on the progression the parity sequence begins with
a one and then $d$ zeros. This is impossible. The translates of
the extended sequence span a vector space of dimension at most
$d$, so after restriction to the progression the $d+1$ translates
by $0,2p,\ldots,2pd$ are dependent. Removing leading and trailing
zeros in this dependence gives a recurrence of order at most $d$
with nonzero end coefficients on the bi-infinite progression,
which propagates those zeros backwards. For $d=0$ the one
already contradicts the zero sequence.

The same argument works for any $h=O(X^{1-\delta})$ with fixed
$\delta>0$ and any anchor $b=2X+o(X)$. Replace $p^2$ by $p^e$
with a fixed integer $e>1/\delta$, so $2ph=o(X)$, and choose
$p^e$ in the same interval.

## 5. A shorter test using the reduced denominator

One can drop the high labels altogether by changing what is
checked after the low match. Now anchor at
$$
             c=2X+3,\qquad b=c+r
$$
and keep $g,h,M$ and the three labels (1) unchanged. The required
totients run from $c+1$ to $c+r+h-1$, a total of $2g+2$ positions
independent of $r$. This version also allows $r=1$.

Choose any two masks matching on (1), take $V,T$ as before and
use the least nonnegative representative of $A_b(r)$. Compute
$$
          p=\frac{V A_b(r)+T}{2^r},\qquad
          v=\frac{V}{\gcd(V,p)}.
$$
Then $p$ is an integer, and **$S$ is irrational if and only if
$v$ is unbounded**. In fact under irrationality there are unbounded
scales where every such choice, simultaneously for all $r$,
gives $v>n/128$. Under rationality $v$ eventually divides $q$.

To verify this, write the full integer
$$
         C=\sum_{j=0}^{r-1}2^j a_{b-j}=2^r s_c-s_b.
$$
In the formula for $p$, replace $A_b(r)$ by $C$ and call the
new integer $P$. The replacement adds a multiple of $V$, so $v$
is still the reduced denominator of $P/V$. By (2),
$$
       |V s_c-P|=|E|/2^r\le 6/n
$$
for all large $X$, using $s_{b+i}\le 2X$, $h\le3n$, and
$M2^r\ge Xn^2$. If $q s_c$ is integral this forces $P/V=s_c$
eventually, proving the divisibility claim.

For irrational $S$ there are unbounded scales with
$$
         \|u s_c\|>6/n\qquad (1\le u\le n/128).
$$
Otherwise at every sufficiently large scale take a violating
$u$ and an integer $w$ with
$|u\,2^{c-1}S-w|\le6/n$, using $s_c\equiv2^{c-1}S\pmod1$.
At the next scale $c'=c+2$ and $n\le n'\le 2n$, whence
$$
         |4w u'-w'u|\le 24u'/n+6u/n'\le54/128<1.
$$
As before the vanishing integer would give eventually identical
rationals tending to $S$. Applying the displayed lower bound
to $P/V$ in reduced form proves $v>n/128$ on these scales.

There is also a test with no denominator threshold. Choose one
matching pair at each scale and form $P,V$ using $C$ as above.
Then irrationality is equivalent to
$$
     4P V'-P'V-(2a_{c+1}+a_{c+2})V V'\ne0
$$
at unbounded scales, where primes denote the next scale. Indeed
under rationality $P/V=s_c$ eventually, and
$s_{c+2}=4s_c-2a_{c+1}-a_{c+2}$. Conversely, eventual vanishing
would give $P'/V'-s_{c+2}=4(P/V-s_c)$. These errors tend to
zero, so they must be zero eventually, making $S$ rational.
The shorter tests do not by themselves locate a differing
high bit of the original columns.
