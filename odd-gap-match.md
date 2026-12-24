# Matching two positions by an odd divisor of their gap sum

Let $a_i=\varphi(i)/2$ for $i\ge3$, and put
$$
 S=\sum_{i\ge1}\frac{\varphi(i)}{2^i},\quad
 P_i=\sum_{t=3}^i 2^{i-t}a_t,\quad
 A_k(i)=P_i\bmod 2^k,\quad s_i=\sum_{t\ge1}2^{-t}a_{i+t}.
$$
Thus $P_i+s_i=2^{i-1}(S-3/4)$. For $i<j$ and $g=j-i$ write
$$
 C_g(j)=P_j-2^gP_i=\sum_{t=1}^g 2^{g-t}a_{i+t}.
$$
The [ordinary pair test](pair-split.md) matches many binary digits
of a prefix. The [odd-modulus mask tests](modular-masks.md) match
two residues of sums with many positions. Here the match itself is
on **two positions**, uses only $k\sim2\ln\ln X$ low binary digits
at each, and requires an odd divisor of $C_g(j)$ determined by
the gap. It need not use any totient before $i-k+1$.

## 1. The match and the converse

Fix $1<\alpha<2\ln2$ and $0<\theta<\alpha-1$. Take integer $X$
and set
$$
 \begin{gathered}
 L=\ln X,\quad B=\ln L,\quad b=\lfloor 2.5X\rfloor,\quad
 H=\lfloor X/L^\theta\rfloor,\quad J=[b,b+H)\cap\mathbb Z,\\
 k=\lfloor 2B-20\sqrt{2B\ln B}\rfloor-1,\qquad
 D=H+\lceil 2\log_2 X\rceil .
 \end{gathered}
$$
Let $M\asymp X/L^\alpha$ be odd and let $d\ll L$ be positive
with $M\mid 2^d-1$. Allow either parameter to vary with $X$.
A pair $i<j$ in $J$ is a match when
$$
 A_k(i)=A_k(j)=0,\qquad d\mid g,\qquad M\mid C_g(j).          \tag{1}
$$
For example take $d=\lfloor\log_2(X/L^\alpha)\rfloor$ and
$M=2^d-1$. Two simultaneous periods are possible. With
$u=\lfloor\tfrac14\log_2(X/L^\alpha)\rfloor$ take
$$
 d=6u,\qquad M=\operatorname{lcm}(2^{2u}-1,2^{3u}-1).
$$
Indeed the gcd is $2^u-1$. The match requires divisibility
by both factors, although neither divides the other.

**Theorem.** For every large $X$, all but $o(H)$ positions
have at least $L^{\alpha-1-\theta-o(1)}$ partners, and there are
$(1-o(1))H/2$ disjoint matches. Fix any rule for selecting a match.

* If $S$ is rational, eventually **all** matches have $s_i=s_j$
  and $A_m(i)=A_m(j)$ through $m=X$. In fact $C_g(j)/(2^g-1)=s_i$,
  with reduced denominator exactly the odd part of the denominator
  of $S$.
* If $S$ is irrational, at unbounded scales **all** matches split
  by $D$, simultaneously. Hence success at unbounded scales for
  the chosen rule is equivalent to irrationality. At a first split
  the difference is $2^{m-1}\bmod 2^m$ with $k<m\le D$. There are
  $\gg X/L$ legal depths $K\in[X,1.05X]$ with odd current
  difference $a_{i-K}-a_{j-K}$.

Here and below the displayed lower bound with $-o(1)$ in its
exponent can use the indicated power of $L$ divided by $B$ and
a fixed positive constant factor. No estimate $2^m\gg X$ at the
split is needed. The odd congruence in (1) is essential to the
forward implication at this low starting precision.

**Counting.** The [short-block divisor bound](prime-collisions.md#1-a-common-divisor-on-a-short-block)
gives $A_k(i)=0$ except at $o(H)$ positions. As in
[the pair test](pair-split.md#1-why-a-pair-always-exists), replace
the length in the progression counts by $H$. The rounding error
$O(X^{1/2})$ is still $o(H e^{-10B})$. Among the remaining
positions group by
$$
                (i\bmod d,\ P_i\bmod M).
$$
One may replace $P_i$ by $P_i-2^{i-b}P_b$ since $2^d\equiv1$.
Each group is a clique of matches and there are at most
$dM\ll X/L^{\alpha-1}=o(H)$ groups. Groups of size at most
$L^{\alpha-1-\theta}/B+1$ contain $o(H)$ positions in total.
Pairing within groups proves the disjoint version as well.

**Rationality.** Let $q$ be the odd part of the reduced denominator.
Then $q s_i$ is eventually integral and $q(P_i+s_i)$ is divisible
by $2^X$ throughout $J$. The recurrence gives
$$
 q(s_j-s_i)=(2^g-1)q s_i-q C_g(j).
$$
This integer is divisible by $M$ and, using the binary labels, by
$2^k$. Since
$$
 2^k M=X L^{2\ln 2-\alpha-o(1)}\gg_q X
 \quad\text{with }2^k M/X\longrightarrow\infty,
$$
and $0<s_i\le(i+2)/2$, it is zero. The claims on all binary
labels and on the reduced denominator now follow from
$P_i+s_i=2^{i-1}(S-3/4)$. In particular under rationality
the gcd of $C_g(j)$ and $2^g-1$ must rise all the way
to $(2^g-1)/q$. This last odd-divisor prediction alone is a
necessary condition. The converse below uses a binary split.

**Direct converse.** This part separates every pair of distinct
positions in $J$, regardless of the choice of odd modulus. If
eventually at every integer $X$ some $i<j$ satisfy
$2^D\mid P_j-P_i$, put
$$
 u=2^{j-b}-2^{i-b},\qquad R=P_j-P_i-uP_b,\qquad
 E=u s_b-R=s_j-s_i.
$$
Then $0<u<2^H$, $|E|\le 2X$ and $uP_b+R\equiv0\pmod{2^D}$.
Use primes on the symbols for the next scale. Write
$c=2^{b'-b}\le8$ and $R_*=P_{b'}-cP_b$. Thus
$s_{b'}=c s_b-R_*$. The integer
$$
             c u'R-u(R'+u'R_*)=uE'-cu'E
$$
is divisible by $2^D$, since $D'\ge D$. Its size is
$O(X2^H)<2^D$ as $H'\le H+1$. It follows that $E'/u'=cE/u$.
The ratios are $O(X)$, so must eventually vanish, since $c\ge4$.
Any such vanishing gives rational $s_b$ and hence rational $S$.
This proves simultaneous separation at unbounded scales. The
[odd pairing sieve](pair-split.md#4-obtaining-the-odd-pairing)
applies unchanged. In the present range $K+3\le i-K<j-K\le 2K+2$
and $D<K$. In particular one can take $i-K$ prime $3\bmod4$
and $a_{j-K}$ even.

## 2. Marks before primes

We can restrict both endpoints in (1) to lie shortly before
different primes. Fix
$$
             2+\theta-\alpha<\beta<1,\qquad R=\lfloor L^\beta\rfloor .
$$
Mark $i=p-1-r$ for $0\le r<R$ and primes $p\in[b+R,b+H)$.
For almost every such prime, all but $o(R)$ of its marks have
at least $L^{\alpha+\beta-2-\theta-o(1)}$ partners at other
primes. We allow the two offsets $r$ to differ. One can require
the partners of a given mark to belong to distinct primes.

Indeed there are $(1+o(1))H/L$ primes by the prime number theorem
with logarithmic savings. Discard all primes within $R$ of
another one in this list. By the upper sieve for prime pairs the
number lost is
$$
 \ll \sum_{1\le v\le R}\frac{H}{(\ln H)^2}
         \prod_{\substack{\ell\mid v\\\ell>2\ \mathrm{prime}}}
                \frac{\ell-1}{\ell-2}
 \ll \frac{HR}{L^2}=o(H/L).
$$
The uniform sieve applies to $p,p+v$ on the interval of length
$H$, with root counts depending only on $v$ and the same
$O(1)$ progression errors as at the origin. For odd $v$ the
prime pairs are absent here. The average of the product is
bounded by expanding it and using
$\prod_{\ell>2}(1+1/(\ell(\ell-2)))<\infty$ over primes.
The surviving mark intervals are disjoint.

For each fixed $r$, all but $o(H/L)$ primes give $A_k(p-1-r)=0$,
uniformly. To see uniformity, use the prime-center proof of
[the lower-tail bound](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
with its $L$ replaced by our $B$. For any one of the $k$ shifts
$-1-r-t$, $0\le t<k$, the only shift restriction in that proof
is that the shift be nonzero of magnitude less than
$Z=\exp(B^2)$. This holds even for $R+k$. With length $H-R$
the failure bound at a single shift is
$O(H B^{-40}/\ln Y+H e^{-9B})$, where $\ln Y\asymp L/B$.
Summing over $k$ gives the assertion. We average over $r$,
without claiming success at every offset for the same prime.

There remain $(1-o(1))HR/L$ marks, and the number of classes
is at most $dM\ll X/L^{\alpha-1}$. As before, classes of size
at most $L^{\alpha+\beta-2-\theta}/B+1$ lose a negligible
fraction. Each surviving class uses any one prime at most once,
since $d\ge\log_2(M+1)>R$. This proves the claim by averaging
the exceptional marks over the primes.

## 3. Antiperiods and sign

Instead suppose $M\mid 2^d+1$ with $d\ll L$, for instance
$M=2^d+1$ with $d=\lfloor\log_2(X/L^\alpha)\rfloor$.
Use the class label
$$
       (i\bmod d,\ (-1)^{\lfloor i/d\rfloor}P_i\bmod M).
$$
The same counts hold since again $d\gg L$. Two positions in
one class have $d\mid g$ and $M\mid C_g(j)$. Put
$\epsilon=(-1)^{g/d}$. Under rationality, $q(s_j-\epsilon s_i)$
is divisible by $2^k M$ by the same proof. Hence $s_j=\epsilon s_i$.
Since both tails are positive, every class must eventually have
**only one parity** of $\lfloor i/d\rfloor$. An opposite-parity
match at unbounded scales is by itself sufficient for irrationality.
No occurrence of that more specific event has been proved here.
One may always force ordinary matches by including that parity
in the class label at cost a factor of two.

More generally, any signed sum of these endpoints with coefficients
$y_i\in\{-1,0,1\}$ such that
$$
 \sum_i y_i 2^{i-b}\equiv\sum_i y_i P_i\equiv0\pmod M,
 \qquad A_k(i)=0\quad (y_i\ne0)
$$
must have $\sum_i y_i s_i=0$ under rationality when
$\|y\|_1=o(2^kM/X)$. This follows by summing
$q(P_i+s_i)=2^{i-b}q(P_b+s_b)$ before applying the size bound.
In particular a nonempty all-positive such sum on unbounded
scales would suffice. This is the two-residue mechanism of
[the mask test](modular-masks.md), here with sparse positions
and a positive-sign obstruction.

## 4. A single initialization removes the period cost

There is a version for prime endpoints $i=p-1$ without any
varying offset. It uses one common initialization in place
of the intrinsic gap-only odd test. Take **any** odd
$M\asymp X/L^\alpha$ and set
$$
 Q=\operatorname{lcm}(1,\ldots,\lfloor\sqrt B\rfloor),\qquad
 N=\left\lfloor Q\sum_{v=1}^{h}2^{-v}a_{b+v}+\tfrac12\right\rfloor,
 \qquad h=\lceil 2\log_2 X\rceil .
$$
Here $Q\le\lfloor\sqrt B\rfloor!=L^{o(1)}$. On the prime endpoints
in $J$ with $A_k(i)=0$, use just the label
$$
          Q(P_i-2^{i-b}P_b)-2^{i-b}N\pmod M.
$$
Almost all of the $(1+o(1))H/L$ primes have at least
$L^{\alpha-1-\theta-o(1)}$ partners, by the prime estimate above
and the bound $M$ on the number of classes.

Under rationality $Q s_b$ is eventually integral and the discarded
tail times $Q$ is $O(Q X2^{-h})=o(1)$, so $N=Q s_b$ exactly.
The labels then reduce to $-Q s_i$. For any match the integer
$Q(s_i-s_j)$ is divisible by $M$ and by $2^k$.
It has magnitude $O(Q X)=o(2^k M)$, giving the same exact
conclusions and the same converse as in Section 1. This match
no longer asserts that $M$ divides $C_g(j)$.

## 5. An opposite-parity example

Take $i=2674552$, $j=2783242$, $d=30$, $M=2^{30}+1$ and $k=2$.
The [integer check](experiments/adjacent/returns/odd_sign.py)
gives
$$
          (j-i)/d=3623,\qquad C_{j-i}(j)\equiv0\pmod M,\qquad
          (A_8(i),A_8(j))=(68,160).
$$
Thus both prefixes vanish modulo four and the first split is at
level three. At depth $K=1048601$ the first current position
$i-K$ is odd in the half-totient pairing and the other is even.
If $S$ were rational with reduced denominator $2^a q$ for $q$
odd and $a\le i-1-k$, then the positive number $q(s_i+s_j)$
would be a multiple of $2^kM$. Since it is at most $q(i+j+4)/2$,
this particular match excludes $q\le1573$ subject to that bound
on $a$. These finite parameters illustrate the sign obstruction
independently of the asymptotic scale choices.
