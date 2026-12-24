# Extra bits on the square-root logarithmic scale

Use [extra bits](extra-bits.md#1-statement) and the multiplier
construction of [growing extra bits](growing-extra-bits.md).
We allow the common modulus in Maynard's theorem to include
a large product of carefully chosen primes.

## 1. Result

There are absolute $k,C$ such that for each $\eta>0$ there is
$c=c(\eta)>0$ with the following property. Prescribe the parity
of $n$, fix $|x_0|,|x_1|\le1/8$ and $\epsilon>0$. At every
sufficiently large $X$ put
$$
          L=\ln X,\quad B=\ln L,\quad G=\lfloor c\sqrt L\rfloor.
$$
There are at least $X^{1-\eta}$ distinct centers $X\le n\le8kX$
with one common $G\le m\le CG$ satisfying
$$
 \begin{gathered}
 v_2(P_{n-1})\ge m+G,\quad
 v_2(a_n)=v_2(a_{n+1})=v_2(P_n)=m-1,\\
 v_2(P_n-P_{n-1})=m-1,\quad
 v_2(P_{n+1}-P_n)=v_2(a_n+a_{n+1})=m+G-1,\\
 |D_{n+i}/a_{n+1}-x_i|<\epsilon\qquad(i=0,1).
 \end{gathered}                                                    \tag{1}
$$
Here $a_i=\varphi(i)/2$, $P_i=\sum_{j=3}^i2^{i-j}a_j$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$ and $D_i=s_i-s_{i-1}$.
The threshold for $X$ may depend on the fixed windows.
Both midpoints have odd pairing at $\gg n/\ln n$ common depths
by the fixed theorem.

For equal nonzero target magnitudes and tolerance one quarter of
that magnitude, the ratio of the normalized errors, right over left,
is $\asymp 2^{-G}=\exp(-\Theta_\eta(\sqrt{\ln n}))$.
One may take the magnitudes to zero along a diagonal sequence.
The individual normalized errors are still uncontrolled at the
scale needed for irrationality.

## 2. A progression estimate with conductors to avoid

Fix a large constant $H\ge10$ and set $J=10H$,
$Q=X^{1/100}$ and $T=X^{1/10}$. Form a list $\mathcal D$ of
conductors $d\le Q$ for which some primitive character has a
nontrivial zero $\beta+i\gamma$ satisfying
$$
           (1-\beta)L\le JB,\qquad |\gamma|\le L^J .
$$
The following two facts hold.

* $|\mathcal D|\ll_H L^{0.30J}$. Among members
  $d\le\exp(L^{2/3})$ there is at most one, denoted $d_*$.
  If present, it is the conductor of a primitive real character,
  and $d_*>L^A$ for every fixed $A$ once $X$ is sufficiently large.
* Let $X^{0.99}\le x\le X^{1.01}$ be integral. Consider
  $F(v)=av+b$ with $1\le a\le X^{0.003}$,
  $1\le b\le a X^{0.01}$ and $(a,b)=1$. Suppose that
  $$
                 d/(d,a)>L^J\qquad(d\in\mathcal D).           \tag{2}
  $$
  For $x\le v<2x$, write $\Pi(q,r)$ for the number with
  $v\equiv r\bmod q$ and $F(v)$ prime. Put
  $I=\int_{ax+b}^{2ax+b}dt/\ln t$. Then uniformly
  $$
   \sum_{q\le x^{1/500}}\max_{(F(r),q)=1}
        \left|\Pi(q,r)-\frac I{\varphi(aq)}\right|
                         \ll_H x L^{-H}.                        \tag{3}
  $$

For the first assertion use the
[log-free density estimate, Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17).
Summing over primitive characters through $Q$ up to height $T$,
the number in a strip $j\le(1-\beta)L<j+1$, $\beta\ge1/2$,
is $O(\exp(0.30(j+1)))$ since $(Q^2T)^{5/2}=X^{0.30}$.
For the small conductors use the
[zero-free region at the start of Thorner and Zaman and Siegel's bound (1.2)](https://arxiv.org/pdf/2108.10878v2#page=1).
Indeed two such characters induce characters at their lcm, at
most $\exp(2L^{2/3})$, and $JB/L$ lies inside that zero-free
region up to height $L^J$. There can only be one exceptional
real zero of one real character. For conductor one one may
include the zeta factor at modulus two in this argument.
Siegel's bound with exponent $1/(2A)$ gives the claimed size.

To prove (3), set $Y=ax$. For primitive $\chi$ define
$$
 R(\chi)=\sum_{Y+b\le p<2Y+b}\chi(p)-\mathbf1_{\operatorname{cond}(\chi)=1} I
$$
over primes. We claim
$$
 \sum_{d\le Q}\sum_{\chi\bmod d}^{*}|R(\chi)|\ll Y/L,\qquad
 \sum_{\substack{d\le Q\\d\notin\mathcal D}}\sum_{\chi\bmod d}^{*}
                |R(\chi)|\ll_H Y L^{-J/2}.                     \tag{4}
$$
Here is the sharp-interval adaptation of the
[primitive twist estimate](prime-transfer.md#1-a-summable-estimate-for-primitive-twists).
Smooth the indicator of $[1+b/Y,2+b/Y)$ by convolution with
a smooth nonnegative bump of integral one supported in
$[-\Delta,\Delta]$, scaled from a fixed bump, $\Delta=X^{-1/20}$.
Divide the result by $\ln(Yu)$ on its support and use it
against $\Lambda(n)\chi(n)$ at $u=n/Y$. After dividing by $Y$,
including the integral error, the total cost of smoothing
and prime powers over all characters is
$O(Q^2(\Delta+Y^{-1/2}L^2))$.
On $-1/2\le\Re s\le2$ the Mellin transform is
$$
          \ll L^{-1}(1+|\Im s|)^{-1}(1+\Delta|\Im s|)^{-4}.
$$
Indeed the $j$th derivative has integral norm $O_j(\Delta^{1-j}/L)$
for $j\ge1$ on a fixed compact subinterval of $(0,\infty)$.
Use one or five integrations by parts.

Use the explicit formula as in the linked proof, shifting to
$-1/2$. The remaining line and the possible residue at zero
cost $O(Q^2 Y^{-1} L^2)$ in total after normalization, by the
logarithmic derivative bound there and the Mellin estimate.
The same local zero count gives $O(Q^2Y^{-1/2}L^2)$ for
$\beta<1/2$, and $O(Q^2 L^2(\Delta T)^{-4})$ for heights
above $T$. All are power savings. For the remaining zeros the
strip sum is bounded by
$$
             O\left(L^{-1}\sum_{j\ge0} e^{0.30(j+1)-0.99j}\right)
$$
using $Y\ge X^{0.99}$. Outside the list, either the height
exceeds $L^J$, gaining $L^{-J}$, or $j>JB-1$, leaving
$O_H(L^{-0.69J})$. This proves (4).

Every prime in the interval exceeds $aq$ throughout (3).
Character orthogonality and induction from primitive characters
therefore bound the left side of (3) by
$$
 \frac1{\varphi(a)}\sum_{d\le Q}\sum_{\chi\bmod d}^{*}
 |R(\chi)|\sum_{\substack{q\le x^{1/500}\\ d/(d,a)\mid q}}
                              \frac{\varphi(a)}{\varphi(aq)} .
$$
Indeed the prime class has representative $ar+b$ modulo $aq$
and $a x^{1/500}\le Q$. The inner sum is
$\ll L/\varphi(d/(d,a))$, using $\varphi(rs)\ge\varphi(r)\varphi(s)$
and $\sum_{q\le X}1/\varphi(q)\ll L$. By (2) and
$\varphi(v)\gg\sqrt v$ this gains $L^{-J/2}$ on the list.
Now (4) and $Y/\varphi(a)\ll xL$ give (3).

Also, under (2), uniformly for $1\le D\le L^J$,
$$
       \frac{\ln x}{ax}\sum_{1<d\mid aD}
       \sum_{\chi\bmod d}^{*}
       \left|\sum_{ax+b\le p<2ax+b}\chi(p)\right|
          \ll_H L^{1-J/2}.                                    \tag{5}
$$
Indeed these conductors are below $Q$ and outside $\mathcal D$.

## 3. Choosing the core progression

Take $k$ sufficiently large for
[Maynard, Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
with $\theta=1/500$, $\alpha=2$ and $\delta=1/2$ to give two
prime hits. Fix $H=1000k^2$ in Section 2.

If $d_*$ exists, reserve a set $\mathcal R$ of its odd prime factors
exceeding $B$ with product greater than $L^J$. This is possible
since its odd part is squarefree, the 2-part divides eight, and
the primes through $B$ have product $L^{1+o(1)}$. Stop on first
exceeding the threshold. Then $|\mathcal R|=O_J(B/\ln B)$ and
$\sum_{p\in\mathcal R}1/p=o(1)$. Otherwise take the empty set.

Use [Sections 2–4 of the growing gain construction](growing-extra-bits.md#2-keep-the-real-conditions-at-fixed-primes)
with $G=\lfloor c\sqrt L\rfloor$ and our targets $x_0,x_1$.
We describe the restrictions and verify the size and avoidance
properties needed here.

1. Keep its fixed data through $P$, tolerances $\tau,\xi$ and
   forward cutoff unchanged. We will take $P$ sufficiently large
   also for Section 5. The forward cutoff is fixed before enlarging
   $P$. For large $X$, $P<B$. At every subsequent choice of an
   individual prime exclude $\mathcal R$. This is negligible in
   all the prime supplies, whose sizes grow at least exponentially
   in $G$.
2. For the common offset modulus $M_0$ of its Section 3 put
   $T_0=M_0^2$ and $U=M_0 T_0$. Sample the offset $h_i$ in the
   half-open interval $[2iU,(2i+1)U)$, uniformly among the
   $T_0$ representatives in its prescribed class. In addition
   to that construction require no prime in $\mathcal R$ to
   divide a gap. The extra failure probability is
   $\ll_k\sum_{p\in\mathcal R}(1/p+1/T_0)=o(1)$, since these
   primes are coprime to $M_0$. Its other probability bounds are
   unchanged. In particular $U\le h_j-h_i\le 3kU$ for $i<j$.
3. Use its balancing step, lifting to unit values of all the forms.
   Leave unassigned primes above $P$ free, including those through
   $B$. The resulting modulus $W_0$ is coprime to every prime in
   $\mathcal R$ and $\ln W_0=O_k(G)$. We retain
   $\ln h_i=O_k(G)$ and $\ln d_i=O_k(G)$ for the offsets and
   multipliers. The constants depend only on $k$ once $X$ is
   sufficiently large for the fixed data.

Thus for each pair $i<j$, with $g=h_j-h_i$ and $n=(t+h_i)/g$,
whenever both $(t+h_i)/d_i$ and $(t+h_j)/d_j$ are large primes,
equation (3) of that construction gives
$$
 v_2(a_n)=v_2(a_{n+1})=m_{ij}-1,\qquad
 v_2(a_n+a_{n+1})=m_{ij}+G-1,\qquad G\le m_{ij}\le CG            \tag{6}
$$
for a constant $C$ depending only on $k$. The old gcd and parity
formulas still apply. The core construction needs only the size
bounds in terms of $G$ and no longer requires $W_0$ to be
polylogarithmic in $X$.

## 4. The large prime factors and Maynard's theorem

Set $M=G+\max_{i<j} m_{ij}$. For every pair and every
$1\le l\le M$ choose a distinct prime $q$ satisfying
$$
           q\equiv1\bmod 2^{M+1},\qquad
           \exp(C'G)<q\le 2\exp(C'G).
$$
Here $C'=C'(k)$ is sufficiently large so that the lower limit
exceeds all offsets, multipliers, absolute nonzero differences of
backward offsets and vertices, and $2^{10(M+1)}$.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
gives exponentially many choices in $G$, as higher prime powers
cost only $O(\exp(C'G/2)G^2)$ in the weighted count. Exclude
every prime dividing **any** member of $\mathcal D$.
This deletes at most $O_H(L^{0.30J+1})$ primes.

Require $t\equiv-h_i+l g\bmod q$ at this prime, forcing
$q\mid n-l$. These classes keep every form a unit since the
backward offset is never a vertex by
[the reserved-prime argument](extra-bits.md#3-which-factors-survive-division-by-the-gap).
Let $W$ be $W_0$ times all these new primes. Every prime of $W$
is at most $\exp(O_k(G))$, and
$$
                     \ln W=O_k(G^2).
$$
Take $c$ so small that $W\le X^{\min(0.001,\eta/2)}$.
For any $a\mid W$, (2) now holds. Indeed if $d\in\mathcal D$
has $d/(d,a)\le L^J$, then $(d,a)\mid W_0$ by exclusion of the
auxiliary primes. Thus $d\le W_0 L^J<\exp(L^{2/3})$.
This forces $d=d_*$, impossible since all of $\mathcal R$
are absent from $W$.

Take the resulting class $t=t_0+Wv$, $1\le t_0\le W$,
and set $x=\lceil 3k U X/W\rceil$. For $x\le v<2x$ the
forms $(t+h_i)/d_i$ have positive integer slopes $a=W/d_i$
and constants $b=(t_0+h_i)/d_i$ satisfying the hypotheses of
Section 2. They are units at all primes of $W$, and there are
at most $k$ roots in total at every other prime, which exceeds
$k$. Hence the tuple is admissible. All centers are in
$[X,8kX]$ by the bounds on $g$. In particular any two prime
hits give primes larger than all multipliers.

Apply Maynard's theorem as above to $[x,2x)$ with all primes and
his exceptional modulus equal to one. Hypothesis 1 for the primes
follows from (3) since $\Pi(1,0)\asymp ax/(\varphi(a)L)$ and
replacing $I/\varphi(aq)$ by $\Pi(1,0)\varphi(a)/\varphi(aq)$
costs $O_H(x L^{1-H})$ in the summed errors. The two interval
hypotheses follow by counting integers. The normalized prime
average is above $1/2$ since $\ln(ax)\le 1.013L$ and
$\ln x\ge0.99 L$. Keep the roughness restriction in
[Maynard's proof, (6.2)–(6.11)](https://arxiv.org/pdf/1405.2593#page=8)
as in [the earlier sampling argument](scales-and-depths.md#3-sampling-prime-hits).
Thus $\gg_k x/L^k$ parameters have at least two prime hits
and every form free of factors below $x^{\delta_0}$ for some
fixed $\delta_0>0$. At each hit (6) applies to the corresponding
pair and the auxiliary primes ensure $2^M\mid a_{n-l}$ for
every $1\le l\le M$. The prefix recurrence gives all the
valuations in (1).

## 5. Keeping the real windows

Fix one forward argument $w=n+1+l$ from the fixed list.
The additional primes of $W$ above $P$ together cost at most
$\xi+o(1)$ in reciprocal sum. Indeed the new multiplier primes
cost $\xi$ and the auxiliary primes cost $O_k(G e^{-C'G})$.
In particular $W/\varphi(W)\ll\ln P$ with an absolute constant.

For any $P<r\le x^{1/8}$ prime not dividing $W$, the condition
$r\mid w$ forces one class of $v\bmod r$ since the slope is
$W/g$. The number of members of the rough sample there is
$$
                  \ll_k \frac{x(\ln P)^k}{r L^k}.
$$
Indeed use [the upper sieve of the sampling argument](scales-and-depths.md#3-sampling-prime-hits)
before dividing by the sample size, on this progression.
At every prime $p$ through $x^{\delta_1}$ outside $rW$ for
a sufficiently small fixed $\delta_1<\delta_0$, there are
exactly $k$ excluded roots since all gaps divide $W$.
The loss for omitted primes is $\ll_k (W/\varphi(W))^k$ and
the sieve rounding error $O(x^{6/100})$ is absorbed.

Weight by $1/r$ and sum. Primes beyond $x^{1/8}$ cost $o(1)$
pointwise since $w=O_k(X)$. Thus only
$O_k(x(\ln P)^k/(\xi P L^k))$ members have reciprocal sum
exceeding $\xi$ from unassigned primes at one specified argument.
Choosing $P$ sufficiently large at the outset leaves
$\gg_k x/L^k$ members satisfying the bounds on the entire fixed
list. The constants here are uniform because the rough lower
bound and upper sieve use only $k$ and the fixed exponents.

Consequently the estimates of
[the final real calculation](growing-extra-bits.md#6-finishing-the-real-estimates)
hold with $2\xi+o(1)$ as the extra reciprocal loss.
Here the $o(1)$ is absorbed by the slack in
$\xi<\tau b_*/100$. This gives the real inequalities in (1).
One of the finitely many pairs accounts for
$\gg_k x/L^k\ge X^{1-\eta}$ surviving hits for large $X$,
and the centers of this pair are distinct by injectivity in $v$.
