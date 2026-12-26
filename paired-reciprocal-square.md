# Intact labels across a long exact block

Combine the [reciprocal product set](paired-reciprocal-block.md)
with the [two progression differences](paired-spline-block.md).
To keep an exact digit after those differences we put a prime
square in one cofactor. A separate small prime detects a nonzero
coefficient in the weighted **past** of the block. This allows
the longer polynomial-height block, even if many of its current
coefficients are even.

## 1. Result

Let $X$ be a sufficiently large integer, $m$ its bit length,
$B=\ln m$. Fix a [short strict pair](paired-reciprocal.md#1-the-family-and-the-estimates)
and its original odd pairing with
$$
 m^3<G\le X\exp(-c m/\sqrt{B\ln B}),\qquad
 C=\left\lfloor\frac{c m}{1000B^{3/2}\sqrt{\ln B}}\right\rfloor
$$
for a fixed $c>0$. Use any allowed auxiliary prime, $h=3H$,
$N=\lfloor X^{.8}\rfloor$, and the original centered integer
labels of length $m$,
$$
     R_{r,\iota}(t)=2^m\operatorname{ctr}\big(D_{m,t}(2r)-D_{m,t}(\iota)\big)
                 \qquad(N\le r<2N).
$$
Here $t$ is the start exponent of the [alternating test](paired-alternating.md#1-statement).
The remote and reference lists both have length $m$. Fix either
$\iota=0,1$ and any $r$ in the displayed range. Every label in
our combination uses exactly this same row and reference.

There are $d\gg C$, $0\le a\le 1.2 C$, and a fixed integer
combination $Z_j(n)$ of these labels whose arguments have the form
$s n+b+j$. The coefficients, rows and slopes are independent of
$n$ and $j$. The slopes are positive integers at most $X^{o(1)}$.
The total absolute coefficient sum before spline weighting is $X^{o(1)}$.
At least $X^{1/2-o(1)}$ distinct positive integers $n$ satisfy
$$
              v_2(Z_j(n))=a+2+j\qquad (0\le j\le d).           \tag{1}
$$
All label starts lie in $[2.58X,2.60X]$. We allow overlap between
comparisons. Within each comparison all original positions, signs
and the odd pairing are unchanged.

The same valuation identity holds on $X^{1-o(1)}$ parameters
for an alternating cubic spline. Put
$$
       T=2\left\lfloor\tfrac12\sqrt X\,e^{-m/B^{1/3}}\right\rfloor,\qquad
       w_b=(-1)^b\sum_{\nu=0}^4(-1)^\nu\binom4\nu(b-\nu T)_+^3 .
$$
For a suitable prime stride $q\in[m^3,2m^3]$ the assertion is
$$
       \mathcal Z_j(n)=\sum_{b=0}^{4T} w_b Z_j(n+qb),\qquad
       v_2(\mathcal Z_j(n))=a+2+j\qquad(0\le j\le d).           \tag{1a}
$$
In both cases the entering totient and proper-divisor combinations
vanish exactly at every offset $1,\ldots,d$. Under rationality the
remaining real tail in half-totient units would have valuation $a+1$.
Its absolute bound still permits such an integer.

## 2. An isolated coefficient in the past

Use $M,I,U,K$ and $z_{i,l}$ from
[Sections 2–4 of the reciprocal block](paired-reciprocal-block.md#2-a-small-product-set)
with $2C\le l<3C$, $s_i=M/i$ and $d=\lfloor C/(10K)\rfloor$.
Use the weights **before** translating the block in Section 5 there.
They satisfy $|z_{i,l}|\le C^2$ and
$$
   \sum_{i(l+j)=v}z_{i,l}\varphi(l+j)=0
                       \quad(1\le j\le d,\ \text{every }v).
$$
At some $i_*$ the integer $\sum_l z_{i_*,l}2^l$ is nonzero.

Take a prime $p$ with $1.9C<p<2C$ by the prime number theorem.
Retain just the indices $i$ with
$v_p(i)=v_p(i_*)$, putting all other coefficients equal to zero.
This preserves the displayed equations since $p<l+j<2p$
for $1\le j\le d$, so they split according to $v_p(v)=v_p(i)$.
The nonzero moment at $i_*$ survives.

Define $f(x)=\varphi(x)/2$ for $x\ge3$, and
$$
 A_j(n)=\sum_{i,l}z_{i,l} f(s_i n+l+j),\qquad
 u_v(n)=(M/v)n+1,\qquad H_1=\lfloor1.4C\rfloor .
$$
For $-H_1\le j\le d$ write
$$
        B_{j,v}=\sum_{i(l+j)=v} z_{i,l} f(l+j).
$$
Every $v=i(l+j)$ used divides $M$ with $M/v$ divisible by every
prime through $5C$. Indeed the exponents reserved for $l+j$ in
the definition of $M$ allow **any** integer from $1$ to $5C$.
Double $M$ once throughout, so that $4\mid M/v$ as well.
Thus multiplicativity gives
$$
         A_j(n)=\sum_v B_{j,v}\varphi(u_v(n)),\qquad
                    A_j(n)=0\quad(1\le j\le d).                \tag{2}
$$
The same zero equations hold for $V$ in place of $f$ by
[the sieve identity at these products](paired-reciprocal-block.md#64-the-actual-proper-divisor-sums).

Set $c_v=\sum_{k=0}^{H_1}2^k B_{-k,v}$. At $v=i_*p$ a contributing
$l-k$ must be divisible by $p$ by our restriction on $i$. Since
$0<l-k<2p$ this forces $l-k=p$ and $i=i_*$. Every $l$ in the
initial range occurs since $0\le l-p\le H_1$. Consequently
$$
        c_{i_*p}=f(p)\sum_l z_{i_*,l}2^{l-p}\ne0,\qquad
                 |c_{i_*p}|\le 2^{1.1C+O(\ln C)}.
$$
Thus the minimum $a$ of $v_2(c_v)$ over nonzero entries is at
most $1.2 C$. Choose $v_*$ attaining it. The number of distinct
labels $v$ is bounded by $O(C^2|I|)=\exp(O(C/\ln C))$.

## 3. One prime square

Take the integer parameters
$$
       2.588 UX\le Mn\le2.592 UX,\qquad R=(2r-\iota)h .
$$
We have $U\le i<1.0001U$ and $M=X^{o(1)}$.
All shifts $s_i G,s_i R,s_i(4qT+2)$ are $o(X)$ by the
[location estimates](paired-reciprocal-block.md#6-locations-and-current-values)
and $MhN=X^{.8+.1/\ln 2+o(1)}=o(X)$. These choices allow the full parameter interval
and all the shifts used below.

Write $S_*=M/v_*$. Require
$$
       u_{v_*}(n)=\ell^2,\qquad
       \ell\ \text{prime},\qquad \ell\equiv-1\bmod 4S_* .       \tag{3}
$$
The prime interval obtained by substituting
$n=(\ell^2-1)/S_*$ has endpoints of order $\sqrt{X/C}$, with
length comparable to that scale, because $v_*\asymp UC$.
The modulus is $X^{o(1)}$. More precisely, writing
$E=m/\sqrt{B\ln B}$, we have $\ln(4S_*)=O(E)$.
The [prime progression estimate used for the spline](paired-spline-block.md#3-the-two-translations-and-the-spline)
at this smaller scale gives at least
$$
                \sqrt X\exp(-O(E))
$$
choices, using its lower bound by a constant times the interval
length divided by $(4S_*)^{3/2}\ln X$ as in
[the proof of (11)](cube.md#61-size-of-the-cube-and-the-prime-progressions).
In particular $v_2(\varphi(\ell^2))=1$.

For any prescribed list of $O(T)$ integer shifts $b$ with
$s_i |b|=o(X)$ uniformly, including zero, we can require that none
of the other $u_v(n+b)$ be squares. Here the one exception is
$(v,b)=(v_*,0)$. Indeed $u_v(n+b)=y^2$ would imply
$$
       v y^2-v_* \ell^2 = v-v_*+Mb=:D\ne0 .                    \tag{4}
$$
For $b\ne0$ the right side cannot vanish since $|v-v_*|<M$.
All variables and the right side are bounded by a fixed power
of $X$.

For fixed $v,b$ there are $\exp(O(m/B))$ possible primes $\ell$ in
(4). To see this, omit first the $O(\ln X)$ prime divisors of
$D$. For the others $z=y/\ell\bmod |D|$ satisfies
$v z^2\equiv v_*\bmod |D|$. Put $g=(v,D)$. If a solution exists
then $g\mid v_*$. After division by $g$ the coefficient of $z^2$
is invertible modulo $|D|/g$, and the number of possible $z$
modulo $|D|$ is at most
$$
                 g\,4^{\omega(|D|)}\sqrt{v_*/g}=\exp(O(m/B)).
$$
Indeed modulo a prime power $q^e$ a square-root congruence with
right side of valuation $t$ has at most $4q^{\min(t,e)/2}$
solutions. For $t<e$ strip off $q^{t/2}$ if $t$ is even and use
the at most four unit roots. For $t\ge e$ count multiples of
$q^{\lceil e/2\rceil}$. Here $v,v_*\le\exp(O(C))$ and we use
$\omega(|D|)=O(m/B)$ from $\omega(|D|)!\le|D|$, as well as $C=o(m/B)$.

Two solutions with the same $z$ would have
$D\mid y_1\ell_2-y_2\ell_1$. Yet
$$
  |y_1\ell_2-y_2\ell_1|=
      \frac{|D|\,|\ell_2^2-\ell_1^2|}
           {v(y_1\ell_2+y_2\ell_1)}\ll |D|/v<|D|.
$$
All four positive quantities $y_i,\ell_i$ are of order
$\sqrt{X/C}$ by the input ranges, and $v\gg C$.
Thus the ratios agree and (4) with $D\ne0$ forces identical
solutions. The total cost of all exclusions is at most
$T\exp(O(m/B))=o(\sqrt X\exp(-K' E))$ for every fixed $K'$,
since $m/B^{1/3}\gg E$ with ratio tending to infinity.

## 4. The original signs and the spline

Write $\Delta_b f(n)=f(n+b)-f(n)$ and
$$
        F_j(n)=\Delta_G\Delta_h\Delta_R A_j(n),\qquad
        P(n)=\sum_{k=0}^{H_1}2^k F_{-k}(n).
$$
Choose a prime $q\in[m^3,2m^3]$ dividing none of the seven
positive sums $\sigma G+\tau h+\eta R$ for
$\sigma,\tau,\eta\in\{0,1\}$. These sums are $O(X)$ so this is
possible by the prime number theorem. Apply Section 3 simultaneously
to the $O(T)$ distinct shifts
$$
          b=\sigma G+\tau h+\eta R+q(u-s),\qquad
          0\le u,s\le4T,\qquad \sigma,\tau,\eta\in\{0,1\}.
$$
Only the three zero bits and $u=s$ can give $b=0$. By (2) we have
$$
         P(n)=\sum_v c_v\Delta_G\Delta_h\Delta_R
                                  \varphi(u_v(n)).
$$
Every $u_v(n+b)$ is $1\bmod 4$. If its totient is $2\bmod4$
it must be a square, since it must be a power of a single prime
congruent to three modulo four and the exponent must be even.
Thus on our parameter set the designated input in (3) is the
only one with this valuation. It has coefficient $-c_{v_*}$
and occurs just once, so
$$
             v_2(P(n))=a+1.                     \tag{5}
$$
At arbitrary parameters $2^{a+1}$ divides $P$ by evenness of
all the totients of the $u_v$. For a surviving $n$ and any
$0\le u,s\le4T$ we have the stronger conclusion
$$
  2^{a+2}\mid P(n+q(u-s))\quad\text{if }u\ne s.
$$
Indeed every input then avoids squares. For
$P_w(x)=\sum_u w_u P(x+qu)$, the odd coefficients occur precisely
at odd indices in $(0,4T)$ by the
[spline parity identity](paired-spline-block.md#3-the-two-translations-and-the-spline).
Consequently $v_2(P_w(n-qs))=a+1$ for **every** odd
$1\le s<4T$. All these parameters are distinct even as $n$
varies, since $n-qs=n'-qs'$ with $s\ne s'$ would give a competing
square at $n+q(s'-s)$. Their number is at least
$2T\sqrt X\exp(-O(E))=X^{1-o(1)}$.

Use the actual integer combination
$$
 Z_j(n)=\sum_{i,l}z_{i,l}
          \sum_{0\le\alpha,\beta,\gamma<s_i}
   R_{r,\iota}(s_i n+l-m+j-\iota h+\alpha G+\beta h+\gamma R).
$$
All starts are in the prescribed interval with room to spare by
Section 3. By the [telescoping identity](paired-spline-block.md#4-actual-proper-divisor-labels),
$$
             Z_j(n)\equiv -2\sum_{k=0}^{m-1}2^k F_{j-k}(n)
                                    \pmod {2^m}.
$$
Indeed the gap differences telescope to $\Delta_{s_iG}$.
The $\beta,\gamma$ sums change the two progression differences to
$\Delta_{s_i h},\Delta_{s_i R}$, with the initial offset
$\iota h$ absorbed into the start. The coefficient cost is at
most $C^3|I|M^3=X^{o(1)}$.
These two differences kill $V+\varphi$, leaving the negative
totient sum on passing to $n$.

By (2) the terms with $k<j$ vanish for $0\le j\le d$, giving
$$
              Z_j(n)\equiv -2^{j+1}P(n)
                                  \pmod {2^{j+H_1+2}} .
$$
Here $j+H_1+2<m$, and $a+1<H_1+1$. This proves (1) by (5),
and the spline version follows by summing the same congruence
with the integer weights.

## 5. Size still needed

Write $T_0(n)=\sum_{j\ge1}2^{-j}F_j(n)$. Under rationality of
the original series, $T_0(n)+P(n)$ is a multiple of $2^{H_1+1}$.
Indeed after division by that power of two we have the same
paired half-totient tails starting $H_1+1$ indices earlier.
Their gap absorbs any fixed odd denominator, since $G$ does
and every shifted gap is $s_i G$. The large exponents absorb
the powers of two in the denominator and in the two initial
half-integer prefix terms. All the other prefix terms are
integral. Thus $v_2(T_0(n))=a+1$ on (5), and the same applies
after spline summation when $v_2(P_w)=a+1$.

Before smoothing the absolute geometric bound is
$$
          |T_0(n)|\ll X\, 2^{-d}\exp(O(C/\ln C))
$$
since the sum of the absolute coefficients $|z_{i,l}|$ is
$\exp(O(C/\ln C))$ and the telescopes can be evaluated at their
endpoints. Both $a$ and $d$ are $o(m)$, so this still allows
an integer of the asserted valuation. The valuation concerns
the intact finite labels. We have no incompatible bound for
the omitted phase.

## 6. Real size after smoothing

On at least $X^{1-o(1)}$ of the successful spline parameters,
$$
       T^{-3}\sum_{j>d}2^{-j}
              \left|\sum_{b=0}^{4T} w_b F_j(n+qb)\right|
                    \le 2^{-d}X^{3/4+o(1)} .
$$
To verify this, use the [dyadic large sieve computation](paired-spline-block.md#6-size-of-the-remaining-smooth-sum)
with the stride $q$ in place of the diagonal prime there.
The averaging interval includes the shifts by $-qs$ above and has
length $Y\asymp UX/M=X^{1-o(1)}$. Each $s_i$ is divisible by four,
so only odd reduced denominators occur. At denominator $l$ the
transformed grid has spacing $1/l'$ with $l'=l/(l,q)$ and is
repeated $l/l'$ times. Thus the same squared transform bound
$O(Tl\min(1,(l/T)^3))$ holds. For an individual totient sequence
divided by $X$ the resulting root mean square is
$O(T^{-1/2}+m\sqrt{T/Y})=X^{-1/4+o(1)}$. This applies to all
$j$ through $4m$. The remaining terms are negligible by the
geometric bound even summing all weights absolutely.
The eight endpoint coefficients and the $z_{i,l}$ together have
absolute sum $\exp(O(C/\ln C))=X^{o(1)}$. The triangle inequality
and then restriction to the $X^{1-o(1)}$ successes give the
displayed estimate, allowing another $X^{o(1)}$ loss and retaining
at least half of them. Dividing by $T^3$ also scales down the
integer spacing by that factor.
