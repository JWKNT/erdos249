# A common odd divisor and a separate large prime at adjacent positions

We keep the notation of [the two adjacent tests](adjacent-factor.md).
A prescribed odd divisor of both $a_p$ and $a_{p+1}$ reduces the
height needed at low precision, provided a separate large prime
divides only $a_p$. We arrange both at once.

## 1. Parameters and conclusion

Fix $1/3\le\alpha<1$, $0<b<1/6$. Suppose some $0<t<\alpha$
satisfies
$$
 \begin{gathered}
 t<1/2-2b,\qquad 1-2b-\alpha>0,\\
 b+t+2\ln\frac{1-2b-t}{1-2b-\alpha}<1.                         \tag{1}
 \end{gathered}
$$
Fix $\eta>0$. For $c>0$ sufficiently small, at every sufficiently
large $X$ and for **each** $1\le m\le c\sqrt{\ln X}$, there are
$\gg X^b/\ln X$ choices of a fixed odd integer $h$ in
$[X^b,2X^b]$, each admitting at least $X^{1-2b-\eta}$ primes
$p\in[2.46X,2.51X]$ with
$$
 \begin{gathered}
  h\mid\gcd(a_p,a_{p+1}),\qquad
  q\mid a_p,\quad q\nmid a_{p+1},\quad q>p^\alpha
                                         \quad(q\text{ prime}),\\
  2^m\Vert p-1,\qquad 2^m\mid a_{p+1},\qquad
  2^m\mid a_{p-j}\quad(1\le j\le m).
 \end{gathered}                                                 \tag{2}
$$
Together they give at least $X^{1-b-\eta}$ distinct $p$.

For every $m\le M\le p/3$, at one of $n=p,p+1$ there are
coprime positive $v,w$ and a bit $m\le k\le M$ with
$$
 \begin{aligned}
 v A_k(n)-w A_k(n-1)&\equiv 2^{k-1}\pmod{2^k},\\
 |v s_n-w s_{n-1}|&<\tfrac12 p^{1-\alpha},\\
 \max(v,w)&<p^\alpha \max(1,\lceil 2p/(h2^M)\rceil).
 \end{aligned}                                                  \tag{3}
$$
Indeed apply [the general transfer](adjacent-factor.md#1-a-general-transfer)
with $Q=p^\alpha$. Its $Q_*$ is at least $q$ by (2). The labels
at $p-1,p,p+1$ are $0,2^{m-1},0$ modulo $2^m$. Thus condition
(2) there holds and no earlier bit can work. In that proof replace
$J$ by $\max(1,\lceil 2p/(h2^M)\rceil)$. The determinant in its
equation (6) is divisible by both $2^M$ and $h$, hence by
$h2^M$, and has absolute value below $2p/J\le h2^M$. This is the
only step where the lower bound on $J$ beyond $J\ge1$ was needed.
Odd current pairing at $\gg X/\ln X$ legal depths follows as there.

For instance one can take $t$ just below $1/2-2b$
if this is at most $\alpha$ and
$$
                1/2-b+2\ln\frac{1/2}{1-2b-\alpha}<1 .
$$
At $\alpha=1/2$ the boundary is $b=0.06116399\ldots$.
One can take $\alpha=0.5001$, $b=0.0611$, giving error below
$\tfrac12p^{0.4999}$ at one bit with height $O(p^{1.439})$,
or height below $p^{0.5001}$ with bit cap
$\lceil\log_2(2p/h)\rceil$. At $\alpha=1/3$ one can take
$b=0.1529$ and $t$ just below $1/2-2b$.
At $\alpha=0.61$ one can still take $b=0.00032$,
giving height $O(p^{1.60968})$ at the original bit with
error $<\tfrac12 p^{0.39}$. The error bound still grows with $p$.

## 2. Choosing the common divisor

Write $L=\ln X$, $\ell=0.05$. Choose small fixed $\delta>0$
and a smooth $0\le w\le1$ supported inside $(2.46,2.51)$
with $W=\int w$ close to $\ell$. Put $s=2b+\delta$. We may
require
$$
 \begin{gathered}
 \delta<\min(\eta/3,b/4,1/1000),\qquad s<1/3,\qquad
 s+t<1/2,\qquad s+\alpha<1,\\
 b+t+\frac{2\ell}{W}\ln\frac{1-s-t}{1-s-\alpha}<1.
 \end{gathered}                                                 \tag{4}
$$
These follow by continuity from (1). Use
$\mathcal P(H)=X^{-1}\sum_p(\ln p)w(p/X)H(p)$ over primes.

Apply [the low-bit progression construction](adjacent-shifted.md#2-a-progression-for-the-low-bits)
with the present weight and $c$ small enough. Write $R_0$
for its modulus, $b_0$ for its unit class and $r_1$ for the
auxiliary prime whose square occurs. We have
$$
 \begin{gathered}
 R_0\le X^{\delta/2},\qquad
 \varphi(R_0)\mathcal P(\mathbf1_{p=b_0\bmod R_0})=W+o(1),\\
 \gcd(p-1,R_0)=2^m r_1\quad (p=b_0\bmod R_0).
 \end{gathered}
$$
The exponents of $2,r_1$ in $p-1$ are exactly $m,1$, and the
low-bit conditions in (2) hold. The odd primes of $R_0$ all
lie in $[2^{40d},2^{40d+1}]$ with $d=\lfloor c\sqrt L\rfloor$.

Take primes $r\equiv3\bmod4$ with $h=(r-1)/2\in[X^b,2X^b]$
and $(h,R_0)=1$. There are $\asymp X^b/L$ choices by the
prime number theorem in fixed progressions. Indeed the removed
integers number $O((d+1)(X^b2^{-40d}+1))$. Set
$$
 R=R_0 rh,\qquad
 p\equiv b_0\bmod R_0,\quad p\equiv-1\bmod r,\quad
 p\equiv1\bmod h,\qquad I_r=\varphi(R)\mathbf1_{\text{class}}.
$$
The three moduli are pairwise coprime and $R\le X^s$. The odd
integer $h$ divides both $a_p$ and $a_{p+1}$, since the latter
has the factor $(r-1)/2$ by the prime-power formula.

We claim that for all but $o(X^b/L)$ choices,
$$
                       \mathcal P(I_r)=W+o(1).                  \tag{5}
$$
In the character expansion the part with conductor dividing
$R_0$ already gives this main term. All coefficients have
modulus one and each primitive twist lifts at most once for a
given $r$. Write the other conductors $f=av$ with $a\mid R_0$,
$1<v\mid rh$. For each $f$ the components $a,v$ are determined
by $R_0$. The proportion of admissible $r$ with $v\mid rh$ is
$$
                         \ll L(1/v+X^{-b}).                    \tag{6}
$$
Indeed if $v\mid h$ count multiples of $v$ through $2X^b$.
Otherwise $r\mid v$, so $r$ must be among the $O_b(1)$ prime
divisors of $v$ in the allowed interval.

For $f\le X^{1/100}$ and $v>L^3$ the mean absolute cost
tends to zero by (6) and
[primitive summability](prime-transfer.md#1-a-summable-estimate-for-primitive-twists).
For $1<v\le L^3$ use Brun–Titchmarsh on $r\equiv1\bmod 2v$
to replace (6) by $O_b(1/\varphi(v))$. The corresponding
weighted sum is $o(1)$ as follows. For $v$ exceeding any
fixed $V$ it costs $O_b(V^{-1/2})$ by the same summability.
For fixed $1<v\le V$ the twists meeting the auxiliary primes
of $R_0$ cost $o(1)$ by their charge bounds. For the remaining
conductors, dividing $2^{m+1}v$, one can instead sum their
**signed** contributions for each $r$. Indeed for each primitive
character of conductor $v$ the value of its coefficient on the
odd class is one whenever $v\mid h$. Summing its products with
all characters of the two-part gives a normalized progression
modulo $2^{m+1}$ twisted by that fixed nonprincipal character.
This is $o(1)$ by the
[conditional progression argument](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit)
applied to the fixed unit classes modulo $v$ (the same proof
works for fixed prime powers). The logarithm of the modulus
is $O(\sqrt L)$ and every real primitive conductor divides
$8v$. All products are within the conductor cutoff for large
$X$. Let $V\to\infty$ after $X$.

For $X^{1/100}<f\le X^s$ split dyadically at $U<f\le2U$.
By (6) and [Vaughan's mean value bound](scaled-anchors.md#12-sieve-errors-in-the-progression)
the mean cost on this range is
$$
 \ll L^5(X^{\delta/2}/U+X^{-b})
       (1+X^{-1/2}U^2+X^{-1/3}U^{3/2}+X^{-1/6}U).
$$
This saves a fixed power for sufficiently small $\delta$.
Indeed at $\delta=0$ the powers with the factor $X^{-b}$
are bounded above by $-b,3b-1/2,2b-1/3,b-1/6$ respectively,
all negative. With the factor $1/U$ use $U\gg X^{1/100}$ and
$U\le X^s$. Thus the mean absolute difference from the
$R_0$ average tends to zero, proving (5).

## 3. Distribution with one fixed modulus

For each choice retained in (5), write $I=I_r$. Fix a small
$\xi>0$ with $\xi<t$. We claim uniformly that
$$
 \sum_{\substack{X^\xi<l\le X^t,\ l\ \mathrm{prime}\\l\nmid R}}
 \left|\mathcal P(I\mathbf1_{l\mid p-1})-
                      \frac{\mathcal P(I)}{l-1}\right|=o(1).   \tag{7}
$$
The saving comes from using the common factor of the moduli
in the large sieve. For integers $n$ use the weight
$$
   H_l(n)=I(n)\left(\mathbf1_{n=1\bmod l}
           -\frac{\mathbf1_{(n,l)=1}}{l-1}\right).               \tag{8}
$$
On the primes sampled this gives exactly the difference in
(7). Replacing primes by the von Mangoldt function costs
$O(RX^{t-1/2}L^2)=o(1)$ in total by (4). Fix $s<u<1/3$ and
put $B=X^u$. With $\mathbf1$ the constant arithmetic function
one, use [Vaughan's identity](carry-density.md#2-an-exponential-sum-over-primes)
$$
 \Lambda=\Lambda_{\le B}+\mu_{\le B}*\log
 -\mu_{\le B}*\Lambda_{\le B}*\mathbf1
 +\mu_{>B}*\Lambda_{>B}*\mathbf1.
$$
The first term is absent. In the second term, and in the third
when the first two variables have product at most $B$, fix the
outside factor $j\le B$. For each interval of integers $n$,
$$
                       \left|\sum_n H_l(jn)\right|\ll R .
$$
Indeed the sum vanishes if $(j,Rl)>1$. Otherwise $I(jn)$
restricts $n$ to one class modulo $R$. On that progression
the parenthesis in (8) has mean zero over a complete period
of length $l$ and total absolute value at most two per period.
Partial summation therefore costs $O(RL)$ including the
logarithm and smooth weight. Outside coefficients are bounded
by $O(L)$ using $\sum_{h\mid j}\Lambda(h)=\ln j$. Thus these
terms cost $O(RBX^{t-1}L^2)=o(1)$ in (7).

The rest is bilinear with both variables greater than $B$,
grouping the first two factors in the third term and the last
two in the fourth. In the third term this uses $X/B^2>B$.
In the character expansion of (8) the nonprincipal characters
at $l$ combine with characters at $R$ to give primitive
conductors $al$, $a\mid R$, with coefficients of modulus
$1/(l-1)$. Each such primitive character occurs at most once.
The induced character equals the primitive one times
$\mathbf1_{(n,R)=1}$, so this extra condition may be inserted
on each bilinear factor independently of $l$.

For coefficients supported on $N\le n<2N$ we use
$$
 \sum_{K<l\le2K,\ l\nmid R}\sum_{\chi\bmod al}^*
        \left|\sum_n c_n\chi(n)\right|^2
        \ll (N+aK^2)\sum_n|c_n|^2.                             \tag{9}
$$
In fact the reduced fractions of denominators $al$ have
circular spacing at least $1/(4aK^2)$. For the trigonometric
sum $S(y)=\sum_n c_n e^{2\pi i n y}$, integrate $|S|^2$ on
disjoint arcs of that length centered at the fractions. Its
value at the center is at most its mean on the arc plus
$2\int_{\rm arc}|SS'|$. Summing and using Parseval and
Cauchy–Schwarz gives the right side of (9). For a primitive
$\chi$ of conductor $f$,
$$
  \sum_{j\bmod f}\overline\chi(j)e^{2\pi i n j/f}
                    =\chi(n)\tau(\overline\chi),
                  \qquad |\tau(\overline\chi)|^2=f.
$$
For nonunit $n$ the sum vanishes by multiplying $j$ by a
unit equal to one modulo $f/(f,n)$ on which $\chi$ is nontrivial,
available by primitivity. The norm follows by Parseval.
Thus orthogonality at each modulus bounds its contribution
in (9) by $\varphi(f)/f$ times the sum over reduced fractions,
as desired. The star denotes primitive characters and $l$ runs over primes.

Dyadically the lengths $N,M$ satisfy $NM\asymp X$
and the coefficients have modulus $O(L)$. The smooth weight
$w(nm/X)$ separates by Fourier inversion of $w(e^y)$ in $y$,
whose transform has finite $L^1$ norm. The resulting powers
of $n,m$ have modulus one. By Cauchy–Schwarz across characters
and (9) the contribution of each box to (7) for fixed $a\mid R$
and $X^\xi/2\le K\le X^t$, $K<l\le2K$, is
$$
 \begin{aligned}
 &\ll\frac{L^2}{KX}\sqrt{(N+aK^2)(M+aK^2)NM}\\
 &\ll L^2\left(K^{-1}+\sqrt{a/B}+\frac{aK}{\sqrt X}\right).
 \end{aligned}
$$
All three terms save a fixed power by (4) and $u>s$.
There are only $X^{o(1)}$ choices of $a\mid R$, so summing
over them and the dyadic boxes proves (7).

## 4. Accounting for the logarithm of $p-1$

We use [the large factor argument](adjacent-shifted.md#4-the-larger-factors)
on this progression. Set $H=2^m r_1 h$. We have
$\gcd(R,p-1)=H$ and $\ln H=bL+o(L)$.
By (5),
$$
         \mathcal P(I\ln((p-1)/H))=(W(1-b)+o(1))L.              \tag{10}
$$
For a prime power $l^k\le X^{2/3}$ dividing $(p-1)/H$, the
extra condition on the progression is either impossible or
a single class modulo $R l^k$. Indeed at any prime where
$R$ contains a higher power than $H$ the extra condition is
impossible, and elsewhere the modulus has to be enlarged by
exactly $l^k$. Since $s<1/3$, Brun–Titchmarsh gives
$$
       \mathcal P(I\mathbf1_{l^k\mid (p-1)/H})
                              \ll_s 1/\varphi(l^k).
$$
Thus first powers up to $X^\xi$ contribute $O_s(\xi L+1)$
and higher powers through this cutoff $X^{2/3}$ cost $O_s(1)$
in (10). The remaining higher powers cost
$O(R L^3 X^{-1/3})=o(1)$ by dropping the progression and
counting multiples as in
[the higher-power bound](adjacent-shifted.md#3-counting-prime-factors-through-the-distribution-level).
First powers with $l\mid R$ exceeding $X^\xi$ cost $o(1)$ by
the same progression bound, since there are $O_s(1/\xi)$ of
them.

By (7), the other first powers through $X^t$ contribute at
most $(Wt+o(1))L$. For $X^t<l\le(3X)^\alpha$ not dividing $R$,
the Montgomery–Vaughan Brun–Titchmarsh inequality gives the
upper bound
$$
 2\ell (L+O(1))\sum_l\frac{\ln l}{(l-1)\ln(\ell X/(Rl))}
 \le \left(2\ell\ln\frac{1-s-t}{1-s-\alpha}+o(1)\right)L .
$$
This follows by partial summation of
$\sum_{l\le y}(\ln l)/(l-1)=\ln y+O(1)$ over primes. By (4)
and then choosing $\xi$ small enough, (10) leaves $\gg L$
for first powers $q>(3X)^\alpha$. Each prime $p$ contributes
at most $O(RL^2/X)$, so there are $\gg X/(RL)$ such primes
in the chosen class.

Finally suppose $q\mid a_{p+1}$. Then $q\nmid p+1$, so some
prime $v\mid p+1$ satisfies $v\equiv1\bmod q$. The other factor
$(p+1)/v$ is $2\bmod q$. It cannot equal two, since $r\mid p+1$
is an odd prime of size $\asymp X^b$ and could not equal $v>q$.
Thus
$$
                        p+1=(1+iq)(2+jq),\qquad i,j\ge1.
$$
Counting the ordered pairs $ij\le3X/q^2$ and summing over
$q>(3X)^\alpha$ costs $O(X^{1-\alpha}L)$ possibilities over
all primes $p$, negligible even in one class since $\alpha>s$.
This proves (2) at the asserted count for each retained $h$.
As $r=2h+1$ divides $p+1$, a given $p$ occurs for only
$O_b(1)$ choices of $h$. This proves the aggregate count.
