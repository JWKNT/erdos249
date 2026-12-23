# Three signed columns past half the logarithmic precision

Let $X$ be large, $s=\log_2 X$, $N=\sqrt s$ and
$$
 c_* = \frac{\sqrt{\tfrac12\ln(30/17)}}{\ln 2}=0.768825\ldots .
$$
For fixed $0<c<c_*$, take **all** integer precisions
$$
               s/2\le m\le s/2+c\sqrt s,\qquad M=2^m .        \tag{1}
$$
For integers $K\in[X,1.05X]$ use the columns
$$
 W_K(n)=\sum_{j=1}^K 2^{K-j}a_{n+j},\qquad
 a_n=\varphi(n)/2,\qquad K+3\le n\le2K+2 .
$$

**Theorem.** At all but $o(X)$ of the depths $K$ in the indicated
interval satisfying
$$
               K\equiv 0,1\pmod 4\quad\text{or}\quad K\equiv2\pmod8,
                                                                  \tag{2}
$$
simultaneously for every $m$ in (1), there are at least
$\sqrt X\exp(\eta\sqrt{s})$ pairwise disjoint triples of columns
for some $\eta=\eta(c)>0$, with
$$
           W_K(n)-W_K(n-1)-W_K(n')\equiv M/2\pmod M             \tag{3}
$$
and exactly one of $a_n,a_{n-1},a_{n'}$ odd. Disjointness holds
even across precisions. Without the odd pairing the conclusion holds for
every $K$ in the interval.

The value of $c_*$ uses [Chen, Gupta and Li,
Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4).
Using [Thorner and Zaman, Corollary 3.1](https://arxiv.org/pdf/2108.10878v2#page=6)
instead gives the same result with
$c_*=\sqrt{\tfrac12\ln(12/7)}/\ln2=0.748949\ldots$.

The proof of (3) on an unbounded sequence with odd pairing needs
only Sections 1–2 below. Sections 3–5 establish the almost-everywhere
conclusion in five of the eight residue classes modulo eight.
No assumption on the original series is made. The modulus in (1)
is still $X^{1/2+o(1)}$. To imply irrationality by the
[midpoint test](halfway.md#1-why-the-midpoint-is-special) we
would need $M/K$ unbounded for bounded support.

## 1. Products giving many centers of exact valuation

Use $\theta_0=13/30$ for the first assertion or $5/12$ for the
second. In this section we construct integers $T$ and a family
$\mathcal D$ of odd squarefree products $D$, where
$$
  0.30s<T<0.36s,\qquad Q_D=2^T D,\qquad Y_D=X/Q_D\ge X^\delta
$$
for some fixed $\delta>0$. All the following centers are distinct:
$$
  E=Q_D r\in I=(2.2X,2.8X],\qquad
                 r\text{ prime},\quad r\equiv3\pmod4 .
$$
We require
$$
 v_2(\varphi(E))=m,\qquad
 \mathcal Y:=\sum_{D\in\mathcal D} Y_D
             \ge M\exp(3\eta N)                                 \tag{4}
$$
for a fixed $\eta>0$. The primes $r$ give $\gg\mathcal Y/\ln X$
centers by the prime number theorem in the fixed progression.

### Prime bins

Fix $\theta<\theta_0$ close enough to $\theta_0$. For constants
$0<\epsilon<1<B$, use the integer pairs
$$
        \epsilon N\le i\le BN,\qquad \epsilon N\le j\le\theta i .
$$
Bin $(i,j)$ consists of all primes
$2^i<p\le2^{i+1}$ with $v_2(p-1)=j$. These bins are disjoint.
Uniformly,
$$
       \sum_{p\text{ in bin }(i,j)}\frac{2^j}p=\frac{1+o(1)}i ,
       \qquad \#\{p\text{ in bin}\}\ge\exp(\Omega(N)).          \tag{5}
$$
Indeed the progression is $1+2^j\bmod 2^{j+1}$ and the totient
of the modulus is $2^j$. On every fixed proportional part of
the dyadic interval the quoted prime theorem gives a log-weighted
count asymptotic to its length divided by $2^j$. For Chen, Gupta
and Li, the underlying prime is 2 and the length divided by $2^j$
is at least $x^{17/30+\epsilon'}$ for some $\epsilon'>0$,
where $x\asymp2^i$. Higher prime powers cost
$O(\sqrt x\ln^2 x)$. For Thorner and Zaman use their (3.2)
with radical 2 and exponent $7/12+\epsilon'$, as in the
[CRT prime pools](crt-density.md#1-many-choices-of-the-crt-primes).
Subdividing into fixed proportional parts and then refining the
partition therefore gives (5), since
$\int_{2^i}^{2^{i+1}} dx/(x\ln x)\sim1/i$.

### A weighted count

For products $D$ of subsets of the binned primes put
$$
     V(D)=\sum_{p\mid D}j,qquad
     B(D)=\sum_{p\mid D}(i-j),\qquad w(D)=2^{V(D)}/D,
$$
using the bin indices at each prime. To count products with
$B(D)$ a little below $s/2$ use the probability proportional to
$w(D)\exp(-\lambda B(D)/N)$, for fixed $\lambda>0$. The
normalization is
$$
          Z=\prod_p (1+u_p),\qquad
          u_p=\frac{2^j}p e^{-\lambda(i-j)/N}.
$$
Primes are independently selected with probabilities $u_p/(1+u_p)$.

Write $\mathcal R=\{(x,y):\epsilon\le x\le B,\,\epsilon\le y\le\theta x\}$ and
$d\nu=e^{-\lambda(x-y)}\,dx\,dy/x$ on this region. By (5) and
Riemann summation,
$$
 \frac{\ln Z}{N}\to\int d\nu,\qquad
 \frac{\mathbb E B(D)}s\to\int(x-y)d\nu,\qquad
 \frac{\mathbb E V(D)}s\to\int y\,d\nu.                        \tag{6}
$$
Indeed $\max u_p\le\exp(-\Omega(N))$ and $\sum u_p=O(N)$,
so the quadratic errors are negligible. Both variances are
$O(N^3)=o(s^2)$ since the individual costs are $O(N)$.

As $\epsilon\downarrow0$, $B\uparrow\infty$, the three integrals
in (6) tend, in order, to
$$
  \frac{A}{\lambda},\qquad \frac{A}{\lambda^2},\qquad
  \frac{\theta/(1-\theta)-A}{\lambda^2},
                   \qquad A=-\ln(1-\theta).
$$
This follows by writing $y=tx$ and integrating over $x$ first.
At $\theta=\theta_0$ and $\lambda=\sqrt{2A}$ the second limit
is $1/2$, the third lies in $(0.16,0.18)$, and the first plus
$\lambda$ times the second is $\sqrt{2A}>2c\ln2$.

Consequently we can first choose $\theta$ just below $\theta_0$,
then $\lambda$ just above $\sqrt{2A}$, and finally fixed cutoffs
$\epsilon,B$ so that the second integral $b_0$ is below $1/2$,
the third is in $(0.15,0.19)$, and
$\int d\nu+\lambda b_0>2c\ln2$. Choose $\delta,\eta>0$ small
enough that $b_0+\delta<1/2-2\delta$ and
$\int d\nu+\lambda(b_0-\delta)>2c\ln2+5\eta$.

The conditions
$$
        |B(D)/s-b_0|<\delta,\qquad 0.15s<V(D)<0.19s             \tag{7}
$$
have probability $1-o(1)$ by Chebyshev. Removing the exponential
factor in the probability gives total $w(D)$ on (7) at least
$(1-o(1))Z\exp(\lambda(b_0-\delta)N)$. Choose one value $V_0$
of $V(D)$ retaining a fraction at least $1/(s+1)$, and let
$\mathcal D$ consist of **all** products satisfying (7) with
$V(D)=V_0$. In particular this family is closed under replacing a
prime by an unused prime from its own bin. We have
$$
          \sum_{D\in\mathcal D} w(D)\ge\exp((2c\ln2+4\eta)N).
$$

Take $T=m-V_0$. Since each product has $O(N)$ prime factors,
$\log_2Q_D=m+B(D)+O(N)\le(1-\delta)s$. Hence $r\gg X^\delta$
is the largest prime factor of $E$, which proves uniqueness.
We get $v_2(\varphi(E))=T-1+V_0+1=m$. Finally
$\mathcal Y=(X/M)\sum w(D)$, proving (4).

## 2. Replacing the repeated label

Write $A_e=\sum_{j=0}^{m-1}2^j a_{e-j}\bmod M$.
For every center from Section 1,
$$
                    A_E-2A_{E-1}=a_E=M/2\pmod M .
$$
Pair the centers arbitrarily within the classes of $A_{E-1}$.
At most $M$ centers remain unpaired. For a pair $E,F$, we have
$$
                 A_E-A_{E-1}-A_{F-1}=M/2\pmod M.                \tag{8}
$$
The four endpoints $E,E-1,F,F-1$ are distinct and disjoint
from all the other pairs, since every center is divisible by eight.
For every $X\le K\le1.05X$ these endpoints $e$ give allowed
columns $e-K$ with $W_K(e-K)\equiv A_e\pmod M$. This proves
the assertion without parity using (4).

For an unbounded sequence with odd pairing one can now fix
any one pair and vary $K$ to make $E-K$ prime $3\bmod4$.
The other two current entries are even for all but
$o(X/\ln X)$ of the $\gg X/\ln X$ such choices, by the
[two-position sieve](halfway.md#2-two-positions-within-42k-of-the-target).
Below we obtain many disjoint triples with odd pairing at almost
every depth in (2).

## 3. Locating large Fourier coefficients of the centers

Put $L=\ln X$, $R=L^{200}$ and $e(t)=\exp(2\pi i t)$. Use the
normalized exponential sum
$$
 F(\alpha)=\frac1{\mathcal Y}\sum_{D\in\mathcal D}
           \sum_{\substack{Q_D r\in I\\r\text{ prime},\ r\equiv3\bmod4}}
                       (\ln r)e(\alpha Q_D r).
$$
Put $B_2=2^{T+2}$ and $w_0=3\cdot 2^T$. Every binned prime
is $1\bmod4$ for large $X$, so $Q_D r\equiv w_0\bmod B_2$.
For each odd $b$ let $\rho_b$ denote the unique class modulo
$B_2 b$ with $\rho_b\equiv w_0\bmod B_2$ and $\rho_b\equiv0\bmod b$.
Define arcs on the circle by
$$
    \alpha=\frac a{B_2 b}+\xi,\qquad
       b\le R\text{ odd},\qquad (a,b)=1,\qquad |\xi|\le R/X .   \tag{9}
$$
Here $a$ runs modulo $B_2 b$ and can be even. The distinct
centers are separated by at least $1/(B_2 R^2)$, so the arcs
are disjoint. We claim
$$
 \begin{aligned}
 |F(\alpha)|&\le L^{-10} &&\text{off the arcs},\\
 F(\alpha)&=e\left(\frac{a\rho_b}{B_2 b}\right)\frac{\mu(b)}{2\varphi(b)}U(\xi)+O(L^{-10})
                          &&\text{on (9)},\\
 U(\xi)&=X^{-1}\int_I e(\xi x)\,dx .
 \end{aligned}                                                   \tag{10}
$$

### Small denominators after removing the odd prime factors

Call $D$ good at $\alpha$ if the absolute value of its inner
sum exceeds $Y_D L^{-11}$. If $|F(\alpha)|>L^{-10}$, the good
products have total $Y_D$ weight $\gg\mathcal Y L^{-10}$ by
the ordinary prime number theorem.

For each good $D$, the phase $Q_D\alpha$ is within
$2L^{80}/Y_D$ of a rational of denominator at most $4L^{80}$.
Indeed expand the restriction modulo four into four additive
characters. For each shifted phase take a reduced rational
approximation via Dirichlet's lemma with denominator
$q\le\lfloor Y_D/L^{80}\rfloor$ and error at most
$1/(q\lfloor Y_D/L^{80}\rfloor)$. If $q>L^{80}$,
[Vaughan's estimate, Zaccagnini, Lemma 3.1](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=11)
bounds that log-weighted prime sum by
$$
  \ll L^4(Y_D q^{-1/2}+Y_D^{4/5}+\sqrt{q Y_D})
                                      =o(Y_D L^{-11}).
$$
Use the bound at both ends of the interval, which are comparable
to $Y_D\ge X^\delta$. Thus at least one shifted phase has small
denominator, as claimed. It follows that $\alpha$ is within
$2L^{80}/X$ of a rational $z_D$ whose denominator divides
$Q_D q_D$ for some $q_D\le4L^{80}$.

There is a good $D$ such that **every** prime $p\mid D$ can be
changed to a different prime from its bin, keeping the product
good. Indeed fix the bin and the other factors $D_0=D/p$.
If one extension $D_0p$ belongs to $\mathcal D$, then all
extensions by unused primes in that bin do, by the closure
property after (7). There are $\exp(\Omega(N))$ of them by
(5), since $D_0$ has only $O(N)$ factors, and their weights
$Y_{D_0p}$ differ by at most a factor two. When there is exactly
one good extension, charge its weight to all extensions in
this fiber at cost $\exp(-\Omega(N))$ each. Summing over
fibers, each product is charged at most $O(N)$ times, once
for each factor. Hence products failing the desired property
have good weight $o(\mathcal Y L^{-10})$.

For this $D$ and any good replacement $D'=Dp'/p$, the denominators
of $z_D,z_{D'}$ have least common multiple at most
$$
            Q_D p' q_D q_{D'}\le X^{1-\delta+o(1)}.
$$
Thus $z_D=z_{D'}$ modulo one by the approximation errors. The
denominator for $D'$ is prime to $p$, since $p$ exceeds every
$q_{D'}$. This works for each prime factor of $D$. Therefore
the denominator of $z_D$ divides $2^T q_D$. Its odd part $b$
is at most $4L^{80}$. If its two-part divides $B_2$ we have
(9). We check the other possibility explicitly.

If the two-part is $2^{T+j}$ with $j\ge3$ then
$z_D=a/(2^{T+j}b)$ in lowest terms and $2^j b\le4L^{80}$.
At this rational the phase of the prime variable is
$e(aDr/(2^j b))$. In the unit classes $r\bmod 2^j b$ with
$r\equiv3\bmod4$ the sum is zero. Translation by $2^{j-1}b$
preserves the classes and negates the phase. The
[Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)
in these classes and partial summation for the perturbation
$|\alpha-z_D|\le2L^{80}/X$ give an inner sum $O(Y_D L^{-20})$.
Indeed $\ln Y_D\gg L$ and both the modulus and total variation
of the extra phase are at most fixed powers of $L$. This contradicts
goodness and proves the first claim of (10).

### Evaluation on the arcs

On (9) split the phase from the rational part using
$Q_Dr\equiv \rho_b\bmod B_2$. Its exponential equals
$$
        e\left(\frac{a\rho_b}{B_2 b}\right)
        e\left(\frac{aD\overline{4}r}{b}\right),
$$
where $\overline{4}$ is an inverse modulo $b$ (take zero for $b=1$).
This follows by reducing $(Q_Dr-\rho_b)/B_2$ modulo $b$.
Separate the primes $r\equiv3\bmod4$ by their unit class modulo
$b$. Siegel–Walfisz for modulus $4b$, with partial summation
against $e(\xi Q_D r)$, gives the main term for this product as
$$
    e\left(\frac{a\rho_b}{B_2 b}\right)
      \frac{\mu(b)}{2\varphi(b)}Y_D U(\xi).
$$
Here $\sum_{u\bmod b}^*e(aD\overline{4}u/b)=\mu(b)$, and the
factors $O(R)$ from summing over residues and $O(1+R)$ from phase
variation cost only fixed powers of $L$. We have $\ln Y_D\gg L$
and $r>b$, so the error per product is $O(Y_D L^{-10})$.
This proves (10).

## 4. Prime translates of the centers

Take $h=1$ or 2 and $t=0$ or 1. We will count centers such that
$$
                       E-K-t=hp,\qquad p\text{ prime},\quad
                       p\equiv3\pmod4 .                         \tag{11}
$$
For $K$ in (2) there is always a choice satisfying the necessary
condition $K+t\equiv-3h\bmod 4h$. Use $(h,t)=(1,1)$ for
$K\equiv0\bmod4$, $(1,0)$ for $K\equiv1\bmod4$, and $(2,0)$
for $K\equiv2\bmod8$.

Use $J=(X/4,3X]$, so that $hJ+K+t$ contains $I$, and put
$$
     P(\alpha)=\sum_{\substack{p\in J\text{ prime}\\p\equiv3\bmod4}}
                          (\ln p)e(\alpha h p),\qquad
     Z_K=\int_0^1 F(\alpha)P(-\alpha)e(-\alpha(K+t))\,d\alpha .
$$
Then $Z_K$ counts (11) with weights $(\ln r)(\ln p)/\mathcal Y$.
We show $Z_K\gg1$ except for $O(X L^{-5})$ compatible depths.

### Removing the large power of two

Replace $F$ by the main term of (10) on the arcs and by zero
elsewhere. The integrated error as a function of $K$ has sum
of squares $O(X L^{-18})$ by Parseval, since
$\int_0^1|P(\alpha)|^2d\alpha\ll XL^2$. We may thus make this
replacement with error at most $L^{-1}$ outside $O(X L^{-16})$
depths.

Write $c_b(w)=\sum_{u\bmod b}^*e(uw/b)$ and
$$
             G(w)=\int_{-R/X}^{R/X} U(\xi)e(-\xi w)\,d\xi .
$$
Summing over $a$ in (9) gives the exact identity
$$
  \sum_{\substack{a\bmod B_2 b\\(a,b)=1}}
      e\left(\frac{a(\rho_b-w)}{B_2 b}\right)
          =B_2\mathbf1_{w\equiv w_0\bmod B_2} c_b(w),
$$
by the Chinese remainder theorem, using $\rho_b=0\bmod b$ and
the invariance of Ramanujan sums under multiplication by units.
Thus the main term equals
$$
 \frac{B_2}{2}\sum_{\substack{b\le R\\b\ \mathrm{odd}}}
      \frac{\mu(b)}{\varphi(b)}
       \sum_{\substack{p\in J\text{ prime}\\hp+K+t\equiv w_0\bmod B_2}}
          (\ln p)c_b(hp+K+t)G(hp+K+t).                         \tag{12}
$$
For compatible $K$, the power of two condition automatically
forces $p\equiv3\bmod4$, since $T\ge3$. In particular we have
a single unit class for $p$ modulo $B_2/h$.

### The progression estimate used in (12)

For $q=(B_2/h)b$, $b\le R$ odd, and each reduced class $u$,
uniformly on subintervals $J'\subseteq J$ we have for every
fixed $A>0$
$$
        \sum_{\substack{p\in J'\text{ prime}\\p\equiv u\bmod q}}
             \ln p=\frac{|J'|}{\varphi(q)}
                      +O_A\left(\frac{X}{\varphi(q)L^A}\right).
                                                                  \tag{13}
$$
Here the radical of $q$ is allowed to grow. Use
[Thorner and Zaman, Corollary 3.1](https://arxiv.org/pdf/2108.10878v2#page=6),
whose error constant is uniform in the radical. A possible
exceptional character would be induced by a primitive real
character of conductor at most $8b$, since the two-part of
a fundamental discriminant is at most eight. By
[Siegel's theorem](https://kskedlaya.org/ant/chapter-11.html)
with exponent $1/1000$, any such real zero $\beta$ has
$1-\beta\gg L^{-1/5}$, excluding an exceptional zero for
$q\ge X^{0.29}$. Thus their $\lambda=1$ and $\theta=7/12$.
Apply the corollary on intervals with fixed lower end $X/8$
and upper end anywhere in $[X/4,3X]$, then subtract. We have
$q\le X^{0.37}$ eventually, so the length divided by
$\varphi(q)$ exceeds $x^{7/12+0.02}$, with $x$ the upper end.
The logarithm of the radical is $O(\ln L)$, so the denominator
in the error exponent is $O((L\ln L)^{3/4})$. This proves (13).

### The singular series

Split the inner sum of (12) according to $p\bmod b$ and use
(13) with partial summation. Indeed $|G|\ll R/X$,
$|G'|\ll R^2/X^2$ and $|c_b|\le b$. Taking $A=3000$ absorbs
the sums over $b$ and over the residue classes, even after
multiplication by $B_2$ since $\varphi(q)\gg B_2$. The error
is $O(L^{-2})$. For the main term use
$$
       \sum_{u\bmod b}^*c_b(hu+K+t)=\mu(b)c_b(K+t)
$$
by expansion, since $(b,h)=1$. As $B_2/(2\varphi(B_2/h))=h$,
(12) becomes, up to this error,
$$
   \left(h\int_J G(hx+K+t)\,dx\right)
     \sum_{\substack{b\le R\\b\ \mathrm{odd}}}
          \frac{\mu^2(b)c_b(K+t)}{\varphi(b)^2}.                \tag{14}
$$
The integral factor is $|I|/X+O(1/R)$ by Fourier inversion.
Indeed the full integral in frequency gives
$|I\cap(hJ+K+t)|/X=|I|/X$ and the omitted tails are bounded
by $O(\int_{R/X}^\infty (X\xi^2)^{-1}d\xi)$.

For $w=K+t>0$ the complete series equals
$$
       \prod_{p>2}\left(1+\frac{c_p(w)}{(p-1)^2}\right)
                  \ge\prod_{p>2}(1-(p-1)^{-2})>0 .
$$
For squarefree $b$, $|c_b(w)|\le(b,w)$. Summing this bound
over $1\le w\le2X$ costs at most $2X\tau(b)$ by expanding the
gcd as a divisor sum. Thus the total absolute tail beyond $R$
over our depths is $O(XR^{-1+o(1)})$, using
$\tau(b)=b^{o(1)}$ and $\varphi(b)=b^{1-o(1)}$. Outside
$O(XL^{-5})$ depths the truncated series in (14) is therefore
bounded below by a fixed positive constant. This proves the
claim on $Z_K$.

## 5. Keeping one odd current entry

Orient each matched pair in (8) both ways, so each paired center
$E$ has its own proposed triple, using the unique partner $F$.
The loss to $Z_K$ from at most $M$ unpaired centers is
$O(ML^2/\mathcal Y)=o(1)$ uniformly by (4). For each remaining
$E$ counted by (11), one position, $E-K-t=hp$, already has
odd $a_{hp}=(p-1)/2$.

For either other position, write its index as $hp+g$, with
$0<|g|=O(X)$ fixed by the oriented pair and $t$. Among the
possible primes $p$ there are at most
$$
                         O(X(\ln L)^2/L^2)
$$
for which $a_{hp+g}$ is odd. Outside $O(\sqrt X L)$ higher
prime powers or their doubles, $hp+g$ would have to be prime
or twice a prime. At each odd sieving prime not dividing $g$
this excludes two residues of $p$, since $h=1$ or 2. The
[uniform two-residue sieve](seven.md#1-prime-endpoints-with-even-current-entries)
gives the stated bound. Each prime fixes $K$.

Summing the lost weights over $K$ and then over $E$ gives
$O(X(\ln L)^2/L)$, since the total weight $\sum_E\ln r$ is
$O(\mathcal Y)$ and $\ln p=O(L)$. Markov's inequality and the
lower bound for $Z_K$ now give $\gg\mathcal Y/L^2$ surviving
oriented triples at all compatible depths outside
$O(X(\ln L)^2/L)$ exceptions. Keep one orientation per pair.
A union bound over $O(\sqrt L)$ precisions still costs $o(X)$.
By (4) we have the required count. In fact the triples for
different $m$ may be kept simultaneously disjoint, since
$v_2(\varphi(E))=m$ determines the precision of each even
center and the odd endpoints are uniquely their predecessors.

## 6. The size of the center pool is a limitation

For comparison, at arbitrary $m\ge1$ we have
$$
   \#\{E\le3X:v_2(\varphi(E))\ge m\}
             \le \frac X{2^m}\exp(O(\sqrt{s\ln s})).             \tag{15}
$$
Thus even the unrestricted pool cannot exceed $M$ if
$m>s/2+C\sqrt{s\ln s}$ for a sufficiently large absolute $C$.
This obstructs forcing a repetition by counting centers alone.
It does not exclude a repetition in smaller pools, or (3) by
any other construction.

To prove (15), for each $E$ take the odd squarefree product
$D$ of all odd prime factors and $V(D)=\sum_{p\mid D}v_2(p-1)$.
If $v_2(\varphi(E))\ge m$ then $D2^{\max(0,m-V(D))}\mid E$.
Counting multiples and summing over $D\le3X$ gives for every
$0<\lambda<1/2$ the upper bound
$$
   \frac{3X}{2^m}(3X)^\lambda
       \prod_{p>2}\left(1+2^{v_2(p-1)}p^{-1-\lambda}\right).
$$
In each dyadic bin $2^i<p\le2^{i+1}$ with $v_2(p-1)=j$,
$1\le j\le i$, there are $O(2^{i-j}/(1+i-j))$ primes. In fact,
write $p=2^j u+1$ and sieve $u\in[2^{i-j},2^{i-j+1})$ at the
odd primes through $2^{\alpha(i-j)}$ for small absolute $\alpha$,
excluding one class per prime. The
[one-class upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with $Q=1$ works for the set of all odd primes, since the mean
logarithm estimate there uses only the sum over all primes.
The product is $O(1/(1+i-j))$ by the
[reciprocal prime estimate](carry-density.md#2-an-exponential-sum-over-primes).
Bounded $i-j$ needs only the trivial estimate. Thus the logarithm
of the displayed product is
$$
      \ll\sum_{i\ge1}2^{-\lambda i}\ln(2i)
                    \ll\lambda^{-1}\ln(2/\lambda).
$$
Taking $\lambda=\sqrt{(\ln s)/s}$ proves (15).
