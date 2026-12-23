# Common divisors at logarithmic widths

Write $L=\ln\ln X$, sample an integer $n$ uniformly in $[2X,4X]$,
and set
$$
 G_m(n)=\gcd_{1\le i\le m}\varphi(n+i),\qquad
 V_p=v_p(G_m(n)),\qquad \kappa_p=1/(p-1).
$$
All limits below are for $X\to\infty$. This extends the shorter
blocks of [rank.md §4](rank.md#4-if-the-collisions-span-a-hyperplane).

**Theorem.** Let $m=(\ln X)^{\beta+o(1)}$, where $\beta>0$ is
fixed. With probability tending to one the following hold.

* Every odd prime divisor $p$ of $G_m$ satisfies $\kappa_p\ge\beta$.
  Every prime with $\kappa_p>\beta$ divides $G_m$ to order
  $V_p\asymp_{p,\beta}L$.
* For a fixed prime $p$ with $\kappa_p\le\beta$ we have
  $V_p=o(L)$. At the boundary $\kappa_p=\beta$ for an odd prime
  $p$, that prime is absent if $m/(\ln X)^\beta\to\infty$ and
  present if $m/(\ln X)^\beta\to0$.

In particular $\ln G_m\asymp_\beta L$ for $0<\beta<1$. At
$\beta\ge1$ the gcd is a power of two of size $(\ln X)^{o(1)}$.
For $m\ge c\ln X$ with $c>0$ fixed there is even a positive
proportion, depending on $c$, with $G_m=2$ and with some
$n+i\equiv3\pmod4$ prime among the first $m$ terms.

At a [packing depth](packing.md) $X\le K<2X$ put $n=2K+3$.
Taking $m=(\ln X)^{1+o(1)}$, the following holds at all but $o(X)$
depths, simultaneously at all $m<h\le K-3\log_2 K$, in the notation
of [the rank estimate](rank.md):
$$
 d_h=1\quad\Longrightarrow\quad D_h\ge X/(\ln X)^{o(1)}.
 \tag{1}
$$
If $m\ge c\ln X$, a positive proportion of the depths admit
$D_h\ge X/3$ under this same hypothesis. These are obstructions to
small determinants when the collision vectors span a hyperplane.
They leave open the question of injectivity.

## 1. Short-interval input

We use [Matomäki and Radziwiłł, *Multiplicative functions in short
intervals II*, Definition 1.8 and Theorem 1.11](https://arxiv.org/pdf/2007.04290#page=7).
For a multiplicative $f:\mathbb N\to[0,1]$ assume that, for fixed
$\alpha>0$ and all $2\le w\le z\le(2X)^{1/20}$,
$$
 \sum_{w<\ell\le z}\frac{f(\ell)}\ell
 \ge\alpha\sum_{w<\ell\le z}\frac1\ell-O(1/\ln w),
 \tag{2}
$$
where $\ell$ always ranges over primes. Put
$$
 \mathcal H(f)=\prod_{\ell\le2X}
      \left(1+\frac{(1-f(\ell))^2}{\ell}\right),
 \qquad h_0=m/\mathcal H(f).
$$
When $2\le h_0$ and $m\le 2X$, except for probability
$O(h_0^{-1/4})$,
$$
 \frac1m\sum_{i=1}^m f(n+i)
 \gg\frac1{2X}\sum_{2X<u\le4X}f(u).
 \tag{3}
$$
The constants depend only on $\alpha$ and the constant in (2).
This is their theorem with $\theta=1/20$, $\epsilon=1/4$. We also
use their equation (13) for the upper mean through the endpoint
$5X$, with (2) verified up to $(5X)^{1/20}$.

## 2. The valuations at fixed primes

Fix $p$, and for $0<t<1$ use $f_t(u)=t^{v_p(\varphi(u))}$.
For odd $p$ we allow $t=0$ as the indicator of $p\nmid\varphi(u)$.
For odd $p$, (2) follows from primes outside $1\bmod p$.
For $p=2$, primes $3\bmod4$ give (2) with $\alpha=t/2$.
These bounds follow by partial summation of the prime number
theorem in fixed progressions.

For $0\le t\le1$, define
$$
 \gamma(t)=\kappa_p-\frac{t}{p-t},\qquad
 J(t)=2\gamma(t)-\gamma(t^2)
     =\sum_{j\ge1}\frac{(1-t^j)^2}{p^j}.
$$
We have, for the allowed $t$,
$$
 \frac1{2X}\sum_{2X<u\le4X} f_t(u)
    =\exp(-\gamma(t)L+o(L)),\quad
 \frac1X\sum_{u\le5X} f_t(u)\le\exp(-\gamma(t)L+o(L)),
 \quad
 \mathcal H(f_t)=\exp(J(t)L+o(L)).
 \tag{4}
$$
Indeed primes with $v_p(\ell-1)=j\ge1$ have density $1/p^j$ in
the primes. Their reciprocal sum up to $2X$ is $L/p^j+O_{p,j}(1)$,
and valuations above a fixed cutoff $b$ cost at most
$L/\varphi(p^{b+1})+O_{p,b}(1)$ in total reciprocal weight.
Taking $b$ large after $X\to\infty$ gives
$\sum_{\ell\le2X}(1-f_t(\ell))/\ell=\gamma(t)L+o(L)$
and the corresponding square sum $J(t)L+o(L)$.
This proves the estimate for $\mathcal H$ and the upper mean
by (13) of the cited paper. For odd $p$ and $t=0$, only
one fixed progression occurs, so both errors in the exponents
of these two estimates are $O_p(1)$.

For the lower mean count $u=v\ell$ with $v\le X^{1/4}$ and
$\ell$ prime in $(2X/v,4X/v]$, taking $\ell\equiv2\bmod p$
for odd $p$ and $\ell\equiv3\bmod4$ for $p=2$. Each representation
is unique and $f_t(\ell)$ is a fixed positive constant.
The prime number theorem in these classes gives a lower bound
$$
 \gg_{p,t}\frac1{\ln X}\sum_{v\le X^{1/4}}\frac{f_t(v)}v.
$$
In the squarefree expansion of
$\prod_{\ell\le X^a}(1+f_t(\ell)/\ell)$, at least half the
weight lies on $v\le X^{1/4}$ for a small fixed $a>0$. Indeed
the mean of $\ln v$ is at most $\sum_{\ell\le X^a}(\ln\ell)/\ell
\sim a\ln X$. Taking logarithms of the product gives
$(1-\gamma(t))L+o(L)$, proving (4).

For clarity, (4) gives explicit upper and lower bounds on the
scale of the minimum. For fixed $0<t<1$ set
$u(t)=tp/(p-t)^2$. For every fixed $\eta>0$, with probability
tending to one,
$$
 \begin{split}
 V_p/L&\ge (\gamma(t)-\beta)/\ln(1/t)-\eta,\\
 V_p/L&\le u(t)+\eta\qquad\text{if }J(t)<\beta.
 \end{split}
 \tag{5}
$$
For the first inequality a position of valuation below the
indicated bound times $L$ would contribute at least
$\exp((\beta-\gamma(t)+\eta\ln(1/t))L)$ to the sum of $f_t$.
Its expected sum is at most $\exp((\beta-\gamma(t))L+o(L))$
by (4). For the second inequality $h_0$ tends to infinity by
(4) and $J(t)<\beta$, so (3) gives a short average at least
$\exp(-\gamma(t)L+o(L))$. Yet on the event
$V_p>(u(t)+\eta)L$, the short average of $f_t$ is at most
$(t/t')^{(u(t)+\eta)L}$ times that of $f_{t'}$ for any $t<t'<1$.
By (4) the expectation of this upper bound is at most
$$
 \exp\left(\big[-\gamma(t')-(u(t)+\eta)\ln(t'/t)\big]L+o(L)\right).
$$
The bracket is strictly below $-\gamma(t)$ for a fixed $t'$
sufficiently close to $t$ since $-t\gamma'(t)=u(t)$.
Markov's inequality proves (5).

When $\beta<\kappa_p$, take $t$ small in the first bound and
close to one in the second to get $V_p\asymp L$. When
$\beta\ge\kappa_p$, every $t>0$ below one has $J(t)<\beta$,
and $u(t)\to0$ as $t\downarrow0$, giving $V_p=o(L)$.
For odd $p$ use also $f_0$. If $m/(\ln X)^{\kappa_p}\to0$
its expected sum tends to zero by the bounded-error form of (4).
If the ratio tends to infinity, $h_0\to\infty$ and (3) forces
a positive sum with high probability. This gives the claimed
transition for each fixed odd prime.

## 3. Excluding growing prime divisors

First, primes above $L^6$ can be excluded using only the first
$k=\lfloor L\rfloor$ terms. With high probability, at least two
of these are $\sqrt X$-smooth by
[the smooth-pair argument](rank.md#42-large-common-prime-factors).
The probability that $p^2$ divides any of the $k$ terms for
some prime $p>L^6$ is $O(k/L^6)$ by counting multiples.
Otherwise a common such $p$ would require primes
$\ell,\ell'\le\sqrt X$ with $\ell,\ell'\equiv1\bmod p$ dividing
two different terms respectively. They are distinct since $p>k$.
The two congruences impose one residue modulo $\ell\ell'\le X$.
By [the reciprocal estimate (8)](rank.md#41-small-prime-factors-of-one-totient),
the total probability is at most
$$
 \ll k^2\sum_{p>L^6}\left(\frac L{p-1}\right)^2=o(1).
$$

Next take $f_0$ for any odd $p\le L^6$. We verify (2) with
$\alpha=1/2$ and an absolute implied constant. For $p<11$
this follows from the fixed progression estimate. For larger
$p$, the contribution of primes $\ell\equiv1\bmod p$
in $(w,z]$ below $p^2$ is $O((\ln p)/p)=O(1/\ln w)$ if $w<p^2$
and zero otherwise. Above $A=\max(w,p^2)$, when $z>A$, the
[Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
and partial summation bound their reciprocal sum by
$$
 \frac4{p-1}\ln\frac{\ln z}{\ln A}
 +O(1/\ln z)
 \le \frac4{p-1}\sum_{w<\ell\le z}\frac1\ell+O(1/\ln w),
$$
using $\ln(t/p)\ge(\ln t)/2$ for $t\ge p^2$.
This proves uniformity and also gives
$\mathcal H(f_0)\ll\exp(4L/(p-1))$ for $p\ge11$.

Choose a fixed $p_0\ge11$ with $4/(p_0-1)<\beta/2$. Uniformly
for $p_0\le p\le L^6$ we have $h_0\ge\exp(\beta L/3)$ eventually.
The long sum in (3) is positive, for example by the prime
number theorem for $\ell\equiv2\bmod p$ from
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html).
Summing the exceptional proportions over these primes costs
$O(L^6\exp(-\beta L/12))=o(1)$. This leaves only the fixed
primes of Section 2 and proves both assertions of the theorem.

## 4. Consequences at the packing depth

At $\beta\ge1$, transfer the result to $n=2K+3$ by injectivity,
losing at most a constant factor and $O(1)$ boundary points.
[The codimension-one estimate](rank.md#4-if-the-collisions-span-a-hyperplane)
gives
$$
 3D_h\ge \frac{\max_{1\le i\le m} a_{n+i}}{G_m(n)/2}.
$$
With probability tending to one $a_{n+1}\ge X/L^2$ since the
mean of $u/\varphi(u)$ on $[2X,5X]$ is bounded by expanding
$u/\varphi(u)=\sum_{d\mid u}\mu^2(d)/\varphi(d)$.
This proves (1).

Finally take $m\ge c\ln X$ and retain only $m'=\lfloor c\ln X\rfloor$
terms. A positive proportion of starts contain a prime
$3\bmod4$ in these positions, both for uniform $n$ and for uniform
$K$ with $n=2K+3$. Indeed let $N$ count those primes.
The prime number theorem in fixed progressions gives
$\mathbb E N\gg_c1$, using only even offsets for the second
sampling. Also $\mathbb E N^2\ll_c1$. For distinct offsets
$i,j$, the simultaneous prime count is
$$
 \ll \frac X{(\ln X)^2}
 \prod_{\substack{p\mid i-j\\p>2}}(1-2/p)^{-1}.
$$
To see this, ignore the progression restriction on the primes
and sample all integer starts. Sieve by the two forbidden classes
at every odd prime $p\le X^a$ not dividing $i-j$ for small fixed
$a>0$, using the [Selberg estimate](odd-valuations.md#11-a-sieve-in-one-progression)
and Mertens' estimate. The product over differences has bounded
mean by expanding over squarefree divisors, with convergent
majorant $\prod_{p>2}(1+2/(p(p-2)))$. This proves the second
moment bound and hence $\Pr(N>0)\gg_c1$ by Cauchy–Schwarz.
On this event $v_2(G_{m'})=1$. With probability tending to one
the odd part is one by the theorem at $\beta=1$. Thus $G_{m'}=2$
on a positive proportion, forcing $G_m=2$. At the packing depths
the prime contributes $a_{n+i}\ge X$, so $D_h\ge X/3$ whenever
$d_h=1$, as asserted.
