# One two-factor rule and the frequency of its exact errors

Let $m=\lfloor\log_2 X\rfloor+1$, $b=\ln 2$, and set
$$
 \delta=1-\frac{1+\ln b}{b}=.08607133\ldots,\qquad
 \gamma=\frac{\delta}{1+\delta}=.07925016\ldots .
$$
For $(\ln m)^2\le r=o(\ln X)$ put
$$
 Y=\sqrt X\,e^{-r/2},\quad M=\mu\mathbf1_{[1,Y]},\quad
 F_Y=(2M-M*M*\mathbf1)*\mathrm{id},\quad \Delta_Y=\varphi-F_Y .
$$
Here $*$ is Dirichlet convolution, $\mathbf1$ is the constant one and
$\mathrm{id}(n)=n$. The rule for $F_Y$ is the same in every slot.
It uses at most two Möbius factors, each at an argument at most $Y$.
Other divisor tests still use the large inputs.

**The paired estimate.** Take any fixed original strict pair at this scale,
with its gap $G=3g\le .075X$, and keep its two signs and odd pairing.
Take $t=3n-3+j$ on the usual scan, with $4\mid n$,
$.852X\le n\le .878X$ and $0\le j\le11$. Write
$S=\sum_{a\ge1}\varphi(a)2^{-a}$. For all but a fraction
$O(r(r/m)^\delta+e^{-r/2})$ of starts, uniformly in the pair,
$$
 2^t(2^G-1)S\equiv
 \sum_{h=1}^{2m}2^{-h}\big(F_Y(t+G+h)-F_Y(t+h)\big)
        +O(e^{-r})\pmod 1 .                                    \tag{1}
$$
In fact the two substitutions are exact at every $h\le\lceil4r\rceil$
at these starts. Thus for $r=o(m^\gamma)$ the estimate holds on a
density-one set. Compared with [the smoothed counts](paired-smoothed-lift.md),
this lowers the two-factor cutoff by a stretched exponential on taking
$r=m^{\gamma-\epsilon}$ for any fixed $0<\epsilon<\gamma$. No prime
divisors have to be prescribed on the scan. This gives a smaller cutoff
for the approximation. The fractional part of the sum in (1) remains open.

**The actual single-slot error.** Throughout the wider range
$(\ln m)^2\le r=o(\ln X)$, put $T=(\ln X)/r$. For either sign
$\sigma=\pm1$,
$$
 T^{-\delta-o(1)}
 \le \frac1X\#\{X\le a\le 2X:\ \sigma\Delta_Y(a)\ge e^{r/12}\}
 \le \frac1X\#\{X\le a\le4X:\ \Delta_Y(a)\ne0\}
 \ll T^{-\delta}.                                              \tag{2}
$$
In particular, cancellation in the actual arithmetic weights does not
improve the exponent of the exceptional set for a single slot. This does
not give a matching exceptional set for (1), where the weights are dyadic.

## 1. Exact localization of the error

Write $e$ for the convolution unit and $A=e-M*\mathbf1$. We have
$$
 \Delta_Y=A*A*\varphi,
 \qquad A(u)=\sum_{d\mid u,\ d>Y}\mu(d).
$$
The first identity follows by expanding and using
$\mathbf1*\varphi=\mathrm{id}$. For $a\le4X$ each nonzero term in
$\sum_{uvw=a} A(u)A(v)\varphi(w)$ has $u,v>Y$, so
$u,v<4X/Y$ and $w\le4e^r$. Consequently
$$
 |\Delta_Y(a)|\le4e^r\tau(a)^4,\qquad
 \Delta_Y(a)\ne0\ \Longrightarrow\
     a\text{ has a divisor in }(Y,4X/Y).                       \tag{3}
$$
There are at most $\tau(a)^2$ pairs $u,v$, and each factor $A$ costs at
most $\tau(a)$. This is the same finite inverse as in the
[periodic lift](paired-periodic-lift.md#2-the-two-divisor-identities)
with modulus one. Here we keep that inverse below its usual exact cutoff.

## 2. Counting slots with a middle divisor

Let $z=e^r$, $t_0=1/b$ and $y=t_0/2$. Count distinct prime factors above
$z$ by $\omega_z$. We use the [elementary multiplicative upper
bound](paired-smoothed-lift.md#4-the-multiplicative-mean)
$$
 \sum_{a\le x} B(a)\ll \frac{x}{\ln x}\exp\Big(\sum_{p\le x}B(p)/p\Big)
$$
for nonnegative multiplicative $B$ uniformly bounded on prime powers.
Applied to $t_0^{\omega_z(a)}$ and using Mertens' estimate, it bounds
the fraction of $a\le4X$ with $\omega_z(a)>t_0\ln T$ by
$$
 \ll T^{t_0-1-t_0\ln t_0}=T^{-\delta}.
$$
Those divisible by the square of a prime above $z$ cost $O(1/z)$
in fraction. Write $s$ for the full part of $a$ supported on primes
through $z$. The mean of $\ln s$ is $O(r)$ by summing
$\sum_{p\le z}(\ln p)/(p-1)$, so $s>X^{1/10}$ costs $O(1/T)$.

For each remaining $a$ with a divisor as in (3), strip the small primes
from that divisor and its complement. We obtain $a=suv$, with $u,v$
supported on primes above $z$, $Y/s<u<4X/Y$ and
$\omega_z(a)=\omega(u)+\omega(v)$. Since $0<y<1$, count these
representations with weight
$y^{\omega(u)+\omega(v)}T^{-t_0\ln y}\ge1$. Put
$B(u)=y^{\omega(u)}$ on integers with all prime factors above $z$,
and zero elsewhere. The same multiplicative bound gives
$$
 \sum_{u\le x} B(u)\ll \frac{x}{\ln X}T^y
     \quad (X^{1/4}\le x\le4X).
$$
Here $\ln x\asymp\ln X$. For each $s$ the sum on $v$ uses
$x=4X/(su)\ge X^{1/4}$. For $u$ the interval is contained in
$[X^{1/4},4X]$ and has logarithmic length $O(r+\ln s)$.
Summing $B(u)/u$ by dyadic intervals therefore bounds the count by
$$
 \ll \frac{XT^{2y-t_0\ln y}}{(\ln X)^2}
       \sum_{s:\ p\mid s\Rightarrow p\le z}\frac{r+\ln s}{s}
 \ll X T^{2y-2-t_0\ln y}
 = X T^{-\delta}.                                              \tag{4}
$$
The harmonic sum over $s$ is $O(r)$ by the Euler product, and the
logarithmic moment adds a factor $O(r)$ by the same prime sum as before.
The last equality uses $t_0\ln2=1$. This proves the upper bound in (2).

## 3. Passing to the original pair

At each of $h\le H=\lceil4r\rceil$ both translations of $t$ are
injective into $[X,4X]$ and there are $\asymp X$ starts. By (3) and
(4), the fraction with any error at these slots is $O(rT^{-\delta})$.
For $H<h\le 2m$ the mean absolute error summed with its dyadic weights
on both sides is
$$
 \ll 2^{-H} e^r m^{15}.
$$
Indeed $\tau(a)^4\le d_{16}(a)$ by comparison at each prime power
and $\sum_{a\le4X}d_{16}(a)\ll Xm^{15}$ by summing the first fifteen
factors harmonically. By Markov's inequality, errors exceeding $e^{-r}$
in this absolute sum cost a fraction
$O(m^{15}e^{(2-4\ln2)r})=O(e^{-r/2})$.
The original tails past $2m$ cost $O(X2^{-2m})=o(e^{-r})$.
Dropping the integer prefixes gives (1).

## 4. Isolated divisors made from large primes

The lower bound needs isolated factorizations on a logarithmic scale of
length $r$. We include a construction to give the exponent needed here.
Fix $0<\eta<1/10$ and choose
$$
 k=\frac{1-3\eta}{b}\ln T+O(1),\qquad (-1)^k=\sigma .
$$
Take $a$ squarefree with exactly $k$ prime factors in the range
$$
                    r T^\eta\le \ln p\le \frac{\ln X}{(\ln T)^2}.
$$
Thus $a=X^{o(1)}$ and every prime factor exceeds $e^{5r}$ eventually.
Let $I(a)$ count divisors $d$ of $a$ such that
$|\ln(d'/d)|>3r$ for every other divisor $d'$ of $a$. We claim
$$
             \sum_a \frac{I(a)}a\ge T^{2-\delta-O(\eta)-o(1)}.    \tag{5}
$$

Choose $k$ independent primes with probabilities $1/(Lp)$ in the
range, where
$$
 L=\sum_p\frac1p=(1-\eta)\ln T-2\ln\ln T+O(1).
$$
Choose one independent fair bit at each prime to form a divisor.
The chance of a repeated prime is $o(1)$ by the largest atom bound.
With probability $1-o(1)$ the ordered logarithms satisfy
$$
           u_{(i)}\ge r T^{\eta/2}2^i,\qquad 1\le i\le k .       \tag{6}
$$
Indeed when the threshold is at most the lower endpoint there is
nothing to show. Otherwise the expected number of logarithms below
it is at most
$$
     \frac{k}{L}\big(ib-(\eta/2)\ln T+O(1)\big)
                       \le i-c_\eta\ln T
$$
for a fixed $c_\eta>0$ and all sufficiently large $T$, by Mertens'
estimate and $kb/L<1$. A binomial tail bound and the union bound
over $i$ prove (6).

Consider a possible second divisor within logarithmic distance $3r$.
Fix the largest rank $i$ at which the two bit vectors differ and the
original label of that prime. Condition on all the other primes and
on the bits of the chosen divisor. If the remaining labelled prime has
rank $i$, the lower ranks are the $i-1$ smallest of the other primes.
Thus at most $2^{i-1}$ choices below that rank are possible for the
second divisor. At the chosen label the bit has to flip. Each choice
therefore requires the remaining logarithm to lie in a specified interval
of length $6r$. We bound the probability of this **together with** (6)
and distinctness, without conditioning the last prime to have rank $i$.

In any such interval intersected with $[U,\infty)$, $U=rT^{\eta/2}2^i$,
the probability is $O(r/(UL))$. This follows by dividing the interval
into pieces of length at most one in logarithms and using the prime
counting upper bound in each piece. Summing over choices, labels and ranks
costs $O(k^2/(LT^{\eta/2}))=o(1)$. Thus with probability $1-o(1)$
the primes are distinct and the chosen divisor is isolated. Expanding
this probability gives
$$
       \sum_a\frac{I(a)}a\ge(1-o(1))\frac{(2L)^k}{k!}.
$$
By Stirling's formula, the logarithm of the right side divided by $\ln T$
tends to
$$
 \frac{1-3\eta}{b}\left(1+\ln\frac{2b(1-\eta)}{1-3\eta}\right)
        = 2-\delta+O(\eta).
$$
This proves (5).

## 5. The signed error in these factorizations

For every $a$ in Section 4, every isolated $d\mid a$ and every integer
$e^{r/5}\le s\le e^{r/4}$ choose two distinct primes $P,Q$ by
$$
       Y e^{r/4}<P d<Y e^{r/3},\qquad
             X<s a P Q\le2X.
$$
Both primes have size $X^{1/2+o(1)}$. Put $U=Pd$, $V=Qa/d$ and $n=sUV$.
Then $U,V>Y$, since $V>X/(s Y e^{r/3})\ge Y e^{5r/12}$.
For fixed $a,d,s$ the number of prime choices is
$$
                    \gg \frac{Xr}{s a(\ln X)^2}.                \tag{7}
$$
Indeed for each $P$ there are $\gg X/(s a P\ln X)$ choices of $Q$
by the prime number theorem even after removing $P$. The reciprocal sum
on $P$ is $\gg r/\ln X$ by using $\gg r$ disjoint dyadic intervals.

Consider $u,v>Y$ with $uv\mid n$. Then $n/(uv)\le 2e^r$, so every
prime of $aPQ$ is used in $uv$. Since $sa=X^{o(1)}$, $P,Q$ must occur
in opposite factors. After orienting with $P\mid u$ write
$u=P d' s_1$, $v=Q(a/d')s_2$ with $d'\mid a$ and $s_1s_2\mid s$.
Both $u$ and $U$ lie between $Y$ and $2X/Y$. Hence
$|\ln(d'/d)|=|\ln(u/U)-\ln s_1|<3r$. Isolation gives $d'=d$.
Every divisor of $u$ above $Y$ must contain all of $U$, since
$u/Y\le2e^r$ and the primes of $U$ exceed $e^{5r}$. Conversely every
multiple of $U$ in $u$ is above $Y$. Therefore
$$
          A(u)=\mu(U)\mathbf1_{s_1=1},\qquad
          A(v)=\mu(V)\mathbf1_{s_2=1}.
$$
Summing the two orientations in the error gives exactly
$$
                \Delta_Y(n)=2\mu(a)\varphi(s).
$$
This has sign $\sigma$ and magnitude above $e^{r/12}$, using
$\varphi(s)\ge\sqrt{s/2}$ from the prime power formula.

The integer $n$ determines $s$ by the prime factors through $e^{5r}$
and determines the unordered pair $P,Q$ as its two largest primes.
It then determines $a$, and the isolation argument shows that each
orientation can use at most one $d$. Thus the overcount is at most
two. Sum (7) over $s$, with reciprocal sum $\gg r$, and over $a,d$
using (5). The result is
$$
 \gg \frac{Xr^2}{(\ln X)^2}T^{2-\delta-O(\eta)-o(1)}
       =X T^{-\delta-O(\eta)-o(1)}.
$$
Taking $\eta$ arbitrarily small proves the lower bound in (2).

## 6. The full logarithmic factor

Two estimates of Ford sharpen (2) to **matching orders**. Put
$$
      D(T)=T^{-\delta}(\ln T)^{-3/2}.
$$
For each sign $\sigma=\pm1$ we have
$$
 \frac1X\#\{X\le a\le2X:\ \sigma\Delta_Y(a)\ge e^{r/12}\}
 \asymp \frac1X\#\{X\le a\le4X:\ \Delta_Y(a)\ne0\}
 \asymp D(T).                                                   \tag{8}
$$
The exceptional fraction in (1) becomes $O(rD(T)+e^{-r/2})$. In
particular, the density-one conclusion holds for
$$
          (\ln m)^2\le r=o\big(m^\gamma(\ln m)^{3/(2+2\delta)}\big).
$$
Indeed $\ln T\asymp\ln m$ in this last range.

For the upper bound in (8), apply
[Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5)
to (3) with $x=4X$, $y=Y$, $z=4X/Y$. We have $y\le\sqrt x$,
$2y\le z\le y^2$ eventually and
$u=\ln(z/y)/\ln y\asymp 1/T$. The resulting count is
$O(Xu^\delta(\ln(2/u))^{-3/2})$. This replaces (4) also in Section 3.

For the lower bound, use
[Ford, equation (5.5), p. 395](https://arxiv.org/pdf/math/0401223#page=29)
with his $y=X$, $\alpha=1/20$, $g=1$ and both logarithmic widths equal
to $20r$. The width tends to infinity and is $o(\ln X)$, so it lies in
the stated range for every sufficiently large $X$. With his
$u=20r/\ln X$, the estimate gives
$$
   \sum_{a_0} \frac{I_{20r}(a_0)}{a_0}
         \gg T^{2-\delta}(\ln T)^{-3/2},
$$
where $a_0\le X^{1/20}$ is squarefree with all prime factors above
$e^{20r}$. Here $I_{20r}(a_0)$ counts divisors $d$ for which every other
divisor has logarithmic distance at least $20r$ from $d$, allowing the
endpoint convention in Ford's definition (4.1).

To impose $\mu(a)=\sigma$, retain $a=a_0$ when the sign agrees. For
the other sign use every $a=p a_0$ with $e^{6r}<p<e^{9r}$ prime, keeping
$d$ unchanged. The latter choices have total reciprocal prime weight
$\ln(3/2)+o(1)$. Their inputs are recoverable from the unique added
prime. The resulting divisor $d$ is still isolated at distance $3r$.
Indeed $pd$ has distance above $6r$, and multiplying any other original
divisor by $p$ decreases its distance by at most $9r$. Thus for each
sign the sum in (5), now over $a\le X^{1/10}$ with that sign and all
prime factors above $e^{5r}$, is $\gg T^{2-\delta}(\ln T)^{-3/2}$.

Section 5 applies with these $a$. The size checks are now
$sa\le X^{.1+o(1)}<Y$ and $P,Q\ge X^{.4-o(1)}$, so the two primes
are still the largest factors and all prime estimates in (7) are uniform.
The factor $r^2/(\ln X)^2=T^{-2}$ from that construction proves (8).
