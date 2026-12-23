# A limitation on cancelling totients by aligning their arguments

In the [cube](cube.md) and [compressed cube](compressed-cube.md)
one aligns multiples of affine arguments. Whenever two expressions
$e_v(M_v+j)$ and $e_w(M_w+j')$ agree identically for fixed positive
multipliers, the unscaled arguments are proportional as functions of
the parameter. We study cancellation within these proportionality
classes. We allow arbitrary multiplicative factors, arbitrary parameters
and even different shifts $j,j'$ in the same cancellation.

For polynomially bounded indices, such cancellations alone cannot give
a small odd witness for the [full divisor problem](bounded-gap.md).
Even for the single weighted equation, an odd witness of subexponential
cost requires $\gg K/\log\log K$ classes whose contributions must cancel
against **other** classes. The result does not constrain methods that
freely use the values of the totients at one parameter, including the
subset sum step of the cube proofs.

## 1. Setup

Take any nonempty parameter set $\Omega$ with a distinguished point
$o$. Let $M_i:\Omega\to[B,N]\cap\mathbb Z$ be finitely many distinct
nonconstant functions with $B\ge3$. Write $a_m=\varphi(m)/2$ and
take integer coefficients $y_i$ with $H=\sum_i |y_i|>0$. We evaluate at
$o$, putting
$$
 F_j=\sum_i y_i a_{M_i(o)+j},\qquad
 W=\sum_{j=1}^K2^{K-j}F_j.
$$
Two terms are in the same class if their arguments as functions on
$\Omega$ are positive rational multiples of each other. A class is
exceptional for a sum if its contribution at $o$ is nonzero. There is
no requirement on how a class is cancelled. Even the coefficients
need only be fixed at $o$. Identical functions can be combined first.
Constant functions would form a separate class containing the original
numerical problem and are excluded.

Group the columns as $M_i=M+b$ with $M(o)=0$ and $b=M_i(o)$. Use
$y_{M,b}=0$ for absent columns. Define
$$
 s_M=\gcd_{\omega\in\Omega}|M(\omega)|,\qquad 1\le s_M\le N-B.
$$
The function $M+t$ is primitive, meaning that its integer values have
gcd one, exactly when $(t,s_M)=1$. Any integer-valued positive rational
multiple of a primitive function must be an integer multiple. Thus
if $M+t$ occurs and is primitive, all the functions in its class are
$rM+rt$ for positive integers $r$. Those with $r>1$ belong to groups
with $s_{rM}=rs_M>s_M$. Distinct primitive functions give distinct
classes. For affine functions of one parameter on consecutive integers,
$s_M$ is simply the absolute slope.

## 2. Individual shifts

Let $J(N)$ be the maximum, over $1\le s\le N$, of the least length
such that every interval of that many consecutive integers has an
integer coprime to $s$. If $K\ge J(N)$, no nonzero vector can cancel
each $F_j$, $1\le j\le K$, within its classes. Pick a group of maximal
$s_M$ among nonzero coefficients, then $b$ with $y_{M,b}\ne0$.
At every $j$ with $(b+j,s_M)=1$, the argument $M+b+j$ is primitive
and has no other nonzero term in its class in $F_j$. In particular
the conclusion needs no coefficient bound. This also works for any
consecutive block of $J(N)$ positive shifts.

For ternary coefficients the same argument already works for $W$.
At such a primitive argument the coefficient in $W$ is a sum of
distinct powers of two with signs, including the term from $(b,j)$.
It cannot vanish, since its largest power exceeds all smaller powers
combined.

## 3. The weighted equation with general integer coefficients

**Proposition.** Suppose $W=0$, $F_0$ is odd and $h\ge1$ is an integer
with
$$
 2^h (N+K)H<2^K .
 \tag{1}
$$
Then for some $M$ there are $h$ consecutive integers $t$ such that
**every** $t$ in this interval coprime to $s_M$ gives an exceptional
class of $W$ with primitive argument $M+t$. In particular, if there
are no exceptional classes then
$$
 H\ge 2^{K-J(N)}/(N+K).
 \tag{2}
$$

**Proof.** Define
$$
 T_M(t)=\sum_{b<t}2^{b-t}y_{M,b},\qquad
 C_M(t)=\sum_{j=1}^K2^{K-j}y_{M,t-j}=2^K T_M(t)-T_M(t-K).
$$
Thus $C_M(t)$ is the total coefficient of $a_t$ coming from the exact
argument $M+t$ in $W$. We have
$$
 2T_M(t+1)=T_M(t)+y_{M,t},\qquad
 \sum_{M,t}|T_M(t)|\le H .
 \tag{3}
$$
Call $t$ good for $M$ if $(t,s_M)=1$ and either $M+t$ does not occur
or its class contributes zero. Suppose every interval of length $h$
contains a good $t$ for each $M$. Descending in $s_M$, we prove that
all $T_M(t)$ are integers.

Fix a good $t$. If its argument is absent, $C_M(t)=0$. Otherwise
divide the class equation by $a_t$, obtaining
$$
 C_M(t)+\sum_{r>1}\frac{\varphi(rt)}{\varphi(t)}C_{rM}(rt)=0
$$
where only occurring arguments are included. By the prime-power
formula, $\varphi(rt)/\varphi(t)$ is an integer at most $r\le N+K$.
For $r>1$ the quantities $T_{rM}(rt)$ are already integral by
induction. Substitution of the expression for $C$ and (3) give in
either case
$$
 \operatorname{dist}(T_M(t),\mathbb Z)
 \le 2^{-K}(N+K)H<2^{-h}.
$$
At the far left $T_M=0$. If $T_M$ is integral at one good point,
its value at the next has denominator dividing $2^h$ by (3) and
the gap bound. Thus it is integral there too. Solving (3) backwards
gives integrality between those points. This completes the induction.

Now $u_{M,b}=T_M(b+1)$ is integral, has total absolute sum at most
$H$, and vanishes outside the range of the original $b$ in each group.
Indeed beyond that range $T_M$ tends geometrically to zero and is
integral, hence is identically zero there. From (3),
$y_{M,b}=2u_{M,b}-u_{M,b-1}$. Writing $F_j(u)=\sum_{M,b}u_{M,b}a_{b+j}$,
telescoping gives
$$
 0=W=2^K F_1(u)-F_{K+1}(u).
$$
But $|F_{K+1}(u)|\le (N+K+1)H/2<2^K$ by (1). Thus $F_1(u)=0$ and
$F_0=2F_0(u)-F_1(u)$ is even, a contradiction. This proves the
proposition. Taking $h=J(N)$ gives (2).

## 4. Sizes

Inclusion and exclusion counts the coprimes in any $h$ consecutive
integers as $h\varphi(s)/s+O(2^{\omega(s)})$, with error at most
$2^{\omega(s)}$, where $\omega(s)$ counts distinct prime factors.
We have $\omega(s)\le(1+o(1))\log N/\log\log N$ uniformly for $s\le N$
by $\omega(s)!\le s$. Also $\varphi(s)/s\ge1/(\omega(s)+1)$ by
ordering the primes. Hence the elementary bound
$$
 J(N)\le \exp\left((\log 2+o(1))\frac{\log N}{\log\log N}\right)
$$
already makes (2) exponential for $N\le K^{O(1)}$. The stronger
[Iwaniec bound, as stated by Hagedorn in (0.1)](https://hagedorn.pages.tcnj.edu/files/2022/08/Jacobsthal.pdf#page=1)
gives $J(N)\ll\log^2(2N)$.

For the count of exceptions, $\varphi(s)/s\gg1/\log\log N$ uniformly.
Use the [elementary prime product estimate (5)](carry-density.md#2-an-exponential-sum-over-primes)
through $\log N$ and note that all larger prime factors have total
reciprocal sum $o(1)$. Consequently for $N\le K^{O(1)}$ and
$H\le 2^{(1-\delta)K}$ with fixed $0<\delta<1$, taking
$h=\lfloor\delta K/2\rfloor$ forces $\gg_\delta K/\log\log K$
distinct exceptional classes in the weighted equation. For polynomially
many columns this includes the heights in (1) of
[the divisor note](bounded-gap.md) if its current pairing is odd.

## 5. Exceptions at primes and almost primes

In fact $\gg_\delta K/\log\log K$ of these exceptional classes have
at least $(1-o(1))\log\log K$ distinct prime factors in **every**
argument at $o$. Indeed every argument there is a positive integer
multiple of the primitive $t$. Thus one cannot bypass the obstruction
by allowing arbitrary exceptions at every prime, prime power or
integer with a bounded number of prime factors.

Here is the uniform interval estimate needed for this claim. Write
$u=\log\log h$, $\lambda=u^{-1/4}$, let $s$ be the least even integer
at least $100u$ and set $Y=h^{1/(4s)}$. For an integer $t$ let
$\omega_Y(t)$ count primes $\le Y$ dividing it. For any interval of
$h$ consecutive integers we have
$$
 \sum_t e^{-\lambda\omega_Y(t)}
 \le h\prod_{p\le Y}\left(1-\frac{1-e^{-\lambda}}p\right)
       +O(he^{-10u}).
$$
Indeed independently exclude multiples of each prime with probability
$1-e^{-\lambda}$. Use the upper Bonferroni sum through order $s$ on
the number of survivors. Counting multiples costs at most
$\sum_{j\le s}Y^j\ll h^{1/2}$ in rounding errors. The excess of the
truncated main term over the product is at most the next Bonferroni
term, bounded by $h(\sum_{p\le Y}1/p)^{s+1}/(s+1)!$. This suffices
since $\sum_{p\le Y}1/p=u-\log u+O(1)$ by the same prime estimate.
Multiply by $\exp(\lambda(u-2u^{3/4}))$ and use
$1-e^{-\lambda}\ge\lambda-\lambda^2/2$. At most
$O(h e^{-\sqrt u})=o(h/u)$ integers have
$\omega_Y(t)<u-2u^{3/4}$. Apply this in the interval supplied by the
proposition. The same conclusion holds for the exceptional shifts in
Section 2 by applying the estimate on $b+1,\ldots,b+K$.
