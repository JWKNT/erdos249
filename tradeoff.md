# Real and modular separation with growing coefficients

Write $a_n=\varphi(n)/2$, $t_n=\sum_{j\ge1}2^{-j}a_{n+j}$,
and, for integer vectors $y=(y_0,\ldots,y_{h-1})$, put
$$
 U_y=\sum_{i<h}2^i y_i,\qquad T_y(r)=\sum_{i<h}y_i t_{r+i}.
$$
At depth $K$ let $B=K+3$ and
$$
 W_i(K)=\sum_{j=1}^K2^{K-j}a_{B+i+j},\qquad
 |v|_b=\min_{z\in\mathbb Z}|v-bz|.
$$
Use a large integer $X$, natural logarithms, and integer bounds $h,H\ge1$.
Set
$$
 L=\ln X,\qquad M=h\ln(2H),\qquad
 \delta=h M/L,\qquad \rho=\delta\ln(2/\delta).
$$

**Theorem.** Assume $M$ is sufficiently large and $\delta$ sufficiently
small, with absolute thresholds. Sample $r$ or $K$ uniformly in
$[X,2X)$. With $y$ ranging over nonzero integer vectors of peak at most
$H$, consider either quantity
$$
 Z_y=|T_y(r)|\quad\text{or}\quad
 Z_y=\left|\sum_{i<h}y_i W_i(K)\right|_{2^K}.
$$
For some absolute $c>0$,
$$
 \Pr(\exists y:\ U_y\ne0,\ Z_y\le X e^{-110M})
 \ll \rho+e^{-cM}.
 \tag{1}
$$
For $T\ge 200 h\ln(2hH)$,
$$
 \Pr(\exists y:\ U_y=0,\ Z_y\le X e^{-T})
 \ll \rho^2+\left(\frac{h\ln(2hH)}{T}\right)^2+(hH)^{-4}.
 \tag{2}
$$
In particular if $h^2\ln(2H)=o(\ln X)$, then at all but $o(X)$ depths
the $(H+1)^h$ sums of the $W_i$ with digits $0,\ldots,H$ are distinct
modulo $2^K$. The same holds for ordinary sums of the $t_{r+i}$ at
almost all starts. If $M$ stays bounded, enlarge $H$ to make
$M\to\infty$ while retaining the hypothesis. In (2) one can take
$T=o(L)$ with $h\ln(2hH)=o(T)$.

At **fixed width** this allows every subpolynomial height and, for
any prescribed exceptional proportion, a sufficiently small positive
power of $X$. In fact taking $H=\lfloor X^{\gamma/h^2}\rfloor$
for small fixed $\gamma>0$ and $h=o(\sqrt L)$ gives
$Z_y>X^{1/2}$ simultaneously for all $y$ outside a proportion
$O(\gamma\ln(2/\gamma))+o(1)$, using $T=L/2$.
The conclusions do not reach the [packing criterion](packing.md)
for irrationality. At ternary height the sharp real separation
exponent in [the neighboring-tail result](tail-minimum.md)
is stronger. The gain here is in allowing larger coefficients.

The main trick is to eliminate the two infinite tails at a pair of
separated bad starts. This avoids recording a number of shifts
proportional to the requested precision $M$, which can be much larger
than $h$. The zero-moment case already has a finite expansion, and
we use a different prime cutoff for each support size.

## 1. An upper comparison for prime divisibility records

We give details of the sieve estimates. The arguments work also for
$r$ uniform on $[X,5X)$, which we use for the longer tails.
Select $s$ distinct shifts in $[1,m]$. Let $Q$ be the product of
the primes at most $m$ and assume
$$
 Q\le X^{1/100},\qquad m<Y,\qquad s\ln Y\le a L,
$$
where $a>0$ is an absolute constant chosen sufficiently small.
Record the full residues of $r$ at primes through $m$. At each
$m<p\le Y$ record the shift $j$ hit by $p\mid r+j$ if any, and
one empty symbol otherwise. At most one selected shift is hit.
Let $\Pr_*$ denote the model with independent uniform residues
modulo the primes. For any event $E$ specified by the record,
$$
 \Pr(E)\ll \Pr_*(E)+ e^{-L/(8\ln Y)}+X^{-1/3}.
 \tag{3}
$$
This is a one-sided variant of the
[full record comparison](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers).

Let $R$ be the product of the hitting primes above $m$ through $Y$.
If $R>X^{1/4}$ there is a subproduct $R'$ in
$(X^{1/4},X^{1/4}Y]$. Put $b=1/\ln Y$. Then
$$
 \sum_{d\mid R,\ d\le X^{1/3}}\prod_{p\mid d}(p^b-1)
 \ \ge\ (R')^b>X^{b/4}.
$$
Each squarefree $d$ in the sum has probability $O(s^{\omega(d)}/d)$
of dividing $R$ by the Chinese remainder theorem, where $\omega(d)$
counts distinct prime factors. Hence
$$
 \Pr(R>X^{1/4})\ll
 X^{-b/4}\prod_{m<p\le Y}\left(1+\frac{s(p^b-1)}p\right)
 \le X^{-b/4}\exp(O(s))\le e^{-bL/8}
$$
up to an absolute factor. We used $p^b-1\ll (\ln p)/\ln Y$
and $\sum_{p\le Y}(\ln p)/p\ll\ln Y$.

For $R\le X^{1/4}$ each assignment gives one progression modulo $QR$.
Sieve out the $s$ shifts at all $m<p\le Y$ not dividing $R$.
The [elementary Selberg bound](odd-valuations.md#11-a-sieve-in-one-progression)
gives an upper bound on the **count** of
$$
 O\left(\frac{X}{QR}\prod_{m<p\le Y,\ p\nmid R}(1-s/p)\right)
 +O(X^{6/100}).
$$
The proof there applies with these local densities, since the mean
logarithm is $\sum (s/p)\ln p\le (\ln X)/200$ for $a$ small,
and the error per pair of sieve indices $d,l$ before applying
weights is at most $[d,l]\le dl$, with $[d,l]$ their least common
multiple. Progression counts have the same error for any modulus
$QR$ coprime to the sieving primes, including the larger range here.
The first term is $O(X)$ times the independent record probability.
There are at most $Q\sum_{R\le X^{1/4}}R\ll X^{0.51}$ assignments,
since $s^{\omega(R)}\le R$ for these products. Summing proves (3).

For the arithmetic input let
$$
 g_j(r)=\frac{\varphi(r+j)}{r+j},\qquad
 f_j=\prod_{p\le Y,\ p\mid r+j}(1-1/p).
$$
Uniformly in the selected shifts,
$$
 \Pr(\max_j |f_j-g_j(r)|>Y^{-3/4})\ll sY^{-1/4}.
 \tag{4}
$$
Indeed the difference is bounded by the sum of reciprocals of omitted
prime divisors, with mean $O(1/Y+(\ln X)/X)=O(1/Y)$ by counting
multiples. Here $m<Y\le X^a$. We use also the elementary lower
bound $f_j\gg1/\ln(2Y)$ and
$\sum_{u<p\le v}1/p=\ln(\ln v/\ln u)+O(1)$ for $v\ge u\ge2$,
with error $o(1)$ when $u\to\infty$, as in
[the prime estimates for real tails](tail-minimum.md#1-a-finite-probability-model).

In the independent model a specified hit at shift $j$ can be removed,
marking its prime empty. Reinsertion of a prime $p$ at $j$ changes
a sum $\sum b_i f_i$ by $-b_j f_j/p$, using the value before
reinsertion. Its probability relative to the residual assignment
is $1/(p-s)$. Thus for fixed coefficients, fixed $j$ and a band
$2s<z<p\le V$ above $m$, if the required interval is shorter than
$$
 c_1 |b_j| V^{-2}/\ln(2Y)
 \tag{5}
$$
for a sufficiently small absolute $c_1>0$, at most one prime works.
The joint probability of hitting $j$ in the band and landing in the
interval is at most $2/z$, by summing over residual assignments.
This argument from [local separation](local-injective.md)
allows multiple removals since only an upper bound is needed.

## 2. Nonzero moments

Call $r$ bad if $|T_y(r)|\le X e^{-100M}$ for some $U_y\ne0$.
We will bound the number of such starts even in $[X,5X)$.
Take
$$
 m=\left\lfloor\min\{a L/(128M),e^{2M}\}\right\rfloor,
 \qquad Y=e^{128M},\qquad
 b_0=\left\lceil\min\{M,12\ln(2/\delta)\}\right\rceil .
$$
Use all $m$ shifts in Section 1. The bound on $Q$ follows from
$\sum_{p\le m}\ln p\ll m$ and the choice of $a$. Also
$$
 \frac{h+b_0}{m}\ll \rho+M e^{-2M},
$$
so we can suppose $m\ge4(h+b_0)$.

Suppose $r,r+d$ are both bad with $h+b_0\le d\le m-h$ and
witnesses $y,y'$ having moments $U,U'$.
Write $c_j(y)=\sum_{j\le i<h}2^{i-j} y_i$ for $1\le j<h$.
By the tail recurrence $T_y(r)=U t_r-\sum_{j<h,\ j\ge1}c_j(y)a_{r+j}$.
Consequently
$$
 \begin{aligned}
 U'T_y(r)-2^{-d}U T_{y'}(r+d)
 &=UU'\sum_{j=1}^d2^{-j} a_{r+j}
 -U'\sum_{j=1}^{h-1}c_j(y) a_{r+j}\\
 &\quad +2^{-d}U\sum_{j=1}^{h-1}c_j(y')a_{r+d+j}
 =\sum_{j=1}^m b_j a_{r+j}.
 \end{aligned}
 \tag{6}
$$
We have $|U|,|U'|\le H2^h\le e^M$ and
$\sum |b_j|\le3e^{2M}$. Crucially for every
$h\le j<h+b_0$,
$$
 |b_j|=|UU'|2^{-j}\ge2^{-h-b_0}\ge e^{-3M}.
$$
These same positions work for all the witnesses and distances.

Divide (6) by $r/2$. Outside the exception in (4), replacing
$2a_{r+j}/r$ by $f_j$ costs at most
$O(e^{2M}(m/X+Y^{-3/4}))$. Thus
$|\sum b_j f_j|\le e^{-90M}$ for large $M$. By (3) we can bound
this **single union event** in the independent model.
Use primes $e^{16M}<p\le e^{32M}$. The probability that none of
the $b_0$ common positions is hit is at most
$$
 \exp\left(-b_0\sum_{e^{16M}<p\le e^{32M}}1/p\right)
 \le e^{-b_0/2}\ll e^{-M/2}+\delta^6 .
$$
For any hit there, (5) exceeds $2e^{-90M}$.
The total probability of a qualifying hit is at most
$$
 2 b_0 m (2H+1)^{2h}e^{-16M}\ll e^{-8M}
$$
by the reinsertion estimate. Including (3) and (4), the proportion
of possible earlier starts of such a pair is $O(\rho+e^{-cM})$
since $L/M=h/\delta$. Partition the interval into pieces of
length $m-h$. Among the remaining bad starts in any one piece
all must lie within $h+b_0$ positions of its first bad start.
This proves (1) for the real tails, even with exponent $100M$.

## 3. Zero moments and sparse totient sums

If $U_y=0$ then $c_j(y)=-2^{-j}\sum_{i<j}2^i y_i$ is integral
of magnitude less than $H$, and at least one $c_j(y)$ is nonzero
for nonzero $y$. It therefore suffices to exclude
$$
 \left|\sum_{j=1}^h u_j a_{r+j}\right|\le X e^{-T},
 \qquad 0\ne u\in[-H,H]^h\cap\mathbb Z^h .
 \tag{7}
$$
In particular we also obtain (2) for this separate event, without
any moment restriction on $u$.

For a singleton support (7) requires $a_{r+j}\le Xe^{-T}$.
This has probability $O(e^{-T})$ at any specified shift, since
the mean of $(r+j)/\varphi(r+j)$ is bounded. Indeed expand
$n/\varphi(n)=\sum_{d\mid n}\mu^2(d)/\varphi(d)$ and use
$O(X/d)$ multiples for $d\le6X$ and the convergent product
$\prod_p(1+1/(p(p-1)))$. Summing over $j$ costs
$O(h e^{-T})=O((hH)^{-4})$.

For a support of size $s\ge2$ use Section 1 with $m=h$ and
$$
 F_s=\ln(eh/s),\qquad B_s=s(F_s+\ln(2H)),\qquad
 z_s=e^{8B_s},\qquad
 \ln Y_s=\min\left(T,\frac{aL}{s F_s\ln(2/\delta)}\right).
$$
The essential estimate is
$$
 \frac{h(F_s+\ln(2H))}{\ln Y_s}
 \ll \frac{h\ln(2hH)}{T}+\rho ,
 \tag{8}
$$
since $s F_s^2\ll h$ and $s F_s\le h$. In particular we can
take $\ln Y_s\ge 100B_s$ for all $s$ by the lower bound on $T$
and by making the upper threshold for $\delta$ small enough.
For the first term of the minimum this follows from
$B_s\le h(1+\ln(2H))$ and $hH$ sufficiently large.
The hypotheses of (3) hold by construction.

Use (4) for all $h$ shifts at each of these cutoffs, without
summing over supports. This costs
$O(h\sum_s Y_s^{-1/4})=O((hH)^{-10})$, since
$B_s\ge\ln(2ehH)$. Outside this exceptional set, (7) implies
$$
 \left|\sum u_j f_j\right|\le Y_s^{-2/3}.
$$
Indeed the error after division by $r/2$ is
$O(e^{-T}+sH(h/X+Y_s^{-3/4}))$ and $sH\le e^{B_s}$.
Now apply (3) for each support separately to the union over
its coefficient choices. Its additive errors total
$$
 \ll 2^h X^{-1/3}+
 \sum_{s=1}^h\exp\left(s F_s-\frac{s F_s\ln(2/\delta)}{8a}\right)
 \ll X^{-1/4}+\delta^2
$$
by taking $a$ small.

In the independent model, the probability of no hit on the given
support by any prime in $(z_s,Y_s^{1/4}]$ is at most
$(C\ln z_s/\ln Y_s)^s$, by the prime reciprocal sum.
Including $\binom hs\le(eh/s)^s$ possible supports, (8) bounds
the total over $s$ by
$$
 O\left(\left(\frac{h\ln(2hH)}{T}\right)^2+\rho^2\right).
$$
Indeed this follows by a geometric sum starting at $s=2$ when the displayed quantity
is sufficiently small, and otherwise the probability bound is trivial.

For a hit on the support, use (5) with $|b_j|=|u_j|\ge1$ and
$V=Y_s^{1/4}$. The qualifying interval of length $2Y_s^{-2/3}$
is short enough. The sum of the probabilities over the supports,
coefficient choices and possible hit positions is at most
$$
 \sum_{s=1}^h \binom hs(2H)^s\frac{2s}{z_s}
 \le\sum_{s=1}^h 2s e^{-7B_s}\ll(hH)^{-4}.
$$
For the last inequality use $B_s\ge\ln(2ehH)$ and $B_s\ge s$.
This proves (2) in the real case.

## 4. Passing to the packing test

We use the determinant argument of
[local separation](local-injective.md#2-two-nearby-bad-starts)
with both the depth and the start varying. Put $x_K=2^{K+2}S$.
We have $t_{B+i}\equiv2^i x_K\pmod1$ and
$W_i(K)=2^K t_{B+i}-t_{B+i+K}$. Thus a small modular value gives
an integer $v$ and a signed remainder $R_K$ with
$$
 2^K(U_y x_K-v)=T_y(2K+3)+R_K,\qquad |R_K|=Z_y .
 \tag{9}
$$
If $U_y=0$ and $Z_y\le X e^{-T}$, the right side is $O(hHX)$,
less than $2^K$ in magnitude. Hence $v=0$ and (2) follows from
the real estimate on $[X,5X)$, since $K\mapsto2K+3$ is injective.

Consider bad depths for (1) with nonzero moments $U,U'$ at
$K,K+d$ and $200M\le d\le X/2$. Since $x_{K+d}=2^d x_K$,
$$
 2^d U'(U x_K-v)-U(U' x_{K+d}-v')
$$
is an integer. Its magnitude is $O(2^{d-K}e^M h H X)=o(1)$,
so it vanishes. Substitution in (9) therefore gives
$$
 |T_y(2K+3)|\le X e^{-110M}+ O(2^{-2d}e^M hH X)
 \le X e^{-100M}.
$$
We have bounded the proportion of such earlier depths in Section 2.
After discarding them, each interval of length $\lfloor X/2\rfloor$
has at most $O(M)$ remaining bad depths. This proves (1).

The distinction between (1) and (2) concerns the size of the
possible near-collisions. For fixed $h$ a nonzero moment permits
us to vary a prime on a growing number of common positions in
(6), even if $h$ itself is small. A zero moment instead gives a
finite totient sum, with no such freedom.

## 5. A matching obstruction at fixed width

For $h=3$, $H\to\infty$ with $\ln H=o(\ln X)$ and any fixed
$A\ge1$, the zero-moment probability at $T=A\ln H$ is
$\gg (A+1)^{-2}$ in the limit inferior, with an absolute implied
constant. For large fixed $A$ this matches the order of the limit
superior in (2). Thus one cannot in general extend (1) to all
nonzero vectors at its stated precision.

We give the argument both for $r$ uniform in $[X,2X)$ and for
$r=2K+3$ with $K$ uniform there. Consider the two consecutive
arguments $r+1,r+2$. Fix a small absolute $\nu>0$ and write
$B'=4A+10$, $z=H^\nu$, $Y=H^{B'}$. Let $E$ be the event
that neither argument has a prime divisor in $(z,Y]$, and let
$R$ be the product of the primes through $z$ hitting either argument.
Then
$$
 \Pr(E)\sim(\nu/B')^2,\qquad
 \mathbb E[\mathbf1_E\ln R]\ll (\nu/B')^2\nu\ln H .
 \tag{10}
$$
Indeed at every odd prime there are two hitting residues, in either
sampling scheme, and two always hits once. For primes in $(z,Y]$
the mean hit count in the independent model tends to
$2\ln(B'/\nu)$. Inclusion-exclusion through any fixed order $k$
transfers termwise by the Chinese remainder theorem, even with the
additional condition of a hit at one fixed prime through $z$.
The total transfer error for each such truncated expression is
$O_k((2Y)^{k+1}/X)=X^{-1+o(1)}$, uniformly in that extra prime.
In the independent model the width between consecutive Bonferroni
bounds at orders $k-1,k$ is at most
$(\sum_{z<p\le Y}2/p)^k/k!$, times the probability of the extra
condition if present. Letting $k$ grow after taking limits gives
the first assertion by the product $\prod_{z<p\le Y}(1-2/p)$.
For the second, take $k$ large enough in terms of $B',\nu$ to make
that width at most $(\nu/B')^2$ times the extra probability.
Sum the bounds with weights $\ln p$, using
$\sum_{p\le z}(\ln p)/p\ll\ln z$. All accumulated transfer errors
are $o(1)$ since $z=X^{o(1)}$.

Thus for $\nu$ sufficiently small, $E$ and $R\le H/4$ hold together
with probability $\gg(A+1)^{-2}$ by Markov's inequality.
Outside an additional set of probability $o(1)$, divisors above
$Y$ change each product by at most $Y^{-1/2}$ as in (4).
Write $f_1,f_2$ for the products through $z$ on these two arguments.
Take $u_1=Rf_2$, $u_2=-Rf_1$, both integers of magnitude at most
$H/4$. Then $y=(-2u_1,u_1-2u_2,u_2)$ has peak at most $H$ and
zero moment. Its tail sum satisfies
$$
 |T_y(r)|=|u_1a_{r+1}+u_2a_{r+2}|
 \ll H+XH Y^{-1/2}\le XH^{-A}.
$$
The cancellation uses $u_1 f_1+u_2 f_2=0$. For $r=2K+3$,
(9) gives the same modular upper bound. This proves the claim.
