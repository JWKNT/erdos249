# A sharp slope bound for arbitrary offsets with divisible slots

Let $E$ be any finite nonempty set of distinct pairs $(s_a,b_a)$
of positive integer slopes and **arbitrary integer offsets**.
Suppose for $a\in E$, $1\le j\le d$ and $b_a+j\ne0$ that
$$
      b_a+j\mid s_a,\qquad
      \frac{b_a+j}{s_a}=\frac{b_{a'}+j}{s_{a'}}
                    \quad\text{for some }a'\ne a\text{ in }E.       \tag{1}
$$
Then for sufficiently large $d$,
$$
                        \max_E\ln s_a\gg d\ln d .                    \tag{2}
$$
The order is attained by the
[reciprocal construction](paired-reciprocal-block.md#3-integer-equations-for-every-product).
As there, the second condition holds whenever separate proportionality
classes cancel with nonzero weights. No bound on the number of
columns or the coefficients is needed.

We prove the following stronger result in the main range. If
$|b_a|\le d^{1+1/1000}$, allow positive **rational** slopes with
rational gcd $g$ defined by $v_p(g)=\min_E v_p(s_a)$.
Drop the divisibility assumption and require a second member
only when $|b_a+j|$ is a prime $\ge d/32$. Then
$$
                       \max_E\ln(s_a/g)\gg d\ln d .                 \tag{3}
$$
Thus separate cancellation equations alone already give the
sharp order in a window of width a small power larger than $d$.

We use graph distance to restrict the maximizers in the proof.
The inverse of a monotone function measures
how many exchanges with one prime can be made near a supporting
line. The estimates are summed at dyadic scales. An entropy
calculation gives the full logarithm even when the maximizing
offsets have large variation.

## 1. The large-offset case

If $|b_a|>d^{1+1/1000}$ then all $d$ nonzero absolute slots at that
vertex lie in an interval of $d$ consecutive positive integers.
By divisibility,
$$
   s_a\ge\operatorname{lcm}_{1\le j\le d}|b_a+j|
       \ge \frac{\prod_{1\le j\le d}|b_a+j|}{d!}.
$$
Indeed, for each prime power $p^v$, the number of slots divisible
by $p^v$ beyond the first is at most $\lfloor d/p^v\rfloor$.
Thus $\ln s_a\ge (d/1000)\ln d-O(d)$, proving (2) in this
case. In the rest of the proof we establish (3), which gives
(2) for integral slopes since then $g\ge1$.

## 2. A uniform approximation by a smaller ball

Put $A=d^{1/1000}$, $x_a=b_a/d$, and
$$
    F_a=\frac12\left(x_a^2-
               \sum_{p\ \mathrm{prime}}(p/d)^2v_p(s_a)\right).
$$
Use the undirected graph joining pairs with equal nonzero ratios
in some row $1\le j\le d$. Start at a vertex $o$ maximizing $F_a$
and use the balls $B_r$ of graph radius $r$ about $o$. Set
$$
                   H_r(u)=\max_{a\in B_r}(F_a+ux_a).
$$
On $0\le u\le1$, $0\le H_r(u)-H_0(u)\le 2A$. Choose
$$
    \rho=d^{-1/10},\qquad T=\lfloor d^{3/5}\rfloor,\qquad
    \mathcal D=\{2^{-j}:\rho\le2^{-j}\le 2^{-12},\ j\in\mathbb Z\},
    \qquad J=|\mathcal D|\sim\frac{\ln d}{10\ln2}.
$$
Averaging over the $\lfloor T/J\rfloor$ successive increases
of radius by $J$ gives an $r$ with $r+J\le T$ and
$$
         \int_0^1(H_{r+J}(u)-H_r(u))\,du\ll AJ/T .
$$
The nonnegative difference is $2A$-Lipschitz and bounded by $2A$.
Its supremum is therefore $O(A\sqrt{J/T})=o(\rho^2)$ by integrating
over an interval on which it is at least half its maximum. Set
$H=H_{r+J}$. In particular
$$
                 H(u)-H_r(u)\le\rho^2
                             \qquad(0\le u\le1).                     \tag{4}
$$

## 3. The inverse function and its mass across scales

For each real $t$, let $\Theta(t)$ minimize
$$
                     H(u)+\tfrac12u^2-tu
                          \qquad(1/4\le u\le3/4).
$$
Strict convexity gives uniqueness. This is the inverse of the
increasing graph $u+\partial H(u)$, clamped to the indicated interval.
Here $\partial H(u)$ consists of the slopes between the left
and right derivatives. In particular $\Theta$ is nondecreasing
and $1$-Lipschitz. These facts follow directly from the two
optimality inequalities, or from monotonicity of the slopes
of $H$ including at the corners. It equals $1/4$ to the left
of $-A$ and $3/4$ to the right of $A+1$.
For $\delta\in\mathcal D$ put
$$
  w_\delta(t)=\frac1\delta\min\{\Theta(t+\delta)-\Theta(t),
                              \Theta(t)-\Theta(t-\delta)\},
       \qquad W(t)=\sum_{\delta\in\mathcal D}w_\delta(t).
$$
Thus $0\le W\le J$ and it is supported in $[-A,A+1]$.
We claim
$$
                  \int_{|t|\ge1/16} W(t)\,dt\ge J/4.                \tag{5}
$$

Let $f=\Theta'$ almost everywhere. We have $0\le f\le1$ and
$\int f=1/2$. Define
$$
      g_\delta(t)=\delta^{-1}\int_{t-\delta}^t f(s)\,ds,
                  \qquad \mathcal E(g)=\int g\ln g
$$
with $0\ln0=0$. The two terms in the minimum defining
$w_\delta(t)$ after division by $\delta$ are
$g_\delta(t)$ and $g_\delta(t+\delta)$. Their arithmetic mean is
$g_{2\delta}(t+\delta)$. For nonnegative $a,b$ the entropy gap
$$
     \frac{a\ln a+b\ln b}2-\frac{a+b}2\ln\frac{a+b}2
                     \ge\frac{(a-b)^2}{4(a+b)}
$$
holds with both sides zero for $a=b=0$. This follows by taking
two derivatives in $(a-b)/(a+b)$ at fixed positive $a+b$.
Integrating and using Cauchy–Schwarz with $\int(a+b)=1$ gives
$$
   \|g_\delta(\cdot+\delta)-g_\delta\|_1
                   \le 2\sqrt{\mathcal E(g_\delta)-
                                    \mathcal E(g_{2\delta})}.
$$
The integral of the minimum is $1/2$ minus half this norm.
Summing, Cauchy–Schwarz and telescoping therefore give
$$
      \int W\ge \frac J2-\sqrt{\frac J2\ln(4A+4)} .
$$
Indeed $\mathcal E(g_\delta)\le0$, and it is at least
$-\tfrac12\ln(4A+4)$ by Jensen since the support has length at
most $2A+2$. This also holds for twice the largest scale. As
$A=d^{1/1000}$ and $J\sim\ln d/(10\ln2)$, the square root is
less than $J/10$ for large $d$. Dropping $|t|<1/16$ costs at
most $J/8$, proving (5).

## 4. How many scales can one exchange cross?

Fix $|t|\ge1/16$ with $W(t)>0$. Then $\theta=\Theta(t)$ is
interior to $[1/4,3/4]$. Write $x_*=t-\theta\in\partial H(\theta)$
and for every $a\in B_{r+J}$ put
$$
    U_a=H(\theta)-F_a-\theta x_a,\qquad
    D_a=|x_a-x_*|,\qquad R_a=\max\{\rho,\sqrt{U_a},D_a\}.
$$
We first record the estimate
$$
          w_\delta(t)\le\frac{2U_a}{D_a\delta}
                              \quad(0<\delta\le D_a/2).              \tag{6}
$$
For $x_a>x_*$ use $v=\Theta(t+\delta)-\theta\ge0$. The left
derivative of $H$ at $\theta+v$ is at most
$t+\delta-(\theta+v)\le x_*+\delta$ by optimality, including
when $\Theta(t+\delta)=3/4$. Hence
$$
      H(\theta)+v x_a-U_a\le H(\theta+v)
                                 \le H(\theta)+v(x_*+\delta).
$$
This yields (6). For $x_a<x_*$ use $v=\theta-\Theta(t-\delta)$
and the right derivative at $\theta-v$, at least $x_*-\delta$.
Taking the minimum in $w_\delta$ allows either direction.

Choose a signed prime $dt'=\pm p$ with $|t'-t|\le\rho$.
It has $p/d\ge1/32$ for large $d$. At any current vertex $a$
with $D_a<2^{-10}$ take $j=d(t'-x_a)$. This is an integer in
$[1,d]$ because $|j/d-\theta|\le\rho+D_a$. For a response $a'$
write $k=|b_{a'}+j|$. Then $s_{a'}/s_a=k/p$. Define
$$
        L(k)=\frac{k^2-\sum_q q^2v_q(k)}{2d^2}\ge0,
$$
where $q$ runs over primes. Nonnegativity follows by iterating
$u^2+v^2\le u^2v^2$ for integers $u,v\ge2$.
By direct substitution,
$$
      F_{a'}-F_a=(j/d)(x_a-x_{a'})+L(k).
$$
As long as both vertices are in the larger ball this gives
$$
     U_{a'}\le U_a+(D_a+\rho)(D_a+D_{a'})-L(k)
                   \le 3R_a^2+2R_a D_{a'}.                         \tag{7}
$$

In particular the sum of $w_\delta(t)$ over the scales
$R_a<\delta\le R_{a'}$ is at most $24$. If $D_{a'}\le R_a$
then $R_{a'}\le\sqrt5 R_a$ by (7), so only two scales are
possible. Otherwise $U_{a'}\le5R_aD_{a'}$ and
$R_{a'}\le\sqrt5 D_{a'}$. For $\delta\le D_{a'}/2$ use (6)
to get $w_\delta(t)\le10R_a/\delta$, summing to at most $20$
over the dyadic scales larger than $R_a$. For larger $\delta$
there are at most three scales before $\sqrt5 D_{a'}$.

## 5. A common starting vertex for a prime interval

Let $a_0$ maximize $F_a+\theta x_a$ on $B_r$. We have
$U_{a_0}\le\rho^2$ by (4). The scales $\delta\le R_{a_0}$
have total weight at most $6$. Indeed if $D_{a_0}\le\rho$ there
is at most one such scale. Otherwise (6) contributes at most
$4\rho/D_{a_0}$ on $\delta\le D_{a_0}/2$, and at most two scales
remain. If $D_{a_0}\ge2^{-10}$ then **all** scales are at most
$D_{a_0}/2$ and $W(t)\le4096\rho$.

Suppose $W(t)>4096\rho$. Starting from this same $a_0$ for
each of the signed primes in Section 4, repeat the exchange up
to $J$ times, stopping on reaching $D_a\ge2^{-10}$. The graph
radius is at most $r+J$. If the stopping threshold is reached
after $n\le J$ exchanges then every scale above $R_{a_0}$ was
crossed on an increasing step, since the largest scale is
$2^{-12}$. It follows that $W(t)\le6+24n$. When $n=J$ this
inequality follows from $W(t)\le J$ as well.

The first $n-1$ exchanges decrease the $p$-valuation by one
each. Indeed their starting and ending positions both have
$D<2^{-10}$. With two
such small distances $0<|x_{a'}-x_a|<p/d$, so $p\nmid k$.
For the last exchange it suffices to check the case $n=1$, since
for $n\ge2$ we may simply count the first $n-1$ exchanges.
In the case $n=1$ suppose $p\mid k$. Then $k=vp$ for an integer
$v\ge2$, since both numerators have the same sign and $k=p$
would give identical pairs. Put $Z=|x_{a'}-x_a|=(v-1)p/d$.
As $\sum_q q^2v_q(v)\le v^2$,
$$
            L(k)\ge\frac{v^2p^2-p^2-v^2}{2d^2}
                                     \ge Z^2/4
$$
for large $d$. But the exact formula before (7) gives
$$
             U_{a'}\le\rho^2+(2^{-10}+\rho)Z-Z^2/4<0,
$$
since $Z\ge1/32$, a contradiction. Thus in all cases the number
of guaranteed decreases at the start is at least $\max(1,n-1)$.
Consequently
$$
              v_p(s_{a_0}/g)\ge W(t)/60 .                          \tag{8}
$$
Indeed $6+24n\le60\max(1,n-1)$ for every integer $n\ge1$.

## 6. Transferring the bounds and summing over primes

Partition the real line into cells of length $\eta=d^{-1/6}$.
For each cell meeting $|t|\ge1/16$ on which the supremum of $W$
there exceeds $4096\rho$, choose a maximizing $t$ there, using
closed cells for this choice. There are $O((A+1)/\eta)$ relevant
cells. Give each cell the weight $W(t)$ so obtained. Since the
loss from smaller suprema is $O((A+1)\rho)=o(1)$, (5) gives
$$
                     \sum_{\rm cells}\eta W(t)\gg J .
$$
For every signed prime with $\pm p/d$ in this cell we have
$|\pm p/d-t|\le\eta\le\rho$. Thus (8) applies at the same vertex
$a_0$ for every prime in the cell.

Choose one path of length at most $T$ from the root $o$ to this
$a_0$. Each edge changes valuations only at primes dividing one
of two integers at most $d^{1+1/1000}+d$. Each integer has at most
one prime factor $\ge d/32$ for large $d$. Hence (8) holds at
$o$ as well except for at most $2T$ primes in this cell.

Each cell corresponds in absolute value to an interval of length
$d^{5/6}$ with location between $d/32$ and $2d^{1+1/1000}$.
Its prime log weight is $\gg d^{5/6}$ uniformly by the
[short-interval prime estimate](short-prime-groups.md#2-short-interval-prime-averages).
For instance, sum the unscreened counts on intervals of length
comparable to the location raised to power $2/3$.
The exceptions cost only $O(T\ln d)=o(d^{5/6})$ per cell.
Use half-open cells in counting, so each prime occurs at most
twice from the two signs. We obtain
$$
             \ln(s_o/g)\gg d\sum_{\rm cells}\eta W(t)
                                   \gg dJ\gg d\ln d .
$$
This proves (3) and completes the proof.

## 7. Sparse exceptions determined by the numerator

The same proof allows a set of forbidden signed prime numerators
in (3), provided at each vertex it removes only
$o(d^{5/6}/\ln d)$ slots. The set of forbidden signed primes
must be the same at all vertices. For each cell, remove the
forbidden primes at its starting vertex $a_0$. All signed primes
in that cell occur there since $D_{a_0}<2^{-10}$. Every remaining
prime stays available in subsequent exchanges, which keep its
signed numerator fixed. The additional loss of prime log weight
per cell is $o(d^{5/6})$. This proves (3) and hence also (2) with
these exceptions to the second condition of (1).
