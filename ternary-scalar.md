# Height one on linear support is equivalent to irrationality for the weighted equation

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$ and $a_n=\varphi(n)/2$ for $n\ge3$.
Put $B=K+3$ and $F_j(y)=\sum_n y_n a_{n+j}$. The single weighted
equation is
$$
 W_K(y)=\sum_{j=1}^K2^{K-j}F_j(y)=0.
$$
The individual $F_j$ need not vanish. This is the weighted version of
[the odd pairing problem](parity.md), with **no free shift**.

**Theorem.** For some absolute constant $C$ the following are equivalent.

1. $S$ is irrational.
2. At unbounded depths $K$ divisible by four but not by three, there are
   $y_n\in\{-1,0,1\}$ supported on $K+3\le n\le CK$ with
   $$F_0(y)\text{ odd},\qquad W_K(y)=0.$$

More precisely, each sufficiently large denominator $q$ of a reduced
fraction $p/q$ with $|S-p/q|<1/q^2$ gives such a witness at the
largest allowed $K\le(\log_2 q)/2$. Its weighted cost is $O(K^2)$.
The construction uses the totient laws at two and three to obtain
two independent integer adjustments by changing signed binary digits.
It does not show that the approximating fractions with unbounded
denominators exist, or settle the stronger simultaneous cancellations.

## 1. Two-dimensional subset sums

Let $K$ be as above, $H=K/2$, and $Y\ge1000K$ a sufficiently large
integer. Use the index set $\mathcal M$ consisting of

* odd integers $m$ in $[dY,1.1dY]$ for $d=1,3$,
* even integers $m$ in $[dY,1.1dY]$ for $d=2,6$.

The pairs $\{m-1,m\}$ are disjoint. Put $v_m=(a_m,a_{m+K})$.

**Lemma.** For some absolute $c>0$, for every assignment of signs
$\epsilon_m\in\{-1,1\}$, the subset sums of $b_m=-\epsilon_m v_m$
contain every integer point of the Euclidean ball
$$
 \left|z-\tfrac12\sum_{m\in\mathcal M}b_m\right|\le cY^2.
 \tag{1}
$$

### 1.1. Multiplicativity separates the two coordinates

Write $|x|_*$ for either absolute value or distance to the nearest
integer, using one convention throughout a calculation. For
$L_m=\alpha a_m+\gamma a_{m+K}$ we claim
$$
 \sum_{\substack{1.04Y\le n\le1.06Y\\ n\text{ odd}}}
 (|\alpha a_n|_*^2+|\gamma a_n|_*^2)
 \ll \sum_{m\in\mathcal M}|L_m|_*^2 .
 \tag{2}
$$
At odd $n$, $n+H$ is odd as well. Since $a_{2n}=a_n$ for odd $n$,
$$
 L_{2(n+H)}-L_n=\alpha(a_{n+H}-a_n),\qquad
 L_{n-H}-L_{2(n-H)}=\gamma(a_{n+H}-a_n).
$$
Denote $\theta(a_{n+H}-a_n)$ by $D_n$ with $\theta=\alpha$ or
$\gamma$. For $h(n)=2+\mathbf1_{3\mid n}$ we have $a_{3n}=h(n)a_n$.
Thus
$$
 (h(n+H)-h(n))\theta a_n
 =D_{3n}+D_{3n+H}+D_{3n+2H}-h(n+H)D_n .
$$
The multiplier on the left is $1$ or $-1$ in two residue classes
modulo three, since $3\nmid H$. In the remaining class use the identity
at $n+H$ and subtract $D_n$. All indices of $L$ needed here lie in
$\mathcal M$ by the margins and $H\le Y/2000$. Each is used a bounded
number of times since each index is one of a fixed list of affine
functions with nonzero slope. The triangle inequality and
$|jx|_*\le |j||x|_*$ for integral $j$ prove (2).

In the real version of (2) the sum of $a_n^2$ over the odd interval
is $\gg Y^3$. Indeed the mean of $1-\varphi(n)/n$ there is at most
$\sum_{p\ge3}1/p^2+O(\log Y/Y)<1/2$ for large $Y$, by counting the
multiples of each odd prime and using the product formula. Thus for
$G=\sum_m b_m b_m^{\mathsf T}$ we have
$$
 c_1 Y^3 I\le G\le c_2 Y^3 I.
 \tag{3}
$$

### 1.2. The only small Fourier frequencies are near zero

Use $\|x\|$ for distance to the nearest integer and
$\xi=(\alpha,\gamma)\in[-1/2,1/2]^2$. We claim that
$$
 \mathcal E(\xi)=\sum_m\|\xi\cdot b_m\|^2\le\log^2 Y
 \quad\Longrightarrow\quad
 |\xi|\ll Y^{-3/2}\log Y .
 \tag{4}
$$

First apply (2) to either coordinate $\theta$ and restrict its left
side to primes $p$ in the indicated interval, where $a_p=(p-1)/2$.
The prime number theorem gives $\gg Y/\log Y$ such primes. For at
least a fixed positive fraction we have
$$
 \|\theta u\|\le\eta=Y^{-1/2}\log^2Y,\qquad u=(p-1)/2,
$$
since the number of exceptions is $O(\log^2Y/\eta^2)$.
Two such integers $u$ differ by some $1\le h\ll\log Y$. Thus
$\theta=b/h+\delta$ with $|h\delta|\le2\eta$. Reduce the fraction,
still denoting the denominator by $h$.

If $\delta\ne0$, each of the good $u$ satisfies
$\|h\delta u\|\le h\eta$. Counting all integers $u$ up to $Y$
in these intervals gives at most
$$
 O\big((Y|h\delta|+1)(1+\eta/|\delta|)\big)
 =O(Yh\eta+1+\eta/|\delta|).
$$
Indeed there are $O(Y|h\delta|+1)$ possible nearest integers and each
interval has length $2\eta/|\delta|$. It follows that
$|\delta|\ll \eta\log Y/Y$. This bound also holds if $\delta=0$.

If $h>1$, take primes $p\equiv-1\pmod{2h}$ in the same interval.
There are $\gg Y/\log^2 Y$ uniformly by the Siegel–Walfisz theorem,
for example [Thorner and Zaman, Theorem 1.1 with (1.6)](https://arxiv.org/pdf/2108.10878v2#page=2)
at modulus $2h\ll\log Y$. For these primes $u\equiv-1\pmod h$, so
$\|\theta u\|\ge1/h-Y|\delta|\ge1/(2h)$ for large $Y$. This
contradicts (2). Hence $h=1$, giving
$|\theta|\ll Y^{-3/2}\log^3Y$ in the chosen fundamental domain.
Now $|\xi\cdot b_m|<1/2$ for all $m$. The energy equals
$\xi^{\mathsf T}G\xi$, and (3) proves (4).

### 1.3. Exact integer adjustment

For a target $z$ in (1) set $d=z-\tfrac12\sum_m b_m$ and
$$
 p_m=1/2+b_m^{\mathsf T}G^{-1}d.
$$
By (3) these numbers lie in $[1/4,3/4]$ for sufficiently small absolute
$c$, and $\sum_m p_m b_m=z$. Let $X_m$ be independent Bernoulli
variables with these probabilities. The probability of hitting $z$
is the integral on $[-1/2,1/2]^2$ of
$$
 \prod_m \mathbb E\,e((X_m-p_m)\xi\cdot b_m),
 \qquad e(t)=\exp(2\pi i t),
$$
by orthogonality, since $z$ is integral. Its absolute value as an
integrand is at most $\exp(-c_3\mathcal E(\xi))$ for some $c_3>0$,
by the identity $|1-p+pe(t)|^2=1-4p(1-p)\sin^2(\pi t)$.
The part with $\mathcal E>\log^2 Y$ is $o(Y^{-3})$.

On the remaining set (4) and Taylor expansion give the product as
$$
 \exp\left(-2\pi^2\sum_m p_m(1-p_m)(\xi\cdot b_m)^2
       +O(Y^{-1/2}\log^3Y)\right).
$$
Indeed each scalar argument is $O(Y^{-1/2}\log Y)$, so the sum of
absolute cubic errors has the displayed bound. The real part is
nonnegative throughout this set and bounded below by an absolute
positive constant on $|\xi|\le c_4 Y^{-3/2}$ by (3). This gives a
positive probability $\gg Y^{-3}$ and proves the lemma.

## 2. A choice of signed digits with two exact corrections

Write
$$
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 z_n=\tfrac12(a_n+s_n)\equiv 2^{n-2}S\pmod1
 \qquad(n\ge4).
$$
The congruence follows by dropping the earlier terms, including the
even totient at $n-1$. We have $s_n\le(n+2)/2$ and
$$
 W_K(y)=2^K\sum_n y_n s_n-\sum_n y_n s_{n+K}.
 \tag{5}
$$

Choose $Y=C_5 K$ with a sufficiently large fixed integer $C_5$.
For $m\in\mathcal M$, set the two digits at $n=m-1,m$ to
$(\epsilon_m,0)$. Choose their signs so that
$$
 \left|\sum_{m\in\mathcal M}\epsilon_m
   \left((s_{m-1},s_{m-1+K})-\tfrac12 v_m\right)\right|\ll Y .
 \tag{6}
$$
Each vector has length $O(Y)$. Start all coefficients at zero in
$[-1,1]$ and move along any real dependence among the interior vectors
until another coefficient reaches an endpoint, keeping the sum zero.
At most two interior coefficients remain when no dependence is left.
Rounding these proves (6).

We also have free digits $0,1$ starting at $B$ in a block of length
$L\le 3K$, disjoint from all the pairs. Suppose they can be set so that
the combined vector $y$, zero elsewhere, satisfies
$$
 2\sum_n y_n z_n=2k+1+\tau,\qquad |\tau|\ll 2^{-K}
 \tag{7}
$$
for some integer $k$. The implied constant can be any fixed absolute
constant. The choice of these digits is justified in Section 3.

Set the integer targets
$$
 x=F_0(y)-(2k+1),\qquad z=W_K(y)+2^K x.
$$
By (5) and (7),
$$
 (x,z)=-\sum_n y_n(s_n,s_{n+K})+(\tau,2^K\tau).
$$
The distance from this target to $-\tfrac12\sum_m\epsilon_m v_m$
is $O(Y+K^2)$ by (6) and the trivial bound on the $L$ low digits.
The constants here are independent of $C_5$. Thus (1) applies by
choosing $C_5$ sufficiently large.

Take a subset from the lemma and set $u_{m-1}=-\epsilon_m$ for the
selected $m$, zero elsewhere. Then
$F_1(u)=x$, $F_{K+1}(u)=z$. Write $(Du)_{n+1}=u_n$ for forward
translation of the indices. Replace $y$ by
$$
 y'=y+2u-Du .
$$
Each selected pair changes from $(\epsilon_m,0)$ to
$(-\epsilon_m,\epsilon_m)$, so every digit is still ternary. Finally
$$
 W_K(y')=W_K(y)+2^K F_1(u)-F_{K+1}(u)=0,\qquad
 F_0(y')=F_0(y)+2F_0(u)-x\equiv1\pmod2 .
$$
The support lies between $B$ and $7Y$. Notice that the adjustment
preserves $\sum_n2^ny_n$. It uses the freedom to represent the same
integer with different signed digits.

## 3. Approximating the half-integer and the converse

Let $p/q$ be as in the theorem, with $q$ large and $K$ the specified
depth. The gaps between permitted depths are at most eight, hence
$2^{2K}\le q<2^{2K+16}$. The first $L=\lceil\log_2 q\rceil\le3K$
digits starting at $B$ can realize any integer $0\le U<q$ via
$U=\sum_{i=0}^{L-1}2^i y_{B+i}$. They add $2^{K+1}U S$ modulo
one to $\sum_n y_n z_n$. The values $2^{K+1}U p/q$ fill a grid
of spacing $\gcd(2^{K+1},q)/q\le2^{K+1}/q$ modulo one. Replacing
$p/q$ by $S$ moves each point by at most $2^{K+1}/q$. Thus **after**
the signs in (6) are fixed, one can reach the half-integer modulo one
with error $O(2^K/q)=O(2^{-K})$. This proves (7).

If $S$ is irrational there are such fractions with unbounded
denominators by the elementary pigeonhole approximation theorem.
Indeed among the first $Q+1$ multiples modulo one two fall in the
same interval of length $1/Q$, giving $1\le q\le Q$ with error
$|S-p/q|<1/(qQ)$. Reduction preserves the required inequality and
bounded denominators could not give errors tending to zero.

Conversely suppose $S$ is rational with odd denominator part $b$.
For large $K$, $b\sum y_n z_n$ is congruent to $b\sum y_n 2^{n-2}S$
modulo one and hence integral. If $F_0(y)$ is odd then $b\sum y_n s_n$
is an odd integer. But $W_K(y)=0$ gives
$$
 \left|b\sum y_n s_n\right|
 = b2^{-K}\left|\sum y_n s_{n+K}\right|
 \ll_C b K^2 2^{-K}<1
$$
for any ternary witness on the stated interval at large $K$.
This contradiction proves the equivalence.

## 4. Only $K$ free digits are needed at unbounded depths

Here is a sharper version of the approximation step, useful when
the adjustment pairs occupy thin bands. Let $\mathcal K$ be any
unbounded sequence of positive integers with bounded successive gaps.
If $S$ is irrational, then for infinitely many $K\in\mathcal K$
the points
$$
 \{2^{K+1} US\bmod1:0\le U<2^K\}
$$
come within $O(K2^{-K})$ of **every** point of the circle.

Indeed write $x_K=2^{K+1}S$. Choose a reduced fraction $p_K/q_K$
with $1\le q_K\le2^K$ and
$|q_K x_K-p_K|<2^{-K}$ by pigeonhole. If $q_K\ge2^K/K$, the
grid modulo $q_K$ and this estimate prove the assertion, by using
$U<q_K$. Suppose instead that $q_K<2^K/K$ eventually along the
sequence. For successive $K,K'=K+h$, the integer
$$
 |2^h p_K q_{K'}-p_{K'}q_K|
 < 2^{h-K}q_{K'}+2^{-K'}q_K=o(1)
$$
must vanish. Thus $p_K/(2^{K+1}q_K)$ is eventually constant along
the sequence and converges to $S$, a contradiction.

Use this grid after fixing the higher digits as in Section 2. Then
(7) holds with $|\tau|=O(K2^{-K})$, costing $O(K)$ at the second
target. Moreover we can arrange for the free digits to contribute
only $O(K^{3/2})$ to the two-dimensional target by using **signed**
digits and at most one additional position. Scan the $K$ ordinary
bits of $U$ from low to high with incoming carry zero or one, initially
zero. If the bit plus carry is even take signed digit zero. Otherwise
take $1$ or $-1$ with equal probabilities. The outgoing carry is
$(\text{bit}+\text{carry}-\text{digit})/2$. Append the final carry.
This still represents $U$. Each of the first $K$ signed digits has
conditional mean zero given the previous choices. Consequently the
expected squared norm of their contribution to
$\sum y_n(s_n,s_{n+K})$ is $O(K^3)$ by orthogonality. Some choice
has norm $O(K^{3/2})$, and the extra digit costs $O(K)$.

Thus the construction works whenever the pairs are disjoint from
$[B,B+K]$, end at $O(K)$, and have the subset sum conclusion (1)
with radius $cK^2$ for some fixed $c>0$. The depth progression may
be any fixed bounded-gap sequence on which that conclusion holds.
