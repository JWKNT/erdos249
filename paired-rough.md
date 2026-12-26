# Removing small primes from the two proper-divisor lists

The [odd proper-divisor test](paired-one.md) allows two further reductions. In both, the sums at the two positions have their original signs and **all divisor multiplicities inside each sum are nonnegative integers**. The odd divisor $1$ is unnecessary except at $o(J)$ slots in every window.

* With a complete sieve through $.001\ln m$, all queried odd divisors have no prime factor through this cutoff. The same sharp maximum as in [the boundary theorem](paired-boundary.md) holds for the new signed residues, with the normalization below.
* With a truncated sieve, every queried argument is at most $4X/Y$ with $Y=J^{1/4-o(1)}$. In this version it is the **complementary** divisor that has no small prime factor. The mean absolute residue is at least a constant times $X/(Y\ln\ln m)$ unconditionally and at most a constant times that quantity under avoidance. Thus the scale of this mean is much smaller than $X$.

The second assertion concerns a new observable with a different boundary term. Neither bound proves that the required cancellation fails.

## 1. Common setup and transfer

Take $X=2^{m-1}$, $2m\le J\le m^{1.04}$ divisible by twelve, $B_J=2^{J+3}$, and $I_X=[.85X,.88X]\cap\mathbb Z$. The starts are **all** $n\equiv0\bmod4$ with $n,\ldots,n+J+2\in I_X$. Write
$$
 A=3n+J,\qquad G=3g,\qquad
 t_n=8^{n-1}(8^g-1)S,\qquad S=\sum_{a\ge1}\varphi(a)2^{-a}.
$$
Use a strict pair with the [gap restrictions](paired-gap-primes.md), including $G=o(X)$ and $D=2^{v_2(G)}\ge m^{1.08}$. We will prescribe extra divisibility in Section 2. This uses the [original two positions and odd pairing](paired-one.md#1-the-test). A hit means one of the [five full readings](five-weights.md) gives $3,4$ or $5$ at one of these times. As in the [single-start proof](paired-one.md#2-why-the-affine-terms-disappear), absence of a hit implies
$$
                       \|t_n\|\le (14/1024)8^{-J}.                 \tag{1}
$$

Write $\Delta f(a)=f(a+G)-f(a)$. For each construction we give $\Phi=\varphi+U$ and a positive integer $\Lambda=2^{o(J)}$ satisfying
$$
                \Lambda\sum_{i=-2}^{\infty}2^{-i-3}\Delta\Phi(3n+i)
                          \in\mathbb Z.                           \tag{2}
$$
Use the numerator, residue and real boundary
$$
 \begin{aligned}
 N_U(n)&=\sum_{i=-2}^{J}2^{J-i}\Delta U(3n+i),\\
 R_U(n)&=\frac1\Lambda\operatorname{rep}_{B_J}(\Lambda N_U(n)),\\
 T_U(n)&=-\sum_{h\ge1}2^{-h}\Delta U(A+h),
 \end{aligned}
$$
where $\operatorname{rep}_B$ takes values in $[-B/2,B/2)$. Both constructions have $0\le U(a)\ll a\ln m$ for all $a$. Thus $|T_U|\ll X\ln m=o(B_J/\Lambda)$.

The terms of $t_n$ preceding offset $-2$ are integral. Using (2) gives exactly
$$
                    B_Jt_n\equiv -R_U(n)+T_U(n)\pmod{B_J/\Lambda}.
                                                                    \tag{3}
$$
Here congruence means the difference is an integer multiple of the indicated real modulus. In particular **absence of a hit** gives
$$
                 |R_U(n)-T_U(n)|\le (14/1024)B_J8^{-J}.            \tag{4}
$$
Indeed the representative cannot wrap around when the right side of (1) is so small and $T_U=o(B_J/\Lambda)$. With the old boundary $T$ of [the earlier estimate](paired-boundary.md#1-the-constant-and-a-computable-upper-bound), the exact adjustment is
$$
             T_U-T=\sum_{h\ge1}2^{-h}(c_{J+h}-\Delta\Phi(A+h)),
 \qquad c_i=G\,\mathbf1_{i\ {\rm odd}}+(G/2)\,\mathbf1_{i\ {\rm even}}.
$$
On the starts eligible there, $R_U-(T_U-T)$ agrees with the earlier $R$ modulo $B_J/\Lambda$ by subtracting the two congruences. The adjustment need not be small in the second construction.

For a fixed positive multiple $r$ of twelve and two eligible starts $n,n+r/3$, let $T_{U,r}$ denote the truncation of $T_U$ at $h=r$. Shifting the numerator shows
$$
 R_U(n+r/3)\equiv 2^r(R_U(n)-T_{U,r}(n))\pmod{B_J/\Lambda}.
$$
The dropped terms after multiplication by $2^r$ are multiples of $B_J$. Since $|T_{U,r}|=o(B_J/(2^r\Lambda))$, this gives the unconditional estimate
$$
         |R_U(n)|+2^{-r}|R_U(n+r/3)|\ge |T_{U,r}(n)|.            \tag{5}
$$

## 2. A complete sieve with the original sharp maximum

Let $\sqrt{\ln m}\le y\le .001\ln m$, with the endpoints interpreted for sufficiently large $m$, and write
$$
 W=\prod_{p\le y}p,\qquad F_y(a)=\prod_{p\le y,\ p\mid a}(1-1/p).
$$
The products here and below use primes. We can impose
$$
 Q=3Q_X\,2^{\lceil1.08\log_2 m\rceil}
         \prod_{2<p\le y}p^{\lceil\log_p y\rceil}\ \mid\ G,\qquad
 Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor).
$$
Indeed the additional product costs at most $2\pi(y)\ln y\le(2+o(1))y$ in natural logarithms. Hence $Q\le(\ln X)^{1.10}$, as allowed by the [gap construction](paired-gap-primes.md). One can impose this at the largest cutoff once and use the same gap throughout.

Write $a=d_a r_a$ with $d_a$ the part supported on primes through $y$. Use
$$
 \Phi(a)=aF_y(a),\qquad
 U(a)=\varphi(d_a)\sum_{\substack{f\mid r_a\\ f<r_a}}\varphi(f),
                      \qquad \Lambda=2^W-1.
$$
The identity $\Phi=\varphi+U$ follows from $\sum_{f\mid r_a}\varphi(f)=r_a$. Since $W\mid G$, the increment $\Delta\Phi(a)=GF_y(a)$ is an integer periodic in $a$ with period $W$. The geometric sum over each period proves (2). Also $W=m^{.001+o(1)}$ or smaller, so $\log_2\Lambda=o(m)$.

At all offsets where $d_a=d_{a+G}$ the term $f=1$ cancels, provided $r_a,r_{a+G}>1$. Equality of the smooth parts holds whenever no $p^{v_p(G)}$ with $p\le y$ divides $a$. The exceptions in any window have count
$$
       O\left(1+J/D+\pi(y)+J\pi(y)/y\right)=o(J).
$$
At the other slots $d_a\mid G$ and $a,a+G>G$, so both rough parts do exceed one. At exceptional slots the contribution of $f=1$ only needs the small prime powers, including a check whether the proper-divisor condition permits it. All remaining evaluations have $1<f<r_a$ or $1<f<r_{a+G}$ with no prime factor through $y$. Each such $f$ is at most $4X/y$ because its complementary divisor in the rough part exceeds $y$.

For the constant $C$ of [the boundary theorem](paired-boundary.md#1-the-constant-and-a-computable-upper-bound), this gives
$$
 \begin{aligned}
        \max_n |R_U(n)|/X&\ge 2.64 C-o(1) &&\text{unconditionally},\\
        \max_n |R_U(n)|/X&\le 2.64 C+o(1) &&\text{under avoidance}.
 \end{aligned}                                                    \tag{6}
$$
Indeed $T_U-T=O(G)=o(X)$, also for truncations at any fixed $r$. The upper bound follows from (4) and the bound for $T$ there, which uses only $12\mid A,A+G$. For the lower bound use the [construction of large truncated boundaries](paired-boundary.md#3-making-the-boundary-sum-large) with the same gap and a sufficiently large fixed $r$. It gives $X^{1-o(1)}$ eligible pairs of starts with $T_r(n)/X\ge 2.64 C-O(\epsilon)$ for any fixed small $\epsilon>0$, taking $2^{-r}<\epsilon$. Apply (5), losing at most a factor $1+2^{-r}$ in passing to the larger residue. Each start can be used at most twice. This proves (6), with $X^{1-o(1)}$ witnesses for any fixed loss.

## 3. A nonnegative truncated sieve

Now take $y=\sqrt{\ln m}$ and use the same notation $W$. Set
$$
              Y=\left\lfloor J^{1/4}/W\right\rfloor
                   =J^{1/4-o(1)},\qquad L=WY^2 .
$$
We construct nonnegative integer weights $C(r)$ with
$$
       C(1)=1,\qquad C(r)=0\quad
           \text{if }1<r\le Y\text{ or }(r,W)>1.
$$

First expand $\prod_{y<p\le Y}(1-\mathbf1_{p\mid r})$ in order of decreasing primes. Equivalently use a tree whose node with selected primes $p_1>\cdots>p_k$ contributes
$(-1)^k\mathbf1_{p_1\cdots p_k\mid r}$. Its descendants append further smaller primes, and the empty node contributes one. Delete the entire subtree at the first node of odd depth on any branch where the product exceeds $Y$. Each deleted subtree has original total
$$
             -\mathbf1_{p_1\cdots p_k\mid r}
                          \prod_{y<p<p_k}(1-\mathbf1_{p\mid r})\le0.
$$
The retained sum is nonnegative. Its coefficient at a product $d$ is either $\mu(d)$ or zero, and every retained product is at most $Y^2$. Indeed an odd-depth product retained is at most $Y$, and an even-depth product appends one prime to such a product, apart from the root.

Multiply the retained sum by $\mathbf1_{(r,W)=1}$, obtaining $C(r)$. This proves the two vanishing claims since no product dividing $r\le Y$ was deleted. Expanding the extra factor gives
$$
          C(r)=\sum_{d\mid r} c_d,\qquad c_d\in\{0,\mu(d)\},
          \qquad c_d=0\quad(d>L).
$$
Each product occurs uniquely because the two prime ranges are disjoint. Use
$$
 \begin{aligned}
     \Phi(a)&=\sum_{d\mid a} c_d\,a/d,\\
     U(a)&=\sum_{\substack{r\mid a\\r>Y}}C(r)\varphi(a/r),\\
     \Lambda&=\prod_{d\le L}(2^d-1)^2 .
 \end{aligned}                                                     \tag{7}
$$
Expanding $a/d$ by the divisor identity gives $\Phi(a)=\sum_{r\mid a}C(r)\varphi(a/r)=\varphi(a)+U(a)$. Also $0\le U(a)\le a(1+\ln L)$. The multiplier costs at most $L(L+1)=o(J)$ bits on the logarithmic scale. For (2), each term $a/d$ at multiples of $d$ has a first contributing offset $i_0$ with $1\le i_0+3\le d$, then a progression of values $b,b+1,\ldots$. Its weighted sum is
$$
           2^{-i_0-3}\left(\frac{b\,2^d}{2^d-1}
                              +\frac{2^d}{(2^d-1)^2}\right).
$$
This denominator divides $(2^d-1)^2$. Apply this separately to both starts.

The coefficients $C(r)$ used in $U$ are nonnegative, and now all arguments $a/r$ in the numerator are at most $4X/Y$. Since $r$ is odd, the only even factor needed is the explicit $\varphi(2^{v_2(a)})$. The odd part of $a/r$ is a proper divisor of the odd part of $a$. It can equal one with nonzero weight only if the odd part of $a$ is coprime to $W$. In each window the number of such slots is at most
$$
           (J+3)\prod_{2<p\le y}(1-1/p)+O(2^{\pi(y)})=o(J)
$$
by inclusion-exclusion and Mertens' estimate. This time the odd divisors queried need not be rough. Their complementary factors $r$ are rough.

## 4. The scale of the new mean

Let $\mathbb E_n$ denote uniform averaging over the starts in Section 1. With (7) we claim
$$
 \begin{aligned}
 \mathbb E_n |R_U(n)|&\gg \frac{X}{Y\ln\ln m} &&\text{unconditionally},\\
 \mathbb E_n |R_U(n)|&\ll \frac{X}{Y\ln\ln m} &&\text{under avoidance}.
 \end{aligned}                                                    \tag{8}
$$

For the upper bound we first need
$$
             \sum_{r>Y}\frac{C(r)}{r^2}\ll\frac1{Y\ln y}.           \tag{9}
$$
The left side is $\zeta(2)\sum_d c_d/d^2-1$. In the latter sum factor out the complete small-prime product $\prod_{p\le y}(1-p^{-2})$. The remaining sum agrees with $\sum_{(d,W)=1}\mu(d)/d^2$ through $Y$, and each coefficient differs by at most one beyond $Y$. For $t\ge Y$, inclusion-exclusion counts at most
$t\prod_{p\le y}(1-1/p)+O(2^{\pi(y)})\ll t/\ln y$
integers coprime to $W$ through $t$. Dyadic summation gives (9).

For $1\le h\le m$, take $a=A+h$ or $A+G+h$. Since $A$ runs with step twelve and $(r,12)=1$ for all contributing $r$, (7) gives
$$
 \mathbb E_n U(a)\ll
       \sum_{Y<r\le4X} C(r)\frac Xr\left(\frac1r+\frac1X\right)
           \ll\frac X{Y\ln y}.
$$
Here $C(r)\le\tau(r)$, where $\tau$ counts divisors, so $\sum_{r\le4X} C(r)/r\ll(\ln X)^2$ by expanding $\tau$. The later $h$ cost $O(X\ln m\,2^{-m})$ in the weighted tail. Thus $\mathbb E_n|T_U(n)|\ll X/(Y\ln y)$. Since $\ln y=\tfrac12\ln\ln m$, (4) proves the upper bound.

### Isolating a positive contribution

For the lower bound put $z=(\ln m)^4$. There is a set $\mathcal D$ of $\gg Y/\ln z$ squarefree integers $d\in(Y,2Y]$ such that
$$
 \Omega(d)\ \text{is odd},\qquad p\mid d\ \Longrightarrow\
       p>z,\quad p\nmid\prod_{e=0}^{11}(G+e).                   \tag{10}
$$
Here $\Omega$ counts prime factors with multiplicity. To prove this, call a prime allowed if it satisfies the two conditions in (10). Among $z<p\le Y^{1/100}$ the reciprocal sum of allowed primes is
$\ln\ln Y-\ln\ln z+O(1)$ by Mertens' theorem and the [gap estimate](paired-gap-primes.md). The sum of $1/u$ over squarefree products of these primes is therefore $\asymp\ln Y/\ln z$. At least half this weight has even $\Omega(u)$, by expanding $\prod_p(1-1/p)>0$. Under the weights $1/u$ the mean of $\ln u$ is at most
$$
                   \sum_{p\le Y^{1/100}}\frac{\ln p}{p}
                           \le (.01+o(1))\ln Y
$$
by partial summation and the prime number theorem. Thus the even products $u\le Y^{1/4}$ retain a fixed positive fraction. For each take $d=uP$ with an allowed prime $Y/u<P\le2Y/u$. There are $\gg Y/(u\ln Y)$ choices by the prime number theorem, since the [gap estimate](paired-gap-primes.md) removes only $O(\ln m)$ primes in this range. The largest prime recovers $P$ uniquely. This proves (10).

For each $d$ in (10), $C(d)=1$. All proper divisors of $d$ are at most $Y$, so their coefficients are the full Möbius coefficients. The coefficient at $d$ itself is zero, either because of a prime above $Y$ or by the odd-depth deletion. Thus $C(d)=-\mu(d)=1$.

Restrict temporarily to the event $\mathcal E$ that some $d\in\mathcal D$ divides $A+1$. In the lower window we have
$$
 \mathbb E_n\big[\mathbf1_{\mathcal E}U(A+1)\big]
       \ge\sum_{d\in\mathcal D}\mathbb E_n
                  \big[\mathbf1_{d\mid A+1}\varphi((A+1)/d)\big]
       \gg X\sum_{d\in\mathcal D}d^{-2}
       \gg \frac X{Y\ln z}.                                    \tag{11}
$$
Indeed the conditional quotient runs in a progression of step twelve, coprime to six, of length $\asymp X/d$. Its mean totient ratio is bounded below by a fixed positive constant. Use $\varphi(v)/v\ge1-\sum_{p\mid v}1/p$, the bound $\sum_{j\ge2}j^{-2}<1$, and a rounding loss $O(d\ln X/X)$. A slot with many such divisors contributes each of them, so the inequality requires no bound for overlap.

For $1\le h\le12$, an upper slot $A+G+h$ divisible by $r$ on $d\mid A+1$ must have $(r,d)=1$ by (10). Thus
$$
 \begin{aligned}
 \mathbb E_n[\mathbf1_{\mathcal E}U(A+G+h)]
 &\ll\sum_{d\in\mathcal D}\sum_{Y<r\le4X}
       C(r)\frac Xr\left(\frac1{dr}+\frac1X\right)\\
 &\ll\frac X{Y\ln y}\sum_{d\in\mathcal D}\frac1d
                       +O(Y(\ln X)^2)
       =o\left(\frac X{Y\ln z}\right).
 \end{aligned}
$$
Indeed the sum of $1/d$ is $O(1/\ln z)$ since even the integers in $(Y,2Y]$ free of primes through $z$ have count $O(Y/\ln z)$ by the elementary sieve bound below. Also $\ln z=8\ln y$. Apply all these estimates on the interval shortened by four at the right end, so both starts in (5) are available. By nonnegativity, (11) with weight $1/2$ dominates the upper slots, giving $\mathbb E |T_{U,12}|\gg X/(Y\ln z)$ there. Summing (5) proves (8).

For the elementary sieve bound just used it suffices to sieve up to $z_0=\sqrt{\ln m}$ instead of $z$. This gives
$O(Y/\ln z_0+2^{\pi(z_0)})=O(Y/\ln z)$
since $\ln z=8\ln z_0$.

The two bounds in (8) leave a concrete open step. For example an unbounded ratio of $\mathbb E_n|R_U(n)|$ to $X/(Y\ln\ln m)$ on any sequence of scales would give hits and hence irrationality. The smaller mean threshold does not by itself prove that the actual signed residues exceed it.
