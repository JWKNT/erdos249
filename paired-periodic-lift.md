# A forced half-turn with Möbius arguments below the square root

Reduce the identity function modulo a power of two before taking its convolution with the Möbius function. One part of the resulting split of the totient can be forced to vanish at chosen slots. The other counts reduced residues in a short initial interval. A second use of Möbius inversion computes this count with arguments smaller than $\sqrt X$ by an exponential in $\sqrt{\ln X}$.

## 1. The result

Keep the [strict odd pair](paired-disjoint.md#1-the-statistic), with $G=3g$, $Q_X\mid g$, $4\mid g$, $m^{1.08}\le G\le .075X$. Let $m=\lfloor\log_2 X\rfloor+1$ and
$$
 0<c<\sqrt{.4736/2}=.48662\ldots,\qquad
 k_0=\lfloor c\sqrt m\rfloor,\quad s=\lceil m^{1/4}\rceil,
 \quad K=k_0+s .
$$
For large integer $X$ there are at least $X^{1-c^2-o(1)}$ distinct $t=3n-3+j$ with $4\mid n$, $.852X\le n\le .878X$ and $0\le j\le11$, selected by the construction below. For each such $t$ the construction specifies an integer $k$ with
$$
 k_0< k\le K,\qquad B=2^k,\qquad z=t+k,\qquad L=m-k+2s.
$$
Define
$$
 u_B(a)=\#\{1\le v\le a/B:(v,a)=1\},\qquad
 R=\sum_{h=1}^L 2^{-h}\big(u_B(z+G+h)-u_B(z+h)\big).
$$

**Unconditionally**, for $S=\sum_{a\ge1}\varphi(a)2^{-a}$,
$$
       2^t(2^G-1)S\equiv \tfrac12+R+O(2^{-s})\pmod1 .           \tag{1}
$$
All the Möbius evaluations for $R$ have arguments through
$$
       Y=\lceil\sqrt{4X/B}\rceil
            \ll \sqrt X\,2^{-c\sqrt m/2}.                       \tag{2}
$$
The divisor tests themselves still involve the large inputs. Except for the explicit unit $\mu(1)=1$, all Möbius values in the computation are at nontrivial proper divisors of the slot being read. The bound concerns the calculation of $R$ once a pair and start are given. It does not bound the arguments used to verify the original pair or to check the forbidden outputs.

**Under rationality**, $\|R\|=1/2+O(2^{-s})$ on every selected trial. Indeed $2^t(2^G-1)S$ is eventually integral by the prescribed divisor in $g$. Here $\|\cdot\|$ denotes distance to the nearest integer. Even [nine-time avoidance](paired-disjoint.md#4-what-avoidance-requires) at $n,\ldots,n+8$ requires
$$
 \|R\|\ge \tfrac12-2^{11}(14/1024)8^{-6}-O(2^{-s})>.4998
$$
eventually. This keeps both unit signs of the original physical pair and its odd pairing at the original depth. We do not know how to prove a violation at unbounded scales.

## 2. The two divisor identities

Write $[a]_B$ for the least nonnegative residue. Put
$$
 b_B(a)=\sum_{d\mid a}\mu(d)[a/d]_B .
$$
By inclusion-exclusion for the count of coprime integers,
$$
 u_B(a)=\sum_{d\mid a}\mu(d)\lfloor a/(Bd)\rfloor,
 \qquad \varphi(a)=b_B(a)+B u_B(a).                            \tag{3}
$$
We have $|b_B(a)|\le B\tau(a)$, where $\tau$ counts divisors. If $a$ has any prime factor $p\equiv1\bmod B$, then $b_B(a)=0$. Pair the squarefree divisors not containing $p$ with those obtained by adjoining $p$. The two residues coincide, even when $p^2\mid a$.

For $BY<a\le BY^2$ we have the shorter formula
$$
 u_B(a)=\sum_{\substack{d\mid a\\d\le Y}}\mu(d)
 \left(\left\lfloor\frac{a}{Bd}\right\rfloor-
       \sum_{\substack{e\mid a/d\\e\le BY}}u_B(e)\right).        \tag{4}
$$
In fact $\sum_{e\mid v}u_B(e)=\lfloor v/B\rfloor$ by (3). Each remaining $e>BY$ forces $a/e<Y$, so its coefficient is the full sum $\sum_{d\mid a/e}\mu(d)$, leaving only $e=a$. The inner $u_B(e)$ in (4) uses just $d\le e/B\le Y$ in (3). Since $BY=o(X)$ and $BY^2\ge4X$, (4) applies throughout both lists. The cutoff in (2) uses the vanishing of $u_B(e)$ for $e<B$, in addition to the usual [small-divisor inversion](mobius-digit.md#4-a-calculation-with-short-windows).

The cutoff compares formulas using at most **two** Möbius factors. It is not a computational lower bound. More generally let $r\ge1$, $Y_r=\lceil(4X/B)^{1/r}\rceil$, $M=\mu\mathbf1_{[1,Y_r]}$, and let $\mathbf1,\epsilon$ denote the constant one and the convolution identity. With $F(a)=\lfloor a/B\rfloor$, expand the Dirichlet convolution
$$
 (\epsilon-\mathbf1*M)^{*r}*u_B .
$$
It vanishes through $4X$ because the first factor before taking powers vanishes through $Y_r$ and $u_B$ vanishes below $B$. Using $\mathbf1*u_B=F$ gives, on that range,
$$
 u_B=\sum_{j=1}^r(-1)^{j-1}\binom rj
              M^{*j}*\mathbf1^{*(j-1)}*F .
$$
The same formula with $B=1$ applies to $\varphi$ directly, with cutoff $\lceil(4X)^{1/r}\rceil$. Thus the gain at fixed $r$ is a factor of order $B^{1/r}$ in the argument, while the unrestricted divisor sums remain.

## 3. Choosing the starts

Choose a fixed $\alpha>1/.4736$ with $\alpha c^2<1/2$. Work with $z\in[2.58X,2.60X]$ and prescribe distinct odd prime divisors of the following arguments. An exponent in the table is a lower bound for $v_2(p-1)$ except at $z$, where it is exact.

| Argument | Exponent |
|---|---:|
| $z$ | $k_0$ |
| $z+G$ | $K$ |
| $z-d,z+G-d$ for $1\le d<K$ | $K-d$ |
| $z+h,z+G+h$ for $1\le h\le2s$ | $K$ |

The offsets are distinct since $G\ge m^{1.08}$. Call the prime assigned to $z$ itself $p_0$. For an exponent $e$ in the other rows use primes with exact valuation $e'=e+\lceil 10\log_2 m\rceil$. For $p_0$ take $e'=k_0$. Apply [the prime pool estimate](harman.md#1-the-prime-input-including-powers-of-two) with $D=2^{e'+1}$, residue $1+2^{e'}$ and upper endpoint $D^\alpha$. The primes in the resulting pool have logarithms to base two $\alpha e'+O(\log m)$ and number at least $2^{(\alpha-1)e'-O(\log m)}$. More precisely the lower bound is $\gg D^{\alpha-1}/\ln D$. Thus the pool sizes exceed $m^9$ eventually. The primes all exceed $10m$. Discard primes dividing any $G+j'$ for $|j'|\le 6m$ and any already used. This costs $O(m^2)$ choices at each step by the logarithm of the product of those nonzero integers.

Let $Q$ be the product of the selected primes. The Chinese remainder theorem gives one class for $z$ modulo $Q$. The sum of the exponents $e'$ over all slots is
$$
 K(K-1)+k_0+K+4sK+O(K\log m)=c^2 m+o(m).
$$
Thus $Q=X^{\alpha c^2+o(1)}\le X^{1/2-\epsilon}$ for some fixed $\epsilon>0$. There are $X^{(\alpha-1)c^2-o(1)}$ or more choices of primes. Each class provides $\asymp X/Q$ integers $z$. In Section 4 we retain a fraction $1-o(1)$ of them, uniformly for each class. Any single $z$ can be counted at most $(2m)^{O(K)}=X^{o(1)}$ times since every assigned argument is below $4X$. Each $t=z-k$ can arise from at most $s$ distinct $z$. This proves the asserted count. All these $t$ have the required form since $3n-3+j$ for $4\mid n$ and $0\le j\le11$ runs over consecutive integers, and $k=o(X)$.

## 4. The adaptive exponent and the discarded tail

Take a uniform $z$ in one of the classes. The quotient $v=z/p_0$ runs through an interval in a unit class modulo the odd number $Q'=Q/p_0$. The unit condition follows from the prime exclusions and the distinct small offsets. The number $J$ of candidates is $\asymp X/Q\gg X^{1/2+\epsilon}$. In particular $p_0\nmid v$ except with probability at most $1/p_0+1/J=o(1)$.

We claim $v_2(\varphi(v))<s$ with probability $1-o(1)$. The power of two in $v$ contributes at most $v_2(v)$, whose mean is bounded by summing $2^{-j}+1/J$ through $m+2$. The expected contribution from odd primes $p\le\sqrt{4X}$ is at most
$$
 \sum_{3\le p\le\sqrt{4X}}\frac{v_2(p-1)}p + O(m\sqrt X/J)
      \ll (\ln m)^2.
$$
Through levels $j\le 2\log_2 m$ use the bound $O(\ln m)$ on the reciprocal prime sum at each level. For higher levels, summing over all integers $1+2^j l$ with $l\ge1$ costs $O(m/2^j)$. Markov's inequality handles these smaller primes.

There is at most one prime factor $p>\sqrt{4X}$. Write $v=pw$, so $w\le\sqrt{4X}$. If $p\equiv1\bmod 2^r$ with $r=\lfloor s/3\rfloor$, then for each $w$ coprime to $Q'$ the two congruences on $p$ give one class modulo $2^r Q'$. The number of such $v$ is at most
$$
 \sum_{w\le\sqrt{4X}}
        \left(1+\frac{4X}{p_0 w\,2^r Q'}\right)
        \ll \sqrt X+Jm2^{-r}=o(J).
$$
This proves the claim. For the retained $z$ take
$$
                        k=k_0+1+v_2(\varphi(v)).
$$
Then $k\le K$ and $v_2(\varphi(z))=k-1$ by multiplicativity. Computing the latter valuation on $v$ is possible by factoring $v$. Alternatively, $p_0>B$ for large $m$ by the pool sizes and the choice of $\alpha$, so the [ordinary inversion](mobius-digit.md#4-a-calculation-with-short-windows) at $v$ needs only arguments through $Y$.

For $2s<h\le4m$ both $z+h$ and $z+G+h$ are in unit classes modulo $Q$, by the same prime exclusions. Their mean divisor counts are $O(m)$ uniformly, since one can count divisors through $\sqrt{4X}$ at cost at most $1/d+1/J$ each and double the result. Thus
$$
 \sum_{2s<h\le4m}2^{-h}\big(\tau(z+h)+\tau(z+G+h)\big)
                         \le 2^{-s}
$$
outside a further fraction $O(m2^{-s})$ by Markov's inequality. Terms beyond $4m$ contribute $O(X2^{-4m})$ by $\tau(a)\le a$.

## 5. The half-turn

Drop the integer prefixes from $2^t(2^G-1)S$. At each $z-d$ and $z+G-d$ for $1\le d<k$, the weight is $2^{-(k-d)}$ and the prescribed prime makes each weighted totient integral. The pair at $z,z+G$ gives a half-integer by the two valuations. For slots beyond $z$, (3) gives the remaining sum modulo one as
$$
 \sum_{h\ge1}2^{-h}\big(u_B(z+G+h)-u_B(z+h)\big)
 + B^{-1}\sum_{h\ge1}2^{-h}\big(b_B(z+G+h)-b_B(z+h)\big).
$$
The first $2s$ slots of the second sum vanish because each prescribed prime is one modulo $2^K$. The rest costs $O(2^{-s})$ by Section 4. In the first sum use $0\le u_B(a)\le a/B$ to bound the tail beyond $L$ by $O(X2^{-L}/B)=O(2^{-2s})$. This proves (1).

## 6. Precision and other moduli

**Fixed exponential precision.** One can take $s=\lceil\delta\sqrt m\rceil$ for any fixed $0<\delta<c$ such that
$$
             H=(c+\delta)^2+4\delta(c+\delta)<.4736/2 .
$$
Choose $\alpha>1/.4736$ with $\alpha H<1/2$. The exponent sum in Section 3 is now $Hm+o(m)$, so the count becomes at least $X^{1-H-o(1)}$. We still have $p_0>B$ since $\alpha c>c+\delta$. Every other estimate goes through unchanged. This yields precision $O(2^{-\delta\sqrt m})$ with the same cutoff (2).

**Simultaneous moduli.** Return to $s=\lceil m^{1/4}\rceil$. Fix any integer $1\le A_*\le 2^s$, allowed to depend on $X$. There are still at least $X^{1-c^2-o(1)}$ starts for which (1) holds simultaneously with $R$ replaced by
$$
 R_D=\frac{D}{B}\sum_{h=1}^L 2^{-h}
                 \big(u_D(z+G+h)-u_D(z+h)\big)
$$
for every $B\le D\le B2^s$ dividing $A_*2^K$. The counts $u_D$ are defined by (3) with $D$ in place of $B$. This includes $D=A B$ for every divisor $A$ of $A_*$. The cutoff becomes $\lceil\sqrt{4X/D}\rceil$. The values $R_D$ even agree to $O(2^{-s})$ as real numbers on each such start.

Change only the last row of the table, using $1\le h\le3s$ and prescribing a distinct prime congruent to one modulo $A_*2^K$ at each argument. To get enough choices consider the $m^5$ distinct reduced classes
$$
      1+i A_*2^K\pmod{A_*2^{K+\lceil6\log_2 m\rceil}},
           \qquad 1\le i\le m^5 .
$$
By [Linnik's theorem as stated by Xylouris](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1), each contains a prime with logarithm $O(K)$, and all exceed $10m$. After the same exclusions as in Section 3 take any one surviving prime per slot. The total cost in $\log_2 Q$ for this row is $O(sK)=o(m)$, and the other rows already supply the stated number of choices up to a factor $X^{o(1)}$.

In Section 4 the weighted divisor-count sum over $3s<h\le4m$ is at most $2^{-2s}$ except for a fraction $O(m2^{-s})$. Each $b_D$ vanishes in the first $3s$ slots. Its remaining contribution is $O((D/B)2^{-2s})=O(2^{-s})$, uniformly on the same retained set. Truncating $u_D$ costs $O(X2^{-L}/B)$ as before. Consequently all the $R_D$ approximate the single real quantity
$$
        \frac1B\sum_{h\ge1}2^{-h}
                    \big(\varphi(z+G+h)-\varphi(z+h)\big)
$$
to the stated precision. The bound $p_0>D$ also continues to hold.

**Limit of these prescriptions.** Even with ideal prime sizes, the distinct primes in the backward rows alone force
$$
                    \log_2 Q\ge 2\sum_{d=1}^{K-1}(K-d)=K(K-1).
$$
Thus the construction using these individual prescriptions and $Q=O(X)$ cannot take $K/\sqrt m\to\infty$. This leaves open more economical ways to control the weighted backward sum.

## 7. A larger cutoff exponent via modular hyperbolas

With the [modular hyperbola and valuation estimates](crt-density.md#2-a-modular-hyperbola-estimate-for-the-products-in-6) the upper endpoint for $c$ improves to
$$
                       \sqrt{.4736\cdot55/82}=.56361\ldots .
$$
In the fixed exponential precision variant replace the condition on $H$ by $H<.4736\cdot55/82$. For the other two variants write $H=c^2$. Choose $\alpha>1/.4736$ with $\alpha H<55/82$. The count of starts and all conclusions are unchanged with these wider parameter ranges.

The bound in Section 3 becomes $Q\le X^{55/82-\epsilon}$. Only Section 4 needs new estimates. We have $\log_2 Q=\alpha Hm+o(m)$, with $Q$ odd, squarefree and all prime factors at most $2^{O(K)}$. This also holds for $Q'=Q/p_0$. In particular the ratios
$$
                \frac{\log(4X)}{\log Q},
            \qquad \frac{\log(4X/p_0)}{\log Q'}
$$
exceed $82/55$ by a fixed margin and are bounded. The number of candidates $J\asymp X/Q$ is still a positive power of $X$, so the elementary exclusion of $p_0\mid v$ holds as before. Apply [the valuation bound (9)](crt-density.md#3-uniform-control-of-the-other-prime-factors) with modulus $Q'$, size parameter $4X/p_0$ and $A=2$. Its hypotheses include $\log Q'\asymp K^2$, and $v$ lies in a unit class. Thus $v_2(\varphi(v))=O(\log K)<s$ except for $o(J)$ candidates.

For each unassigned future argument $a$ through $h=4m$ use [the hyperbola bound (8)](crt-density.md#2-a-modular-hyperbola-estimate-for-the-products-in-6) with modulus $Q$ and size parameter $4X$. All factorizations $a=xy$ lie in the $O(m)$ boxes
$$
                2^i\le x<2^{i+1},\qquad 1\le y\le 4X/2^i
               \qquad (0\le i\le m+2).
$$
The product $xy$ is in a fixed unit class for this slot. Each box has area at most $4X$ and contributes $O(X/Q)$ pairs by (8). Hence the mean of $\tau(a)$ is $O(m)$ again. This restores the two estimates used in Sections 5 and 6.
