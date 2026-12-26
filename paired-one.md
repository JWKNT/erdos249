# One start and only odd proper divisors

We can remove the affine terms at **one start** on almost the whole scan. The two signs are still $+1,-1$ and the odd pairing and strict return are unchanged. This uses a larger prescribed power of two in the gap than in the [previous construction](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position).

In the test below **every odd prime cofactor gives zero**. There is no deleted site, extra twist, conditioning on the record of small primes or comparison of four starts. One nontrivial residue of a signed sum of proper divisors would suffice. The required distance on the circle can be smaller than any fixed negative power of $X$.

## 1. The test

Let $X=2^{m-1}$ and take the [five-weight scan](five-weights.md#1-test-on-the-same-two-positions). For all sufficiently large $m$ we can choose a strict pair of centers $i_0>j_0$ with
$$
 G=i_0-j_0=3g,\qquad Q_X\mid g,\qquad 1\le g\le.025X,
 \qquad D=2^{v_2(G)}\ge m^{1.08}.                              \tag{1}
$$
Here $Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$. At the original depth $K_0$ the half-totients at the positions $+(i_0-1-K_0)$ and $-(j_0-1-K_0)$ have odd signed sum. There is a strict drop and recovery at the three original depths. The scan uses the same two positions, changing the depth to $K_0+3n+2-j_0$.

Take $2m\le J\le m^{1.04}$ integral. Use any $n\equiv0\bmod4$ with $n,\ldots,n+J+2$ in $I_X=[.85X,.88X]$ and
$$
                    D\nmid 3n+i\qquad(-2\le i\le J).           \tag{2}
$$
This excludes a fraction $O(J/D+J/X)=o(1)$ of the multiples of four in the scan, including endpoint losses. Indeed for each $i$ the bad starts occupy at most one class modulo $D$.

Write $a=d r$ with $d=2^{v_2(a)}$ and $r$ odd. Use only
$$
 U(a)=\varphi(d)\sum_{\substack{f\mid r\\1<f<r}}\varphi(f),
 \qquad
 N_J(n)=\sum_{i=-2}^J 2^{J-i}
                 \big(U(3n+G+i)-U(3n+i)\big).
$$
In particular the only totient evaluations needed in the sum, apart from the explicit power-of-two factor, are at odd proper divisors of odd parts. Put
$$
       B_J=2^{J+3},\qquad R_J(n)=3n+G+J+2,\qquad
       \|x\|_B=\operatorname{dist}(x,B\mathbb Z).
$$

**Single-start criterion.** If
$$
                       \|N_J(n)\|_{B_J}> R_J(n)+1,             \tag{3}
$$
there is a forbidden output $3,4$ or $5$ among the five weights during $n,\ldots,n+J+2$. In particular for $J=\lfloor m^{1.04}\rfloor$ the threshold after dividing by $B_J$ is $2^{-m^{1.04}+O(m)}$. It suffices to beat it once at each of unbounded scales.

Two larger discrepancies certify the original weight $u=1$ at $n$ itself. With $V=N_J(n)/B_J$ they are
$$
 \begin{aligned}
 \|V\|&\ge 3/8+R_J(n)/B_J &&\Longrightarrow\ \text{output }3,4\text{ or }5,\\
 \|V\|&\ge 31/64+R_J(n)/B_J &&\Longrightarrow\ \text{output }4 .
 \end{aligned}                                                 \tag{4}
$$
The implications hold for any finite strict pair with $4\mid g$ and (2) whenever $n$ and the readings used are in the scan and the slots exceed $D$. The lower bound on $D$ in (1) is for the asymptotic supply.

## 2. Why the affine terms disappear

Condition (2) gives exactly the same power of two in $a=3n+i$ and $a+G$ throughout the window. Both odd parts exceed one. By the divisor identity and multiplicativity,
$$
                \varphi(a)+U(a)=\varphi(d)(a/d-1).
$$
Therefore the difference at this offset of the two right sides is $G$ for odd $i$ and $G/2$ for even $i$. Denote these two alternating constants by $c_i$. Starting at $i=-2$ their weighted sum is
$$
                \sum_{i=-2}^\infty 2^{-i-3}c_i=2G/3\in\mathbb Z.
$$
With $S=\sum_{a\ge1}\varphi(a)2^{-a}$ and $t_n=8^{n-1}(8^g-1)S$, this gives
$$
                     \|t_n+V\|\le R_J(n)/B_J .                 \tag{5}
$$
In detail, the earlier terms in $t_n$ are integral. At $i>J$ the difference $\varphi(3n+G+i)-\varphi(3n+i)-c_i$ lies between $-(3n+G+i)$ and $3n+G+i$, since $0\le c_i\le G$. Summing the absolute bounds gives (5).

If no forbidden output occurs during $n,\ldots,n+J+2$, the [three-step implication](five-weights.md#2-the-local-implication) gives $\|2t_{n+s}\|\le28/1024$ for $0\le s\le J$. The nearest integers multiply exactly by eight. The half-integer alternative at $n$ gives a four at unit weight, since $4\mid n,g$ kills the first two Möbius terms there. Thus $\|t_n\|\le(14/1024)8^{-J}<1/B_J$. This proves (3).

For (4), the unit reading differs from $8t_n$ by at most $2/7+1/32$ modulo eight before rounding. The first bound is the remaining Möbius tail for $4\mid n,g$ and the second is the [finite reading error](five-weights.md#2-the-local-implication). The two margins are $3-2/7-1/32>5/2$ and $1/8+2/7+1/32<1/2$.

## 3. Paying for the larger gap divisor

We give the parameter changes to the [strict-return proof](two-unit-return.md#2-many-prime-and-almost-prime-blocks). In fact one can prescribe any $Q\le L^{1.10}$ in the gap, with $L=\ln X$ and $B=\ln L$.

Use $Y=L^{7.7}$ in the [product family](chen-collision.md#1-the-product-family), retaining its exponent $5/7$. It has $N=L^{5.5+o(1)}$ members and common totient $F=L^{7.7+o(1)}$ with $v_2(F)=o(B)$. For coprime multipliers $c,d$ from the family and twice the family, respectively, take the same centers
$$
     n=cp,\qquad n+1=d\ell q,\qquad
     W(n)=2a_n+a_{n+1},\qquad a_j=\varphi(j)/2.
$$
Here $\ell=1$ or is prime as in that proof. The [uniform Chen estimate](chen-uniform.md) permits any fixed power of $L$ for the multipliers. The same upper sieve removes the upper end of the $\ell$ range. Thus the supply and number of keys satisfy
$$
   \#\{\text{centers}\}\ \ge X L^{-6.4+o(1)},\qquad
   \#\{W(n)\}\ \le X L^{-7.7+o(1)} .
$$
Indeed the first exponent is $2\cdot5.5-2\cdot7.7-2$, and $W(n)$ is a multiple of $F/2$. The [prefix estimate](two-unit-return.md#3-keeping-the-entering-prefixes-divisible) still gives $2^{r_0}\mid P_{n-1}$ outside a negligible fraction, with $r_0=\lfloor2B-B^{4/5}\rfloor$ and $P_j=2P_{j-1}+a_j$, $P_2=0$. The prime tests there start at $L^{20}>cd$ and their rounding loss is $X^{-1+o(1)}$ for the new multipliers as well.

Now take $k=\lfloor1.95B\rfloor$ in the [collision bound (2)](chen-collision.md). It allows any fixed exponent in $Y$ and $k=O(B)$. The number of distinct matches of $W$ with $2^k\mid p-p'$ is at most
$$
  X L^{4\cdot5.5-3\cdot7.7-4-1.95\ln 2+o(1)}
          (1+L/N^2)=o(X L^{-6.4+o(1)})
$$
with a fixed saving because $1.95\ln 2>1.3$. Delete both endpoints. For any remaining match, $p\ne p'$ and the entering level is at least $r_0+1$, while $1+v_2(a_n-a_v)\le v_2(F)+k<r_0$. This ensures the strict drop and recovery. The [second deletion for visibility](two-unit-return.md#4-removing-every-bad-match) costs $o(X L^{-A})$ for every fixed $A$ as before. The number of choices of the six parameters remains $X^{1-2\delta+o(1)}$ there and the total length for the longer progressions is still $XL^{O(1)}$ using the same collision proof with $k=0$.

Use the [prescribed-gap grouping](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position), keeping intervals of length $X/L^{1/24}$ for the three real coordinates. The hidden larger endpoints still occupy a span $O(L^{1/5})$ in each interval for the center. Appending the class of the center modulo $Q$ and making groups of $\lfloor L^{.01}\rfloor$ members costs at most
$$
                 X L^{-7.7+3/24+1.10+.01+o(1)}
                          =o(XL^{-6.4+o(1)})
$$
in remainders. The [translated prime argument](pair-split.md#4-obtaining-the-odd-pairing) gives the odd pairing at the desired original positions, taking the larger center as the distinguished member. Finally take
$$
                  Q=3Q_X\,2^{\lceil1.08\log_2 m\rceil}.
$$
Since $Q_X=L^{o(1)}$ this meets the prescribed bound, and the center interval length ensures $g=o(X)$. This proves (1).

## 4. A finite example

The [integer verifier](experiments/paired_one.py) checks the original strict pair $i_0=675372$, $j_0=656748$, $K_0=262164$ at $m=19$. Here $G=18624$, $D=64$, $J=38$. Use the 1,961 multiples of four leaving $m+2$ further times in the scan. For the direct test (4) we only need the reading at the start. Of these, 736 satisfy (2). The first inequality of (4) certifies 192 forbidden unit readings. The second certifies 21 fours. Direct calculation of the unit reading gives 287 forbidden outputs among the 736 starts.

At $n=229808$ the distance numerator is $1095057668834$ with $B_J=2199023255552$. Thus the distance is about $.497975$ and the unit output is four. The check sums the odd proper divisors explicitly and verifies the affine cancellation with integers at each eligible start.

What remains is to prove that (3) holds on the indicated starts at arbitrarily large scales. The small **normalized** threshold still allows an interval of order $X$ integer residues around zero. The calculation does not rule out concentration in that interval.

## 5. Including all starts with at most one extra offset

We can keep every multiple of four in the stated scan range by allowing the divisor $1$ of the odd part at **one offset at most**. At an offset with $D\mid 3n+i$ replace $U$ in both lists by
$$
                 U^+(a)=\varphi(d)\sum_{f\mid r,\ 1\le f<r}\varphi(f).
$$
All other offsets use exactly $U$. Indeed $J+3<D$ for large $m$. At the exceptional offset both arguments are even, and
$$
                  \varphi(a)+U^+(a)=\varphi(d)r=a/2
$$
even when $r=1$. The difference is again $G/2$. Thus (3) and (4) hold with this modified numerator for all these starts. No factorization of an odd cofactor is needed for the correction itself.

For this version one gets an equivalence by allowing **all integer scales** $X$ with $m=\lfloor\log_2 X\rfloor+1$ in place of dyadic scales. All the supply and error bounds above apply unchanged. If $S$ is rational the modified (3) eventually fails everywhere, since $t_n$ is then integral for every allowed gap at all sufficiently large scales. Conversely, if $S$ is irrational there are unbounded integer scales where every gap satisfying (1) has a start obeying the modified (3).

To prove the converse, suppose every sufficiently large integer scale had a gap for which the modified (3) fails at all starts. By (5) we would have $\|t_n\|\ll X2^{-J}=o(1)$ at each multiple of four in range. The intervening times satisfy the same bound with a factor at most $8^3$. From the first such multiple $a$ to the last $b$, the nearest integers to $t_n$ must therefore multiply by eight. With $q_g=8^g-1$ this yields an integer $p$ with
$$
       \left|S-\frac{p}{8^{a-1}q_g}\right|\le\frac{1}{8^{b-1}q_g}.
$$
At the next integer scale use primes on the parameters. Multiplying the difference of the approximants by $8^{\max(a,a')-1}q_g q_{g'}$ gives an integer bounded in absolute value by
$$
           8^{\max(a,a')-b}q_{g'}+8^{\max(a,a')-b'}q_g=o(1),
$$
since $b-a=.03X-o(X)$ and $g,g'\le .025(X+1)$. The approximants eventually agree and tend to $S$, proving rationality.

The equivalence permits the one exceptional offset. The sufficient test on the density-one set (2) uses only $1<f<r$ throughout.
