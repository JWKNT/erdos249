# What the small-prime identities can force

The columns in [integer interpolation](interpolation.md) have full integer span. This note gives two limitations on turning that rank argument into a small odd kernel. The conclusions concern proofs using specified identities. They leave open a proof using more arithmetic of the actual totients.

The construction follows the [fixed-prime comparison and growing-cutoff estimate](https://erdosproblems.ai/wiki/research/totient_binary_new_attack/partial_multiplicativity). The change here is a uniform bound on the gaps between the indices at which one can change a coefficient. This replaces a primorial in the exponent by $O(P^3)$, where $P$ is the largest prime allowed in the identities.

## Assumptions and conclusions

Fix integers $P\ge 3,\ B\ge4,\ K\ge1$. Consider positive integer functions $f$ satisfying

* $f=\varphi$ at $1$, at every prime power and at all $n<B$.
* $f(n)\equiv\varphi(n)\pmod4$ everywhere.
* For each prime $p\le P$ and every $n\ge1$,
  $$
    f(pn)=(p-1+\mathbf1_{p\mid n})f(n).
  $$

The function may depend on $P,B$. No multiplicative law at a larger prime is assumed. For finitely supported integers $y_n$ with $n\ge B$, set
$$
 F_j^f(y)=\sum_n y_n f(n+j),\qquad
 C_K(y)=\sum_n |y_n|(n+K+2).
$$
The parity condition is $F_0^f(y)\equiv2\pmod4$, the same for all these functions.

There is an integer $G=G(P)=O(P^3)$ with the following properties.

1. **A fixed choice of coefficients.** If $K\ge G$ and $F_j^f(y)=0$ for every $1\le j\le K$ and every allowed $f$, then $y=0$. This also holds if one requires $\varphi(n)\le f(n)\le n$ throughout, for $B\ge16$.
2. **Coefficients chosen after seeing the function.** There exists an allowed $f$ with $\varphi(n)\le f(n)\le A n$, where
   $$
     A=1+\frac{2^{G+3}}{B},
   $$
   such that every odd $y$ satisfying even the single equation
   $$
      \sum_{j=1}^K 2^{K-j} F_j^f(y)=0
   $$
   has $C_K(y)\ge 2^{K+1}/A$. If $B\ge 2^{2G+6}$, one may take $A=1$.

For $P$ the $(\lceil\log_2(K+1)\rceil+1)$-st odd prime and $B=K+3$, assertion 2 gives
$$
 C_K(y)\ge 2^{K-O((\log K\log\log K)^3)}.
$$
The full integer span conclusion in [the interpolation proof](interpolation.md) still holds for this comparison. Its proof uses only the stated prime laws, the values at powers of two and three, and integrality of $f(n)/2$ for $n\ge3$. Thus those data alone admit examples where the cost exceeds $(2-\delta)^K$ for every fixed $0<\delta<2$ and all sufficiently large $K$.

At this cutoff and $B=K+3$ the bound permits $o(2^K)$, and the construction imposes a larger size allowance than $f(n)\le n$. With $B=K+3$ and any growing $P=o((\log K)^{1/3})$, the sharper conclusion $A=1$ applies eventually. It also applies at the full interpolation cutoff if one increases $B$ to $2^{2G+6}$ or more. The claims are pointwise at each scale. They do not give a single function different from $\varphi$ satisfying all the prime laws as $P\to\infty$.

## Uniform gaps

Call an integer rough here if all its prime divisors exceed $P$, and smooth if they are all at most $P$. We need a rough integer with at least two distinct prime factors in every interval of $G$ consecutive positive integers.

Let $q$ be the first prime above $P$, and let $L$ be a length such that every $L$ consecutive positive integers include one coprime to the product of the primes up to $q$. Take $G=q(L+1)$. Every interval of this length contains $L+1$ consecutive multiples $qt$. One can take $L$ consecutive quotients $t\ge2$ and choose one coprime to that product. Then $qt$ has the required property.

By [Iwaniec's bound for Jacobsthal's function, as recorded by Hagedorn, equation (1.1)](https://hagedorn.pages.tcnj.edu/files/2022/08/Jacobsthal.pdf#page=2), one can take $L=O((\pi(q)\log\pi(q))^2)=O(q^2)$. Here $\pi(q)$ counts primes up to $q$, and $q=O(P)$ by the [prime number theorem](https://dlmf.nist.gov/27.12). This gives $G=O(P^3)$.

An elementary alternative suffices for $G=K^{o(1)}$ at the interpolation cutoff. Let $J$ be the least odd integer at least $8\log q$, with natural logarithm. Take $L=4q(q+1)^J$. In inclusion–exclusion for the count coprime to the prime product in an interval of length $L$, stopping at odd degree $J$ gives a lower bound. The total floor error is at most $(q+1)^J$. The full density is at least $1/q$ by including all factors $1-1/m$ for $2\le m\le q$. Its discarded part has absolute value at most
$$
 \sum_{i>J}\frac{(\log q)^i}{i!}\le \sum_{i>J}2^{-i}\le\frac1{2q},
$$
using $\sum_{p\le q}1/p\le\log q$ and $i!\ge(i/e)^i$. The count is positive. This yields $G=\exp(O((\log P)^2))$.

## Proof of the two limitations

Every $n$ is uniquely $sr$ with $s$ smooth and $r$ rough. An admissible change at a rough $r\ge B$ with at least two distinct prime factors is
$$
 f(sr)=\varphi(sr)+4c_r\varphi(s)\qquad(s\text{ smooth}),
$$
where $c_r$ is a nonnegative integer. Different $r$ give disjoint sets of indices, and the formula preserves all the stated identities. At an unchanged rough part take $c_r=0$. For such a composite $r$, the multiples of its least prime factor give $r-\varphi(r)\ge\sqrt r$. Hence $4c_r\le\sqrt r$ ensures $f(sr)\le sr$.

For assertion 1, suppose $N=\max\operatorname{supp}y$ exists. Choose such an $r$ in $[N+1,N+K]$. Compare the unchanged function with the change $c_r=1$ alone. At $j=r-N$ the largest argument of $f$ in the row is $r$, so the pairing changes by $4y_N$, a contradiction. The preceding size estimate proves the bounded version.

For assertion 2, list all such $r\ge B$ in increasing order as $r_1,r_2,\ldots$. We have $r_1<B+G$ and $r_{i+1}-r_i\le G$. Each unit of $c_r$ changes the binary sum by the entire weight
$$
 w_r=4\sum_{s\ {\rm smooth}}\varphi(s)2^{-sr},
 \qquad 4\cdot2^{-r}\le w_r\le 8\cdot2^{-r}.
$$
The upper bound follows by summing $s2^{-sr}$ over all $s\ge1$.

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$ and choose the smallest multiple $D$ of $2^{2-B}$ strictly above $S$. Starting with $\eta_0=D-S$, use
$$
 c_{r_i}=\left\lfloor\eta_{i-1}/w_{r_i}\right\rfloor,\qquad
 \eta_i=\eta_{i-1}-c_{r_i}w_{r_i}.
$$
The remainders satisfy $0\le\eta_i<w_{r_i}\to0$. The first coefficient is at most $2^{r_1-B}$ and the later ones are at most $2^{G+1}$ by consecutive weight ratios. Thus $4c_r\le2^{G+3}$, proving $f(n)\le A n$ since changed rough parts are at least $B$. The stronger condition on $B$ gives $4c_r\le\sqrt r$. Summing the nonnegative changes gives $\sum f(n)2^{-n}=D$ exactly.

Finally put $T_n^f=\sum_{j\ge1}f(n+j)2^{-j}$. For $n\ge B$, $2^nD$ is divisible by four, so
$$
 T_n^f=2^n D-\sum_{m=1}^n 2^{n-m}f(m)
 \equiv -f(n)\pmod4.
$$
The parity condition makes $|\sum y_n T_n^f|\ge2$. The single weighted equation makes the same absolute value equal to $2^{-K}|\sum y_n T_{n+K}^f|\le 2^{-K}A C_K(y)$. This proves assertion 2.

## The last successive minimum

For the comparison in assertion 2 at the full interpolation cutoff, fix a finite support interval $[B,R]$ as in [integer interpolation](interpolation.md) with $k=K+1$. Let $\Lambda$ be the integer kernel of the $K$ rows $F_1^f,\ldots,F_K^f$ there. Its rank is $d=R-B+1-K$. The last successive minimum in the norm $C_K$ is the least radius containing $d$ linearly independent elements of $\Lambda$.

Full integer span supplies a $y\in\Lambda$ with $F_0^f(y)=2$. Hence the real linear functional $y\mapsto\sum y_n T_n^f$ is nonzero on the span of $\Lambda$. On $\Lambda$ it takes values in $2\mathbb Z$, by the congruence above. Every lattice vector of cost strictly below $2^{K+1}/A$ therefore lies in its zero hyperplane. It follows that
$$
 \lambda_d(\Lambda,C_K)\ge 2^{K+1}/A.
$$
This argument needs a real hyperplane. An even pairing alone would only put short vectors in a sublattice of index two, which still has full rank.
