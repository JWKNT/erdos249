# Simultaneous low and high words at a prime endpoint

This combines the prime choices in [prime-center.md](prime-center.md) with the two high words in [conditional-bits.md](conditional-bits.md). A prime number theorem with a relative error of just $o(1)$ for each progression does not by itself justify summing the errors over all the residue patterns. We keep the Dirichlet characters for zeros near one and estimate their contributions **after** summing the patterns.

## 1. Result

Let $K$ tend to infinity, fix $\gamma>36/13$, and set $X=2^{\gamma K^2}$. Write

$$
 P=n+K,\qquad I_n=\sum_{j=1}^K2^{-j}\varphi(n+j),\qquad
 T_n=\sum_{j\ge1}2^{-j}\varphi(n+j)=I_n+2^{-K}T_P.
$$

For a sufficiently small fixed $c=c(\gamma)>0$, put

$$
 m=\lfloor cK\rfloor,\qquad L=\lfloor\log_2 X\rfloor-m,\qquad
 D(z)=\lfloor 2^{m-L}z\rfloor\bmod 2^m .
$$

Fix a positive integer $b$. Choose **any** even $0\le r<2^K$ and any three $m$-bit words $l,d_0,d_1$. There are at least

$$
 X\,2^{-K(K-1)/2-(K-1)m-O_\gamma(K\log K)}
 \tag{1}
$$

integers $n\in[X,2X)$ with $P$ prime satisfying

$$
 \{I_n\}=r/2^K,\qquad \lfloor I_n\rfloor\equiv l\pmod{2^m},
 \qquad D(bI_n)=d_0,\qquad D(bT_P)=d_1.
 \tag{2}
$$

One may replace $D(bI_n)$ by $D(bT_n)$. If the low integer word $l$ is omitted, the term $-(K-1)m$ in (1) may be omitted too.

**Consequence under rationality.** If $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational with odd denominator part $b$, then $bT_n$ and $bT_P$ are integers here for large $K$. Necessarily

$$
 bT_P=2^K bT_n-b\,2^K I_n\equiv-br\pmod{2^K}.
$$

Thus **every even low word** of $bT_P$ would occur with every pair of high words in (2), since $b$ is odd. The low word here is inferred from rationality. The unconditional assertion controls the low digits of the finite sum. It does not show that $bT_P$ violates the congruence, which would be needed for a contradiction.

## 2. Progressions and analytic inputs

Use $a=m$ for the full statement and $a=0$, $l=0$ when omitting the low integer word. Fix $30/13<\alpha<5\gamma/6$. For $1\le j<K$ choose a prime $p_j$ as in [the prime pools (5)](crt-density.md) with

$$
 s=\lceil 6\log_2 K\rceil,\qquad q_j=2^{j+a+s+1},\qquad
 q_j^\alpha<p_j\le2q_j^\alpha,\qquad p_j\equiv1+q_j/2\pmod{q_j}.
$$

Each pool has size $\gg_\alpha q_j^{\alpha-1}/\log q_j$ by [Chen, Gupta and Li, Corollary 1.5, v2](https://arxiv.org/pdf/2507.08296v2#page=4). They are disjoint by the valuations of $p_j-1$. Impose

$$
 P\equiv K-j\pmod{p_j},\qquad P\equiv1+2^K l+r\pmod{2^{K+a}},
 \qquad B=2^{K+a}\prod_{j<K}p_j .
$$

Write $A_0$ for this unit class modulo $B$. Each $2^{K-j}\varphi(n+j)$ for $1\le j<K$ is a multiple of $2^{K+a}$. The last term in $2^K I_n$ is $P-1$ for prime $P$, giving both low conditions. We have

$$
 \log_2 B=\alpha(K(K-1)/2+(K-1)a)+O_\gamma(K\log K).
$$

Fix $\epsilon>0$ small enough that $B\le X^{5/12-2\epsilon}$ for large $K$, decreasing $c$ if necessary. We will use two zero counts, with multiplicities, for nontrivial zeros $\rho=\beta+i\tau$.

* For a fixed modulus $q\ge2$, summing over all its characters, the count with $\beta\ge1-z$, $|\tau|\le U$ is $\ll_\nu(qU)^{(12/5+\nu)z}$ for $0\le z\le1$, $U\ge1$ and fixed $\nu>0$. See [Thorner and Zaman, Theorem 2.1, (2.1)](https://arxiv.org/pdf/2108.10878v2#page=4). We count zeros of the primitive inducing characters, which agree in the open strip.
* Summing over primitive characters of conductor at most $Q$, with $|\tau|\le Q$, the count with $\beta\ge1-z$ is $\ll Q^{Cz}$ for $0<z<1/100$ and $Q\ge3$, with absolute $C$. See [Thorner and Zaman, Theorem 1.2](https://arxiv.org/pdf/2208.11123#page=2), using $2z$ for the strict boundary. By [Theorem 2.6 there](https://arxiv.org/pdf/2208.11123#page=4) the same family has no zero with $\beta\ge1-c_0/\log Q$ at these heights, except possibly one simple real zero of a real primitive character, for some absolute $c_0>0$.

## 3. Selecting the base moduli

Take $R=\exp(K^{3/2})$, $U=\exp(FK\log K)$, $\eta=FK\log K/\log X$, with $F$ a sufficiently large **fixed** constant to be chosen below. Call a primitive character and one of its zeros a pair of interest if the conductor $f\le X$, $|\tau|\le U$ and $\beta\ge1-\eta$. The family count gives $\exp(O_F(K\log K))$ such pairs in total, and only $\exp(O_F(\sqrt K\log K))=\exp(o(K))$ with $f\le R$ since $U<R$ eventually.

Delete one odd prime factor of the exceptional conductor for $Q=R$ from the pools if there is one. A real primitive character of power-of-two conductor has conductor at most eight (the odd squares modulo $2^k$ for $k\ge3$ are exactly the units congruent to one modulo eight). None of these fixed characters has a real zero tending to one. Thus the exception cannot divide $B$ for large $K$.

For all but $o(1)$ of the remaining choices we have, simultaneously for all pairs of interest with $f>R$,

$$
 (f,B)<f^{1/3}. \tag{3}
$$

Indeed, choose independently and uniformly from the pools. For a fixed $f$, the probability that $p_j\mid f$ is at most $O(K^2\log q_j)q_j^{1-\alpha}$ since $f\le X$. This is at most $(2q_j^\alpha)^{-\kappa}$ for some fixed $\kappa>0$ by $q_j\ge K^6$ and $\alpha>30/13$. If (3) fails, a subset of the chosen primes dividing $f$ has product at least $f^{1/4}$ since $2^{K+a}< f^{1/12}$. A union bound over subsets costs at most $2^K f^{-\kappa/4}$, using the upper endpoints of their pools to bound the product. Summation over the pairs proves (3). Retain only these choices.

## 4. An explicit formula with the near zeros retained

Fix a smooth nonnegative $w$ supported in $(5/4,7/4)$ with integral one. Use $W(x)=w(x)e(xv)$, where $e(z)=\exp(2\pi iz)$ and $|v|\le 4\exp(K)$. Write $\widehat W(z)=\int W(x)x^{z-1}\,dx$. For a unit class $A$ modulo $q=Bd\le X^{5/12-\epsilon}$ with $(d,B)=1$, we have

$$
 \frac{\varphi(B)}X\sum_{\substack{P\equiv A\bmod q\\P\text{ prime}}}\log P\,W(P/X)
 =\frac1{\varphi(d)}\left(
 \widehat W(1)-
 \sum_{\substack{(\chi,\rho)\text{ of interest}\\ f_\chi\mid q}}
 \overline{\chi(A)} X^{\rho-1}\widehat W(\rho)
 + O(\exp(-c_1 F K\log K))\right).
 \tag{4}
$$

Here $c_1>0$ depends on $\epsilon$ and is independent of $F$. Each primitive character of conductor dividing $q$ induces one character modulo $q$.

For details, apply character orthogonality and the truncated explicit formula at height $X^2$, retaining zeros with $\beta\ge1/4$. See [Tao, Notes 2, (5) and Exercise 45(iv)](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/), with the pole term for the principal character. Partial summation against $W$ gives the Mellin weights in (4), with error $O((1+|v|)X^{1/4}\log^2 X)$ per character before division by $X$. Omitting higher prime powers costs at most $O(\sqrt X\log^2 X)$ per character. Even multiplied by $\varphi(q)/X$ these errors save a fixed power of $X$.

Take $\nu$ small so that $(qU)^{12/5+\nu}\le X^{1-\delta}$ for some fixed $\delta>0$. For heights at most $U$, divide $1-\beta$ into intervals $[j/\log X,(j+1)/\log X)$. By Section 2 the sum of $X^{\beta-1}$ in interval $j$ is $O(\exp(-\delta j))$. Thus the omitted part with $1-\beta>\eta$ has size $O(\exp(-\delta\eta\log X))$, since $|\widehat W(\rho)|\ll1$. At heights up to $2^{i+1}U$ the same interval bound increases by at most a factor $O(2^{(i+1)(12/5+\nu)})$ using the zero count at that height. On $2^iU<|\tau|\le2^{i+1}U$, integration by parts gives $|\widehat W(\rho)|\ll_N ((1+|v|)/(2^iU))^N$. Taking $N=8$ and summing proves (4).

In particular the positive measure

$$
 \mu(P)=\frac{\varphi(B)}X\,(\log P)w(P/X)
 \quad(P\text{ prime},\ P\equiv A_0\bmod B)
$$

has total mass $1+o(1)$, uniformly for retained choices. Indeed with $d=1$ all pairs in (4) have $f\le R$ by (3), so $1-\beta\ge c_0/\log R$ by the exceptional-conductor deletion. Summing the same interval bounds starting there costs $O(\exp(-c_2\sqrt K))$ for some $c_2>0$.

## 5. Cancellation in the independent model

For real $u_0,u_1$ put $t=\max(|u_0|,|u_1|)$, with

$$
 \exp(\lambda K/10)\le t\le\exp(\lambda K)
$$

for a sufficiently small fixed $\lambda>0$ to be specified. We seek cancellation of $e((u_0 I_n+u_1 T_P)/X)$ under $\mu$. Set $J=\lceil24\log_2 t\rceil$, $y=t^{24}$, taking $\lambda$ small enough for $J\le K/2$. For each prime $p\le y$ use a residue $Z_p$ for $P$. Freeze $Z_p=A_0\bmod p$ at $p\mid B$. For other primes use independent uniform **nonzero** residues. Define

$$
 H_h=\prod_{\substack{p\le y\\ Z_p+h\equiv0\bmod p}}(1-1/p),\qquad
 V=\sum_{j=1}^J 2^{-j}(u_0 H_{j-K}+u_1 H_j),\qquad G(x)=e(xV).
$$

For the actual residues of a prime $P$ in the support of $\mu$, $G(P/X)$ approximates the desired phase with error

$$
 O(t(2^{-J}+K/X+K^2/y))=O(t^{-21}).
$$

This follows by truncating the geometric tails, replacing all numerators by $P$, and bounding the number of prime factors of each input by $\log_2(3X)$. The approximation also holds with $T_n$ in place of $I_n$.

We need the uniform estimate

$$
 |\mathbb E[G(x)\overline{\chi(Z)}]|\ll t^{-20}
 \qquad(1\le x\le2)
 \tag{5}
$$

for any primitive character modulo $f\le X$ with $f\mid B d$ for some squarefree $d$ coprime to $B$ supported on primes at most $y$. Evaluate the part on $B$ at the fixed class $A_0$, and the remaining local factors on $Z_p$. The trivial character is included.

Here are the changes to [the marked-prime argument, Section 3](carry-density.md) and [its two-block version, Section 2](conditional-bits.md). Condition on all free primes dividing $f$. In the band $t^\theta<p\le t^{1/2}$ the deletion of all primes dividing $Bf$ costs $O(K^2t^{-\theta})$ in reciprocal sum and in the exponential sum (9) of the marked-prime argument. For $p>2K$ the $2J$ roots $K-j,-j$ are distinct and nonzero. Each is hit with probability $1/(p-1)$ at an unconditioned prime. Relative to no hit, a specified hit has weight $1/(p-1-2J)$. Its difference from $1/p$ is $O(J/p^2)$ in the band, with total $O(Jt^{-\theta})$.

Use shifts $1\le j\le(\log_2 t)/4$ in the sum with the larger coefficient. Take $\theta>0$ small enough that the reciprocal sum of the band makes the probability of hitting fewer than any fixed number of distinct candidate shifts $O(t^{-22})$, as in that argument. The product at every candidate is at least $\prod_{p\le y}(1-1/p)\gg1/\log t$, even with all conditioned factors. The reciprocal phase parameters of the marked primes thus have absolute values between a constant times $t^{3/4}/\log t$ and $2t$. Estimate (9) there still gives a power saving $O(t^{-\xi})$, decreasing $\xi$ to less than $\theta/2$ if needed. Marking a fixed number $k$ of distinct shifts with $k\xi>22$ and expanding the label distinctness conditions as there gives (5). In particular, conditioning on the character factors leaves the bound uniform, so averaging them back with weights of modulus one is allowed.

## 6. The signed expansion and its absolute weights

The following details allow us to transfer (5) to primes. For every free prime up to $2K$ record the full unit residue. At each larger free prime up to $y$ record which of the $2J$ roots it hits or that it misses all. For fixed $x$ the resulting pattern determines $G(x)$.

As in [Section 4 of the model comparison](carry-density.md), group the larger free primes in $(y^{2^{-i-1}},y^{2^{-i}}]$ for $i\ge0$, intersected with $(2K,y]$. There are $O(\log K)$ nonempty groups. The expected hit count $Y_i$ in each is $O(\log t)$ by the reciprocal prime sum on these intervals. The probability of any hit at a given such prime is $2J/(p-1)\le1/2$. Take $b_*$ to be the least even integer at least $C_*\log t$ for a sufficiently large absolute $C_*$.

Keep patterns with at most $b_*$ hits per group. For each such pattern let $A_*$ be the indicator of its small residues and specified hits. In group $i$ let $Y'_i$ count hits at the other primes, and put

$$
 U_i=\sum_{k=0}^{b_*}(-1)^k\binom{Y'_i}k,\qquad V_i=\binom{Y'_i}{b_*+1}.
$$

Form $G_*(x)$ by giving each retained pattern its phase times $A_*\prod_i U_i$, summed over the patterns. The binomial identity and telescoping give a pointwise bound for all assignments

$$
 |G(x)-G_*(x)|\le E_*=
 \sum_i\binom{Y_i}{b_*+1}
 +\sum_{\text{retained patterns}} A_*\sum_i V_i\prod_{j\ne i}U_j .
$$

In the independent model $\mathbb E E_*\ll t^{-21}$. Indeed $\Pr(Y'_i=0)\ge\exp(-2\mathbb E Y'_i)$, and $\mathbb E V_i\le(e\mathbb E Y'_i/(b_*+1))^{b_*+1}$ is at most $t^{-24}\Pr(Y'_i=0)$ by the choice of $C_*$. Also $0\le U_i-\mathbf1_{Y'_i=0}\le V_i$. Independence across groups and from $A_*$ bounds the second sum in expectation by $O(t^{-24}\log K)$ times the sum of the actual model probabilities of retained patterns. The first sum uses the same factorial moment estimate.

Expand $G_*$ and $E_*$ into signed terms, each a phase $e(xv)$ (possibly $v=0$) times a single unit residue class modulo a squarefree $d$ coprime to $B$. Each group contributes at most $2b_*+1$ primes, and the product of the small primes is at most $\exp(O(K))$ by Chebyshev's bound. Hence

$$
 \log d\le O(K)+2(2b_*+1)\log y .
$$

Fix $\lambda$ small enough that $d\le X^\epsilon$ throughout. Then $Bd$ is admissible in (4).

For either expansion, counting terms with multiplicity, the sum of $1/\varphi(d)$ is bounded by

$$
 O(1+\log K)\prod_{2K<p\le y}\left(1+\frac{4J}{p-1}\right)
 \le \exp(C_3 K\log K). \tag{6}
$$

Indeed at a large prime a term can specify a hit either in the pattern or as an extra hit from a binomial coefficient, each with $2J$ choices, or leave it unrestricted. There is at most one distinguished group in each error term. At small primes summing over all units has total weight one. The last estimate uses $\sum_{p\le y}1/p=O(\log\log y)$. If we restrict to terms with $g\mid d$ for a squarefree $g$, the bound on the right may be multiplied by

$$
 \prod_{p\mid g,\ p>2K}\min\left(1,\frac{4J}{p-1}\right).
 \tag{7}
$$

Indeed these primes must occur. A required prime outside the available set leaves no terms.

## 7. Transferring the phases to prime endpoints

Apply (4) to every expanded term, combining the fixed class modulo $B$ with that term's specified class modulo $d$. Choose $F$ so large that $c_1 F>C_3+1$. By (6) the total remainder is $O(\exp(-K\log K))$. The pole terms recombine to $\int w(x)\mathbb E G_*(x)\,dx$, or $\int w(x)\mathbb E E_*\,dx$ for the error bound. They are $O(t^{-20})$ by (5) and Section 6.

For a fixed pair of interest with $f\le R$, either its conductor divides no $Bd$ in the expansion, or its total contribution for $G_*$ is exactly

$$
 -X^{\rho-1}\int w(x)x^{\rho-1}
     \mathbb E[G_*(x)\overline{\chi(Z)}]\,dx . \tag{8}
$$

In fact a term with $f\mid Bd$ has character value fixed on its class and model probability $1/\varphi(d)$. For every other term at least one prime of $f$ outside $B$ is absent from $d$. The local character there is nonprincipal by primitivity, and averaging that unused unit residue gives zero. This proves (8). The identical formula applies to $E_*$. Thus (5) and the pointwise error bound control the contribution by $O(t^{-20})$ per pair, uniformly, including any real zeros. There are only $\exp(o(K))$ such pairs.

For $f>R$ a contributing term requires $g=f/(f,B)\mid d$, so $g$ must be squarefree and by (3) we have $\log g>(2/3)K^{3/2}$. The primes up to $K^{5/4}$ account for only $O(K^{5/4})$ in this logarithm. At larger primes $4J/(p-1)\le p^{-1/10}$ for large $K$. Thus (7) saves a factor $\exp(-c_4 K^{3/2})$ with some absolute $c_4>0$. This absorbs (6) and even the total number $\exp(O_F(K\log K))$ of pairs. Here absolute values of the Mellin weights suffice.

Since $\mu$ is positive, the estimate for $E_*$ controls the replacement of $G_*$ by $G$. Incorporating the approximation in Section 5 yields

$$
 \left|\sum_P\mu(P)e\big((u_0I_{P-K}+u_1T_P)/X\big)\right|
 \ll t^{-18}.
$$

This also holds with $T_{P-K}$ in place of $I_{P-K}$.

## 8. Finishing the count

Take $c=\lambda/(8\log 2)$, reducing $\lambda$ if needed to meet the earlier conditions. Normalize $\mu$ to mass one. As in [Section 3 of the high-word proof](conditional-bits.md), every nonzero frequency pair of maximum norm at most $2^{6m}$ for $(bI_n/2^L,bT_P/2^L)$ has $t$ in the required range since $b2^m\le bX2^{-L}<2b2^m$. The Fejér kernel bounds there give mass $2^{-2m}+O(2^{-3m})$ for each pair of high words. Each prime has weight $O(\varphi(B)\log X/X)$ and the support ensures $P-K\in[X,2X)$. Hence we obtain $\gg 2^{-2m}X/(B\log X)$ primes per retained choice.

Only a vanishing fraction of the tuples were lost, and $B\le 2^{K+a}\prod_{j<K}(2q_j^\alpha)$ for every tuple. Summing the lower bound over tuples gives at least

$$
 \frac{2^{-2m}X}{2^{K+a}\log X}
 \prod_{1\le j<K}\frac{c_5}{q_j\log q_j}
$$

up to a fixed constant, for some $c_5>0$. Each $P$ occurs at most $(\log_2(3X))^{K-1}$ times, since $p_j$ divides $P-K+j$. Dividing by this multiplicity proves (1) and its stated variant.

This is a working proof. The main point to check is the recombination in (8), which uses cancellation before taking absolute values over progressions. Neither the digit count nor the rationality consequence bounds the intervening digits of the infinite tail.
