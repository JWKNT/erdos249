# Reciprocal indices and cancellation in complete paired tails

Write $T_t=\sum_{j\ge1}2^{-j}\varphi(t+j)$. We use an integer combination of translated differences $T_{t+G}-T_t$ on the same strict pair. The starts lie on two short parts of a reciprocal curve. Multiplicativity cancels a proportion $1-o(1)$ of the endpoint terms **at every offset through $2m$**. The remaining arguments have no small prime factors after an explicit factor is removed.

We also give a two-sided mean square estimate and a quantitative normal law for the full real sum. The proof of the lower bound separates surviving slots using independent prime divisibilities and keeps all the other slots. We have no lower bound on the distance of this sum from the integers.

## 1. The family and the estimates

Use integer scales $X$ and write
$$
  m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad
  R=\lceil m B\rceil,\qquad H=\lceil10\log_2(\ln B)\rceil,\qquad
  A=\lceil 10^4 R H^2\rceil .
$$
Use any [strict pair with odd pairing](five-weights.md#1-test-on-the-same-two-positions) having
$$
 G=3g,\qquad 4Q_X\mid g,\qquad
 m^3<G\le X\exp(-c m/\sqrt{B\ln B})                         \tag{1}
$$
for some fixed $c>0$, where $Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$. Section 2 gives the supply for a sufficiently small $c$. Set
$$
 y=\frac{c m}{100\sqrt{B\ln B}},\qquad
 M=\prod_{p\le y}p^{2\lfloor\ln(3A)/\ln p\rfloor+1}.
$$
The product is over primes. Let $D$ range over the $RH^2$ integers starting at $2A$, and put
$$
 I_-=[A-2R,A-R)\cap\mathbb Z,\qquad
 I_+=D-I_-,\qquad I=\{i\in I_-\cup I_+:P^+(i)\le y\}.
$$
Give the two intervals signs $\epsilon_i=-1,+1$, respectively. For uniform integers $n$ with $2.585 AX\le Mn\le2.595 AX$, use the starts
$$
 t_i(n)=Mn/i-i+D,\qquad t_i(n+G)=t_i(n)+(M/i)G.
$$
Define the unnormalized sum and its normalized version by
$$
 \mathcal L(n)=\sum_{i\in I}\epsilon_i\varphi(i)
                 \big(T_{t_i(n+G)}-T_{t_i(n)}\big),\qquad
 Z(n)=\mathcal L(n)/(Mn).                                     \tag{2}
$$

* There are $X^{1-o(1)}$ possible $n$. For each $n$, (2) combines translates of the **original** two positions with their original unit signs, by telescoping over $M/i$ steps of length $G$. The endpoint lists of length $2m$ are mutually disjoint.
* Uniformly in $D,n$ and each $1\le j\le2m$, the contribution at offset $j$ is given exactly by at most
$$
          \left(\frac32+o(1)\right)\frac{\ln B}{B}\,|I|           \tag{3}
$$
surviving pairs of arguments, out of $|I|=(2+o(1))R$. The list of survivors depends only on $D,j$ and the small indices. Each surviving pair can be computed from a known integer term and totients at odd nontrivial proper divisors of its original inputs, of size at most $4X/y$. Truncating at $2m$ gives error $O(AR/X)$ for $\mathcal L(n)$.
* For every $D$, $\mathbb E_n |Z(n)|^2\le m^{-1+o(1)}$. For a proportion $1-o(1)$ of the $D$ for each gap, we have
$$
                       \mathbb E_n |Z(n)|^2=m^{-1+o(1)}.         \tag{4}
$$
The same assertion holds for the variance. In particular, in root mean square the full signed sum is smaller by $m^{1/2-o(1)}$ than the scale $AX$ of a single weighted input.
* For each such $D$, writing $\sigma^2=\operatorname{Var}_n Z(n)$ and $\Phi$ for the standard normal distribution function,
$$
   \sup_{x\in\mathbb R}
        \left|\Pr_n\{Z(n)\le x\sigma\}-\Phi(x)\right|
                  \le m^{-1/2+o(1)}.
$$
In particular any real interval of length $1/m$ contains at most $m^{-1/2+o(1)}$ of the normalized values.
* For fixed $0<\epsilon<1/4$ the circle discrepancy of $\mathcal L(n)/Q$ is at most $m^{-\epsilon+o(1)}$ uniformly for every real $Xm^\epsilon\le Q\le Xm^{1/2-\epsilon}$.
* If the totient series is rational then $\mathcal L(n)\in\mathbb Z$ for every such choice at all large scales. Thus the sparse computation in (3) has distance $O(AR/X)$ from an integer under rationality. A version for the forbidden outputs is in Section 4.

## 2. Geometry and short strict gaps

The prime number theorem gives $\ln M=(3+o(1))y$, since powers beyond the first cost $O(\sqrt{3A}\ln(3A))=o(y)$ in the prime logarithm sum. In particular $M=X^{o(1)}$ and
$$
                      MG\le X\exp(-c m/(2\sqrt{B\ln B})).
$$
Every $i$ used is $A(1+O(1/10^4))$, and more explicitly $A-2R\le i\le A+RH^2+2R$. All starts in the telescopes lie between $2.58X$ and $2.60X$. For consecutive integer $i$ the values of $Mn/i-i+D$ differ by $\gg X/A$. The full shift $(M/i)G$ is $o(X/A)$ and exceeds $2m$. This proves the disjointness, and in fact the different starts of step $G$ within each telescope have disjoint length-$2m$ lists as well.

Here are details for adding the gap divisibility in (1) to the [repeated-gap argument](chen-repeated.md#3-supply-and-collisions). In its Section 3, refine the center residue modulo four to a residue modulo $12Q_X$. This multiplies the key count by at most $3Q_X=\exp(o(\ln\ln X))$. The strict inequality for $\nu$ leaves a fixed positive multiple of $\ln\ln X$ in the logarithm of the ratio of sample size to key count. The two deletion bounds there remain negligible on multiplying their ratios by $3Q_X$. Indeed the first has exponent $(\gamma+\alpha+\beta-2+o(1))\ln\ln X$ in base two and the second also has a fixed negative margin by $\alpha+\beta<2$. The fixed power savings are unchanged, as are visibility and the odd pairing. [Counting at a fixed gap](chen-repeated.md#4-counting-at-a-fixed-gap) still gives $X^\rho$ distinct gaps for some fixed $\rho>0$, so we discard the gaps through $m^3$. Its upper bound for the gaps gives (1) on reducing $c$.

## 3. Exact pairing at each offset

Fix $i\in I$, $1\le j\le2m$, and put
$$
                       k=D+j-i .
$$
Both $i,k$ are positive and below $3A$. If $k\in I$ it is in the opposite interval since $D-i$ lies there and $j\le 2m<R$ is less than the separation of the intervals. The map $i\mapsto k$ is an involution on those matched indices, without fixed points. By the exponents in $M$, we have $ik\,\operatorname{rad}(ik)\mid M$ on a match. For $b=n$ or $n+G$ it follows that
$$
 \varphi(i)\varphi(t_i(b)+j)
     =\varphi(i)\varphi(k)\varphi(Mb/(ik)+1)
     =\varphi(k)\varphi(t_k(b)+j).                             \tag{5}
$$
The quotient $Mb/(ik)$ is divisible by every prime of $ik$, so both applications of multiplicativity hold even when $i,k$ have common factors. Opposite signs cancel these terms exactly on each side separately.

Write $E_j=\{i\in I:D+j-i\notin I\}$. At most $2j$ indices fail the interval condition. For the others a prime above $y$ divides $k$. We record a count that will also be used in the lower bound. In any integer interval of length $R$ contained in $[1,3A]$ the number of integers with such a factor is
$$
 R\sum_{y<p\le 3A}\frac1p+O(\pi(3A))
           =\left(\frac32+o(1)\right)R\frac{\ln B}{B}.          \tag{6}
$$
There is at most one such factor, with exponent one, since $y^2>3A$. The error is $O(RH^2/B)=o(R\ln B/B)$. By partial summation of the prime number theorem the sum is $(1+o(1))\ln(3A/y)/B+O(1/B)$, and $\ln(3A/y)=(3/2+o(1))\ln B$. This proves (6), $|I|=(2+o(1))R$, and (3) since $m=o(R\ln B/B)$.

For $i\in E_j$ write $k=vp$ with $p=1$ if $k$ is $y$-smooth and $p>y$ its unique large prime otherwise. Then $v$ is $y$-smooth, and $M/(iv)$ is integral and divisible by every prime through $y$. Define
$$
                     q_b=\frac{M}{iv}b+p \qquad(b=n,n+G).
$$
These are integers with no prime factors through $y$. The two original inputs equal $v q_b$, with $(v,q_b)=1$. Consequently the exact contribution from this pair, before the factor $2^{-j}$, is
$$
 \epsilon_i\varphi(i)\varphi(v)
       \left(\frac{MG}{iv}-U(q_{n+G})+U(q_n)\right),\qquad
 U(q)=\sum_{\substack{d\mid q\\1<d<q}}\varphi(d).              \tag{7}
$$
Indeed $\varphi(q)=q-1-U(q)$. Each queried divisor in $U(q)$ is odd and at most $4X/(vy)$, since its complementary divisor is larger than $y$. At a smooth unmatched $k$ even $v=k\asymp A$ is available. The small weights $\varphi(i),\varphi(v)$ are computed once from the indices. The asserted size bound on the queried proper divisors concerns the sums $U$.

Finally $\varphi(a)\le a$ bounds the two tails past $2m$ by $O(X2^{-2m})$ per index before the factor $\varphi(i)$. This proves the truncation error.

## 4. Relation to the original strict pair

Write $j_0$ for the smaller original center and $K$ for the strict return depth. Each translated exponent $t$ gives legal depth $K+t+1-j_0$ between $.88X+O(1)$ and $1.20X+O(1)$ by the [position bounds](mobius-digit.md#1-the-two-positions). The odd pairing concerns the original two positions at $K$. The aggregate coefficients $\varphi(i)$ are even.

Exactly over the reals the difference at $i$ in (2) equals
$$
 \sum_{a=0}^{M/i-1}\big(T_{t_i(n)+(a+1)G}-T_{t_i(n)+aG}\big).
$$
Modulo one each summand equals $2^{t_i(n)+aG}(2^G-1)S$ for $S=\sum_{j\ge1}2^{-j}\varphi(j)$. Thus rationality gives the integrality in Section 1 because $Q_X\mid g$ absorbs the order of eight modulo any fixed odd denominator. In fact the sum then belongs to $\gcd_{i\in I}\varphi(i)\,\mathbb Z$.

If the [five weights](five-weights.md#2-the-local-implication) avoid all three forbidden outputs throughout the original scan, each of the same summands has distance $O(2^{-.01X})$ from an integer. To see this write its starting exponent $t$ as $3l-3+u$ with $1\le u\le3$. The three-step implication bounds the distance of $2^{3l-2}(2^G-1)S$ from the integers by $28/1024$ through two indices before the scan ends. The nearest integers multiply by eight at successive indices since $9\cdot28/1024<1$. There are at least $.01X$ further indices for the $l$ in question. Multiply by $2^{u-1}$ after using this geometric improvement. The total absolute weight in the telescopes is at most $2RM$. Therefore avoidance puts the sparse sum of (7) with weights $2^{-j}$ within $O(AR/X)$ of the integers as well. The shift length in (2) varies with the index, while the individual translated comparisons in this implication all have the same physical gap $G$ and odd pairing.

## 5. A model for the real second moment

Write $f(a)=\varphi(a)/a$ and use $q_b$ from Section 3 with the dependence on $i,j$ implicit. Let
$$
 Z_0(n)=\sum_{1\le j\le2m}2^{-j}\sum_{i\in E_j}
       \epsilon_i f(i)f(v)\big(f(q_{n+G})-f(q_n)\big).
$$
For every fixed $D$ and every fixed $C>0$ we have
$$
                       Z(n)=Z_0(n)+O_C(m^{-C}).                 \tag{8}
$$
Indeed the exact factor multiplying $f(i)f(v)f(q_b)$ after normalization is $(Mb+ik)/(Mn)$. The total error is $O(R(G/n+A/X)+R/X^2)$ by Section 2 and the tail estimate.

For each prime $y<l\le m^3$ put
$$
 \begin{aligned}
   r_{i,j,\sigma}(l)&=-\sigma G-i(D+j-i)M^{-1}\pmod l
                                                     &&(\sigma=0,1),\\
   L_l(n)&=-\frac1l\sum_{j\le2m}2^{-j}\sum_{i\in E_j}
             \epsilon_i f(i)f(v)
             \big(\mathbf1_{n\equiv r_{i,j,1}(l)\bmod l}
                   -\mathbf1_{n\equiv r_{i,j,0}(l)\bmod l}\big),\\
   L(n)&=\sum_{y<l\le m^3}L_l(n).
 \end{aligned}                                                  \tag{9}
$$
The roots test divisibility of $q_{n+\sigma G}$ by $l$. Introduce the independent model $L_*=\sum_l L_l(n_l)$ with $n_l$ independent uniform residues modulo their respective primes. Its individual summands have mean zero.

We claim that outside a fraction $O_C(m^{-C})$ for every fixed $C$, and also in root mean square,
$$
                         Z(n)=L(n)+O(m^{-1+o(1)}).             \tag{10}
$$
Indeed each $q_b$ has mean divisor count $O(m)$ on our interval of $J_0\asymp AX/M=X^{1-o(1)}$ integers. No prime dividing the slope divides $q_b$, by the exclusion of all primes through $y$. Count divisors through $\sqrt{4X}$ at cost at most $1/d+O(1/J_0)$ each and double. Since $\tau(q_b)\ge2^{\omega(q_b)}$, a union bound over $O(Rm)$ inputs gives $\omega(q_b)\le B^2$ simultaneously outside the stated exception. On the retained set
$$
              f(q_b)=1-\sum_{\substack{l\mid q_b\\y<l\le m^3}}
                       \frac1l+O(B^4/y^2+B^2/m^3)
$$
by expanding the product and bounding terms of degree at least two by $O((\sum_{l\mid q_b}1/l)^2)$. The constant terms cancel in $Z_0$. The summed error is $O(R(B^4/y^2+B^2/m^3))=m^{-1+o(1)}$. Both $Z$ and $L$ are polynomially bounded everywhere, proving (10) also in root mean square.

For each $l$, in any one residue modulo $l$ and at fixed $j,\sigma$, at most $O(1+R/l)$ terms are active by the quadratic in (9) on two intervals of length $R$. Thus
$$
                \|L_l\|_\infty\ll (1+R/l)/l\le m^{-1+o(1)} .
$$
Actual moments of $L$ through degree $m/(100B)$ differ from those of $L_*$ by at most $X^{-.7}$ for large $X$. More generally the same bound holds if all $L_l$ are multiplied by a common factor as long as their new sup norms are at most one. Indeed the expansion at degree $r$ has at most $m^{3r}$ prime tuples. Each product has period at most $m^{3r}$ and its mean over a period is the independent mean, with repeated primes using the same residue. The total error is $O(m^{6r}/J_0)\le X^{-.7}$.

## 6. Upper bound for the whole sum

At fixed $j,\sigma$ consider the centered indicator sum over $i$ in (9) for one prime $l$, before multiplication by $1/l$. For indices $i,i'$ the covariance of their indicators is bounded absolutely by
$$
           \frac{\mathbf1_{r_{i,j,\sigma}(l)
                                 =r_{i',j,\sigma}(l)}}{l}
                             +\frac1{l^2}.
$$
For fixed $i$ there are $O(1+R/l)$ possible $i'$ giving equality of roots, again by the quadratic. The weights $f(i)f(v)$ are at most one. Summing the variances over independent primes, now including the factors $1/l$, gives the bound
$$
      \ll |E_j|\sum_{l>y}\left(\frac1{l^3}+\frac{R}{l^4}\right)
      \ll |E_j|\frac{1+R/y}{y^2\ln y}\le m^{-1+o(1)}
$$
by the prime counting upper bound and partial summation, with sums over primes. The two means agree. The triangle inequality in mean square over the sides and the geometric weights proves the upper bound for $\mathbb E|L_*|^2$. By Section 5 it transfers to $\mathbb E_n |Z|^2$ for every $D$.

## 7. Isolating surviving terms for a lower bound

We use the full summands $L_l(n_l)$ of (9) for primes $10A<l<20A$. Their variances add by independence and are bounded in sum by $\mathbb E|L_*|^2$.

Use as anchors all nonsmooth $k$ in $I_-$ except its first integer, where nonsmooth means having a prime factor above $y$. There are $\asymp R\ln B/B$ anchors by (6). For each anchor $k$, the index $i=D+1-k=D-(k-1)$ is in $I_+$, and whenever $i$ is smooth it belongs to $E_1$. We seek to isolate the lower-side residue of this $i$ at $j=1$ in (9).

Fix $k$. Omit from the prime interval the divisors of the nonzero integers
$$
          (h-1)k+\sigma MG,\qquad
           1\le h\le H,\quad \sigma=0,1,\quad (h,\sigma)\ne(1,0).
$$
There are $O(Hm/\ln A)=o(A/\ln A)$ such primes. For each remaining $l$, vary $D$ over the $RH^2$ choices. A competing term at $h\le H$ and side $\sigma$ has index $i'$ in one of the two intervals. If it lies in $I_-$ set $b=i'$, otherwise set $b=D+h-i'\in I_-+h$. Equality of residues with the anchor requires
$$
                b(D+h-b)+\sigma MG\equiv k(D+1-k)\pmod l .
$$
For $b\ne k$ this specifies at most one $D$ since $b,k<l$ and the interval of variation is shorter than $l$. The cost is $O(RH)$ values of $D$ over the offsets and sides. For $b=k$ the exclusions leave only $(h,\sigma)=(1,0)$, and the left index $i'=k$ is absent by nonsmoothness. The right index is the anchor itself. Also $D+1-k$ fails smoothness on only $o(RH^2)$ choices of $D$ by (6), partitioning into intervals of length $R$.

The fraction of all anchor, prime and $D$ triples excluded is $o(1)$. By Markov’s inequality, for a proportion $1-o(1)$ of the $D$ we have
$$
                     \gg (R\ln B/B)(A/\ln A)
$$
isolated pairs $(k,l)$. At fixed $l$ the isolated roots for these anchors are distinct. At such a root the $j=1$ term inside (9) has magnitude $\gg(\ln B)^{-2}$ before the factor $1/l$. Indeed for $a\le3A$, the factors through $\ln(3A)$ give $f(a)\gg1/\ln\ln(3A)$ after allowing the remaining primes, whose reciprocal sum is bounded since their number is $O(\ln(3A))$. This applies to $i$ and $v$. At each $j>H$ the quadratic in (9) gives at most two indices per side at that residue since all indices lie below $l$. Thus the entire remaining contribution is $O(2^{-H})=o((\ln B)^{-2})$ there.

Each isolated pair contributes $\gg l^{-3}(\ln B)^{-4}$ to the second moment of $L_l$, including the probability $1/l$ of that residue. The resulting lower bound is
$$
             \mathbb E |L_*|^2
                 \gg \frac{R\ln B}{B A^2\ln A\,(\ln B)^4}
                 =m^{-1-o(1)} .
$$
With $\sigma_*^2=\mathbb E|L_*|^2$ and $\sigma^2=\operatorname{Var}_n Z(n)$, the moment comparison and (10) now give
$$
          \sigma/\sigma_*=1+O(m^{-1/2+o(1)}),\qquad
          |\mathbb E_n Z|\le m^{-1+o(1)}.
$$
This proves (4) and its variance version.

## 8. A normal law for the complete real sum

Fix $D$ as in Section 7. Set $W=L/\sigma_*$ and $W_*=L_*/\sigma_*$. Each independent summand $\xi_l=L_l(n_l)/\sigma_*$ of $W_*$ is bounded by
$$
                      d_0=\max_l\|L_l\|_\infty/\sigma_*
                             \le m^{-1/2+o(1)}.
$$
Their variances sum to one. Take $K$ to be the largest even integer at most $\min(m/(100B),1/(100d_0^2))$. Then $K=m^{1-o(1)}$. By the last paragraph of Section 5 the moments of $W,W_*$ through degree $K$ differ by at most $X^{-.7}$ each.

For $|u|d_0\le 1/2$, Taylor expansion and centering give
$$
        \mathbb E\exp(u\xi_l)\le\exp(Cu^2\mathbb E\xi_l^2)
$$
with absolute $C$. Apply independence with $u=\pm\sqrt K$, and use the degree $K$ term of the hyperbolic cosine to get
$$
                   \mathbb E |W_*|^K\le (C_1\sqrt K)^K .
$$
The same estimate holds for $W$ with a change of constant. Let $\psi,\psi_*$ denote the two characteristic functions in the convention $\mathbb E\exp(itW)$. Taylor expansion through degree $K-1$ and the bounds on moments imply, for $|t|\le\sqrt K$,
$$
             |\psi(t)-\psi_*(t)|
                \le X^{-.6}|t|+(C_2|t|/\sqrt K)^K .
$$
Indeed the total moment error is at most $X^{-.7}|t|\exp(|t|)$, and the Taylor remainder uses the absolute $K$th moment divided by $K!$.

For $|t|d_0$ sufficiently small, the logarithm of the product of independent characteristic functions satisfies
$$
           \log\psi_*(t)=-t^2/2+O(d_0|t|^3).
$$
For each summand the cubic error is bounded by a constant times $|t|^3 d_0\mathbb E\xi_l^2$. The error from expanding the logarithm obeys the same bound since $\mathbb E\xi_l^2\le d_0^2$. On $|t|\le T=c_0\sqrt K$ with $c_0>0$ sufficiently small this yields
$$
       |\psi_*(t)-\exp(-t^2/2)|
                       \ll d_0|t|^3\exp(-t^2/4).
$$
Esseen's smoothing inequality against the standard normal now gives a uniform distribution-function error for $W$ bounded by
$$
  \ll T^{-1}+\int_0^T
        \frac{|\psi(t)-\exp(-t^2/2)|}{t}\,dt
  \ll T^{-1}+d_0+X^{-.6}T+(C_2c_0)^K
  \le m^{-1/2+o(1)},
$$
on choosing $C_2c_0<1/2$. By (10) and the bounded normal density this transfers to $Z/\sigma_*$. Replacing $\sigma_*$ by $\sigma$ costs $O(m^{-1/2+o(1)})$ since the normal density times $|x|$ is bounded. This proves the assertions about intervals.

## 9. Large moduli for the unnormalized sum

Split the $n$ interval into $\lceil m^2\rceil$ consecutive intervals of equal length up to rounding. Only the length of the sample in Section 5 changes in the proof of the normal law, and each new length is still $X^{1-o(1)}$. The model, its $\sigma_*$, and the good $D$ of Section 7 are unchanged. Thus $Z/\sigma_*$ has distribution-function error $m^{-1/2+o(1)}$ against a standard normal on each interval.

On a piece starting at $n_0$, put $V=\mathcal L(n)/(Mn_0\sigma_*)$. Then $V=(n/n_0)Z/\sigma_*$ with $n/n_0=1+O(m^{-2})$. Comparing distribution functions at the two extreme scaling factors gives the same error for $V$. For $Q$ as in Section 1 put $a=Mn_0\sigma_*/Q$, so
$$
                        m^{\epsilon-o(1)}\le a\le m^{1/2-\epsilon+o(1)} .
$$
Inside $|V|\le B$, membership of $aV\bmod1$ in a given arc consists of $O(1+aB)$ real intervals. The normal comparison costs $O((1+aB)m^{-1/2+o(1)})$, including the tail outside this range by the Gaussian bound. A standard normal multiplied by $a$ has discrepancy $O(1/a)$ modulo one, by comparing the integral over each unit interval with its average density and summing the total variation of that density. Thus the discrepancy on each piece is $m^{-\epsilon+o(1)}$, and averaging proves the claim.

This is a fractional-part estimate for the complete sum at large moduli. It still allows $\mathcal L(n)$ to be integral, and the fractional part of the sparse sum of (7) at modulus one remains open.
