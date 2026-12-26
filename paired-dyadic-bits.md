# High dyadic harmonics of the actual integer labels

Consider the difference of two length-$m$ proper-divisor labels. In a block of $R$ bits chosen using prime divisibilities in the past and future, the first $R-O(\ln B)$ bits are jointly asymptotically uniform even given those divisibilities. With a coarse location of the start, the data also determine the corresponding omitted sum to absolute accuracy $\exp(-m^{1/2-\epsilon})$. This accuracy falls short of one wavelength of the harmonic. The result leaves the full omitted phase open.

## 1. Statement

Keep the original [odd pair and disjoint progression](paired-disjoint.md#1-the-statistic) and [alternating sums](paired-alternating.md#1-statement). Use the operator $f(N)-f(N+1)$ in (2) of the latter note. This chooses the sign at the first pair to be positive. Write $A=A_2(t)$ for the resulting actual sum of two individually centered labels and $E=E_2(t)$ for the omitted sum. The variable $t=3n_0-3+j_0$ with $4\mid n_0$, $.852X\le n_0\le .878X$ and $0\le j_0\le11$ is uniform on the consecutive interval $I$ of that note, of length $.078X+O(1)$. Put
$$
 h=3H,\quad c_{u,v}=m+2Nh+uh+vG,\qquad
 \epsilon_{u,v}=(-1)^v(1,-1,-1,1)_u
 \qquad(0\le u\le3,\ 0\le v\le1)
$$
using zero-based indexing. Write $c$ for one of these eight offsets and $\epsilon_c$ for its sign. The condition on the auxiliary prime $p_*$ ensures disjointness of all eight length-$m$ windows as in the disjoint construction. We use
$$
 L=\ln X,\quad B=\ln L,\quad b=\sqrt{6B/\ln B},
 \qquad Z=X^{1/B^{24}},\qquad T=m^{1/2-\epsilon}
$$
for fixed $0<\epsilon<1/2$. Choose any positive integer $R$ with $\ln B=o(R)$ and $R=o(b)$.

Give the following record $\mathcal R$ of $t$.

* Use the cell of any fixed partition of $I$ into at most $\exp(3T)$ consecutive intervals, and the residue of $t$ modulo any fixed integer $1\le D\le Z$.
* For $0\le j\le\lfloor3B\rfloor$ and all eight $c$, record the odd prime divisors through $Z$ of $t+c-j$.
* For $1\le j\le\lceil4T\rceil$ and all eight $c$, record the prime divisors through $\exp(4T)$ of $t+c+j$.

Define the recorded scores and adaptive level by
$$
 U_{c,j}=j+\sum_{\substack{2<p\le Z\\p\mid t+c-j}} v_2(p-1),\qquad
 k=\min\left(\lfloor3B\rfloor,\ R+\min_{c,j} U_{c,j}\right).
$$
Here and below the sums indexed by $p$ use primes.

**Theorem.** Uniformly in the gap, step, partition and modulus, the conditional law of
$$
 W=\left\lfloor 2^s\{2^{m-k} A\}\right\rfloor,
 \qquad s=\lfloor(1-\eta)R\rfloor,\qquad 0<\eta<1
                                                               \tag{1}
$$
has mean total variation distance $o(1)$ from uniform on $0,\ldots,2^s-1$ for each fixed $\eta$. The conditioning is on the whole record $\mathcal R$ and the mean is over records. This holds also if any real function of the record is added inside the fractional part.

More precisely, for integer $s$ the conclusion holds throughout $1\le s\le R-C_0\ln B$ with an absolute $C_0$. The order of this loss is necessary for the stated level $k$. For $s\ge R-9\ln B$ the mean distance tends to one, also after a translation by any function of the record.

For example choose intervals of length at most $2X\exp(-2T)$ and $D=1$. There is a function $\widetilde E$ of the record with
$$
 |\widetilde E-E|\le e^{-T}
$$
uniformly. Thus $\{2^{m-k}(A-\widetilde E)\}$ has the uniform-bit conclusion of (1). If $S$ is rational, $A=E$ exactly for all sufficiently large $X$, so the same conclusion must then hold for $\{2^{m-k}(E-\widetilde E)\}$. Since $2^{k-m}=X^{-1+o(1)}$, the approximation alone cannot exclude this.

## 2. One site supplies the bits

The sieve identity $V(z)+\varphi(z)=z F_P(z)-\mathbf1_{(z,\Pi)=1}$ is affine on progressions of step $h$. The four signed coefficients in $u$ annihilate affine functions. The reference cancels modulo one in $A$. Consequently
$$
 \begin{aligned}
 2^m A&\equiv -\sum_c\epsilon_c\sum_{j=0}^{m-1}
                      2^j\varphi(t+c-j)\pmod{2^m},\\
 E&=\sum_c\epsilon_c\sum_{j\ge1}2^{-m-j}\varphi(t+c+j).
 \end{aligned}                                                  \tag{2}
$$
For the approximation in Section 1 truncate the second line at $\lceil4T\rceil$, replace the linear factor $t+c+j$ in each totient by the value at the left endpoint of the cell, and keep the multiplicative factors through $\exp(4T)$. The respective costs are $O(2^{-4T})$, $O(e^{-2T})$ and $O(m e^{-4T})$ since each argument in range has $O(m)$ distinct prime divisors.

With probability $1-o(1)$, the least recorded score is $2B+o(B)$, its gap to every other score exceeds $2R$, and simultaneously
$$
 0\le j+v_2(\varphi(t+c-j))-U_{c,j}\le C\ln B                   \tag{3}
$$
at all recorded backward sites for an absolute $C$.

Here are details for the shifted windows. Couple the scores minus $j$ to independent compound Poisson variables of parameter $B$ and mark probabilities $2^{-l}$, $l\ge1$, with simultaneous error $O(\ln B)$ outside probability $o(1)$. Use the [interval coupling](midpoint-law.md#2-a-simultaneous-approximation-on-intervals) with retained primes $L^{10}<p\le Z$ excluding the prime divisors of the product $\Delta$ of all nonzero pairwise differences of the backward shifts. The shifts are distinct, and $\ln|\Delta|=O(B^2 L)$. With $w_p=v_2(p-1)$ the extra excluded primes above $L^{10}$ cost
$$
 \sum_{p\mid\Delta,\ p>L^{10}} 2^{w_p/4}/p
 \ll B^2 L (L^{10})^{-3/4}=o(1).
$$
The [weighted prime sums](prime-poisson.md#1-weighted-prime-sums) give
$$
 \sum_{l\ge1}2^{l/4}
 \left|\sum_{p\ \mathrm{retained},\ w_p=l}1/p-B2^{-l}\right|
 +\sum_{2<p\le4X,\ p\ \mathrm{omitted}}2^{w_p/4}/p
 \ll \ln B.
$$
Indeed $\ln\ln Z=B-24\ln B$ and $\ln\ln(L^{10})=O(\ln B)$. At retained primes each of the $O(B)$ sites has a distinct class. Inclusion-exclusion through $\lceil B^3\rceil$ hits as in the coupling costs $o(1)$ since the expected count is $O(B^2)$ and $(O(B)Z)^{\lceil B^3\rceil}=X^{o(1)}$. Replacing categorical hits by independent Poisson counts costs $O(B^2/L^{10})$. The unmatched Poisson marks have exponential moment at $2^{1/4}$ of size $B^{O(1)}$ per site. So does the omitted actual weight at odd primes, by expanding the product on squarefree divisors $d\le4X$ and bounding the divisibility probability by $O(1/d)$ on $I$. The power of two is handled by geometric counting. A union bound gives (3) and the asserted coupling, for $C$ large enough.

The [single-tilt bounds](poisson-extremes.md#1-a-single-exponential-tilt) give the least score in the independent model as
$$
 a+O_{\Pr}(b),\qquad
 a=2B-b\big(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\big).
$$
Indeed the expected number through $a+bx$ tends to $8e^x$ by summing the distribution function with the linear penalty, and the largest individual probability tends to zero. The probability of no such score tends to $\exp(-8e^x)$. For fixed $x$, at any value through $a+bx$ the sum of the point probabilities is $O_x(1/b)$ by the same tilt. Thus the chance of two scores within $3R$ of one another below this cutoff is $O_x(R/b)$ by independence. If the minimum lies below $a+b(x-1)$, a second score within $3R$ would lie below $a+bx$ eventually. Letting $x$ grow proves the gap claim since the coupling costs $o(R)$.

Restrict to the record event of a unique winner $(c,j)$ with gap $>2R$ and minimum $\le 5B/2$. On this event $k=R+U_{c,j}$, and by (2)
$$
 2^{m-k} A\equiv -\epsilon_c\varphi(n)/2^{k-j}\pmod1,
                    \qquad n=t+c-j.                            \tag{4}
$$
All other recorded terms vanish by the lower inequality of (3), which is deterministic. Later penalties exceed $k$.

## 3. Three prime factors and short boxes

We will restrict to a single set $\mathcal G$ of probability $1-o(1)$, independently of the harmonic used to test (1). Start with the record event of Section 2. Factor the winning $n$ as
$$
 n=a p q r,\qquad p>q>r>Y=X^{1/B^8},\qquad P^+(a)<r,
$$
where $p,q,r$ are primes and $P^+(1)=1$. This costs $o(1)$ in probability even after allowing $O(B)$ choices of winner. Indeed at one site the primes in $(Y,X^{1/B^2}]$ have reciprocal sum $6\ln B+O(1)$. Inclusion-exclusion through $\lceil B\rceil$ hits compares their record to independent hits of probability $1/p$, with error $o(B^{-6})$, by the same factorial bound and $(2X^{1/B^2})^{\lceil B\rceil}=X^{o(1)}$. The model probability of at most two hits is $O(B^{-6}(\ln B)^2)$. Prime squares above $Y$ cost $O(1/Y)$ by counting multiples. Also require
$$
 v_2(\varphi(a))\le k-j-R+C\ln B.                               \tag{5}
$$
This loses $o(1)$ by (3) and multiplicativity. Also $v_2(\varphi(a))\ge k-j-R$ at our winner, since every recorded odd prime factor of $n$ divides $a$. We include this deterministic lower bound in the restriction on $a$.

Take a geometric grid of ratio $1+\tau$, $\tau=\exp(-10T)$ starting at $Y$ for the three primes. Discard points where two occupy the same interval. At one site this costs
$$
 \ll\sum_{Y<p\le4X}(\tau p+1)/p^2=o(B^{-2})
$$
by counting multiples of the product. In each remaining triple of boxes at fixed $a,c,j$, discard it if the range of $apqr-c+j$ straddles a cell boundary, including the ends of $I$. Every lost $t$ is within $O(\tau X)$ of one of at most $2+\exp(3T)$ boundaries. The total proportion lost is $o(1)$, since the winning factorization was unique. This finishes the definition of $\mathcal G$.

For fixed winner and fixed $k$, sum over $a$ satisfying (5) and the remaining ordered boxes mapping into a cell. The condition $r>P^+(a)$ is a restriction on $r$ alone. Take an integer cutoff $V$ satisfying
$$
 2\le V\le 2^{R-C\ln B-2}.
$$
At harmonic $0<|v|\le V$ the exponential of $v$ times the phase in (4) becomes
$$
 e\left(\frac{d(p-1)(q-1)(r-1)}{2^w}\right),\qquad
 w=k-j-v_2(\varphi(a))-v_2(|v|)\ge R-C\ln B-v_2(|v|),           \tag{6}
$$
with $2\le w\le R$, $d$ odd and $e(x)=\exp(2\pi i x)$. Consider complex weights $f_v(\mathcal R)$ satisfying
$$
                  \sum_{0<|v|\le V}|f_v(\mathcal R)|^2\le4
$$
on every record. In each sum with fixed $c,j,k$ multiply all these weights by the same record indicator imposing the winner, gap, minimum bound and level. Continue to write $f_v$ for the resulting weights. Extend the vector by zero to any inconsistent records.

## 4. Expanding the record

Within these boxes each record weight is a function of $pqr$. Use the **same** exponent
$$
 J=\max(R,v_2(D))
$$
at all harmonics. For each fixed odd residue of $pqr$ modulo $2^J$, the remaining data are the odd part of the residue modulo $D$ and the outcomes of divisibility tests at odd primes. Group these tests by prime $l$. Since $p,q,r>Y$, their product is a unit at every tested $l$. If $l\mid a$, all tests there are deterministic. Otherwise a hit of any one test prescribes one residue of $pqr\bmod l$, and that residue determines the whole list of hits at $l$. Discard impossible tests and combine repetitions. The default is no hit.

Use two groups of primes. Through $\exp(4T)$ there are $O(T)$ possible hit residues per prime. From there through $Z$ there are $O(B)$. In independent uniform unit residues, the respective mean numbers of hit primes are $O(TB)$ and $O(B^2)$ using $1/(l-1)$. Truncate the expansion in hit indicators through
$$
 d_1=\lceil TB^3\rceil,\qquad d_2=\lceil B^4\rceil
$$
selected primes in the two groups. Specifically, expand about the all-blank pattern by inclusion-exclusion, keeping the residue modulo $D$ as a separate parameter. The coefficient for a set of hits is the alternating sum over its subsets. We state the error for functions bounded by one, incurring an additional factor two for $f_v$.

For actual hit counts $n_1,n_2$ the pointwise error is at most $E_1+E_2+E_1E_2$, where
$$
 E_i=2^{d_i+1}\binom{n_i}{d_i+1}.
$$
For one group the truncation is exact through $d_i$ hits. Above this, the total absolute coefficients on values of the bounded function in the truncated operator, plus the omitted exact value, are at most $2^{d_i+1}\binom{n_i}{d_i+1}$. Indeed a subset of size $s\le d_i$ gets coefficient of absolute value $\binom{n_i-s-1}{d_i-s}\le\binom{n_i-s}{d_i+1-s}$ by the alternating binomial sum. Expand the two commuting operators as identity plus error to get the stated estimate.

The mean error is $O(\exp(-B^3))$ in the unit model. Indeed if $\mu_i$ is the mean in group $i$, then $\mathbb E E_i\le(2e\mu_i/(d_i+1))^{d_i+1}$ by factorial moments, and the two groups are independent. The estimate holds uniformly in the fixed dyadic residue. It also holds on averaging over the three prime boxes with normalization
$$
 M_i=\frac{\tau P_i}{\ln P_i}
$$
for a box $(P_i,(1+\tau)P_i]$ at each of the three variables, now indexed by $i=1,2,3$. Indeed every prescription in the error bound uses modulus at most
$$
 \exp(4T(d_1+1)) Z^{d_2+1}\le X^{1/B^{18}}=:D_*,
$$
since $T^2 B^3=o(L/B^{20})$. At fixed $q,r$ a prescription puts $p$ in a unit class modulo the product $f$ of the selected primes. The elementary sieve in Section 5 gives $O(M_1/\varphi(f))$ primes there since $D_*=P_1^{o(1)}$ and $\tau P_1=P_1^{1-o(1)}$. The count for $q,r$ is $O(M_2 M_3)$. Thus the same nonnegative factorial sums apply up to a constant.

Let $U=(\mathbb Z/2^J\mathbb Z)^\times$. Take $Q$ to be the least common multiple of the odd part of $D$ and all tested odd primes, and write $U_Q=(\mathbb Z/Q\mathbb Z)^\times$. The model for $pqr$ uses uniform probability measure on $U\times U_Q$. In particular, tests and the residue modulo $D$ use the same unit residue at shared primes. Interpret $f_v$ as functions on this product using the record in the given box, and put
$$
 \gamma_v=\|f_v\|_{L^2(U\times U_Q)},\qquad
 \sum_{0<|v|\le V}\gamma_v^2\le4.
$$
This model and the weights $\gamma_v$ can depend on $a,c,j,k$ and the boxes.

Fourier expand the truncated function $g_v$ in the second variable. Each term of the inclusion-exclusion expansion factors there through a divisor of $Q$ at most $D_*$, since the preceding modulus bound still holds with an extra factor $D$. Characters on $U_Q$ are induced by unique primitive characters, and all box primes are units modulo $Q$. Thus the truncated weight is
$$
 \sum_\chi F_{\chi,v}(pqr\bmod 2^J)\chi(pqr),\qquad
 \|F_{\chi,v}\|_{L^2(U)}\le\gamma_v+O(e^{-B^3}),                 \tag{7}
$$
summing over distinct primitive Dirichlet characters of odd conductors at most $D_*$. Indeed at $x\in U$ the coefficient is $\mathbb E_{y\in U_Q}g_v(x,y)\overline{\chi(y)}$. Replacing $g_v$ by $f_v$ changes this by $O(e^{-B^3})$ uniformly in $x$ by the mean error above. Jensen's inequality gives the bound $\gamma_v$ in $L^2(U)$ for the replacement.

## 5. A large sieve on each prime box

Write $u_0=|U|$. For a box of lower endpoint $P_i$, any prime weights $|\alpha_p|\le1$ supported there, and the characters in (7), set
$$
 A_\chi(x)=\frac{u_0}{M_i}
          \sum_{p\equiv x\bmod 2^J}\alpha_p\chi(p),\qquad x\in U.
$$
Use normalized counting measure on $U$. We have
$$
                \sum_\chi \|A_\chi\|_2^2\ll1,
                \qquad \|A_\chi\|_\infty\ll1 .                 \tag{8}
$$
We prove below the prime count in a unit class giving the second estimate. For the first it suffices by duality, separately at each $x$, to show
$$
 \sum_{\substack{p\text{ in the box}\\p\equiv x\bmod 2^J}}
       \left|\sum_\chi a_\chi\chi(p)\right|^2
             \ll \frac{M_i}{u_0}\sum_\chi |a_\chi|^2.             \tag{9}
$$
Indeed apply the dual bound to the prime weights, sum in $x$, and use $\sum_p |\alpha_p|^2\ll M_i$.

Let $z=P_i^{.05}$. For a modulus $f$ equal to $2^J$ or at most $D_*$ use the [elementary sieve weights](paired-alternating.md#3-two-estimates-used-in-the-mean-square) supported on squarefree $d\le z$ coprime to $f$. They satisfy $\lambda_1=1$, $|\lambda_d|\le d$ and
$$
 \sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}
    =J_f^{-1},\qquad
 J_f=\sum_{d\le z,\ (d,f)=1}\frac{\mu^2(d)}{\varphi(d)}
    \gg\frac{\varphi(f)}{f}\ln z.
$$
Indeed take $y_k=\mu(k)/(J_f\varphi(k))$ on $k\le z$ coprime to $f$ and zero otherwise, and $\lambda_d=d\sum_{j\le z/d}\mu(j)y_{dj}$. Inversion gives $\sum_{d:\, k\mid d}\lambda_d/d=y_k$, so the quadratic sum is $\sum_k\varphi(k)y_k^2$. Also $J_1\gg\ln z$ by the positive density of squarefree integers, and separating the primes of $f$ gives $J_1\le J_f\prod_{p\mid f}(1+1/(p-1))$.

Majorize the prime restriction inside the box by $(\sum_{d\mid n}\lambda_d)^2$. On any unit class modulo $f$, counting multiples of $[d,e]$ gives a sum of the majorant of size
$$
 \frac{\tau P_i}{f J_f}+O(z^4)\ll M_i/\varphi(f)
$$
since $f,1/\tau=P_i^{o(1)}$. This proves the prime counts in Sections 4 and 5. For (9) apply this majorant with $f=2^J$ to the whole character square. Its diagonal costs $O(M_i/u_0)\sum_\chi|a_\chi|^2$ since $|\chi(n)|\le1$.

For distinct primitive characters $\chi,\psi$, their product $\chi\bar\psi$ is nonprincipal modulo the least common multiple $l\le D_*^2$ of their conductors. On the progression $[d,e]\mid n$, $n\equiv x\bmod 2^J$ it vanishes identically if $([d,e],l)>1$, and otherwise sums to zero on each full period of length $l$ in the progression parameter. Summing the incomplete errors over $d,e$ costs $O(z^4 D_*^2)$ per pair of characters. There are $O(D_*^2)$ characters, so Cauchy–Schwarz bounds the whole error by $O(z^4 D_*^4)\sum|a_\chi|^2$. This proves (9) since $D_*,2^J,1/\tau$ are all $P_i^{o(1)}$.

## 6. The dyadic calculation

For any functions $A',B',C',F$ on $U$, odd $d$ and $2\le w\le J$ we have
$$
 \begin{aligned}
 &\left|\mathbb E_{x,y,z\in U}
       A'(x)B'(y)C'(z)F(xyz)
       e\left(\frac{d(x-1)(y-1)(z-1)}{2^w}\right)\right|\\
 &\qquad\le\sqrt{(w-1)2^{2-w}}\,
      \|A'\|_2\|B'\|_\infty\|C'\|_2\|F\|_2 .
 \end{aligned}                                                  \tag{10}
$$
Group by $u=xy$, so $(x-1)(y-1)=u+1-x-u/x$. Apply Cauchy–Schwarz in $u,z$. Since $(z,uz)$ is uniform on $U^2$, the factor from $C'(z)F(uz)$ is exactly $\|C'\|_2\|F\|_2$. In the other factor expand the square of the $x$ average with a second variable $x'$. The average over odd $z$ vanishes unless
$$
 x+u/x\equiv x'+u/x'\pmod{2^{w-1}},
 \qquad\text{equivalently}\qquad
 2^{w-1}\mid(x-x')(u-xx').
$$
Bound both $B'$ factors by their supremum. By symmetry in $x,x'$ and $2|ab|\le |a|^2+|b|^2$, the second factor squared is at most
$$
 \|B'\|_\infty^2\,\mathbb E_x\left[|A'(x)|^2
        \Pr_{u,x'}\big(2^{w-1}\mid(x-x')(u-xx')\big)\right].
$$

For fixed $x$, the residues $x-x'$ and $u-xx'$ are independent and uniform on the even residues modulo $2^J$. Indeed after fixing $x'$ the latter is still uniform there. Put $n=w-1$. For $n\ge2$ the probability is
$$
 \sum_{a=1}^{n-2}2^{-a}2^{1-(n-a)}+2^{2-n}=n2^{1-n}.
$$
Here $a$ is the exact valuation of the first difference below $n-1$, and the final term allows all larger valuations, including a zero difference. For $n=1$ the probability is one, again $n2^{1-n}$. This proves (10).

Apply (10) to (6) with $F=F_{\chi,v}$ from (7). Take the normalized prime sums from Section 5 for $A',B',C'$, including the restriction $r>P^+(a)$ in the third box. Multiplying the expectation in (10) by $M_1M_2M_3$ recovers the corresponding character term of the prime sum. Sum in $\chi$ using (8) in the first and third boxes by Cauchy–Schwarz and the uniform supremum bound in the second. By (7) and the mean truncation error of Section 4, the absolute value of the sum at $v$ over one triple of boxes at fixed $a,c,j,k$ is
$$
 \ll M_1 M_2 M_3\left(\sqrt{w2^{-w}}\,\gamma_v+e^{-B^3}\right).
                                                                    \tag{11}
$$
For this same triple, Cauchy–Schwarz in $v$ gives
$$
 \begin{aligned}
 \sum_{0<|v|\le V}\sqrt{w2^{-w}}\,\gamma_v
 &\le 2\left(R\,2^{-R+C\ln B}
               \sum_{0<|v|\le V}2^{v_2(|v|)}\right)^{1/2}\\
 &\ll R\left(V2^{-R+C\ln B}\right)^{1/2}.
 \end{aligned}
$$
Indeed for each valuation $a\le\log_2 V$ there are at most $2V/2^a$ such integers, and $\log_2 V\le R$. The estimate uses the joint bound on $\gamma_v$ in Section 4 before summing over triples.

For each fixed $c,j,k$ and each triple of boxes there are $O(X/(P_1P_2P_3))$ possible integers $a$. Each one-dimensional grid has $\sum_P\tau/\ln P\ll\ln B$ over all its lower endpoints from $Y$ through $4X$, by integration on the logarithmic scale. Thus the mass $M_1M_2M_3$ summed over all triples and cofactors is $O(X(\ln B)^3)$. There are $O(B^2)$ winner and level choices. Writing $\theta=2^{m-k}A$ and using the original record weights before restriction to each winner, we obtain
$$
 \left|\mathbb E_t\mathbf1_{\mathcal G}
          \sum_{0<|v|\le V} f_v(\mathcal R)e(v\theta)\right|
 \ll B^2(\ln B)^3
      \left(R\sqrt{V2^{-R+C\ln B}}+V e^{-B^3}\right).             \tag{12}
$$
All losses from the exceptional set can be treated once, since $\mathcal G$ is independent of the frequency.

## 7. Recovering the block

First take $s=\lfloor(1-\eta)R\rfloor$ and $V=\lfloor2^{(1-\eta/2)R}\rfloor$. Then $V$ satisfies Section 3, $2^s/V=o(1)$ and (12) is $o(1)$ since $\ln B=o(R)$. More generally, if $1\le s\le R-C_0\ln B$, take $C_0=C+20$ and $V=\lfloor2^{R-(C+10)\ln B}\rfloor$. These three properties still hold since $R\le\sqrt B$ eventually and $5\ln2>5/2$.

For each record choose any subset of the $2^s$ bins, and let $\mathcal H$ be the corresponding union of half-open arcs on the unit circle, translated back by any prescribed function of the record. Write $|\mathcal H|$ for its normalized length. We need an upper bound uniform in this record-dependent choice, including all endpoints. Set
$$
 \delta=(2^sV)^{-1/2},\qquad
 K_V(y)=\frac1{V+1}\left|\sum_{j=0}^V e(jy)\right|^2,\qquad
 \alpha=\int_{\|y\|>\delta}K_V(y)\,dy.
$$
The Fejér kernel has integral one. Its geometric sum bound gives $\alpha\ll1/(V\delta)=o(1)$. Enlarge each arc by $\delta$ at both ends to obtain $\mathcal H^+$, and form the trigonometric polynomial
$$
 P_{\mathcal R}=(1-\alpha)^{-1}\mathbf1_{\mathcal H^+}*K_V
                =\sum_{|v|\le V}f_v(\mathcal R)e(v\,\cdot).
$$
Every point of $\mathcal H$ receives the full mass $1-\alpha$ from $\|y\|\le\delta$ before division, so $\mathbf1_{\mathcal H}\le P_{\mathcal R}\le2$ everywhere for large $X$. Hence
$$
 f_0(\mathcal R)\le |\mathcal H|+O(2^s\delta+\alpha)=|\mathcal H|+o(1),
 \qquad \sum_{|v|\le V}|f_v(\mathcal R)|^2\le4
$$
by the length of $\mathcal H^+$ and Parseval. Applying (12) gives
$$
 \Pr_t(\{\theta\}\in \mathcal H)
 \le\Pr(\mathcal G^c)+\mathbb E_t\mathbf1_{\mathcal G}P_{\mathcal R}(\theta)
 \le\mathbb E_t|\mathcal H|+o(1).
$$
On each record of positive probability, select all bins whose conditional probability exceeds $2^{-s}$. The excess on this union over its length equals the conditional total variation distance. Averaging proves (1) and the stronger range claimed in Section 1.

## 8. Why some bits must be lost

At each backward site $n=t+c-j$, consider the number of prime factors in $(Z,X^{1/B^2}]$, counted without multiplicity. The comparison with independent Bernoulli hits in Section 3 applies unchanged, now with mean $22\ln B+O(1)$. For the model count $D'$,
$$
 \Pr(D'<10\ln B)
 \le 2^{10\ln B}\mathbb E\,2^{-D'}
 \le \exp\big((10\ln2-11)\ln B+O(1)\big)=o(B^{-1}).
$$
Thus with probability $1-o(1)$ all backward sites have at least $\lfloor10\ln B\rfloor$ such factors. Each contributes at least one extra power of two to its totient beyond the recorded score. By (4), except on a set of probability $o(1)$, $\{\theta\}$ belongs to the fixed grid of denominator $2^{R-\lfloor10\ln B\rfloor}$. A translation depending on the record just translates this grid on that record. For $s\ge R-9\ln B$ the fraction of bins meeting the translated grid is at most $2^{R-\lfloor10\ln B\rfloor-s}=o(1)$. Their mean conditional mass is $1-o(1)$, proving the total variation lower bound.
