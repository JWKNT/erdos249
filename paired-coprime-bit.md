# One free bit in the full coprime-count sum

The [two-cutoff comparison](paired-coprime-spread.md) can work with just one free bit of the endpoint totient. The center may depend on prime divisibilities at both the earlier and later inputs. We obtain the estimate by making three prime factors of one endpoint vary while keeping their product fixed modulo a power of two.

## 1. Statement

Keep the original strict pair, signs, gap $G$, range $2.58X\le t\le2.60X$, $m,s,W$, $\mathcal T_k$ and complete sums $R_k(t)$ of [the coprime-count estimate](paired-coprime-spread.md#1-result). In particular $s=\lceil m^{1/4}\rceil$, $W=\lfloor\sqrt m/\ln m\rfloor$, and
$$
 R_k(t)=\sum_{j=1}^{m-k+2s}2^{-j}
    \big(u_{2^k}(t+k+G+j)-u_{2^k}(t+k+j)\big),\qquad
 u_B(a)=\#\{1\le v\le a/B:(v,a)=1\}.
$$
For $1\le h\le\lceil\log_2 m\rceil$ restrict to
$$
 \mathcal T_k(h)=\{t\in\mathcal T_k:2^{k-h}\mid\varphi(t+k)\}.
$$

Fix $0<c<C<\sqrt{.4736/2}=.48662\ldots$. There is a constant $\delta>0$ depending only on $C$ with the following property. For each $k$ the record $\mathcal R_k(t)$ may contain

* $t\bmod D_k$ for any fixed $1\le D_k\le X^\delta$ with all its prime factors at most $\exp(m^{.9})$,
* the prime divisors up to $2^{\delta\sqrt m}$ at each of at most $2\sqrt m$ arbitrary fixed shifts $t+a$.

For example one can include the two full prefixes and the next $\lfloor\sqrt m/2\rfloor$ slots on each side, and $\lfloor\delta\log_2 X\rfloor$ low bits of $t$.

**Theorem.** At every sufficiently large scale, for each $h$ as above, all but $O((h+6)\ln m)$ integers $k\in[c\sqrt m,C\sqrt m]$ have the following property. For every allowed record and every real function $\beta_k$ of it, at least $X^{1-k^2/m-o(1)}$ distinct $t\in\mathcal T_k(h)$ satisfy
$$
 \|R_k(t)-\beta_k(\mathcal R_k(t))\|
       \ge \frac{1-2^{-h}}4-\frac1{m^2}.                         \tag{1}
$$
The exceptional set may depend on the strict pair and $h$. In particular $h=1$ gives distance $1/8-o(1)$ with just one free bit. Taking $h=\lceil\log_2 m\rceil$ gives distance at least $1/4-1/m$ with $O((\ln m)^2)$ exceptions.

By the [prefix identity](paired-coprime-spread.md#1-result) we have on these starts
$$
 R_k(t)\equiv 2^t(2^G-1)S+\frac{\varphi(t+k)}{2^k}
                +O(2^{-s})\pmod1 .                              \tag{2}
$$
When $h=1$ the last totient term is either zero or $1/2$ modulo one. The estimate leaves both possibilities in the sample. Under rationality that term alone would predict $R_k$ to $O(2^{-s})$. We do not get (1) on the [forced half-turn](paired-periodic-lift.md) alone.

## 2. Two estimates for prime sums

Fix $\alpha>1/.4736$ and $0<\epsilon<.01$ with $\alpha C^2<1/2-4\epsilon$. Write $L=\ln X$ and $K=100/\epsilon$. Call a primitive character of conductor at most $X$ bad if it has a zero with
$$
       \Re z\ge1-K\ln m/L,\qquad |\Im z|\le m^{500}.
$$
By the [log-free density estimate of Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17) there are at most $O(m^{7.5K})$ bad characters, taking the conductor and height bounds $X,X$ and exponent $5/2$. Let $\mathcal E$ be the set of all prime divisors of their conductors. It has size $O(m^{7.5K+1})$.

Fix $0<\kappa<\epsilon/10$ small enough that among bad characters with conductor $f\le X^\kappa$ and $P^+(f)\le\exp(m^{.9})$ there is at most one, which if present has an odd prime in its conductor. Here $P^+$ is the largest prime factor, with $P^+(1)=1$. Indeed apply [Banks–Freiberg–Maynard, Lemma 4.1](https://arxiv.org/pdf/1404.5094#page=7) with $T=X^\kappa$ and $P=T^{2/\ln\ln T}$. Eventually $P>\exp(m^{.9})$, $\exp(\ln P/\sqrt{\ln T})>m^{500}$ and the lemma's width $c_0/\ln P$ exceeds $K\ln m/L$ for sufficiently small $\kappa$. The exceptional conductor has $P^+(f)\gg\ln\ln T$.

Choose a fixed smooth nonnegative weight $w$ supported in $(1,1.001)$ of integral one. For $X^{2\epsilon}\le A\le X^{.5}$ write
$$
 S_A(\chi)=\frac1A\sum_{p\ \mathrm{prime}}(\ln p) w(p/A)\chi(p).
$$
For a character induced by a primitive character of conductor at most $X$ which is not bad, provided the inducing and induced values coincide in the prime range, we have
$$
                 S_A(\chi)=\mathbf1_{\chi\ \mathrm{principal}}
                                    +O(m^{-100}).                 \tag{3}
$$
Indeed use the [smoothed explicit formula](prime-transfer.md#1-a-summable-estimate-for-primitive-twists). Replacing the prime sum by the von Mangoldt sum costs $O(A^{-1/2}L^2)$. The Mellin transform of $w$ is $O((1+|\Im z|)^{-4})$ on the critical strip, and the local zero count in a unit interval at height $v$ is $O(L+\ln(2+|v|))$. Zeros up to height $m^{500}$ cost $O(Lm^{-200})$ in total, and the remaining ones contribute $O(m^{-1400})$. The error of moving the contour is $O(L/A)$.

We also need an elementary mean square. Let $Q'$ be odd with $A/Q'\ge X^\epsilon$, and $\mathcal F$ any collection of distinct primitive characters with conductors $\le X^\kappa$ coprime to $Q'$. For any fixed character $\xi$ of power-of-two modulus at most $32m$,
$$
  \sum_{\chi\bmod Q'}\sum_{\psi\in\mathcal F}
                  |S_A(\chi\psi\xi)|^2\ll m.                    \tag{4}
$$
Apply orthogonality in $\chi$, giving $\varphi(Q')$ times a sum over unit classes modulo $Q'$. In each class the dual quadratic bound on all integers in the box is
$$
 \sum_{n\equiv b\bmod Q'}\left|\sum_\psi a_\psi\psi(n)\right|^2
 \ll (A/Q'+X^{4\kappa})\sum_\psi|a_\psi|^2 ,
$$
where the sum in $n$ is restricted to $[A,1.001A]$. For distinct $\psi$ the product with the conjugate is nonprincipal, of period at most $X^{2\kappa}$ in the progression variable. There are $O(X^{2\kappa})$ characters, so the bound follows by Cauchy–Schwarz. Dualizing and using that the squared normalized prime weights sum to $O(m/A)$ over all classes proves (4).

## 3. A common sample

Take two cutoffs $k<l$ with
$$
                 h+6\le l-k\le W .
$$
We may fix different proposed records and centers at the two cutoffs. Their joint record uses at most $4\sqrt m$ shifts and a modulus $D=\operatorname{lcm}(D_k,D_l)\le X^{2\delta}$. Set $\delta=\kappa/10000$.

Use the [prime assignments for two cutoffs](paired-coprime-spread.md#2-comparing-cutoffs) with the above $\alpha$. At each $t+i,t+G+i$ for $1\le i\le l+2s$ assign a distinct prime with valuation of its predecessor equal to $\min(i,l)+\lceil100K\log_2 m\rceil$, except at $t+l$ where the prime $p_0$ has
$$
                  v_2(p_0-1)=l-h-6\ge k .
$$
Exclude all primes of $\mathcal E$, those dividing $D$, and those dividing some $G+j$ for $|j|\le6m$. The [prime pool estimate](harman.md#1-the-prime-input-including-powers-of-two) gives $\gg 2^{(\alpha-1)e}/(e+1)$ choices at exact valuation $e$ before exclusions, with $\log_2 p=\alpha e+O(\ln m)$. Even the smallest pool absorbs all $O(m^{7.5K+1})$ excluded primes. Writing $Q$ for the product of the assigned primes, we have
$$
 \log_2 Q=\alpha l^2+o(m),\qquad Q\le X^{1/2-3\epsilon},\qquad
 \#\{\mathrm{assignments}\}\ge2^{(\alpha-1)l^2-o(m)} .           \tag{5}
$$
The exponent error is $O(sl+l\ln m)$. All assigned primes exceed $10m$ and are $X^{o(1)}$.

Fix an assignment. Write $Q'=Q/p_0$ and choose
$$
 t+l=p_0pqr,\qquad pqr\equiv b\pmod {Q'},\qquad
 p\equiv3\pmod4,\quad q\equiv5\pmod8,\quad r\equiv1\pmod8,       \tag{6}
$$
where the unit class $b$ implements the assigned congruences by the Chinese remainder theorem. The prime exclusions make it a unit. Give the primes $p,q,r$ the respective normalized weights of Section 2 with
$$
         A_1=X^{.5-2\epsilon},\qquad A_2=X^{.5-\epsilon},\qquad
         A_3=2.585X/(p_0 A_1 A_2).
$$
The ranges are disjoint and $2.58X<t<2.60X$. The third range has $A_3=X^{3\epsilon-o(1)}$, and $A_i/Q'\ge X^\epsilon$ for $i=1,2$. For a positive sample point the prescribed prime conditions at both cutoffs hold and $2^k\mid\varphi(t+k)$. Also
$$
 \frac{\varphi(t+l)}{2^l}=\frac{a_0 U}{2^h},\qquad
 a_0=\frac{p_0-1}{2^{l-h-6}}\ \text{odd},\qquad
 U=\frac{p-1}2\frac{q-1}4\frac{r-1}8 .                           \tag{7}
$$
In particular $2^{l-h}\mid\varphi(t+l)$.

The mass $M$ of (6) under these prime weights is
$$
                   M=\frac{1/32+O(m^{-90})}{\varphi(Q')}.         \tag{8}
$$
Expand the first congruence in characters $\chi\bmod Q'$ and the other three in characters modulo eight. At nonprincipal $\chi$ each resulting twist has a conductor sharing a prime with $Q'$, hence avoids the bad conductors by construction. Bound the third factor by (3) and sum the first two by (4) and Cauchy–Schwarz. At principal $\chi$, (3) applies to the characters modulo eight by Section 2. The principal term gives $(1/2)(1/4)(1/4)$ as stated. Here and below every character in (3) has modulus at most $Q' X^\kappa\cdot32m<X$ after replacing induced characters as in (9), and every prime factor of that modulus is $X^{o(1)}$.

## 4. Expanding the record

For any weight $|F|\le1$ on the joint record, regard it within (6) as a function of $pqr$. We can replace it by
$$
               \sum_{\psi\in\mathcal F} c_\psi\psi(pqr),
           \qquad |c_\psi|\le2,                                \tag{9}
$$
at mean absolute cost $O(m^{-90})$ relative to $M$. Here $\mathcal F$ is as in (4), with the additional property that every conductor has largest prime factor $\le\exp(m^{.9})$.

For details fix the data at primes dividing $Q$, which are deterministic on (6). On the other primes through $Z=2^{\delta\sqrt m}$ each hit of any test specifies the residue of the unit $pqr$, hence all hits there. Keep full residues through $\sqrt m$ and the residue modulo $D$ throughout. On the remaining primes form blocks
$$
      (Z^{2^{-i-1}},Z^{2^{-i}}]\cap(\sqrt m,Z],\qquad i\ge0 .
$$
Under independent uniform unit residues the mean number of hit primes in each block is at most $4\sqrt m$ eventually, by the reciprocal prime sum on $(y,y^2]$, since the relevant $y$ tend uniformly to infinity. Use the same residues for $D$ and the hit tests at shared primes.

Expand $F$ by inclusion-exclusion about the no-hit pattern, retaining at most $d=\lceil128\sqrt m\rceil$ hits per block. Extend $F$ to inconsistent records with the same bound. For hit counts $n_i$ the pointwise error is at most
$$
              \prod_i\left(1+2^{d+1}\binom{n_i}{d+1}\right)-1 ,
$$
by the [one-block truncation bound](paired-dyadic-bits.md#4-expanding-the-record) and expanding the commuting operators as identity plus error. The model expectation is $O(e^{-100\sqrt m})$ by independence and the factorial bound $(8e\sqrt m/(d+1))^{d+1}$ per block. Every term of the truncated expansion or the error majorant uses, apart from $D$ and the small primorial, a modulus at most
$$
                       Z^{2(d+1)} .
$$
With $D$ and the small primorial the bound is still $X^{\kappa/2}$ by the choice of $\delta$.

The error bound transfers to the actual measure. At fixed $q,r$ a prescription in the error majorant at a product $f$ of distinct test primes puts $p$ in one class modulo $Q'f$. Counting integers in that class and bounding each prime weight by $O(m/A_1)$ costs $O(m/(Q'f))$ since $Q'f\le X^{.5-3\epsilon+\kappa/2}=o(A_1)$. The other two prime weights sum separately to $O(1)$. Dividing by (8) this costs at most $O(m)$ times the model probability $1/\varphi(f)$, sufficient for the asserted error.

Finally expand on the unit group for the least common multiple of $D$ and the tested primes coprime to $Q$. Each term factors through a modulus at most $X^{\kappa/2}$. The characters are induced by distinct primitive ones, and we may use their primitive values since all three primes exceed every prime factor of this modulus. Every coefficient is bounded by the model mean absolute value of the truncated function, at most $1+O(e^{-100\sqrt m})$. This proves (9).

## 5. Uniformity even at a fixed product

Let $H=2^h$ and use the units modulo $8H$. For each $j\bmod H$ define on triples of these units
$$
 B_j(p,q,r)=\mathbf1_{p\equiv3\ (4),\ q\equiv5\ (8),\ r\equiv1\ (8)}
                     \left(\mathbf1_{U\equiv j\ (H)}-1/H\right)
$$
with zero outside the indicated classes. Its conditional mean under uniform units is zero at **every** fixed product $v=pqr\bmod 8H$. Indeed after fixing $v$ and $q\equiv5\bmod8$, take $r=1+8x$, $x\bmod H$, and $p=v/(qr)$. The class of $p\bmod4$ is independent of $x$. If it is $3$, the map
$$
                     x\mapsto x\frac{p-1}2\frac{q-1}4
                                  \pmod H
$$
is a permutation. For $x\ne x'$ the change in $p$ is divisible by $2^{3+v_2(x-x')}$, so the change in the displayed value has valuation exactly $v_2(x-x')$.

Consequently the multiplicative Fourier expansion of $B_j$ has no term $\xi_1(p)\xi_2(q)\xi_3(r)$ with $\xi_1=\xi_2=\xi_3$. There are $O(m^3)$ terms of coefficients at most one in modulus. We claim for the measure (6), normalized by $M$, that
$$
 \left|\mathbb E\,F(\mathcal R_k,\mathcal R_l)
                      (\mathbf1_{U\equiv j\ (H)}-1/H)\right|
                     \ll m^{-80}.                              \tag{10}
$$
Replace $F$ by (9) on the sample, then use $B_j$ to include the power-of-two class restrictions. Expand the congruence modulo $Q'$ as in (8). For each fixed Fourier triple the expression to bound, up to bounded factors from (8), is
$$
             \sum_{\chi\bmod Q'}\sum_{\psi\in\mathcal F}
                      \overline{\chi(b)} c_\psi
                   \prod_{i=1}^3 S_{A_i}(\chi\psi\xi_i).
$$
For each summand at least one prime sum is $O(m^{-100})$. When $\chi$ is nonprincipal, all three twists retain a conductor prime from $Q'$ since the other moduli are coprime to $Q'$. For principal $\chi$, the twists have conductors $\le X^\kappa$ by the $X^{\kappa/2}$ bound and $8H\le16m$, and satisfy the smoothness requirement of Section 2. If $\psi$ has a nontrivial odd component, none is principal and at least two primitive twists are distinct, so at most one distinct twist can be bad. If $\psi$ has only a dyadic component, none is bad and at least one is nonprincipal. This proves the asserted saving by (3) in every case. For nonprincipal $\chi$ take the third prime for this saving and use (4) and Cauchy–Schwarz at the first two. For principal $\chi$ split according to the saving factor and apply (4) at the other two with modulus one in place of $Q'$, so that even $A_3$ satisfies the size condition. The sum costs $O(m^{-99})$ per Fourier triple, proving (10).

## 6. From the grid to the complete sums

The divisor-tail requirement in each $\mathcal T_k,\mathcal T_l$ fails with probability $O(m^4 2^{-s})$ on (6). Indeed for a fixed assignment the mean of each relevant divisor count on the full progression is $O(m)$ by [the small-divisor count](paired-coprime-spread.md#4-passing-to-the-actual-residuals), including inputs with a single assigned prime. Each $t$ occurs in at most one triple in (6) by unique factorization and disjoint prime ranges. Its normalized weight is $O(m^3 Q/X)$ by (8), so the mean on this sample is $O(m^4)$. Sum the geometric weights beyond $2s$ and use Markov's inequality.

On the retained sample both (2) and (7) apply, hence
$$
                  R_k-R_l\equiv -a_0 U/H+O(2^{-s})\pmod1 .
$$
For each joint record choose a grid point $-a_0j/H$ at distance at least $(1-1/H)/2$ from $\beta_k-\beta_l$. This exists since $a_0$ is odd. By (10), summed over $j$ using as $F$ the indicator that the record chooses $j$, the probability of realizing the chosen point before tail deletion is $1/H+O(Hm^{-80})$. Thus on a proportion $\gg1/m$ at least one of the two tests (1) succeeds.

Combining all assignments, the normalized weight bound per $t$, (5), and the multiplicity bound $(2m)^{O(l+s)}=2^{o(m)}$ on assignments at a fixed $t$ give at least $X2^{-l^2-o(m)}$ distinct successes for one cutoff. All losses can be absorbed in a common $o(m)$ in the exponent, including $l^2-k^2=O(m/\ln m)$. Consequently two exceptional cutoffs for (1) can never be separated by a distance in $[h+6,W]$, even for independently chosen records and centers. Splitting the range into $O(\ln m)$ blocks of $W$ consecutive integers proves the theorem.

## 7. Centers fixed independently of the record

For $h=1$ and any fixed $0<\eta<1/4$, all but $O_\eta(\ln m)$ cutoffs have at least $X^{1-k^2/m-o(1)}$ distinct $t\in\mathcal T_k(1)$ with
$$
                     \|R_k(t)-\beta_k\|\ge 1/4-\eta
$$
for every prescribed constant center $\beta_k$. The starts may depend on the center.

Indeed for each exceptional cutoff take a witnessing center. In one block of $W$ successive cutoffs group the centers modulo $1/2$ in intervals of length at most $\eta$. For two in the same group, one of $0,1/2$ has distance at least $1/2-\eta$ from the difference of the centers modulo one. If their cutoffs are separated by at least seven, (10) gives that grid point with probability $1/2+o(1)$, even after the tail exclusions. Hence at one cutoff the distance from the center is at least $1/4-\eta/2-O(2^{-s})$ on a positive proportion of the common sample. The distinct-start count in Section 6 excludes this. Thus there are at most seven exceptional cutoffs per group in each block.
