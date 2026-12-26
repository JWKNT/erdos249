# Superpolynomial class discrepancy at every scale

The [spectral growth theorem](paired-spectral-growth.md#1-result-and-parameters)
holds on the full interval for **every** sufficiently large integer scale $X$.
In the notation of that theorem, for every allowed gap and step there exist
$t\in I$, a $P$-smooth modulus $q=X^{.7+o(1)}\le X^{.7}$ and two
equal-size classes $c,c'$ on $[N,2N)$ with
$$
 \left|\sum_{\substack{N\le r<2N\\r\equiv c\bmod q}} A_t(r)
       -\sum_{\substack{N\le r<2N\\r\equiv c'\bmod q}} A_t(r)\right|
                 \ge m^{m^\delta/5},\qquad \delta=10^{-8}.
$$
This remains within the [upper bound under rationality](paired-smooth-means.md#1-bounds).

The [density-one argument](paired-spectral-full.md) aligns the endpoint
for almost all $X$ by varying the smooth part $q_0$ of the modulus.
Here we align the endpoint for each individual $X$ using a second
application of bilinear exponential sum estimates. Shrinking the
prime bands in the first application makes the required precision
attainable in the second.

## 1. An endpoint lemma

Write $m$ for the bit length of $X$, $B=\ln m$, $N=\lfloor X^{.8}\rfloor$
and $P=m/10$. Let $S$ be any integer satisfying
$$
                        m^{.02}\le\ln S\le 3m^{.02}.
$$
There is a $P$-smooth integer $q_0$ such that
$$
         \frac{X^{.7}}{2S^{120}}<q_0\le \frac{X^{.7}}{S^5},
         \qquad 0\le N/q_0-M<1/4                              \tag{1}
$$
for some odd multiple $M$ of $S$.

To prove this, take $Q$ to be the product of the primes in the
two bands $[.001m,.002m]$ and $[.003m,.004m]$, multiplied by the
largest power of two keeping $Q\le X^{.7}/S^{20}$. This is possible by
the prime number theorem, since the initial product is
$\exp((.002+o(1))m)$. Thus
$$
 \frac{X^{.7}}{2S^{20}}<Q\le\frac{X^{.7}}{S^{20}},
 \qquad \alpha=\frac{N}{2SQ}=X^{.1+o(1)}.
$$

**Avoiding small denominators.** There is a $P$-smooth $b\le S^{15}$
such that
$$
                 |\alpha/b-a'/s'|>S^{-40}
          \quad (a'\in\mathbb Z,\ 1\le s'\le S^{10}).          \tag{2}
$$
If this fails for $b=1$, take a fraction $a/s$ with $s\le S^{10}$
within $S^{-40}$ of $\alpha$. We have
$$
          1\le a\le \exp((.1\ln 2+o(1))m).
$$
The product of all primes at most $P$ is $\exp((.1+o(1))m)$.
Consequently the product of those not dividing $a$ is larger than
$S^{15}$, since $.1\ln 2<.1$. Multiplying such primes until first
exceeding $S^{12}$ gives $S^{12}<b\le S^{15}$ and $\gcd(a,b)=1$.
If (2) failed for this $b$ then
$$
                  |a/s-b a'/s'|\le (1+b)S^{-40}<S^{-20}.
$$
The denominators force equality of the two fractions, so $b\mid s'$,
impossible. This proves (2).

**Sampling products.** Put $D_1=S^{50}$, $J_1=\lfloor 50\ln S/B\rfloor$.
Let $\mathcal U_1,\mathcal V_1$ be the products of $J_1$ distinct
primes in the first and second bands used for $Q$, respectively.
Each $u\in\mathcal U_1$, $v\in\mathcal V_1$ is at most $D_1$,
and $uv\mid Q$. Each set has size at least
$$
       \left(\frac{c m}{B J_1}\right)^{J_1}
              = S^{49+o(1)}                                      \tag{3}
$$
for an absolute $c>0$. This follows from the prime number theorem
and the binomial bound, since $\ln(BJ_1)=(.02+o(1))B$.

For $1\le h\le S^3$ take a reduced $a_1/s_1$ with
$1\le s_1\le D_1$ and $|h\alpha/b-a_1/s_1|\le1/(s_1D_1)$.
Then $s_1>S^7$, since otherwise $a_1/(hs_1)$ contradicts (2).
Averaging uniformly and independently over the two product sets gives
$$
 \left|\mathbb E_{u,v}e(huv\alpha/b)\right|
   \ll \frac{D_1}{\sqrt{|\mathcal U_1||\mathcal V_1|}}
            \left(\frac1{s_1}+\frac{\ln(2D_1)}{D_1}\right)^{1/2}
   \le S^{-5/2+o(1)}.                                             \tag{4}
$$
This is the [bilinear estimate preceding (6)](paired-spectral-growth.md#3-concentration-near-rational-frequencies),
using only the upper bounds on $u,v$, the rational approximation
and (3).

Use the periodic triangle of height one, centered at
$1/2+1/(16S)$ with radius $1/(16S)$. As in the spectral growth
proof, its Fourier coefficients have absolute sum one, constant
coefficient $1/(16S)$ and tail $O(S^{-2})$ beyond $|h|=S^3$.
By (4) its average at $uv\alpha/b$ is positive. Thus some pair has
$$
             \frac12<\{uv\alpha/b\}<\frac12+\frac{1}{8S}.
$$
Taking $q_0=Qb/(uv)$ gives $N/q_0=2Suv\alpha/b$. The bounds on
$Q,b,uv$ give the size inequalities in (1), and $q_0$ is a
$P$-smooth integer. This proves the lemma.

## 2. Using the aligned endpoint

Keep $A=\lceil m^\delta\rceil$, $K=12A$, $J=10^5A$, $D=m^J$ and all
other parameters of the spectral growth proof. For the main
product sets $\mathcal U,\mathcal V$ use the prime bands
$[y,2y]$ and $[3y,4y]$ with $y=m^{.02}$. The product $S_0$
of all primes in these bands satisfies $\ln S_0=(2+o(1))y$ by
the prime number theorem. Apply (1) with $S=S_0$.

Form the two sets using all products of
$$
               J_2=\left\lfloor\frac{J B}{\ln(4y)}\right\rfloor
                        =(50+o(1))J
$$
distinct primes per product. Thus all products lie between
$y^{J_2}=D^{1-o(1)}$ and $D$. The cardinalities satisfy
$$
 \min(|\mathcal U|,|\mathcal V|)
       \ge\left(\frac{c' y}{B J_2}\right)^{J_2}
       =D m^{-(50\delta+o(1))J}
$$
with $c'>0$ absolute, by the prime number theorem and the binomial
bound. In [estimate (6)](paired-spectral-growth.md#3-concentration-near-rational-frequencies)
the loss in the exponent of $m$ is now
$(50\delta+o(1))J=(.05+o(1))A$ against a saving of $4.5A$.
The estimate $o(m^{-2A})$ still holds. The geometric sum estimate
also holds since $d=2uv\gg D^{3/2}$.

By (1), $q=q_0 d$ is $P$-smooth with $q=X^{.7+o(1)}\le X^{.7}$
since $2D^2<S_0^5$. For every such $d$, $M\equiv d/2\bmod d$
because $M$ is an odd multiple of $S_0$. The extra interval
$[N+q_0M,2N)$ has length less than $q_0/4$ and starts at offset
$q_0d/2\bmod q$ from $N$. It misses all the classes $N+q_0a$
with $0\le a<d/2$. Thus the full interval gives the same class
sizes and [telescoping identity (3)](paired-spectral-growth.md#2-smooth-steps-and-the-ends-of-the-progression).
All translation and cutoff bounds persist because $q_0=X^{.7+o(1)}$
and $M=X^{.1+o(1)}$. At primes above $P$ the coprimality arguments
are unchanged. Sections 3–6 of the spectral growth proof now apply
and give the asserted discrepancy.

## 3. How far the same argument can go

The same lower bound holds unconditionally with $A_t$ replaced by the
[omitted phase](paired-smooth-means.md#1-bounds)
$$
      U_t(r)=e(-T_t(r)),\qquad
      T_t(r)=D_\infty(2r;n,j)-D_L(2r;n,j).
$$
Indeed $U_t$ has unit modulus and obeys the same translation rule.
Shifting the absolutely convergent tail by one gives
$T_{t+1}(r)=2T_t(r)-W_t(r)$, where $W_t(r)$ denotes the entering
slot in [identity (11)](paired-spectral-growth.md#5-a-restriction-on-an-entering-phase).
Hence
$$
                   U_{t+1}(r)\overline{U_t(r)}^2=e(W_t(r)).
$$
These are all the properties of $A_t$ used in the proof. Thus an
upper bound for the omitted phases alone cannot lower the rationality
bound below the discrepancy proved here.
