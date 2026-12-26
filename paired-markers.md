# Varying the boundary with the same interior data

In the [boundary test](paired-boundary.md#1-the-constant-and-a-computable-upper-bound) the actual signed residue $R(n)$ has to track a real sum $T(n)$ if all the readings avoid the forbidden outputs. Here we vary $T(n)$ through an interval to precision $X2^{-\Omega(\sqrt m)}$. We keep the same high bits of **every** interior totient and proper-divisor sum, all small-prime valuations, and even the residue of the start to a prescribed modulus. This forces corresponding variation in the omitted information under avoidance. It leaves open a mismatch for the full residue.

## 1. Statement

Take $X=2^{m-1}$ and the [strict pairs](paired-one.md#1-the-test) with
$$
    G=3g=o(X),\qquad Q_X\mid g,\qquad D=2^{v_2(G)}\ge m^{1.08}.
$$
We make one more deletion in their construction in Section 2. The supply, drop and recovery, and odd pairing are preserved. Fix any such gap and any multiple of twelve $J$ with $2m\le J\le 5m/2$. Write
$$
 A=3n+J,\qquad a_{\nu,j}=A+\nu+j,\qquad \nu\in\{0,G\}.
$$
The **interior** consists of the slots $-J-2\le j\le0$ on both sides. Take $n\equiv0\pmod4$ with $n,\ldots,n+J+2\in[.85X,.88X]$ and $D\nmid a_{0,j}$ throughout the interior. Write $d_a=2^{v_2(a)}$ and
$$
 U(a)=\varphi(d_a)\sum_{f\mid a/d_a,\ 1<f<a/d_a}\varphi(f),
 \qquad
 T(n)=\sum_{j\ge1}2^{-j}
   \big(\varphi(a_{G,j})-\varphi(a_{0,j})-c_{J+j}\big),
$$
with $c_i=G$ at odd $i$ and $G/2$ at even $i$.

**Theorem.** Fix $0<\eta<1/2$. There are constants $\gamma,c,\kappa>0$ depending only on $\eta$. Put
$$
 w=\lfloor c\sqrt m\rfloor,\qquad
 k=\left\lfloor\log_2\big(m/(\ln m)^7\big)\right\rfloor .
$$
For all sufficiently large $m$ one can fix the following data.

* A single interval of length $2^{-5w}$ for $A/X$ inside $[2.57,2.59]$.
* The exact valuations $v_p(a_{\nu,j})$ at all primes $p\le\gamma m$ throughout the interior and at $1\le j\le4w$ on both sides.
* Both integers
  $$
   \left\lfloor\frac{2^k\varphi(a)}{4X}\right\rfloor,\qquad
   \left\lfloor\frac{2^k U(a)}{4X}\right\rfloor
  $$
  at every interior slot $a$.
* An interval $I$ of length at least $\kappa/\ln m$.

For any given integer $1\le M\le X^{\eta/10}$ one can then fix **one** residue of $n$ modulo $M$ such that for every $t\in I$ at least $X^{1-\eta}$ starts satisfy all these conditions and
$$
                       |T(n)/X-t|\le 2^{-2w}.                   \tag{1}
$$
The residue may depend on $M$. More generally, Section 5 gives a common law of $n\bmod M$ up to total variation $m^{-\omega(1)}$ on the constructed samples. One modulus is specified at a time. For each gap and each $J$ the assertions are uniform in the target, and the starts can depend on all three.

The order $1/\ln m$ is sharp up to constants with these valuation and location data. Indeed the loss in any boundary Euler product through slot $4w$ from primes above $\gamma m$ is at most
$$
      \sum_{p\mid a,\ p>\gamma m}1/p
      \le \frac{\ln(4X)}{\gamma m\ln(\gamma m)}.
$$
The remaining normalized tail is $O(2^{-4w})$.

## 2. Primes that hit only the first boundary slot

We require a constant $C$ sufficiently large and, in every dyadic interval $[x,2x)$ with $x=2^i Cm$, $i\ge0$, at least a quarter of its primes satisfying
$$
                 q\nmid G+e\qquad (|e|\le3m).                 \tag{2}
$$
For $x>m^3$ this follows from the prime number theorem. The product of the $|G+e|$ has logarithm $O(m^2)$ and no factor vanishes since $G\ge D>3m$.

For smaller $x$ use the [line count and deletions](paired-gap-primes.md#1-lines-of-equal-weighted-sums) through Section 3 there, before grouping. On each surviving line the signed difference of the centers is integral affine in the parameter with nonzero slope of magnitude $\le X^{O(1)}$. There are $V\ge X^\delta$ consecutive parameter values to consider for a fixed $\delta>0$, and the sum of $V$ over the lines is $X(\ln X)^{O(1)}$ at most. The shift list in (2) is symmetric so that the sign does not matter.

Write $P$ for the number of primes of the dyad. At most $O(m/\ln x)<P/4$ of them divide the slope by taking $C$ large. Each other prime excludes at most $6m+1$ parameter residues. With $s=\lceil(\ln m)^2\rceil$, for any $s$ such primes the fraction violating (2) at all of them is at most
$$
                      (7m/x)^s+(7m)^s/V
$$
by the Chinese remainder theorem. If at least $P/3$ nonslope primes give violations, there are at least $\binom{\lfloor P/3\rfloor}{s}$ witnessing subsets. The fraction of parameters with this property is at most
$$
       4^s\big((7m/x)^s+(7m)^s/V\big)=m^{-\omega(1)},
$$
using $s=o(P)$ and enlarging $C$ if needed. Sum over the $O(\ln m)$ dyads and all lines, and discard both endpoints of offending matches. The cost is $Xm^{-\omega(1)}$. The [grouping and odd pairing](paired-one.md#3-paying-for-the-larger-gap-divisor) still give groups of $\lfloor(\ln X)^{.01}\rfloor$ members with at least $X(\ln X)^{-6.4+o(1)}$ centers in total. All their gaps work, with this deletion independent of $J$ and $M$.

In selecting primes in (2) we may further omit all divisors of $3M$. There are $O(m/\ln x)$ such primes per dyad. With $C$ sufficiently large at least $P/8$ primes are still available.

## 3. The common record

Set $Z=2^{6w}$. For each prime $p\le\gamma m$ start with $A\equiv0\pmod p$, requiring $4\mid A$ at two. Lift this to one class modulo
$$
                 p^{e_p},\qquad e_p=1+\lceil\log_p(100m)\rceil
$$
in which none of the $a_{\nu,j}$ for $-J-2\le j\le4w$ is divisible by $p^{e_p}$. There are at least $50m$ lifts and fewer than $7m$ slots for large $m$. This fixes all the stated valuations. In particular $12\mid A$ gives $4\mid n$, and $2^{e_2}=O(m)<D$. Thus the two powers of two agree at corresponding slots and the odd parts exceed one. The product $M_0$ of these moduli has
$$
              \ln M_0\le\sum_{p\le\gamma m}
                  \big(2\ln p+\ln(100m)\big)\ll\gamma m
$$
for fixed small $\gamma$ and large $m$, by the prime number theorem.

Write $F_a=\prod_{p\le\gamma m,\ p\mid a}(1-1/p)$, so $F_{A+1}=1$. For an interior slot $a=A+b$, use the functions of $u=A/X$
$$
 f_a(u)=\frac{2^k}4(u+b/X)F_a,\qquad
 h_a(u)=\frac{2^k}4(u+b/X)(\chi_a-F_a),\qquad
 \chi_a=\frac{\varphi(d_a)}{d_a}.
$$
Both slopes are nonnegative. By the [proper-divisor identity](paired-one.md#2-why-the-affine-terms-disappear),
$\varphi(a)+U(a)=\chi_a a-\varphi(d_a)$.
Thus each true quantity before taking the floor differs from its corresponding function by
$$
        O\left(2^k\sum_{p\mid a,\ p>\gamma m}\frac1p+
                              2^k m/X\right).                 \tag{3}
$$
Slopes below $1/8$ give function values below $3/8$ throughout $[2.57,2.59]$, since $G=o(X)$. In this case an $o(1)$ error suffices for floor zero by nonnegativity of the true values.

For a slope at least $1/8$ and $u$ uniform in $[2.574,2.586]$ the probability of coming within $r$ of an integer is $O(r)$ for $0<r<1/2$. This follows by counting integers in the image interval. A union bound and Markov's inequality give a point $u_0$ where every such value has distance at least $m^{-3}$ from an integer and at most $O(m/(\ln m)^4)$ slots have such a value within $(\ln m)^{-4}$ of an integer. Call the latter slots sensitive. Restrict $u$ to the interval of length $2^{-5w}$ centered at $u_0$. All functions move by $o(m^{-4})$ and all starts are in the required scan range.

For the sensitive slots forbid every prime in $(\gamma m,m^6]$. For the other interior slots allow at most $\lceil\ln m\rceil$ distinct prime factors in this interval. With these conditions the error in (3) is $O(m^{-4})$ at the sensitive slots and $O_\gamma((\ln m)^{-6})$ elsewhere, since the total number of prime factors of each argument is $O(m)$. This fixes all the claimed floors.

## 4. Prescribing the real sum

Given $0\le y\le\lambda/\ln m$ with $\lambda>0$ small, select a set of distinct available primes $\mathcal Q\subset[Cm,Z]$ such that
$$
          0\le y-\sum_{q\in\mathcal Q}\ln\frac{q}{q-1}
                                     \le 2^{-3w}.             \tag{4}
$$
First use primes from $[Cm,2Cm)$ until the residual is at most $2/(Cm)$. Each contribution lies between $1/(2Cm)$ and $2/(Cm)$. The available mass is $\gg1/\ln m$, and taking $\lambda$ small ensures at least half the available primes in this dyad remain unused. The logarithm of the product used so far is $O(C\lambda m)$.

While the residual $r$ exceeds $2^{-3w}$, choose a dyad as in Section 2 with $2/r\le x<4/r$. Any fresh available prime in it contributes between $r/8$ and $r$. There are $O(w)$ steps, fewer than the remaining supply in any dyad, and $q\le8\cdot2^{3w}<Z$. This part costs $O(w^2)$ in the logarithm of the product.

Prescribe $A\equiv-1\pmod q$ for all the chosen primes. Each hits only $A+1$ among all our slots by (2) and $|j-1|\le3m$. Forbid all unchosen primes in $(\gamma m,Z]$ throughout the $8w$ boundary slots $1\le j\le4w$. Below we prove the simultaneous conditions have enough solutions. For each solution,
$$
 \begin{aligned}
 T(n)/X&=H(y)+O(2^{-3w}),\\
 H(y)&=\sum_{j=1}^{4w}2^{-j}\left[
       (u_0+(G+j)/X)F_{a_{G,j}}
       -(u_0+j/X)F_{a_{0,j}}e^{-y\mathbf1_{j=1}}
       -c_{J+j}/X\right].
 \end{aligned}                                                \tag{5}
$$
Indeed the contribution from primes above $Z$ is $O(m/Z)$, the discarded geometric tail is $O(2^{-4w})$ and the location error is $O(2^{-5w})$. The error from the marker primes is bounded by (4). Since $H'(y)=(u_0+1/X)e^{-y}/2\ge1$ for large $m$, take $I=H([0,\lambda/\ln m])$ and $\kappa=\lambda$. The formula uses the actual boundary totients to the precision in (1).

## 5. Counts and conditioning on a residue

First ignore the residue modulo $M$. On the progression prescribed by $M_0$ and the marker primes, in the interval for $A$, there are
$$
 N=\frac{X2^{-5w}}{M_0\prod_{q\in\mathcal Q}q}+O(1)
                           \ge X^{1-\eta/3}
$$
candidates. Choose $\gamma$, then $\lambda$, then $c$ sufficiently small depending on $\eta$ to ensure this and the estimates below.

At each unchosen prime $\gamma m<p\le Z$ exclude the classes hitting the boundary slots and, if $p\le m^6$, also the sensitive slots. Let $s_p$ be the number of distinct excluded classes. In the model with independent uniform residues the survival probability is
$$
 \Pi=\prod_p(1-s_p/p)
 \ge \exp\left(-O_\gamma\left(m/(\ln m)^4+w\ln m\right)\right)
 =X^{-o(1)}.                                                   \tag{6}
$$
In fact $s_p/p<1/2$ for large $m$. The mean hit count in the first range $p\le m^6$ is $O_\gamma(m/(\ln m)^4)$ by Mertens' theorem. Group the other primes in
$(Z^{2^{-i-1}},Z^{2^{-i}}]$, truncating at $m^6$. There are $O(\ln m)$ nonempty such groups, each with mean $O(w)$ by the same estimate.

For clarity, apply the [relative inclusion-exclusion argument](edge-bits.md#4-finding-both-centers) to these groups including the first range as a separate group. For group $i$ with hit count $Y_i$ and independent survival probability $\pi_i$, take even $b_i$ just above a sufficiently large constant times $m/(\ln m)^4$ for the first range and times $w$ for the others. Put
$$
 U_i=\sum_{j=0}^{b_i}(-1)^j\binom{Y_i}j,\qquad V_i=\binom{Y_i}{b_i+1}.
$$
Then $0\le U_i-\mathbf1_{Y_i=0}\le V_i$ and
$$
  \mathbb E V_i\le(e\mathbb E Y_i/(b_i+1))^{b_i+1}
                   \le e^{-w}\pi_i
$$
in the independent model, since $\pi_i\ge e^{-2\mathbb E Y_i}$. The product of the $U_i$ bounds survival above. Subtracting $\sum_i V_i\prod_{j\ne i}U_j$ bounds it below by telescoping. Both expectations are $(1+o(1))\Pi$.

Expanding in single residue conditions, the first group costs at most $\exp(O_\gamma(m/(\ln m)^3))$ terms, using at most $O(m^7)$ choices for one prime and residue. For the other groups the logarithm of the number of terms is
$$
 O\left(\sum_i (w+1)(\ln(8w+2)+2^{-i}\ln Z)\right)
                           =O(w(\ln m)^2+w^2).
$$
These estimates absorb the number of summands and hold with any primes omitted. The total cost is $\le X^{1/5}$ on decreasing $c$. Each term has counting error at most one by the Chinese remainder theorem, since the remaining primes are coprime to the progression modulus. Thus the count is $(1+o(1))N\Pi$.

We need the **same** extra residue for all targets. Here are the details of the conditioning. Choose $A$ uniformly modulo $\operatorname{lcm}(M_0,3M)$ subject to the base class modulo $M_0$. At each $p\mid 3M$ above $\gamma m$ and at most $Z$ condition on avoiding its excluded classes. This product law is independent of the marker choices since none divides $3M$. Its marginal on each such prime is uniform on the allowed classes. For any interior slot the probability of having at least $r=\lceil\ln m\rceil$ distinct factors among these primes through $m^6$ is at most
$$
             \frac{1}{r!}\left(\sum_{\gamma m<p\le m^6}2/p\right)^r
                   =m^{-\omega(1)}.                             \tag{7}
$$
In order to control the **total** number including primes outside $3M$, use (7) with $r$ replaced by $r_1=\lceil r/2\rceil$, still with the same decay. A union bound allows one fixed residue with fewer than $r_1$ such factors at every slot. This determines $n\bmod M$.

Now for each target use this same class in place of the base class, with the marker conditions as before. The length count $N'$ is at least $N/(3M)-O(1)\ge X^{1-\eta/2}$ for large $m$. In the relative sieve omit the primes of $3M$, increasing the survival product to some $\Pi'\ge\Pi$. The same proof yields $(1+o(1))N'\Pi'$ survivors. For one interior slot and any $r_1$ distinct remaining unchosen primes in the first range, the proportion among these survivors where all divide the slot is at most
$$
                           3\prod_{p\ \mathrm{in\ the\ list}}(2/p).
$$
Indeed an incompatible condition gives zero. Otherwise impose the list by CRT, omit its factors from the upper sieve, and use $1/(1-s_p/p)\le2$. The list product is $\le m^{6r_1}=X^{o(1)}$, so the $X^{1/5}$ rounding error remains negligible even relative to this restricted main term. Summing as in (7) and over all interior slots loses $m^{-\omega(1)}$ in proportion. Chosen primes hit no interior slot. Thus there are at most $2(r_1-1)\le r$ factors at each nonsensitive slot, while sensitive slots meet none in the first range. The surviving count exceeds $X^{1-\eta}$. This proves (1), including the modulus assertion.

In fact use **all** the classes of $A$ modulo $\operatorname{lcm}(M_0,3M)$ retained by this conditioning, including the bound of fewer than $r_1$ factors from $3M$ at each interior slot. They are in bijection with their images under $n=(A-J)/3$ modulo $M$. For one target the number of candidates $N'$ varies by at most one across these classes and $\Pi'$ is constant. In each class keep all survivors with fewer than $r_1$ further factors at every slot in the first range. The relative error from the sieve is $O(e^{-w}\ln m+X^{1/5}/(N'\Pi'))$ before this last restriction. Hence the distribution of $n\bmod M$ for a uniform start on the resulting sample is within $m^{-\omega(1)}$ in total variation of the uniform law on those images. The reference law is the same for every target. This comparison concerns the constructed samples, with no claim about conditioning all starts solely on (1).

## 6. What avoidance would imply

Let $R(n)$ be the centered residue of
$$
     \sum_{j=-J-2}^{0}2^{-j}\big(U(a_{G,j})-U(a_{0,j})\big)
                          \pmod {2^{J+3}}.
$$
By [the individual boundary estimate (3)](paired-boundary.md#1-the-constant-and-a-computable-upper-bound), if the scan avoids forbidden outputs,
$$
       |R(n)-T(n)|\le (14/1024)2^{J+3}8^{-J}.
$$
Consequently for each $t\in I$ the same $X^{1-\eta}$ starts must satisfy
$|R(n)/X-t|\le 2\cdot2^{-2w}$. A grid of spacing $5\cdot2^{-2w}$ forces $\gg 2^{2w}/\ln m$ disjoint ranges of the signed residue on this one record, each with the stated multiplicity. Even an estimate of $R(n)/X$ using only the fixed data and the extra residue, accurate to $\kappa/(4\ln m)$, must fail at $\ge X^{1-\eta}$ starts under avoidance, by taking the farther endpoint of $I$.

The construction does not fix the other bits of the interior values. Nor does it identify the distributions of all the larger prime factors for different targets. Those data could still supply exactly the variation in $R(n)$ required by the boundary.
