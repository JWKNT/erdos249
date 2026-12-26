# Fractional parts of complete coprime counts with one site free

We prove an unconditional anti-concentration estimate for the full residual sum in the [periodic lift](paired-periodic-lift.md). It works with all the prefix divisibilities except the one fixing the half-integer. The proof compares two cutoffs at the same original start. A bilinear sum over the two large prime factors of one input controls their difference. It does not prove anti-concentration once that last site is fixed.

## 1. Result

Keep any [strict pair and scan](paired-disjoint.md#1-the-statistic), its gap $G$, both unit signs and the original odd pairing. Write $m=\lfloor\log_2 X\rfloor+1$, $s=\lceil m^{1/4}\rceil$, $W=\lfloor\sqrt m/\ln m\rfloor$. Take integer $t\in[2.58X,2.60X]$. Each is an allowed $3n-3+j$. Put $z=t+k$, $B=2^k$, $L=m-k+2s$ and
$$
 u_B(a)=\#\{1\le v\le a/B:(v,a)=1\},\qquad
 R_k(t)=\sum_{h=1}^{L}2^{-h}\big(u_B(z+G+h)-u_B(z+h)\big).
$$
In particular the sum uses the complete coprime counts on both sides, with the [two-factor Möbius cutoff](paired-periodic-lift.md#2-the-two-divisor-identities) $O(\sqrt{X/B})$.

For each $k$, let $\mathcal T_k$ consist of starts satisfying the following conditions.

* At each $t+i,t+G+i$ for $1\le i<k$ there is a prime divisor congruent to one modulo $2^i$. At $t+G+k$ require such a divisor modulo $2^k$. At $z=t+k$ require one only modulo $2^{k-W}$.
* At each $z+h,z+G+h$ with $1\le h\le2s$ require a prime divisor congruent to one modulo $2^k$.
* With $\tau$ the divisor count, require $\sum_{2s<h\le4m}2^{-h}(\tau(z+h)+\tau(z+G+h))\le2^{-s}$.

Fix $0<c<.3$. For all sufficiently large integer scales, **all but $O(s\ln m)$ integers** $k\in[c\sqrt m,.3\sqrt m]$ satisfy both assertions below. The exceptional set may depend on the pair.

1. For any union of at most $2^{s/32}$ circle intervals of length $2^{-s/8}$, at least $X^{1-k^2/m-o(1)}$ distinct $t\in\mathcal T_k$ have $R_k(t)$ modulo one outside the union.
2. For any prescribed center $\beta$, at least $X^{1-k^2/m-o(1)}$ distinct $t\in\mathcal T_k$ have $\|R_k(t)-\beta\|\ge1/4-1/m$.

The estimates are uniform in the intervals and centers. If we drop the first bullet entirely, the assertions hold on $X^{1-o(1)}$ starts, with $.3$ replaced by any fixed $C>c$. Both conclusions apply to the same length $L$.

**Scope.** By the [periodic lift identity](paired-periodic-lift.md#5-the-half-turn), on $\mathcal T_k$ we have
$$
 R_k(t)\equiv 2^t(2^G-1)S+\frac{\varphi(z)}{2^k}+O(2^{-s})\pmod1. \tag{1}
$$
Indeed $\varphi(a)=2^k u_B(a)+b_B(a)$, where $|b_B(a)|\le B\tau(a)$ and $b_B(a)=0$ in the presence of the indicated future prime. The later slots cost $O(2^{-s})$ by the last bullet, geometric summation beyond $4m$, and $u_B(a)\le a/B$ beyond $L$. The prefix contributes $-\varphi(z)/2^k$ modulo one. The estimate requires $v_2(\varphi(z))\ge k-W$ but does not prescribe its exact value. Under rationality the right side of (1) would simply track this one totient modulo $2^k$, up to the same error. The [forced half-turn](paired-periodic-lift.md#1-the-result) restricts to $v_2(\varphi(z))=k-1$, where anti-concentration is still open.

## 2. Comparing cutoffs

Take $k<l=k+d$ in range with $s\le d\le W$. We will find a weighted sample of $t\in\mathcal T_k\cap\mathcal T_l$ on which
$$
                  R_k(t)-R_l(t)\pmod1                         \tag{2}
$$
has circle interval discrepancy $O(2^{-s/6})$. Weights arise from counting tuples, and we will bound their multiplicity.

Prescribe one distinct odd prime at each of $t+i,t+G+i$ for $1\le i\le l+2s$. Except at $t+l$ use a prime congruent to one modulo $2^{\min(i,l)}$. At $t+l$ use $p_0$ with $v_2(p_0-1)=k$. Thus $p_0\equiv1\pmod{2^{l-W}}$. These prescriptions imply both sets of prime conditions, even if $t+l$ is among the first $2s$ future inputs of $z=t+k$.

Put $\alpha=2.2>1/.4736$. At ordinary sites with required exponent $e$ choose primes of exact valuation $e'=e+\lceil10\log_2 m\rceil$ for $p-1$. At $p_0$ use $e'=k$. By the [prime pool estimate](harman.md#1-the-prime-input-including-powers-of-two) at modulus $2^{e'+1}$, residue $1+2^{e'}$ and upper endpoint $2^{\alpha(e'+1)}$, we may choose primes with
$$
 \log_2 p=\alpha e'+O(\ln m),\qquad
 \text{number of choices}\ \ge 2^{(\alpha-1)e'-O(\ln m)}.
$$
All exceed $10m$ for large $m$. Exclude primes dividing some $G+j$ with $|j|\le6m$ and any already chosen. The exact pool lower bound $\gg 2^{(\alpha-1)e'}/(e'+1)$ absorbs these $O(m^2)$ exclusions. The product $Q$ of all assigned primes is odd, and the prescriptions specify one class for $t$ modulo $Q$. We have
$$
 \log_2 Q=\alpha l^2+o(m),\qquad Q\le X^{.20},\qquad
 \text{number of assignments}\ \ge 2^{(\alpha-1)l^2-o(m)}.        \tag{3}
$$
Indeed the sum of exponents is $l^2+O(sl+l\ln m)$, and $\alpha\cdot.3^2=.198$.

On the common sample write $t+l=p_0v$ with $p_0\nmid v$. Equation (1) at $k$ and $l$ gives
$$
 R_k(t)-R_l(t)\equiv -a\,\varphi(v)/2^d+O(2^{-s})\pmod1,
 \qquad a=(p_0-1)/2^k\quad\text{odd}.                           \tag{4}
$$
The input $t+k$ is integral after weighting because of its prescribed prime. The unknown phase cancels exactly. The same comparison works if we impose just the primes at $k<i\le l+2s$ and drop the first bullet in Section 1. Indeed the entire prefix through $k$ cancels between the two formulas before reduction. In this version $\log_2 Q=O((d+s)(l+\ln m))=o(m)$, so we need just one assignment, and any fixed upper constant $C$ is allowed.

## 3. The bilinear sample

Fix an assignment and set $Q'=Q/p_0$. Our required class is $v\equiv b\pmod{Q'}$ with $(b,Q')=1$ by the prime exclusions. Put
$$
 P=X^{.22},\quad U=X^{.23},\quad V=2.585X/(p_0 P U),\quad \eta=.001.
$$
Take primes $p\in[P,(1+\eta)P]$, $q\in[U,(1+\eta)U]$ and integers $r\in[V,(1+\eta)V]$, requiring $v=rpq\equiv b\pmod{Q'}$. The product gives $2.58X\le t\le2.60X$ for large $X$. Here $p_0=X^{o(1)}$ and $V=X^{.55-o(1)}$. All assigned primes are smaller than $P$. At each $p,q$ the variable $r$ lies in one unit class of length in points
$$
                 J\asymp V/Q'\ge X^{.35-o(1)}.
$$
The prime number theorem gives $\asymp PUV/(Q'm^2)\asymp X/(Qm^2)$ tuples.

Retain only $r$ with $v_2(\varphi(r))\le d/4$. This discards a fraction $o(1)$ uniformly at each $p,q$. Here are elementary details. The prime power at two has bounded mean valuation, by counting in the odd progression. For odd primes $w\le\sqrt{2V}$ the expected contribution is
$$
 \ll\sum_{w\le\sqrt{2V}} v_2(w-1)/w + O(m\sqrt V/J)
      \ll (\ln m)^2,
$$
where the sum uses odd primes. At each level $j\le2\log_2 m$ use the reciprocal prime sum. At larger levels sum over all $1+2^j b'$ through $2V$, at cost $O(m/2^j)$ per level. Apply Markov's inequality. At most one larger prime can divide $r$. If its valuation for $w-1$ is at least $h=\lfloor d/10\rfloor$, writing $r=wu$ gives at most
$$
             O(\sqrt V+Jm2^{-h})=o(J)
$$
possibilities by counting $w$ in one class modulo $2^h Q'$ for each $u\le\sqrt{2V}$ coprime to $Q'$. This proves the truncation claim.

For the moment use all retained tuples and the model phase $-a\varphi(r)(p-1)(q-1)/2^d$. For any $1\le j\le 2^{s/5}$ the reduced denominator $M$ of $ja\varphi(r)/2^d$ is a power of two satisfying
$$
                    2^{.55d}\le M\le2^d,
$$
by $d\ge s$. At fixed $r$ coprime to $Q'$ split $p$ into unit classes modulo $Q'$. Each forces one class of $q$. Within those classes sum the prime indicators further over residues of $p-1,q-1$ modulo $M$, giving vectors $A,B'$. A coordinate of $A$ is $O(P/(Q'M))$ by counting integers, since $Q'M\le X^{.20+o(1)}$. Similarly for $B'$ with $U$. For $(a',M)=1$ orthogonality and Cauchy–Schwarz give
$$
 \left|\sum_{x,y\bmod M} A_x B'_y e(a'xy/M)\right|
       \le\sqrt M\,\|A\|_2\|B'\|_2
       \ll \frac{PU}{(Q')^2\sqrt M},
$$
where $e(u)=\exp(2\pi i u)$. Summing over at most $Q'$ classes and $O(V)$ integers $r$, then dividing by the count of retained tuples, bounds the absolute harmonic mean by $O(m^2 2^{-.275d})$. The Erdős–Turán inequality through $\lfloor2^{s/5}\rfloor$ gives discrepancy $O(2^{-s/5})$.

## 4. Passing to the actual residuals

Exclude $r$ divisible by any of $p,q,p_0$. At each $p,q$ this costs a fraction $O(1/p+1/q+1/p_0+1/J)=o(2^{-s})$, by the progression count. This ensures multiplicativity in (4).

For either cutoff, each future input beyond its first $2s$ slots through $4m$ is in a unit class modulo $Q$, except possibly for one assigned prime dividing that input throughout the progression. The exceptions can occur for the earlier cutoff, since we also prescribed primes beyond it. Over the entire original $t$ progression of length $\asymp X/Q$ the mean of $\tau$ for each such input is $O(m)$. Indeed count divisors $f\le\sqrt{4X}$ and double. The probability of divisibility is at most $(f,Q)/f+O(Q/X)$ if compatible. Only one possible assigned prime $p'$ can divide $(f,Q)$ for compatible $f$, by the exclusions and the distinct offsets. Thus the main term sums to $O(m)$ by bounding it by $(1+p'\mathbf1_{p'\mid f})/f$, and the total rounding error is $O(Q/\sqrt X)$.

For a fixed assignment any $t$ occurs in $O(1)$ tuples because its $t+l$ has boundedly many prime divisors of size at least $X^{.22}$. Thus the mean of either weighted divisor tail in Section 1 on the retained tuples is $O(m^3 2^{-2s})$. The two tail exclusions together cost $O(m^3 2^{-s})$ by Markov's inequality. These deletions preserve discrepancy $O(2^{-s/5})$ up to a change in its constant. Equation (4) moves each surviving phase by $O(2^{-s})$ on the circle, proving the claimed $O(2^{-s/6})$ bound for (2) by enlarging and shrinking intervals.

Combine all assignments with their tuple weights. The same discrepancy bound holds by averaging. Any $t$ arises from at most $(2m)^{O(l+s)}=2^{o(m)}$ assignments, since each prescribed input has at most $2m$ distinct prime divisors. By (3) the total number of tuples is at least $X2^{-l^2-o(m)}$, or $X^{1-o(1)}$ without the prefix prescriptions. Consequently even a proportion $\gg1/m$ of the sample gives $X2^{-l^2-o(m)}$ distinct starts, with the same improvement in the second version.

## 5. Deducing the two conclusions

For any proposed arc covers at $k,l$, their difference is contained in at most $2^{s/16}$ intervals of length $2\cdot2^{-s/8}$. By discrepancy this has sample probability $o(1)$. Thus at least one cover misses a positive proportion of the common sample at its own cutoff. For proposed single centers, the difference of the two arcs of radius $1/4-1/m$ has length $1-4/m$, so at least one arc misses a proportion $\gg1/m$ of the sample. Apply the distinct-start count separately in the two arguments.

For precision about uniformity, choose a common $o(m)$ loss in the exponent large enough to absorb all counting losses above, as well as $l^2-k^2=O(m/\ln m)$. For each assertion separately two exceptional cutoffs can therefore never be separated by $d\in[s,W]$, even if each chooses its own worst cover or center. Divide the range into $O(\ln m)$ blocks of at most $W$ successive integers. Within each block the exceptional cutoffs for a given assertion span fewer than $s$ positions. This proves the claimed exceptional count.
