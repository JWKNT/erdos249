# Three fully forced starts at the scale of the divisor tail

The [one-site estimate](paired-coprime-spread.md) leaves the valuation at the half-turn free. Here all three half-turns are forced. The separation is at the scale of the allowed divisor error. It comes from the first few inputs after the forced future block and remains consistent with rationality.

## 1. Statement

Keep the gap, positions, signs and odd pairing of the [periodic lift](paired-periodic-lift.md). Put $m=\lfloor\log_2 X\rfloor+1$, $s=\lceil m^{1/4}\rceil$. For a start $t$, exponent $k$, $B=2^k$, $z=t+k$ and $L=m-k+2s$, write
$$
 R_k(t)=\sum_{h=1}^L2^{-h}\big(u_B(z+G+h)-u_B(z+h)\big),\qquad
 u_B(a)=\#\{1\le j\le a/B:(j,a)=1\}.
$$
We impose all of the following conditions.

* At $t+j,t+G+j$ for $1\le j<k$ there is a prime divisor congruent to one modulo $2^j$. At $z+G$ there is such a divisor modulo $B$.
* At $z$ we require $v_2(\varphi(z))=k-1$. There is a prime divisor $p$ of $z$ with $v_2(p-1)=k-O(1)$.
* At $z+h,z+G+h$ for $1\le h\le 2s$ there is a prime divisor congruent to one modulo $B$. Also
$$
       \sum_{2s<h\le 4m}2^{-h}\big(\tau(z+h)+\tau(z+G+h)\big)
                    \le 2^{-s}.                               \tag{1}
$$

Fix $0<c<\sqrt{.4736/2}$ and $0<\delta<1/3$. There is a constant $\eta>0$ depending on $c$ only with the following property for every sufficiently large $X$ and every original gap. Take $1\le M\le 2^{(1/3-\delta)s}$. For each $k$ let $U_k$ be any union of at most $M$ circle intervals of length
$$
                        \eta\,2^{-s}/M^3 .
$$
There are at least $X^{1-c^2-o(1)}$ triples of starts $2.58X\le t_0<t_1<t_2\le2.60X$ with $t_2-t_0=O_c(1)$ and exponents $k_i=c\sqrt m+O(s)$ satisfying all the above conditions. On each triple **there is no common translate** $\beta$ such that
$$
                       R_{k_i}(t_i)\in\beta+U_{k_i}
                          \quad(0\le i\le2).
$$
In particular for $M=1$ and identical intervals at each exponent, the diameter in the circle metric of each triple of residuals is $\gg_c 2^{-s}$. For any prescribed center there are $X^{1-c^2-o(1)}$ distinct fully forced starts a distance $\gg_c 2^{-s}$ from it.

We use an adaptive exponent in a window of bounded size at each of three base exponents. This narrows the buffer used in the prime table in Section 3 of the periodic lift. The starts satisfy the actual prefix and future divisibilities above and do not need the extra slack of $s$ in that table.

## 2. Offsets and assigned primes

Fix $\alpha>1/.4736$ and $0<\epsilon<.01$ with $\alpha c^2<1/2-5\epsilon$. We choose a small fixed $\kappa>0$ depending only on $\epsilon$ below. Put
$$
 w=X^\kappa,\qquad J=\lceil 2/\kappa\rceil,\qquad
 C=FJ,\qquad T=C+2,
$$
where $F$ will be a sufficiently large fixed integer. Take
$$
 d=6\lceil s/6\rceil,\quad H=6\lceil(2s+1)/6\rceil,\quad
 b_i=\lfloor c\sqrt m\rfloor+i(d-T),\quad K_i=b_i+C+1.
$$
Let $y$ run in $[2.585X,2.595X]$ and write
$$
 z_i=y+id\quad (0\le i\le2),\qquad a=z_2+H.
$$
In the two lists $y+r,y+G+r$, $1-K_0\le r\le2d+2s$, assign one distinct odd prime per input. Apart from $z_i$ itself, prescribe exact valuation
$$
       v_2(p-1)=\min(K_0+r,K_2)+\lceil20\log_2 m\rceil.
$$
At $z_i$ prescribe one prime $p_i$ of exact valuation $b_i$ for $p_i-1$. At the single additional input $a$ assign $s-J$ distinct primes congruent to $-1$ modulo $2^{K_2}$, with product $P$. All assigned primes must be distinct and exceed $m^{10}$. Exclude prime divisors of $G+j$ for all $|j|\le6m$.

Use the [prime pool estimate](harman.md#1-the-prime-input-including-powers-of-two) at modulus $2^{e+1}$ for the exact valuations $e$ and at $2^{K_2}$ for the negative class. At modulus $D_0$ take endpoint $D_0^\alpha$. The primes have logarithms to base two $\alpha\log_2 D_0+O(\ln m)$ and the pool size is $\gg D_0^{\alpha-1}/\ln D_0$, absorbing all $O(m^2)$ exclusions. The sum of the logarithms of the moduli to base two is $c^2m+o(m)$ by summing the two increasing rows, with the extra $O(s)$ primes costing $O(s\sqrt m)$. Consequently, for the product $Q$ of all assigned primes,
$$
 Q=X^{\alpha c^2+o(1)}\le X^{1/2-4\epsilon},\quad P=X^{o(1)},
 \quad\#\text{assignments}\ge X^{(\alpha-1)c^2-o(1)}.           \tag{2}
$$
Ordering the primes at $a$ or forgetting their order changes this count at most by $X^{o(1)}$.

Each assignment fixes one class of $y$ modulo $Q$. Put $Y=X/Q$ and set
$$
                    u_i=z_i/p_i,\qquad q=a/P.
$$
The four integers $u_i,q$ are affine forms in the progression parameter. We will retain $\gg Y/m^4$ choices per assignment for which the forms have no prime divisor below $w$ and have totient valuations at most $C$. Call an integer with no prime divisor below $w$ rough. In particular the four rough forms are coprime to $Q$ since every assigned prime is $X^{o(1)}$. Each has at most $J$ prime factors with multiplicity and divisor count at most $2^J$.

## 3. Sieve counts

Write $\nu(l)$ for the number of distinct residues of $0,d,2d,2d+H$ modulo a prime $l$. Introduce
$$
          V=\prod_{\substack{l<w\\l\nmid Q}}
                    (1-\nu(l)/l)\gg_\kappa m^{-4}.
$$
Here $\nu(2)=\nu(3)=1$, and $\nu(l)\le4$ elsewhere, so the lower bound follows from Mertens' theorem. We retain the same $V$ for upper and lower bounds to allow coincidences at other primes.

Use the [fundamental lemma as in the rough endpoint estimate](rough-endpoint.md#2-a-sieve-in-one-residue-class), with sieve dimension at most four. On any subprogression with at least $X^\epsilon$ terms whose index within the original progression has no odd prime divisor below $w$, the number avoiding divisibility of any form by $l<w$, $l\nmid 2Q$, is comparable to the length times $V$. Indeed the progression parameter visits all residues at such $l$, and precisely $\nu(l)$ are excluded since division by the assigned factors is invertible there. The remainder at a squarefree modulus $n$ is $O(4^{\omega(n)})$ by counting the residue classes. The densities are at most $4/l$ and at most $4/5$, so Mertens' theorem gives the dimension bound uniformly, with absolute constants. Choose the fixed sieve parameter $A$ large enough for a positive lower bound and then choose $\kappa<\min(.01,\epsilon/(6A))$. Summing the errors through $w^A$ costs $O(w^{3A})$, negligible compared to $X^\epsilon V$. Omitting $2$ costs an absolute factor, and it can also be included if the subprogression has odd index.

**Requiring a large prime in $q$.** For every prime
$$
                   X^{1/2-\epsilon}\le p\le X^{1/2+\epsilon}
$$
restrict to $p\mid q$. This gives a progression of length $\asymp Y/p\gg X^\epsilon$ by (2), since $p$ is coprime to the slope $Q/P$. Sieve all four forms including the prime two. Summing over $p$ gives $\gg_\epsilon YV$ by the prime reciprocal estimate. Any $q$ occurs at most three times. Now remove failures at the primes dividing $Q$. For any one such prime, only the form whose denominator contains that prime can be divisible by it, by the exclusions and distinct offsets. Its slope is a unit at the prime. Counting in the original progression, all such failures together cost $O(\sqrt m (Y/m^{10}+1))=o(YV)$. We may exclude $p^2\mid q$ for any prime in the displayed range at cost $O(X^{1/2+\epsilon})=o(YV)$ by summing $4X/p^2$ over all integers from the lower endpoint on. There remain $\gg_\epsilon YV$ choices with the four forms rough and $q=pv$, $p\nmid v$.

**Bounding the valuations.** We show that for any one of the four forms $u$ the number of rough quadruples with a prime divisor $l\mid u$, $l\equiv1\bmod 2^F$, is
$$
                       \ll_\kappa 2^{-F}YV.                    \tag{3}
$$
The constant is independent of the fixed $F$. Write $u=lr$.

If $l\le r$, fix $w\le l\le\sqrt{4X}$ and impose $l\mid u$. Sieve the subprogression of length $\asymp Y/l$ to bound its contribution by $O(YV/l)$. The reciprocal sum of the eligible primes is $O_\kappa(2^{-F})$ by the prime number theorem in the fixed reduced class modulo $2^F$ and partial summation. The constant is uniform for sufficiently large $X$ depending on $F$.

If $r<l$, fix the rough $r\le\sqrt{4X}$ coprime to $Q$. Require $u\equiv r\bmod 2^F r$. Since the slope of $u$ divides the odd $Q$, this gives one subprogression of length $\asymp Y/(2^F r)\gg X^\epsilon$. Sieve with the prime two omitted, giving $O(YV/(2^F r))$. The sum of $1/r$ over all rough $r\le4X$ is $O_\kappa(1)$ by the Euler product over $w\le l\le4X$. This proves (3).

The constants in the previous lower bound and (3) do not depend on $F$ through the offsets, because the local product $V$ is retained throughout. Take $F$ large enough to lose at most half of the lower bound over all four forms. Each remaining form has totient valuation at most $C=FJ$ by multiplicativity.

## 4. Avoiding short intervals for the exceptional cofactor

On the retained set fix any $k\in[b_2+1,K_2]$. If $\mathcal I$ is a union of $N$ intervals of total length $A_0$ on the circle, we have
$$
 \#\{y:\varphi(q)/2^k\bmod1\in\mathcal I\}
       \ll_\kappa YV\big(A_0+ N2^{C-k}\big).                   \tag{4}
$$
For each representation $q=pv$ from Section 3, $v$ is rough, coprime to $Q$, at most $4X^{1/2+\epsilon}$ and $v_2(\varphi(v))\le C$. We have $\varphi(q)=(p-1)\varphi(v)$. With $v$ fixed the proportion of residues $j\bmod 2^k$ giving $(j-1)\varphi(v)/2^k$ in $\mathcal I$ is at most $A_0+2N2^{C-k}$ by equally spaced points.

For each such residue require $q\equiv vj\bmod 2^kv$, giving a single subprogression of length $\asymp Y/(2^kv)\gg X^\epsilon$. The preceding sieve with two omitted bounds the count by $O(YV/(2^kv))$ even after dropping primality of $q/v$. Sum over residues and use the rough reciprocal bound for $v$ to get (4).

## 5. The three residuals

Define
$$
 e_i=v_2(\varphi(u_i)),\quad k_i=b_i+1+e_i,\quad
 t_i=z_i-k_i,\quad B_i=2^{k_i},\quad R_i=R_{k_i}(t_i).
$$
Then $0\le e_i\le C$ and $t_i-t_0=iT+e_0-e_i$ gives strictly increasing starts separated by bounded distances. Roughness implies $p_i\nmid u_i$, hence $v_2(\varphi(z_i))=k_i-1$.

The ordinary prescribed exponent at $r$ dominates $\min(K_i+r-id,K_i)$ whenever the input is needed for the $i$th start. At an earlier marker $z_j$ with $j<i$, we have $K_i-(i-j)d=b_j+C+1-(i-j)T\le b_j$. At a later marker $z_j$ with $j>i$ we have $b_j\ge K_i$ for large $X$. Thus every required prefix and future divisibility holds, including the one at $z_i+G$. The original scan contains the starts since $3n-3+j$ for $4\mid n$, $0\le j\le11$ gives all the integers in the interior of the scan.

For each start omit the single occurrence of $a$ in (1) for now. At every other input through $h=4m$ the mean of $\tau$ on the original $y$ progression is $O(m)$ uniformly. Indeed compatibility with divisibility by $f\le\sqrt{4X}$ forces $(f,Q)$ to divide at most one assigned prime, by the exclusions and distinct offsets. The bound $(f,Q)/f+O(1/Y)$ for a compatible $f$ sums to $O(m)$, by majorizing the first term with $(1+p'\mathbf1_{p'\mid f})/f$ if the slot has one possible assigned prime $p'$, and by $\sqrt X/Y=o(1)$. Double the small divisor count. Hence on discarding $O(m2^{-\sqrt s}Y)=o(YV)$ choices, the weighted sums for the three starts excluding $a$ are each at most $2^{-2s+\sqrt s}$. At $a=Pq$ we have $\tau(a)\le 2^{s-J}2^J=2^s$. Its slot $H+(2-i)d$ exceeds $2s$, so its contribution to each (1) is at most $2^{-s-1}$. This proves (1) on the survivors.

Write $b_B(n)=\sum_{f\mid n}\mu(f)[n/f]_B$, where $[\cdot]_B$ is the least nonnegative residue. We have $\varphi(n)=Bu_B(n)+b_B(n)$, $|b_B(n)|\le B\tau(n)$, and $b_B(n)=0$ whenever a prime factor of $n$ is one modulo $B$. For $B=B_2$ there is the further exact identity
$$
                        b_B(Pq)=(-2)^{s-J}b_B(q).              \tag{5}
$$
In fact adjoining any prime $l\mid P$ to the odd integer $v>1$ made from $q$ and a subset of the other primes gives
$$
 b_B(lv)=\sum_{f\mid v}\mu(f)(B-2[v/f]_B)=-2b_B(v),
$$
using $l\equiv-1\bmod B$ and $(l,v)=1$. Iterating gives (5).

Put $\lambda_i=2^{t_i-t_0}$ and $\theta=2^{t_0}(2^G-1)S$. Dropping the prefixes, using these identities and truncating as in the [half-turn calculation](paired-periodic-lift.md#5-the-half-turn), gives
$$
 \begin{aligned}
 R_i&\equiv\tfrac12+\lambda_i\theta+O(2^{-2s+\sqrt s})\pmod1
                       &&(i=0,1),\\
 R_2&\equiv\tfrac12+\lambda_2\theta+E+O(2^{-2s+\sqrt s})\pmod1,\\
 E&=2^{-H}(-2)^{s-J}\,b_{B_2}(q)/B_2,\qquad |E|\le 2^{-s-1}.
 \end{aligned}                                                 \tag{6}
$$
Indeed the earlier occurrences of $a$ cost at most $2^{-s-d}$, and the discarded coprime counts after $L$ cost $O(X2^{-L}/B_i)=O(2^{-2s})$ at their respective exponents. The divisor terms after $4m$ are bounded geometrically. The sign before the exceptional $b_B(a)$ is positive since $a$ is on the subtracted side of the original pair.

## 6. Removing both common terms

Let
$$
   (A_0',A_1',A_2')=(\lambda_2-\lambda_1,\,1-\lambda_2,\,\lambda_1-1).
$$
These are bounded integers depending only on the three $e_i$ and constants. Their sum and their dot product with $(1,\lambda_1,\lambda_2)$ vanish, and $A_2'>0$. Thus
$$
              \sum_i A_i'R_i\equiv A_2'E+
                      O_c(2^{-2s+\sqrt s})\pmod1.               \tag{7}
$$
For any fixed choice of $e_i$, simultaneous membership in $\beta+U_{k_i}$ puts the left side in a union of at most $M^3$ intervals of length $O_c(\eta 2^{-s}/M^3)$ independent of $\beta$. Enlarge by the error in (7) and lift the intervals to the real range $|A_2'E|\le A_2'2^{-s-1}$. Each interval contributes at most two pieces there for large $X$. Divide by $A_2'2^{-H}(-2)^{s-J}$, whose absolute value is $\gg_c 2^{-s}$. Since $b_{B_2}(q)/B_2\equiv\varphi(q)/B_2\bmod1$, the resulting restriction on $\varphi(q)/B_2$ uses $O(M^3)$ intervals with total length
$$
                      O_c(\eta+M^3 2^{-s+\sqrt s}).
$$
By (4), summed over the boundedly many $e_i$ vectors, the number lost is $O_c((\eta+o(1))YV)$ since $M^3\le 2^{(1-3\delta)s}$ and $k_2\sim c\sqrt m$. Choose $\eta$ sufficiently small to retain $\gg_c YV$ triples per assignment.

Combining (2) with $V\gg_c m^{-4}$ gives $X^{1-c^2-o(1)}$ counted triples. A single $y$ comes from at most $(2m)^{O(\sqrt m)}=X^{o(1)}$ assignments by counting the prime divisors at each required input. Any one $t_i$ allows only $O_c(1)$ values of $y$ since $e_i$ and $i$ are bounded. These estimates give the asserted distinct counts, including the single-center conclusion.

**Limit.** Under rationality $\theta$ in (6) would be integral. The exceptional input alone would still contribute $E$, and (7) removes $\theta$ identically. Thus the lower bound reaches the order of the allowed divisor error in (1) and gives no strict separation from the rational prediction.

## 7. Almost every base exponent with the original buffer

For prescribed covers we can retain the entire buffer in the [original table](paired-periodic-lift.md#3-choosing-the-starts). There are two starts in this version. We give up the freedom to rotate the covers after seeing the pair.

Fix $0<c_-<c_+<\sqrt{.4736/2}$ and $0<\delta<1/2$. For an integer base exponent $b\in[c_-\sqrt m,c_+\sqrt m]$, put $K=b+s$ and impose all of the following conditions at $z$.

* There is a prime $p_*\mid z$ with $v_2(p_*-1)=b$ and $p_*\nmid z/p_*$. Use $k=b+1+v_2(\varphi(z/p_*))\le K$, forcing $v_2(\varphi(z))=k-1$.
* There are distinct prime divisors of $z+G$, of $z-j,z+G-j$ for $1\le j<K$, and of $z+h,z+G+h$ for $1\le h\le2s$, with valuations of prime minus one at least $K$, $K-j$ and $K$, respectively. They are distinct from $p_*$.
* Require the divisor bound (1) and use $t=z-k$ in the original scan.

These are the prime valuation conditions in the table. The auxiliary padding of ordinary prime exponents used to furnish large pools in the original proof is not required here at inputs shared between the two constructions.

There is a constant $\eta'>0$ depending only on $c_-,c_+$ with the following property. Fix any allowed $M$, common to all base exponents but permitted to depend on $X$. For all but $O(s\ln m)$ base exponents $b$ in the range, the following holds. For each $b<k\le b+s$ prescribe any union $U_{b,k}$ of at most $M$ circle intervals, where
$$
        1\le M\le2^{(1/2-\delta)s},\qquad
               \text{interval length}=\eta'2^{-s}/M^2 .
$$
At least $X2^{-b^2-o(m)}$ distinct starts satisfy the three conditions with $R_k(t)$ outside their prescribed $U_{b,k}$. The exceptional set works for all the covers simultaneously, with the count referring to each choice separately. With uniform count $X^{1-c_+^2-o(1)}$ the exceptional set has at most $s$ base exponents.

**Two base exponents.** Take $b_0,b_1$ in range with $b_1-b_0\ge s$. Choose the Section 2 constants using $c_+$ in place of $c$. Put $K_i=b_i+s$ for $i=0,1$ and choose $0\le u\le5$ so that
$$
              d=b_1-b_0+s+u\equiv0\bmod6 .
$$
Use $z_0=y$, $z_1=y+d$, $a=z_1+H$. Impose both tables together, assigning one prime at each ordinary input with valuation of prime minus one equal to the maximum required there plus $\lceil20\log_2 m\rceil$. Give $z_0,z_1$ their respective exact primes $p_0,p_1$ of valuations $b_0,b_1$ for prime minus one. At $z_0$ this covers the second table since $K_1-d=b_0-u$. At $z_1$ it covers the first table if needed since $d\ge2s$ and $b_1\ge K_0$. Also assign a distinct prime $l_*$ at $z_1$ with
$$
                         v_2(l_*-1)=s-C-1 .
$$
Assign the same product $P$ of $s-J$ negative-class primes at $a$, now with modulus $2^{K_1}$. Use all the previous prime exclusions.

The sum of exponents in the two lists is $b_1^2+o(m)$ uniformly. Indeed the second table already costs $b_1^2+O(s\sqrt m)$ before padding. On its backward row at offset $r$ from $y$, the requirement is $b_0-u+r$. The first table extends the row by $s+u$ slots and adds at most $s+u$ to each overlapping requirement. All marker adjustments, extra primes and padding cost $O((s+\ln m)\sqrt m)$. Thus
$$
       Q=2^{\alpha b_1^2+o(m)}\le X^{1/2-4\epsilon},\qquad
       \#\text{assignments}\ge2^{(\alpha-1)b_1^2-o(m)} .
$$

Use Sections 3 and 4 with the three forms
$$
        u_0=z_0/p_0,\qquad u_1=z_1/(p_1l_*),\qquad q=a/P.
$$
In $V$ use $\nu(l)$ from the three offsets $0,d,d+H$. The local density at two and three is unchanged and the sieve dimension is at most four as before. The slopes still divide $Q$, and the slope at a form whose denominator contains a given assigned prime is a unit at that prime. Thus the same proof gives $\gg YV$ rough triples with totient valuations bounded by $C$ and (4) valid at each $k\in[b_1+1,K_1]$, with the constants chosen uniformly for three or four forms.

Write $e_i=v_2(\varphi(u_i))$. The exact adaptive exponents are
$$
       k_0=b_0+1+e_0,\qquad k_1=b_1+s-C+e_1.
$$
In particular $t_1-t_0=C+1+u+e_0-e_1$ is positive and bounded. The extra prime at $z_1$ has absorbed the difference between the later buffer and the earlier marked valuation. The tail estimates of Section 5 apply unchanged, with one detail at $z_1$ if it occurs in the earlier divisor tail. This input has two assigned primes. The majorant for $(f,Q)$ at this input is
$$
             (1+p_1\mathbf1_{p_1\mid f})(1+l_*\mathbf1_{l_*\mid f}),
$$
which still sums against $1/f$ to $O(m)$. Hence, with $\lambda=2^{t_1-t_0}$,
$$
 R_{k_1}(t_1)-\lambda R_{k_0}(t_0)
        \equiv (1-\lambda)/2+
               2^{-H}(-2)^{s-J} b_{2^{k_1}}(q)/2^{k_1}
                      +O_{c_-,c_+}(2^{-2s+\sqrt s})\pmod1.
$$
If both prescribed covers succeed, the left side lies in at most $M^2$ intervals of length $O_{c_-,c_+}(\eta'2^{-s}/M^2)$ for fixed $e_0,e_1$. Apply the lifting and rescaling of Section 6 and then (4). This costs
$$
        O_{c_-,c_+}\big((\eta'+M^2 2^{-s+\sqrt s}
                              +M^2 2^{C-b_1})YV\big)
$$
even after summing over the possible $e_i$.

Taking $\eta'$ small leaves $\gg YV$ successful pairs per assignment, at least one start per pair outside its prescribed cover. Counting as in Section 6 gives at least $X2^{-b_1^2-o(m)}$ distinct successful starts at one of the two base exponents. For a fixed allowed $M$, even if each exponent chooses its own covers adversarially, two exceptions to the uniform count cannot be separated by $s$ or more. This gives the bound $s$. For the individual counts divide the range into $O(\ln m)$ consecutive blocks of at most $\lfloor\sqrt m/\ln m\rfloor$ integers. Within a block the loss $b_1^2-b_0^2=O(m/\ln m)$ is absorbed in the common $o(m)$ allowance. Each block contains at most $s$ exceptions for fixed $M$. This proves the individual count with the stated exceptional bound for each fixed allowed $M$.
