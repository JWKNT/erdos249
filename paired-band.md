# Forcing a four on the same odd pair after retaining three bands

Here is a way to force the **particular output four**, with the original weight one, when we keep a high block, a low block and a band of intermediate bits of each totient. For the full series we get a necessary cancellation by the omitted digits on these very same trials. It must occur on a large set of starts for **each** original strict gap if the [five-weight test](five-weights.md) never hits. The starts can all have the same residue modulo every prime up to a constant times $\sqrt{\log X}$ in the parameter choice with $k\asymp\sqrt m$ below.

The [one-center argument](middle-band.md) permits a wider choice of bands. Here we have to handle both windows for a given gap. The main point is that a change shared by the two late windows still produces an **odd** coefficient on the grid of possible phases.

## 1. Result for the actual two positions

Let $X=2^{m-1}$ tend to infinity, and take any integer $1\le g\le .025X$ divisible by four. This includes all sufficiently late prescribed gaps in [the scan](mobius-digit.md#1-the-two-positions). In particular for the [strict construction](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position) take $Q=3Q_X$ and $3g=i-j'$ for original centers $i,j'$. The positions are still $+(i-1-K_0),-(j'-1-K_0)$, with odd pairing and strict return at the original depths. We vary the depth to $K_0+3n+2-j'$ as in the scan.

In $[2^m,2^{m+1})$ retain the following bits of $\varphi(a)$ with their original weights, counting from the units bit zero.

* The low $\lfloor\lambda\sqrt m\rfloor$ bits.
* Bits $j,\ldots,j+r-1$.
* Bits $m-k,\ldots,m$.

Take disjoint bands. Let $\varphi_*$ denote the result, using the full totients outside this block, and $S_*=\sum_a 2^{-a}\varphi_*(a)$. Write
$$
 t_n=8^{n-1}(8^g-1)S,\quad t_n^*=8^{n-1}(8^g-1)S_*,
 \qquad D_n=t_n-t_n^* .
$$
In particular $D_n$ is an explicit **finite** sum of omitted bits only.

Use $\theta=.4736$, fix $0<\eta<\theta$, and take $\delta>0$ sufficiently small in terms of $\eta$. The hypotheses are
$$
 \begin{gathered}
   6\le h\le k,\quad 1\le r\le k,\quad
   4\log_2 m\le k\le\delta\sqrt m,\qquad \lambda\ge0,\\
   \lambda^2 m+2(r+h+4)j\le(\theta-\eta)m .                    \tag{1}
 \end{gathered}
$$
For example take $h=6,r=2,j=\lfloor m/64\rfloor,\lambda=1/5,k=\lfloor m^{1/3}\rfloor$. For growing precision one may take $h=r=k=\lfloor m^{1/3}\rfloor$, $j=\lfloor m^{2/3}/16\rfloor$ and $\lambda=1/5$.

For each target $z$ on the circle there are at least $X^{\eta/4}$ starts $n\equiv0\bmod4$ in $I_X=[.85X,.88X]\cap\mathbb Z$ with $n+h+2\in I_X$ and
$$
                         \|t_n^*-z\|\le .85\cdot2^{-h}.          \tag{2}
$$
They can be chosen in one common progression determined before the target. Here and below the norm is distance to the nearest integer.

At $z=1/2$ this gives the following conclusions.

1. With $\varphi_*$ in the [finite reading](five-weights.md#1-test-on-the-same-two-positions) and the unchanged Möbius correction, the output at $n$ with $u=1$ is four.
2. With **all** the genuine totient bits the same trial outputs $3,4$ or $5$ if $\|D_n\|\le1/8$.
3. If all five weights avoid those outputs at every time $n,\ldots,n+h+2$, the omitted digits must satisfy
   $$
                        \|D_n-1/2\|<2^{-h}.                     \tag{3}
   $$
   More generally for the starts from (2) at any target $z$, avoidance forces $\|D_n+z\|<2^{-h}$.

Indeed $4\mid n,g$ gives $\mu(n)=\mu(n+g)=0$. The remaining Möbius contribution before rounding has modulus at most $2/7$ modulo eight. Since $0\le\varphi_*\le\varphi$, the truncation bound $1/32$ applies to both readings. At $z=1/2$ the total distance from four is at most $8(.85)2^{-h}+2/7+1/32<1/2$, or less than $3/2$ with the extra $8/8$ in item 2. For item 3, [the three-step implication](five-weights.md#2-the-local-implication) gives $\|2t_{n+i}\|\le28/1024$ through $i=h$. The nearest integers multiply exactly by eight. Thus $\|2t_n\|\le(28/1024)8^{-h}$. The half-integer alternative for $t_n$ would give four at $u=1$, so $\|t_n\|\le(14/1024)8^{-h}$, proving the claim.

## 2. The two sets of congruences

Write $B=2^m$, $N=3n-3$, $G=3g$ and
$$
 K=\lceil\lambda\sqrt m\rceil+h+4,\quad T=r+h+4,\quad
 H=k+h+6,\quad d=H+\lceil\log_2 m\rceil,\quad y=2^{8d}.
$$
Take $N/B\in[1.29,1.30]$, so both starts $N,N+G$ and the next $2m$ slots stay in the same dyadic block. Choose $N\equiv1\bmod4$ and $N\equiv0$ modulo nine and every odd prime through $40H$. In particular $N=3n-3$ with $4\mid n$.

For both $A=N,N+G$ require
$$
 2^v\mid\varphi(A+v)
       \quad\text{for }1\le v\le K\ \text{or}\ j+1\le v\le j+T .
$$
Use a distinct odd prime $p>y$ for each requirement, even if two arguments coincide. As in [the middle band construction](middle-band.md#2-the-arc-left-by-the-low-and-middle-terms) take $2^v\mid p-1$ with $\log_2 p\le a(v+5d)$ for $a>1/\theta$ sufficiently close to $1/\theta$. Require $p\mid A+v$. The total bit cost in the modulus is at most
$$
 a\big(\lambda^2m+2Tj\big)+O\big((\sqrt m+k)d+d^2\big).
$$
This follows by summing the two triangular costs and using $r,h\le k$. By (1) the joint modulus is at most $B^{1-\eta}$ for small enough $\delta$ and large $m$.

At $A$ all scaled low terms through offset $K$ are integral and all middle terms through offset $j+T$ are integral. The remaining low and middle contributions from this block are at most $2^{-h-4}$ each in absolute value. For the high terms only the slots
$$
                  A+m-k+i,\qquad 1\le i\le H,
$$
matter, the prior terms being integral and the later ones costing at most $2^{k+1-H}$. The tail beyond this block is exponentially small in $B$. All these error estimates apply separately at the two starts.

## 3. The shared high slots

Let $U=N+e$ run through the distinct high slots in the two lists, at most $2H$ of them. Put $R_e=\prod_{p\le40H,\ p\mid U}(1-1/p)$, a fixed number in $[1/(40H),1]$. The affine functions
$$
                  f_e(u)=2^k R_e(u+e/B)
$$
have slopes between $2^k/(40H)$ and $2^k$. Choose a subinterval of $[1.29,1.30]$ of length $\gg2^{-k}/H$ on which all are at distance $\gg H^{-2}$ from the integers and vary by at most $1/16$. Indeed start on an interval of length $2^{-k-4}$, mark at most one crossing per function, and take the middle half of a longest remaining piece. Denote its midpoint by $u_0$.

For each $1\le i\le h$ at $e=m-k+i$ choose a different prime $q_i$ with
$$
        \left|f_e(u_0)/q_i-(\{f_e(u_0)\}+1/2)\right|<1/16 .
$$
Exclude primes dividing any nonzero difference of two high offsets. There are $O(H^2m)$ exclusions, whereas the prime number theorem gives $\gg 2^k/(Hk)$ choices in each interval of fixed relative length. This suffices since $H=O(k)$ and $k\ge4\log_2 m$. The chosen primes lie in $(40H,y)$.

For a prescribed binary word $(b_i)_{1\le i\le h}$, impose $q_i\mid N+m-k+i$ if $b_i=1$. Otherwise choose one residue modulo $q_i$ avoiding all high slots. Exclude every other prime in $(40H,y]$ from these slots. At a high slot with $u=N/B$ in the chosen interval, $2^k\varphi(U)/B$ now equals $f_e(u)$ up to $O(2^k m/y)$, with the additional subtraction of $f_e(u)/q_i$ if marked. Multiplicativity gives this estimate since there are $O(m)$ prime divisors above $y$. The floor is unchanged except for a decrease of exactly one at every marked slot.

The upper start contributes with a plus sign. Decreasing the floor at the lower slot $i$ changes $t_n^*$ by $2^{-i}$, and also by $-2^{G-i}$ if the same slot occurs at the upper start. When it does not, $i\le G$ and this last quantity is integral. Hence the high contribution runs modulo one through
$$
                   Z_0+(1-2^G)\sum_{i=1}^h b_i 2^{-i}
$$
for a common $Z_0$. This is an entire translated grid of spacing $2^{-h}$ because $1-2^G$ is odd. Match the nearest grid point to $z$. The rounding of the target and the two errors in Section 2 cost together at most $(1/2+2(1/16+1/16+1/32)+o(1))2^{-h}$.

The congruences on the $q_i$ add $O(k^2)$ bits to the modulus. After shortening the interval the progressions still have at least $B^{\eta/2}$ candidates for small enough $\delta$. For the exclusions at the remaining primes the [relative sieve](middle-band.md#4-the-count-and-the-full-phase) applies verbatim with at most $2H<p/2$ forbidden classes at each prime and at most $O(d)$ expected hits per prime group. Its main term loses at most $\exp(O(d\ln d))$, and the absolute error is $\exp(O(d^2))$, below $B^{\eta/3}$ after decreasing $\delta$. This leaves at least $X^{\eta/4}$ starts for every word and proves (2).

In particular rationality would force (3) at every one of the selected half-grid trials for all large scales. Controlling the digits between the three retained bands remains necessary.

## 4. Checking the omitted bits on seven strict gaps

The [integer check](experiments/paired_band.py) uses $h=6$ on the seven strict pairs from the [original scan](mobius-digit.md#6-integer-checks). For these small examples retain four bottom bits, two bits starting at $\lfloor m/2\rfloor$, and six top bits. These masks illustrate the finite implication. The middle band is farther up than (1) guarantees. We simply enumerate every eligible $n\equiv0\bmod4$, without the auxiliary congruences.

| $m$ | $g$ | Starts | Satisfy (2) at $1/2$ | Also $\|D_n\|\le1/8$ | Hits at $u=1$ among (2) |
|---:|---:|---:|---:|---:|---:|
|17|120|489|21|8|8|
|18|2420|981|29|8|11|
|19|6208|1964|69|21|27|
|20|4140|3930|110|26|40|
|21|4020|7862|202|50|84|
|22|5336|15727|460|116|174|
|23|1228|31455|835|190|285|
|Total| |62408|1726|419|629|

The interval sums through offset 64 enclose $8t_n,8t_n^*$ modulo eight and their difference to within $(3(n+g)+66)2^{-64}$. This follows from $0\le \varphi_*,\varphi-\varphi_*,\varphi\le a$ at argument $a$. The last column uses the original finite reading with the genuine correction. All 419 predicted hits occur. These finite checks do not show that even one of the constructed half-grid trials escapes cancellation at unbounded scales.
