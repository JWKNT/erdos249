# A positive fraction of weak gains from two primes

Use the [original odd pairing](paired-disjoint.md) at frequency one,
with the actual proper-divisor phases and the true omitted phases.
The [fixed-threshold theorem](paired-intact-threshold.md)
gives a dichotomy at a **single** legal gap and scale. The weak
alternative below holds at **every** legal prime. In the other
alternative, if just one prime has little excess above the fixed
threshold, every other prime has a lower bound larger by a factor
of order $N$. This uses a spatial second difference on the quiet
prime's progression.

## 1. A quantitative statement

At the original lengths, rows and frequency one write $H=h_0$,
$M=m^3$, $T=NMH$, $h_p=pH$, $g_{i,p}=C_i^{o,p}-C_i^p$ and
$g_p=\min_i g_{i,p}$. Let $I$ be any interval of $W$ starts
in the scan, with $W/T\to\infty$. Fix $c<3\rho/4$ positive,
for instance $.62$. Put
$$
 E_{i,p}=\sum_{t\in I}(g_{i,p}(t)-c)_+,\qquad
 E_p=\min_i E_{i,p},\qquad L=\min_p E_{1,p},\qquad
 K=\min_{p\ne q}(E_p+E_q/N).
$$
Equivalently $K$ is the least $E_p$ plus the second least divided
by $N$. One may replace the positive excesses throughout by
numbers of starts above $c$, changing absolute constants.

For each legal prime $s$ let $B_s$ count $0\le g_s<1/N$ in $I$.
Then simultaneously for **all** $s$,
$$
 \begin{split}
 B_s&\ge (1/4-o(1))W-O_c(T(1+K)),\\
 B_s&\ge (1/2-o(1))W-O_c(T(1+K)+HL).                         \tag{1}
 \end{split}
$$
Both lower bounds still hold with the sliding relative thresholds
in §4. Strict positivity holds under irrationality. Under rationality
all gains eventually vanish, and the non-strict bound counts them.
For irrational $S$, $B_s\le(1/2+o(1))W+O_c(T(1+K))$ as well.

For example, fix a tolerance $\varepsilon>0$. One of the following
holds, at each sufficiently large scale and gap.

* Every prime has $E_p\gg_{c,\varepsilon} W/T$.
* All but at most one prime have $E_p\gg_{c,\varepsilon} NW/T$.
* Every prime has $B_s\ge (1/4-\varepsilon)W$.

In the last case, if selected because $K\le c_0 W/T$ for a
sufficiently small constant, either every prime has
$B_s\ge(1/2-\varepsilon)W$ or there are $\gg_{c,\varepsilon}W/H$
**common starts** with
$$
                g_{1,s}>1.25,\qquad |g_{0,s}|<1/N
                                  \quad\text{for every }s.   \tag{2}
$$
For the full scan the two fixed-threshold sums have scales
$X^{.05573049\ldots+o(1)}$ and $X^{.85573049\ldots+o(1)}$.
In particular, $o(X/T)$ excess at one reference at one prime,
$o(NX/T)$ at one reference at another, and $o(X/H)$ at
reference one at any prime suffice for the half-density conclusion.
If two primes have $o(X/T)$ at **both** references this applies
immediately. No gap variation or information at adjacent scales
is used.

## 2. A quiet prime makes crossings at another prime expensive

Let $Q=2^H$, $Z(t)=2^t(2^G-1)S$ in turns and
$$
 Y_p(t)=(Q^p-1)(Q^{2p}-1)Z(t),\qquad
 \mathcal C_p=\{t:\|Y_p(t)\|\ge 1/4\}.
$$
On the interior of $I$ deleting $20T$ at each end,
$$
                     \#\mathcal C_p\ll_c E_p.                \tag{3}
$$
Indeed take $c<c'<3\rho/4$ in the proof of (6) of the
fixed-threshold theorem. Use the cheaper reference $i$ and
$k=1$, at base $t-ih_p$. A crossing forces failure of regularity
at one of the two bases, or at a fixed positive fraction of
its indicated remote references. Each failure gives a gain
$>c'$ within the next bounded number of ordinary advances.
Translations are injective at fixed remote row, and averaging
over that row gives (3). All the translates fit the displayed
buffer, since the maximum is $4Nh_p+O_c(1)\le8T+O_c(1)$.
The proof of (6) is local and does not require $W\ge m^2T$.

Fix distinct $p,q$ attaining $K$. Partition $I$ into consecutive
blocks of length $T$, ignoring a final remainder. Discard a
bounded number of blocks near the ends so every expansion below
fits inside the interior of (3). For each remaining block $J$,
write $J^+$ for its enlargement by $300T$ at either end and
$J^{++}$ for the enlargement by $400T$. Discard $J$ if $J^{++}$
meets $\mathcal C_p$, at a total cost of $O_c(E_p)$ blocks.

If instead $J^+$ meets $\mathcal C_q$ at $t$, the same
$J^{++}$ must contain $\gg N$ members of $\mathcal C_q$.
To see this put $D_a=\tau^a-1$, where $\tau$ translates by
one ordinary position. We have exactly
$$
        D_{h_p}D_{2h_p}Y_q=D_{h_q}D_{2h_q}Y_p\pmod1 .
$$
On $J^+$ and for at least $30T$ steps beyond it, $Y_p$ is
$O(2^{-50T})$ by doubling to the right without a crossing.
Since $D_{2h_p}^2=(1+\tau^{h_p})D_{h_p}D_{2h_p}$, for
$1\le j\le N$ this implies
$$
    Y_q(t+4jh_p)-2Y_q(t+2jh_p)+Y_q(t)
                    =O(j^2 2^{-50T})\pmod1 .
$$
To obtain this multiply by $(1+\tau^{2h_p}+\cdots+\tau^{2(j-1)h_p})^2$.
At least one of the first two values has distance $\ge1/13$.
Advance it by at most two ordinary steps to a crossing. Each
resulting position has bounded multiplicity, proving the claim.
Discarding all these blocks costs $O_c(E_q/N)$ by bounded
overlap and (3).

After discarding, combine consecutive surviving blocks into
intervals. Their total length is $W-O_c(T(1+K))$, with only
$O_c(1+K)$ components. On each such component $J$ there are
no $p$ or $q$ crossings on its $300T$ enlargement.

## 3. One parity and all true steps on each surviving interval

Write $Y_*(t)=(Q-1)(Q^2-1)Z(t)$ and $B_*(t)=(Q-1)^2 Z(t)$
in turns. On the enlargement of $J$ by $200T$, both $Y_p,Y_q$
are $O(2^{-90T})$. The two integers
$$
    b_p=\frac{Q^p-1}{Q-1}\frac{Q^{2p}-1}{Q^2-1},\qquad b_q
$$
are coprime. Every common prime divides both $Q^{2p}-1$ and
$Q^{2q}-1$, hence divides $Q^2-1$. At $Q\equiv1$ the two
factors in $b_p$ both reduce to $p$, and at $Q\equiv-1$ they
reduce to $1,p$ respectively. The same holds with $q$ in place
of $p$, which proves coprimality. Both numbers are $2^{o(T)}$.
Bézout therefore gives $\|Y_*\|\le2^{-80T}$ there.

Take the centered real lift $y(t)$ of $Y_*(t)$. It doubles
without wrap, and
$$
             \omega(t)=B_*(t)-y(t)/(Q+1)\pmod1
$$
is killed by $Q+1$, doubles and changes sign after $H$. For every
legal prime $s$ put $A_s=(Q^s-1)/(Q-1)$ and
$H_{s,r}=A_s(Q^{2rs}-1)/(Q^2-1)$. The actual minus omitted
angles in turns are exactly
$$
 x_{r,0}^s=-H_{s,r}y,\qquad
 x_{r,1}^s=\omega-\big(H_{s,r}-A_s^2/(Q+1)\big)y\pmod1.       \tag{4}
$$
Indeed by the [exact cancellation formula](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
 x_{r,0}^s=-(Q^s-1)(Q^{2rs}-1)Z,\qquad
 x_{r,1}^s-x_{r,0}^s=R(t;s,s)=(Q^s-1)^2 Z\pmod1 .
$$
Use $A_s\equiv1\pmod{Q+1}$ since $s$ is odd. Both real
multipliers of $-y$ are between $H_{s,r}/2$ and $H_{s,r}$,
and $1\le H_{s,r}\le2^{8T}$. The real corrections are
exponentially small everywhere in use. This gives in particular
$|g_{0,s}|<1/N$ on $J$.

If $\omega$ is nonzero, then $\|\omega\|\ge1/3$ somewhere
in every $H$ consecutive positions. The uniform omitted mean
gives (2) at every such crossing since
$g_{1,s}=\rho(1-\cos(2\pi\omega))+o(1)$ and
$3\rho/2>1.25$. Write $W_1$ for the combined length of
nonzero-parity surviving intervals. Each has length at least
$T$, so (2) holds on $\gg W_1/H$ common starts. Hence
$W_1\ll HL$.

## 4. The simultaneous weak counts

Each counted $t$ may use the middle half of the sliding interval
$I_t=[t-124T,t+4T)$ to define its two discrepancies
$\Delta_i(t)$, taking the maximum of $\|x_{r,i}^s\|$ over all
positions in that half, all legal primes and all original rows.
Require both
$$
                 g_{i,s}(t)\ge
         \min(2^{-H},2^{16T}\Delta_i(t)),\qquad g_s(t)<1/N.    \tag{5}
$$
This uses the same relative exponent $1/8$ and cap as the
[moments theorem](paired-intact-moments.md). If $y$ vanishes
then $S$ is rational, with all discrepancies and gains eventually
zero by the gap condition. Otherwise its sign is constant in the
whole component. At reference zero and at reference one when
$\omega=0$, (4) and exact doubling give
$$
                   2^{16T}\Delta_i(t)\le2^{-4T}|y(t)|.
$$

For each prime $s$, apply the last-row sine expansion of
[the joint proof](paired-intact-joint.md) on consecutive
pieces of length $Nh_s$ of $J$, with the surrounding $5Nh_s$
blocks in its enlargement. Only $O(T)$ positions are lost at
the ends of each component. At reference zero the signed sine
event gives a gain $\ge |y(t)|/(N\sqrt m)$, and with trivial
parity at reference one at least half as much. Both sines have
this sign on a proportion $1/2+o(1)$ of each counted part.
Indeed the omitted last-row arguments at the two references
differ by $T_1-T_0$. Each $T_i$ is $o(m^{-1/2})$ on a
proportion $1-o(1)$ of each class by the first-hit calculation
in §3 of the joint proof, which works for either reference.
The sign test there at reference zero uses a margin $m^{-1/2}$.
The opposite sine sign forces a negative gain at reference
zero on another $1/2+o(1)$, giving the upper bound in §1.

With nonzero parity couple opposite classes modulo $2h_s$ as
in §§3–4 of the joint proof. On a proportion $1/2-o(1)$ of
paired samples the signed sine at reference zero works at
both members and the gain at reference one is
$\gg m^{-3}\|\omega(t)\|$ at one member. In all but
$O(\log m)$ classes modulo $H$ one has
$\|\omega(t)\|\ge m^5 2^{-H}$ by going backwards from a crossing
of size at least $1/3$ and using the doubling Lipschitz bound.
Their lifts to classes modulo $2h_s$ lose a vanishing proportion.
Thus $1/4-o(1)$ of the starts in use satisfy both (5).

After summation this gives the stronger intermediate lower bound
$$
       B_s\ge(1/2-o(1))W-W_1/4-O_c(T(1+K)).
$$
This proves (1) and the common-start alternative (2).

### Fixed tiles in the usual convention

If (5) instead uses the fixed full tiles of length $W_0=m^4T$
inside $I$, the relative tests of the moments proof themselves
give
$$
 B_s^{\rm fixed}\ge (1/32-o(1))W-O_c(W_0(1+K)),\qquad
 B_s^{\rm fixed}\ge (1/16-o(1))W-O_c(W_0(1+K)+HL).            \tag{6}
$$
Indeed discard a fixed tile if any of its constituent $T$-blocks
was discarded in §2. For the others use the final eighth after
deleting its first $12T$ positions. This leaves the extra margin
of $8T$ for the row multiplier and $4T$ for the last-row estimate
in (5), and covers $(1/8-o(1))W_0$ starts before sine selection.
There is only a further $O(T)$ loss per fixed tile.
The same proof gives (6) for any prescribed full tiling of
length $W_0$ with $W_0/T\to\infty$, allowing up to two partly
overlapping constituent blocks at each tile boundary.

The distinction is relevant at the endpoint $K\asymp W/T$.
For power exponents, requiring $E_p\le X^{.05573}$ and
$E_q\le X^{.85573}$ at two distinct primes on the full scan
already gives the fixed-tile $1/32-o(1)$ count for **every**
prime, and $1/16-o(1)$ if any prime has
$E_{1,s}\le X^{.85573}$. The larger sliding fractions in (1)
also hold. These bounds allow exact equality under rationality.

## 5. The one exceptional prime and a constant parity cutoff

For one prime $p$ alone, even if no other cost is bounded, the
unrestricted weak count at that prime satisfies
$$
 B_p\ge(1/4-o(1))W-O_c(T(1+E_p)),\qquad
 B_p\ge(1/2-o(1))W-O_c(T(1+E_p)+h_p E_{1,p}).                \tag{7}
$$
Indeed discard just the blocks meeting a $p$ crossing in §2
with the same buffer. Use $Q'=2^{h_p}$, $Y_p$ itself in place
of $Y_*$, and $R(t;p,p)$ in place of $B_*$. The parity now
has denominator dividing $Q'+1$, with the same reversal after
$h_p$. The sign and coupling proof is unchanged. In (5) this
single-step version takes the maximum over that step only and
uses cap $2^{-h_p}$ at the second reference. Thus a single
prime with $E_p=o(W/T)$ has its own positive-density count.

There is a rigidity improvement to §3. If $E_p=o(N)$ at one
prime, and $p$ is the first prime used in §2, then the surviving
intervals **all have the same parity orbit**, whenever there are
any. In particular fix a small $c_0>0$ depending on $c$ so that
$K\le c_0 W/T$ leaves at least half the scan interval surviving.
The minimizing $p$ satisfies $E_p=o(N)$ since $W\ll X$. Then
either parity is identically zero on every survivor, or (2)
holds on $\gg W/H$ common starts. A single reference-one excess
below a sufficiently small constant times $W/H$ therefore removes
the $HL$ error entirely in (1).

To verify rigidity put $f(t)=D_\infty^t(0)$ at prime $p$, working
modulo one. Use the cheaper reference $i$ in (6) of the
fixed-threshold theorem. In a fixed $30T$ interior (deleting
$30T$ at either end), declare $t$ good when $t-ih_p$ through
its next ten ordinary advances are regular. This omits
$O_c(E_p)=o(N)$ positions. Every remote regularity condition
in (6) holds since the total number of nonregular starts is
$o(N)$. For two good positions differing by $2k h_p$ with
$|k|\le\delta N$, the distance of their $f$ values is at most
$2^{-10}/4$ by doubling through the ten advances.

Cover this interior by intervals of length
$\lfloor\delta Nh_p\rfloor$ with overlap at least half that
length. In each interval choose a good representative for every
class modulo $2h_p$, and write $u_j$ for its $f$ value. Each
class has $\gg_c N$ candidates, so one may also find consecutive
good representatives for each neighboring pair. It follows that
$\|u_{j+1}-2u_j\|\le3\cdot2^{-12}$. Correct
each $u_j$ by $\sum_{a\ge0}2^{-a-1}\operatorname{ctr}
(u_{j+a+1}-2u_{j+a})$. The resulting periodic doubling orbit
$u^*(t)$ differs from $f$ at every good position by $<.002$.
Overlaps have a common good representative in each class.
Two such exact cycles within $.004$ everywhere agree identically
by doubling. Thus one orbit works on the entire interior.

For comparison with (4), $f(t+h_p)-f(t)=-R(t;p,p)$ by affine
cancellation. On each survivor $R(t;p,p)$ differs from
$\omega(t)$ by $A_p^2y(t)/(Q+1)$ modulo one, exponentially small.
Each survivor has length $\ge T$, so for every class modulo
$2h_p$ there is a representative with both $t,t+h_p$ good
inside it. Consequently $u^*(t)-u^*(t+h_p)$ agrees with the
survivor's $\omega$ up to $.005$ on every class. Both are
exact period-$2h_p$ doubling orbits, after extending $\omega$
periodically. They coincide identically. This proves the
asserted common parity, without requiring $E_q=o(N)$.
