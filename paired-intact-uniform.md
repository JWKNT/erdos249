# Every start of the nontrivial periodic case

Use the [block theorem](paired-intact-block.md) with $B=\ln m$,
$D=\lceil\log_2(8B)\rceil$, $e(x)=\exp(2\pi i x)$ and
$\rho=\exp(-1/(8\ln2))$. Keep the original pairing, lengths
$L,m$, all rows and ordinary frequency one. Write
$$
 \lambda_t=\mathbb E_r e(D_L^t(2r)-D_\infty^t(2r)).
$$

**Theorem.** For every legal gap and step, uniformly for every
start of the scan,
$$
                  |\Im\lambda_t|<\rho/\sqrt B.                 \tag{1}
$$
If at least one $C_i$ stays above $500/B$ throughout an interval
of $5Nh$ starts and the approximating orbit in the block theorem
has $q>1$, then for **both** references and **every** $t\in J$
in its interior interval,
$$
 \boxed{\quad E_i(t)>580/B,\qquad
         C_i^o(t)-C_i(t)>.810 E_i(t).\quad}                   \tag{2}
$$
Here $E_i$ is the mean of $1-\cos(2\pi(A_{r,i}-U_{r,i}))$.
For any fixed $\epsilon>0$ the ratio in (2) differs from
$\rho$ by at most $\epsilon$ throughout $J$ for all but
$O_\epsilon(1)$ choices of the auxiliary prime at a fixed gap.
The exceptional set is independent of the interval.

The one-point case still allows exact agreement. Rationality
would give that case at every sufficiently large scale.

## 1. The complex omitted mean

Use the [omitted prime calculation](paired-poisson.md) with
$$
  Y=X2^{-L},\qquad K=\left\lceil
     \frac{\sqrt B/4+20\ln B}{\ln 2}\right\rceil,\qquad
                         U=m\exp(3\sqrt B).
$$
For $u,v=0,1$ and $1\le j\le K$ use the signed coefficient
$$
 W_{uvj}= -(-1)^{u+v}2^{-j}\frac{t+vG}{X}F_P(t+vG+L+j).
$$
For each $P<p\le U$ partition the labels by equality of
$uh+vG+j$ modulo $p$. Write $W_C$ for the sum over a class $C$.
Then
$$
 \lambda_t=
   \prod_{P<p\le U}\left(1+p^{-1}
             \sum_C(e(YW_C/p)-1)\right)+O(B^{-10}).            \tag{3}
$$
Indeed the cited §2 applies with the new cutoffs. The tail cost
is $O(Y2^{-K}(1/(P\ln P)+B/N+1/p_*))=O(B^{-20})$ plus the
geometric error after $3m$. The linearization and freezing errors
remain $O(B^{-10})$. In the stopped expansion of §3 retain
every prime, merging events for each coincident class before
expansion. The factorial bounds and CRT rounding estimates there
hold with unchanged upper bounds since the total hit probability
at each prime is at most $4K/p$.

Let $\mathcal P_h$ consist of those primes $P<p\le U$
dividing $G$ and some $h+d$ with $0<|d|<K$. We prove the
more precise estimate
$$
 \frac{|\Im\lambda_t|}{\rho}\le
              \frac{4K}3\sum_{p\in\mathcal P_h}\frac1p
                                +o(B^{-1/2}).                  \tag{4}
$$
The product in (3) has modulus $\rho+o(1)$ by the
[omitted-prime estimate](paired-poisson.md#1-statements).
Its argument in radians is, up to $o(B^{-1/2})$,
$$
          \sum_{P<p\le U}\frac1p\sum_C\sin(2\pi YW_C/p),
$$
by expanding the logarithm near one. The quadratic error is
$O(K^2\sum_{p>P}p^{-2})$. It suffices to bound the absolute
value of the displayed sum.

First consider $p\nmid G$. With no collision the contribution
vanishes by pairing the two $u$ labels.
Each collision prime divides one of the $O(K)$ differences
$ah+v'G+d$, with $(a,v')\ne(0,0)$, coefficients in
$\{-1,0,1\}$ and $|d|<K$. All differences used are nonzero by
disjointness. The log product bound $O(Km)$ shows the cost above
$mB^{10}$ is $O(B^{-10})$, counting $O(K)$ labels per prime.
The remaining primes have total reciprocal weight $\ll\ln B/B$.

### Sines with separated frequencies

Call a class regular if, with $j$ its first slot,
$$
                      |W_C|\ge 2^{-j} B^{-2}.                  \tag{5}
$$
The total weighted sum from regular classes through $mB^{10}$,
even restricted to any subset of the primes, is $o(B^{-1/2})$.

Divide the primes into $O(K^6)=O(B^3)$ types. For each of the six
pairs of corners record the unique signed slot difference of
magnitude $<K$ giving equality modulo that prime, or absence of
such a difference. There is at most one since $p>2K$. Within a
type all classes are fixed. Order the corners to break ties in the
choice of the first slot and group class terms by the first corner.
Thus each prime has at most four sums with one term per slot in
each sum, with coefficients independent of the prime in its type.

Omit the last $O(\ln B)$ slots of each such sum to ensure
$$
          B^{60}\le |a_j|=Y|W_C|/m\le\exp(O(\sqrt B)).
$$
This costs $O((\ln B)^2/B)$. In each sum split slots by their
residue modulo $\lceil20\ln B\rceil$. On one residue the
magnitudes of $a_j$ decrease by a factor greater than 100 at each
successive slot used, by (5) and $|W_C|\le16\cdot2^{-j}$.
For $S(n)=\sum_j e(ma_j/n)$ on this residue, with signed
$a_j=YW_C/m$, one has
$$
            \sum_{P<n\le mB^{10}}\frac{|S(n)|^{24}}n
                          \ll K^{12}\ln B                     \tag{6}
$$
over all integers. In the expansion the frequencies can sum to
zero only by pairing equal terms on the two sides. This gives
$O(K^{12})$ possibilities. Every other sum $a$ of frequencies
satisfies $|a|\ge B^{60}/2$ by the ratio bound, and costs
$$
  \left|\sum_{P<n\le mB^{10}}\frac{e(ma/n)}n\right|
      \ll B^{10}/|a|+(1+|a|)/m
$$
by the integral comparison and substitution $y=m/n$. Even after
multiplication by $K^{24}$ this is negligible. Hölder over the
primes with weights $1/p$, then (6) separately per type for the
last moment, gives for one residue and one corner sum
$$
 \ll(\ln B/B)^{23/24}(B^3 K^{12}\ln B)^{1/24}
                      \ll B^{-7/12}\ln B .
$$
The $O(\ln B)$ residues fit the claimed error.

### Near cancellations

Only class terms failing (5) remain. At the first label
$(u,v,j)$ put $f=F_P(t+vG+L+j)$. At least one opposite sign
label in the class must have magnitude $\ge(1-o(1))|W_{uvj}|/2$
since there are at most two opposite signs and the first label
has magnitude $\gg 2^{-j}/B$. The opposite label is at slot
$j+d$, where
$$
             0\le d\le \log_2(2.07/f).
$$
Indeed $(t+G)/t<1.03$ throughout the scan. The opposite sign
changes either $u$ or $v$. For $d>0$ the prime therefore
divides one prescribed $h\pm d$ or one prescribed $G\pm d$,
respectively, where the sign is fixed by the first corner.

Here $d=0$ is impossible since $p\nmid hG$. Each of the
nonzero integers just listed has reciprocal sum of prime divisors
above $P$ at most
$$
            [\ln(1+10\ln2)+o(1)]/B.                           \tag{7}
$$
For the upper bound take consecutive primes above $P$ within the product
budget $4X$. By the prime number theorem their endpoint is
$(.1+\ln 2+o(1))m$, giving (7) by partial summation.

### Limiting distribution over the slots

For uniform $1\le j\le K$ consider the factors
$F_P(t+vG+L+j+d)$ at any fixed finite list of integers $d$ and
$v=0,1$. Their joint limiting law has entries
$$
       f_d=\prod_{p:\,x_p+d\equiv0\bmod p}(1-1/p),
$$
where $x_p$ are independent uniform residues. The same $f_d$
appears for both $v$ since $Q_X\mid G$, so every fixed prime
eventually divides $G$. For fixed primes the assertion follows
by CRT. The mean absolute log cost of all primes above $R$
is at most
$$
 \sum_{R<p\le P}(1/p+1/K)\ln\frac p{p-1}
                          \ll 1/R+(\ln B)/K .
$$
This proves convergence and asymptotic uniform integrability
of the absolute logs, by first fixing $R$ and using the bounded
partial log. In particular all limiting factors are positive
almost surely.

For **distinct** fixed $d$, any nonzero deterministic real
linear combination of the $f_d$ vanishes with probability zero.
To prove this choose one entry with nonzero coefficient. First fix the residues through the largest pairwise
difference (take zero if there is only one shift). At larger
primes condition on all the other hit indicators. This fixes the other entries. The primes
with any of the other hits have finite reciprocal sum almost
surely, by the finite expectation of that sum. On the remaining
primes, the chosen indicator is still conditionally independent
across primes with hit probability $1/(p-r)$, where $r$ is
the number of other distinct entries. These probabilities sum
to infinity. The chosen product has no atom, since on a finite
block of sufficiently large primes different hit lists give
different products. The largest prime of the symmetric
difference proves this after cancelling shared factors. The
maximal atom of the finite product therefore tends to zero,
and independent positive factors outside the block cannot
increase it. This proves the assertion.

### Near cancellations away from divisors of G

For $p\nmid G$, consider any pattern of a collision class,
meaning its corner set and the slot displacements from the
first slot. Among $1\le j\le K$ the number of placements of
this pattern failing (5) is $o(K)$ **uniformly**. Otherwise
pass to a sequence with fixed corners, each displacement either
fixed or tending to infinity, and convergent $t/X,G/X$.
The terms with diverging displacement disappear in
$2^j W_C$. The remaining sum converges in law to a linear
combination of the $f_d$ above, grouped by equal displacements.
Its coefficient at zero cannot vanish. Two opposite signs at
the same slot would require $p\mid h$ or $p\mid G$, both
excluded. Thus the nonzero first coefficient has terms of
one sign. The zero-probability assertion proves the uniform
claim. When testing a pattern one may extend the slot formula
outside $1,\ldots,K$ for later labels, which only enlarges
the placement count.

Split the opposite displacement at a fixed positive integer $A$. For
$d\le A$, only divisors of $h\pm d,G\pm d$ are charged,
of reciprocal sum $O(A/B)$ altogether. At each such prime
there are at most 32 patterns, since a first corner and the
subset of other corners fix each displacement modulo $p>2K$.
Thus the cost is $o_A(K/B)$. The displacements $d>A$ cost
$$
       \ll B^{-1}\sum_{v,j}
               \big(\log_2(2.07/F_P(t+vG+L+j))-A\big)_+ .
$$
The asymptotic uniform integrability already proved makes this
arbitrarily small relative to $K/B$ by increasing $A$. The
oscillatory estimates of §1 apply to this subset of primes
without change. This accounts for all $p\nmid G$ in (4).

### Divisors of G

For $p\mid G$ combine the two $v$ values at each $j$ first.
In radians write the resulting phase as $a_j$ at $u=0$
and $-a_j$ at $u=1$. If no slot hits an opposite column, the
local imaginary contribution vanishes. Otherwise the unique
displacement $d$ matching the two columns has $0<|d|<K$
since $p\nmid h$ and $p>2K$. The slots split into chains
of stride $|d|$. On a chain of $l$ slots the sine sum has
$l+1$ terms, with arguments
$$
        a_1,\ a_2-a_1,\ \ldots,\ a_l-a_{l-1},\ -a_l
$$
after ordering along the displacement and indexing locally.
For $l=1$ the sum vanishes. For $l=2$ the absolute sum is
at most $3\sqrt3/2$ by maximizing
$|\sin x+\sin y-\sin(x+y)|$. Indeed for fixed
$u=(x+y)/2$ it is at most
$2|\sin u|(1+|\cos u|)$, largest at $|\cos u|=1/2$.
For $l\ge3$ the trivial bound $l+1\le4l/3$ suffices.
Thus the total is at most $4K/3$ per prime, proving (4).

By (7) the right side of (4) is at most
$$
 \left(\frac{\ln(1+10\ln2)}{3\ln2}+o(1)\right)B^{-1/2}.
$$
The constant is less than $.996$, proving (1).

### Varying the auxiliary prime

Take $h=2\Pi p_*$ and $h'=2\Pi p_*'$ at one gap with
distinct auxiliary primes. Any prime in
$\mathcal P_h\cap\mathcal P_{h'}$ divides some
$d p_*'-d'p_*$ with $0<|d|,|d'|<K$.
These integers are nonzero and of size $m^{O(1)}$. Each has
$O(1)$ prime divisors above $P$. The reciprocal weight of an
intersection is therefore $O(K^2/m)$. Since all the sets
use prime divisors of $G$, for fixed $\delta>0$ at most
$O_\delta(1)$ sets have weight at least $\delta/B$. Indeed
any fixed number larger than $3/\delta$ of such sets would
violate (7) for large $B$ by inclusion-exclusion.

## 2. A lower bound for the variance

Use $M(s),y(s),F_s,Z_s$ from the block proof.
Fix one retained reference $i_*$ and suppose $q>1$.
We claim that
$$
             \min_s (1-|Z_s|)\ge (500/\rho-o(1))/B.           \tag{8}
$$
We may move any local argument about these periodic sets by
whole periods into $J$, including the $h$-shifts and $O(D)$
consecutive times we need. As in (3)–(5) of that proof, at
such times the mean $M(t)$ has positive projection on all
points of $e(F_{t+i_*h})$.

Take a minimum at $s$ and write $\nu=1-|Z_s|$,
$\theta=\arccos |Z_s|$. It suffices to treat $\nu\le600/B$.
The minimum pair separation $1/(2B)$ in turns gives
$\nu\gg1/(q B^2)$ by the chord bound.
In radians the width of $F_s$ is $O(\sqrt q\,\theta)$, since the mean squared chordal
distance from $\zeta=Z_s/|Z_s|$ is $2\nu$. All points of
$e(F_{s+i_*h})$ are also within $O(\sqrt q\,\theta)$ of
$\zeta$ by the forward doubling argument of Section 2 of
the block proof. Indeed that argument uses only the bound
on the width at $s$ and the pair separation.

### Width of the tested set

Its width $d$ in radians is at most $(4+o(1))\theta$.
Take the first $j\ge0$ when this set under doubling has width
at least $\pi/2$. This takes $O(D)$ steps since a smaller
width doubles exactly. Hence $2^j d<\pi$.
The two endpoints are at least a quarter turn apart.
The [two-time argument](paired-intact-block.md#a-fixed-deficit-somewhere-in-every-block)
at $s+j$ gives
$$
            2|Z_{s+j}|^2+|Z_{s+j+1}|^2\le1+o(1).
$$
But $|Z_{t+1}|\ge 2|Z_t|^2-1$ by the same variance identity.
Thus $2^j\theta\ge\pi/4-o(1)$, since if it is below $\pi/4$
iteration gives $|Z_{s+j}|\ge\cos(2^j\theta)$.
This proves the claimed width bound.

### The two preceding means

At $s-1$ the square roots of the cluster $e(F_s)$ occupy
both signs around a chosen square root $\xi$ of $\zeta$.
Indeed if all had the same sign, the mean squared chordal
distance from that signed root would be
$(1/4+o(1))\theta^2$, contradicting minimality of $\nu$.
At $w=s-1+i_*h$ the cluster likewise lies near $\pm\xi$
by the preceding bounds. The projection inequalities give
both signs in each cluster in equal proportions.
Explicitly, at $w$ test $M(w)$ against both signs in
$F_{s-1}$, ruling out a one-sign $F_w$. At $s-1$ then
test against both signs in $F_w$. The real parts of
$M(w)\bar\xi$ and $M(s-1)\bar\xi$ are $O(\sqrt q\,\theta)$.
In each cluster the signed difference in proportions is
therefore $O(\sqrt q\,\theta+B^{-10})=o(1/q)$ by (5)
of the block note.

Subtract the balanced roots at $s-1$ and average distances.
At $w$ use instead the two roots of the midpoint of the arc
of width $d$. Every point is then within $d/4$ radians of
its chosen root. Thus
$$
 |Z_{s-1}|\le(1+o(1))\theta/2,\qquad
 |Z_w|\le d/4\le (1+o(1))\theta .
$$
For each point of $F_w$ the projection of $M(s-1)$ on that
direction is at least $(500-o(1))/B$. Indeed $|M(s-1)|=o(1)$,
so the reference omission costs only $O(|M(s-1)|/B)$, and
sliding by $O(q)$ rows and replacing the infinite reference
by the model cost $o(1/B)$. Averaging these projections yields
$$
 \frac{500-o(1)}{B}\le |M(s-1)|\,|Z_w|
       \le(\rho+o(1))\frac{\theta^2}{2}+O(B^{-10})
       =(\rho+o(1))\nu+O(B^{-10}),
$$
as required in (8).

## 3. From the complex mean to both cosine differences

For $t\in J$ and either $i$, put
$z=Z_t e(-y(t+ih))$, $F=1-\Re z$. The block proof gives
$$
 E_i(t)=F+O(B^{-10}),\qquad
 C_i^o(t)-C_i(t)
 =\Re\big(e(D_\infty^t(i)-D_m^t(i))\lambda_t(1-z)\big)
           +O(B^{-10}).
$$
Thus $F\ge\nu$ and $E_i(t)>580/B$ by (8).
The reference rotation costs $O(1/B)$ in the complex factor
multiplying $1-z$. We have
$$
       \frac{|\Im z|}{F}\le\frac{|z|}{\sqrt{1-|z|^2}}
          \le (1+o(1))\sqrt{\rho B/1000}.
$$
The first inequality follows by squaring and cancelling,
leaving $(\Re z-|z|^2)^2\ge0$.
Hence by (1)
$$
 \left|\frac{C_i^o(t)-C_i(t)}{E_i(t)}-\rho\right|
       \le \rho\sqrt{\rho/1000}+o(1).
$$
Since $\rho(1-\sqrt{\rho/1000})>.810$, this proves (2).
For the assertion about the auxiliary primes apply (4)
in place of (1), taking $\delta$ sufficiently small in
Section 1. The same argument gives ratio $\rho+o(1)$ at
all steps whenever $\sum_{p>P,\,p\mid G}1/p=o(1/B)$.
