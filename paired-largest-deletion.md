# First-harmonic cancellation after deleting one summand

For a fixed original trial, deleting **just the largest individual
summand at one site** gives ordinary cancellation for almost
every slot of any growing arithmetic progression of interior slots.
This holds on the
whole consecutive scan, with any one of the eight columns fixed,
even conditional on the prime record and a bounded amount of
information about the intact comparisons. No gap average or
random divisor mask is needed. One may instead delete an entire
site or any fixed number of its leading summands.

The unconditional estimate also applies to the intact first
harmonic itself, in the form of independence from a sampled
interior factor. This does not exclude constant intact phase.

## 1. The estimate

Use [the original disjoint trial](paired-disjoint.md) with
fixed gap, step, remote row and reference. Let $t$ be uniform
on its consecutive scan $I$, $m$ the bit length of $X$ and
$V=V_P$, $P=m/10$. Take the offset $c$ of any one column, so
$t+c+j\in[2.5X,2.8X]$ for $1\le j\le m$. Fix $0<\epsilon<1/2$.
For any arithmetic progression $J$ of positive integer step $b$ in
$[\epsilon m,(1-\epsilon)m]$ with $|J|\to\infty$, put
$$
                  Y_j(t)=2^{-j}V(t+c+j).
$$
Use a [prime record](paired-odd-resampling.md#1-the-conditional-law)
$\mathcal R_j$ at each $j$ with the same asymptotic size bounds.
The records may differ. The odd input modulus can be any $X^{o(1)}$.
For each fixed nonzero integer $h$,
$$
 \boxed{\quad
 \sup_{|f|\le1}\ \frac1{|J|}\sum_{j\in J}\mathbb E_t\sup_{\alpha\in\mathbb R}
     \left|\mathbb E_t\left[
       f(t)e(hY_j(t)+\alpha t)\mid\mathcal R_j\right]\right|
                                      =o(1).\quad}              \tag{1}
$$
Here $e(x)=\exp(2\pi i x)$. The arbitrary function $f$ is common
to the positions. Slopes can be chosen on each record.
For $n=t+c+j$, list the nontrivial complementary divisors
$r_1(n)<r_2(n)<\cdots$ coprime to $\Pi$ with $r_i<n$, and put
$D_i(n)=\varphi(n/r_i)$, zero if missing. Then (1) holds also
with $hY_j$ replaced by
$$
    2^{-j}F(n),\qquad F(n)=h_0V(n)+\sum_{i=1}^k h_i D_i(n)
$$
for any fixed nonzero integer vector. Here $k$ is fixed. The
first $r_1$ is the smallest prime factor exceeding $P$ when
that prime is proper. Its term is maximal since dividing out
any other prime $q>P$ costs at least a factor $q-1$ in the
totient, and dividing out $r_1$ costs at most $r_1$.

One can also include a bounded number of
fixed-size alphabets of arbitrary observations of $t$, common
to all $j$, in the conditioning, by applying (1) to their
individual indicators. Section 3 below gives the consequences.

## 2. Dilation and a lacunary sum

Align the conditional means by weights $|a_j(\mathcal R_j)|\le1$
and choose separate record-dependent slopes $\alpha_j$.
We give the calculation with $hV$ first. Thus we bound the joint
average over $t,j$ of
$$
       f(t)a_j(\mathcal R_j(t))e(hY_j(t)+\alpha_j t).
$$
Choose a large fixed integer $R_0$, a much larger fixed $R_1$,
both powers of two. Use the odd primes $R_0\le p<R_1$, with
$S=\sum 1/p$ as large as desired. Insert the weight
$S^{-1}\sum_p\mathbf1_{p\mid t+c+j}$ at cost
$O(S^{-1/2})+o(1)$ by single and double congruence counts.
At each such prime put $t+c+j=pn$. For $p\nmid n$ and
large $X$,
$$
         V_P(pn)=(p-1)V_P(n)+(p-1)\mathbf1_{(n,\Pi)=1}
$$
by the exact divisor identity since $p\le P$. The last summand
costs $o(1)$ in phase. In the notation $\alpha_j(pn-c-j)$ below
we mean the product of the chosen slope at this record and the
argument $pn-c-j$. Dropping the restriction $p\nmid n$
after this replacement costs $O(S^{-1}\sum_p p^{-2})+o(1)$.
Consequently it suffices to bound a reciprocal-prime weighted
average of the absolute values of
$$
 C_p=\frac{p}{|I||J|}\sum_{n,j}
   f(pn-c-j)a_j(\mathcal R_j(pn-c-j))
     e\left(h(p-1)2^{-j}V_P(n)+\alpha_j(pn-c-j)\right),
$$
with $j\in J$, $f$ extended by zero. The auxiliary primes and the number of shifts
are fixed before sending $X$ to infinity. The step $b$ may grow.

Take a dyad $R\le p<2R$, write $M$ for its prime count, and fix
$D_0\ge2$. Average the summand over the simultaneous translations
$(n,j)\mapsto(n+bl,j+pbl)$ for $1\le l\le D_0$, extending the
$j$ weight by zero outside $J$. The argument of $f$ stays fixed.
The enlarged domain has size $O((X/R)|J|)$ since on the index progression
we add at most $pD_0$ positions and $bD_0=O_{D_0}(m)=o(X/R)$.
By Cauchy, expansion and recentering, for $1\le d<D_0$ the
off-diagonals are correlations of the form
$$
 B_{p,j,d}=\mathbb E_n A_{p,j,d}(n)e\left(\beta_{p,j,d} n+
 h(p-1)\left(2^{-j}V_P(n)-2^{-j-pbd}V_P(n+bd)\right)\right),
                                                               \tag{2}
$$
where $n$ is uniform on the common interval $[1.1X/R,3.5X/R]$,
$j,j+pbd\in J$, and $\beta_{p,j,d}=p(\alpha_j-\alpha_{j+pbd})$.
The weights have modulus at most one. They contain the scan
indicator, the two record weights and constant phases. In this
Cauchy step remove $f$ before expanding, retaining only the
indicator that its argument is in $I$. All shifted supports
are interior to the common interval for large $X$. Explicitly,
$$
 \frac1M\sum_p |C_p|^2\ll \frac1{D_0}+
    \frac1{D_0|J|}\sum_{d=1}^{D_0-1}\sum_{j\in J}
                          \frac1M\sum_p |B_{p,j,d}|,
                                                               \tag{3}
$$
with invalid $j+pbd$ assigned zero. The implied constant is absolute.
Here the two slopes in $\beta_{p,j,d}$ are evaluated at the same
$t=pn-c-j$, each using its own record.

For each $j,d$ the weights and slopes for all $p$ in the dyad are functions
of **one allowed record of $n$**. Indeed $p$ is fixed and each
prime test at $pn+a$ either is constant or prescribes one
residue of $n$ at the test prime. For a whole translated site
the latter residues are realized by one translate by CRT.
Such offsets are only divisibility tests, with no range needed.
Pull back the interval cells and input residues in the same
way and refine. There are only a fixed number of primes in
this operation. For fixed $j,d$ the odd input moduli at $j$ and the
finitely many $j+pbd$ have least common multiple of
size $X^{o(1)}$. The proof in
[proper middle bits, Section 3](paired-proper-middle.md#3-adaptive-record-and-bits)
allows such a modulus directly, since splitting the exposed
primes into its classes costs $X^{o(1)}$. The same proof works
at scale $X/R$, for the same $P$ and record cutoff as at $X$.
All are changed by constant scale factors or remain subpower,
and $P$ is used only below the exposed primes.

Absorb scalar rotations aligning (2) into $A_{p,j,d}$.
Take $p_{\rm top}=2R$ and put
$$
    u=h2^{-j} V_P(n),\quad y=h2^{-j-p_{\rm top}bd}V_P(n+bd),\quad
                    k_p=(p-1)2^{(p_{\rm top}-p)bd}.
$$
Then
$$
 \sum_p|B_{p,j,d}|\le
   \mathbb E_n\sup_{z\in\mathbb R}
       \left|\sum_p A_{p,j,d}(n)
               e(\beta_{p,j,d} n+(p-1)z-k_p y)\right|.        \tag{4}
$$
The supremum includes the possible value $z=u$. A grid
of $O(R^3)$ values of $z\bmod1$ costs $O(1)$ in the sum by
differentiation. The frequencies $k_p$ decrease by ratios
at least two for consecutive odd primes $p\ge3$. Thus no
nonempty signed subset sums to zero.

For each grid point let $Z_p$ be the real part of the summand
in (4), optionally after any common rotation. For fixed
$0<\lambda\le1/2$,
$$
   \mathbb E_n\exp(\lambda\sum_p Z_p)
     \le e^{2M\lambda^2}\,
         \mathbb E_n\prod_p(1+\lambda Z_p)
     =e^{2M\lambda^2}(1+o_R(1)).
$$
The inequality follows from the logarithm on $[-1/2,1/2]$.
In the expansion every nonconstant term is a bounded record
weight times a record-dependent linear twist times $e(k y)$ for a
nonzero signed sum $k$ of the $k_p$. Because $|J|\to\infty$
we have $b=o(m)$, so $\log_2|k|=O_{R,D_0}(1+b)=o(m)$.
After cancelling powers of two the denominator exponent in
$ky$ is therefore $j+o(m)$. The mean vanishes uniformly by
[the one-site estimate](paired-proper-middle.md#1-statements)
at $n+bd$, using $\epsilon/2$ and its arbitrary odd multiplier
and record-dependent linear twist. The offset $bd=o(m)$ is
within the input range on the common interval. In particular
no two-site independence is used. The error tends to zero
with $X$ for fixed $R,D_0,h$, uniformly over $j$ and the
chosen weights.

Bound a complex modulus by a constant times the maximum of
the four signed coordinate projections. Sum the exponential
bounds over these and the grid and use Jensen with
$\lambda=\sqrt{(\ln R)/M}$ for large $R$. The right side
of (4) is $O(\sqrt{M\ln R})+o_R(1)$. This proves from (3)
$$
 \limsup_{X\to\infty}\frac1M\sum_p|C_p|^2
           \ll D_0^{-1}+\sqrt{(\ln R)/M}.
$$
Reciprocal weights on each dyad differ by a factor at most two.
Use Cauchy and $M\asymp R/\ln R$. First take $D_0$ and $R_0$
large, then take a finite $R_1$ making $S$ large. The insertion
and replacement costs vanish in this iterated limit, proving (1).

### Individual summands

For the general $F$, under $n\mapsto pn$ with $p\le P$ and
$p\nmid n$, the same complementary divisors remain eligible
except possibly $n$ itself. This extra one is last and its term
is $p-1$. Thus $F(pn)=(p-1)F(n)+O_{\mathbf h}(p)$ uniformly.
Use $F(n)$ and $F(n+bd)$ instead of $hV_P(n)$ and $hV_P(n+bd)$
in (2)–(4). The needed one-site estimate follows by the same
[multiaffine proof](paired-proper-middle.md#2-a-multilinear-estimate).

Indeed at its fixed exposure threshold $X^\delta$ write
$n=a\prod p_i$, $a\le X^{\epsilon/8}$, using $\epsilon/2$ there.
With probability $1-o(1)$ the first $k$ complementary divisors
are all below $X^\delta$, supported on $a$, and their successive
ratios tend to infinity in probability. For the first assertion
count prime factors in $(P,X^{\delta/2}]$ by the first two
moments. For the ratios, first restrict $r_k\le m^C$. The
complement probability can be made arbitrarily small by taking
$C$ large since the count of prime factors in $(P,m^C]$ has
mean $\ln C+o(1)$ and variance at most this plus $o(1)$.
The chance of a repeated such prime is $o(1)$. For fixed $C$
there are at most $2C$ factors in each of these divisors.
Cancel their common factors. For two distinct products within
a fixed ratio the remaining factors on both sides are nonempty.
After fixing all but one prime the last lies in an interval
of bounded ratio above $P$, with reciprocal sum $O(1/\ln P)$.
Sum the reciprocal weights of the others, bounded in terms of
$C$, and count multiples of their squarefree product. This
proves the ratio claim. Uniformly for every eligible $r$,
$\varphi(n/r)/\varphi(n)=(1+O(1/\ln m))/r$, since $r$ has
$O(m/\ln m)$ prime divisors all exceeding $P$. Applying the
ratio claim through $k+1$ therefore identifies the first $k$
terms as the $k$ largest in order off $o(1)$ of the sample.

On this event all $r_l$ are fixed by $a$ and
$D_l(n)=\varphi(a/r_l)\prod_i(p_i-1)$.
In the multiaffine phase the coefficient of $\prod(p_i-1)$
is therefore $2^{-j}$ times
$$
           -h_0\varphi(a)+\sum_{l=1}^k h_l\varphi(a/r_l).
$$
This integer numerator is nonzero off a set of probability
$o(1)$, since $\varphi(a/r_l)/\varphi(a)=(1+o(1))/r_l$
for $r_k\le m^C$ and the first nonzero term dominates.
Its magnitude is $O_{\mathbf h}(a)$. Require these conditions
on $a$ before expanding record tests. All bounds on the reduced
denominator in the one-site proof persist with slack, since the power of two
cancelled from the nonzero numerator has exponent at most
$(\epsilon/8)m+O_{\mathbf h}(1)$, in addition to the $o(m)$
from the signed sum of the $k_p$. The discarded mass in
the one-site calculation is paid for fixed $R,D_0$ before
increasing those constants. This proves (1) for $F$.

## 3. Intact and deleted ordinary phases

Let $A_K(t)=D_K(2r)-D_m(i)$ at $K=L,m$ and $U_K$ its true
omission. For the actual sign $\sigma$ of the chosen column,
put $F_{K,j}=A_K-\sigma Y_j$. For every fixed nonzero $h$,
$$
 \frac1{|J|}\sum_{j\in J}\mathbb E_t
   \left|\mathbb E_t(e(h F_{K,j})\mid\mathcal R_j)\right|=o(1).
$$
This is (1) with $f=e(hA_K)$. More sharply, replace $Y_j$
here by $2^{-j}D_1(t+c+j)$, so **all other summands are kept**.
The vector version even gives joint Haar for the first $k$
individual angles and the remaining part of this same site,
together with the original intact comparison as a separate
unrestricted coordinate.
The same statement holds jointly with any fixed finite partition of
the two intact and omitted comparisons. The omitted values after
deletion are the original omissions, since the removed term
precedes both cutoffs. In particular, on all but $o(|J|)$ slots
the deleted mean is $o(1)$ whereas the omitted mean tends to
one at $m$ and to $\exp(-1/(8\ln2))$ at $L$ by [the omitted law](paired-first-slot.md#3-the-omitted-law-survives-selection).

There is an intact version. For every fixed $s$, the first $s$
fractional bits of $Y_j$ have mean conditional total variation
$o(1)$ from fair bits given the record and any fixed finite
partition of the intact phases, averaged over $j$. This follows
by finite trigonometric approximation of bin majorants in (1).
Consequently the first $s$ bits of $F_{K,j}$ have conditional
entropy $s-o(1)$ bits even given such a partition. Also, for any
arc $E$ of fixed positive length,
$$
   \mathbb E_t[ e(A_K)\mid Y_j\bmod1\in E]
                =\mathbb E_t e(A_K)+o(1)
$$
for almost all slots. This holds in the corresponding integrated
form with arbitrary record weights and with the arc selected by
the record. Thus an intact ordinary discrepancy cannot be made
larger by selecting on a single typical interior angle this way.

More generally take a fixed number of independently sampled
slots in growing interior progressions, in any columns. The angles
are jointly conditionally Haar in this averaged sense, also
jointly with the intact comparisons. In a nonconstant Fourier
test fix all but one slot with nonzero multiplier and put all
the fixed-slot phases into $f$ in (1). This proves the claim
even with a common record chosen separately for each tuple
within the allowed bounds. It gives cancellation for every
nonempty subdeletion on almost all such tuples simultaneously.

Finally, at a typical individual start the empirical law of
$Y_j$ over $J$ tends to Haar in probability. For each harmonic
take $f$ aligning the empirical sum at that start in (1).
The same holds for the empirical single deletions $F_{K,j}$
by rotation. None of these conclusions forces cancellation of
$e(A_K)$ itself. In fact the common weight in (1) can be
identically one or can cancel any proposed intact phase.
The surviving terms have enough entropy at fixed resolution
to offset the removed term.

## 4. A common odd multiplier

One can multiply the fixed vector in Section 1 by any odd integer
$w=w_X$ common to the positions, with no size restriction. To see
this, the error $O_{\mathbf h}(p)$ in the dilation formula only
occurs when $(n,\Pi)=1$. Indeed the possible extra complementary
divisor is $n$ itself. At each fixed prime $p$ in the proof the
fraction of such $n$ tends to zero, by first imposing coprimality
to the primes up to a fixed bound, then sending that bound to
infinity. Charge their entire mass. Elsewhere the common multiplier
passes through (2)–(4) by including it in $u,y$. It does not affect
the reduced denominator bound since it is odd. The grid size in (4)
is unchanged. This gives (1) uniformly in the common multiplier.
The [finite checks](experiments/paired_largest_deletion.py) verify
the underlying dilation identity, the largest-term choice and
the frequency separation for small examples.

## 5. A position for each remote row

There is a choice of **one position $j_r\in J$ per remote row**
in a prescribed remote column, fixed independently of $t$, such
that the resulting modified comparisons $A'_{K,i}$ satisfy
$$
 \mathbb E_t\left|
         \frac1N\sum_{N\le r<2N} e(A'_{K,i}(t,r))
            \right|=o(1)
$$
at both lengths and references. Only the single summand
$2^{-j_r}D_1(t+c_r+j_r)$ with its original sign is removed
from that column. There is no change to the reference lists
or the omitted angles. The positions can be chosen in common
over all legal gaps and steps at each scale.

Indeed first draw $j_r$ independently and uniformly from $J$.
The mean over $t$ of the modulus of the expected row average
is bounded by
$$
 \frac1N\sum_r\mathbb E_t
       \left|\frac1{|J|}\sum_{j\in J}
              e(-\sigma 2^{-j}D_1(t+c_r+j))\right|=o(1)
$$
by (1), taking $f$ separately for each $r$ to align the inner sum.
For any fixed $t$ the real and imaginary parts of the row average
differ from their expectations by at most $N^{-1/4}$ outside
probability $O(\exp(-c\sqrt N))$ by Hoeffding's inequality.
The number of choices of starts and discrete parameters is
polynomial in $X$, so a single choice suffices. The same argument
works for the difference from the omitted angle by including
$e(-U_K)$ as an additional fixed weight. In contrast, the
[unchanged omitted first harmonic](paired-poisson.md#1-statements)
has modulus $\rho+o(1)$ or $1+o(1)$ at every start.

## 6. Every prescribed slot at shrinking arc widths

Even a slot fixed in advance cannot give concentration on shrinking
arcs. Fix $j$ in the interior range, a nonzero fixed vector defining
$F$ in Section 1, and any allowed record $\mathcal R$. Write
$$
     W(t)=A_K(t)-2^{-j}F(t+c+j),\qquad W^*(t)=W(t)-U_K(t).
$$
In particular $W$ can be the comparison after deleting only the
largest summand in that slot, with the sign of the column included
in $F$. For $Z=W$ or $W^*$ and any $\rho_X\to0$,
$$
 \mathbb E_{\mathcal R}\sup_{\alpha,\beta\in\mathbb R}
   \Pr\left(\|Z(t)+\alpha t-\beta\|_{\mathbb R/\mathbb Z}
                    \le\rho_X\mid\mathcal R\right)=o(1).          \tag{5}
$$
The quantifier on $j$ here is uniform. No exceptions in the
interior range are required.

Indeed $A_K-U_K$ is the infinite comparison. Increasing the
start by one doubles each infinite list modulo one, since the
first term removed after doubling is integral. Therefore for
$0\le d\le\epsilon m/2$,
$$
  2^d W^*(t)\equiv (A_K-U_K)(t+d)
       -2^{-(j-d)}F((t+d)+c+j-d)\pmod 1 .
$$
On any arithmetic progression of such $d$ with length tending to
infinity the mean conditional interval discrepancy of
$2^d W^*(t)+\alpha_d t$ tends to zero on averaging over $d$,
even with slopes chosen on the record. For each fixed nonzero
Fourier index $l$, change variables to $t'=t+d$, transferring the
record by translation and replacing the translated scan by the
original at total variation cost $O(m/X)$. Use (1) at slots
$j-d$ with margin $\epsilon/2$, common weight
$e(l(A_K-U_K)(t'))$ and vector $-l F$. The constant from
translating the slope can be absorbed in the record weight.
This proves the claim by the Erdős–Turán inequality, first
using a fixed cutoff and then letting it grow.

For positive $\rho_X$ use the interval of $d$ from zero through
$\lfloor\min(\epsilon m/2,\frac12\log_2(1/\rho_X))\rfloor$.
A point in the event of (5) for $W^*$ belongs after doubling
to an arc of radius at most $\sqrt{\rho_X}$ at each such $d$,
with slope $2^d\alpha$. Average to prove (5). One may enlarge
zero radii by $1/X$. For $W$ enlarge the record by the terminal
prime tests as in [the affine approximation](paired-shared-middle.md#3-the-retained-terms).
The omitted $U_K$ is then an affine function of $t$ up to $o(1)$
in absolute error. Absorb it in the slope and intercept and
enlarge the radius by this error. The estimate with more data
implies the one with the original record.

In particular for each fixed $l\ne0$ the mean conditional modulus
of $e(lZ+\alpha t)$ is bounded away from one, even when optimized
over record-dependent slopes. Otherwise align conditional means
along a subsequence tending to one. The expected cosine loss
would tend to zero, putting probability tending to one on a union
of $|l|$ shrinking arcs for $Z+(\alpha/l)t$, contrary to (5).
This argument gives a fixed deficit at every position. It leaves
ordinary cancellation at a single prescribed position open.
