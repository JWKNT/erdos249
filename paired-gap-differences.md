# Two coupled progression steps for intact differences

At adjacent scales where the [proper-divisor cutoff](paired-disjoint.md#1-the-statistic)
gains a prime $p$, the upper progression step acquires the factor
$p$. The auxiliary primes at the two scales may differ. A
rectangle using the two steps removes the unknown common part of
the two phases **without dropping any slot of either difference**.
A grid of such rectangles also gives estimates on concentration.

## 1. Results

Let $p$ tend to infinity through primes and put
$$
 m=10p,\qquad B=\ln m,\qquad X=2^{m-1},\qquad X_-=X-1,\quad X_+=X .
$$
Write $m_-=m-1$, $m_+=m$, $P_s=m_s/10$ for $s\in\{-,+\}$.
Use the original lengths $L_s,m_s$, proper-divisor sum $V_s$
and consecutive interval $I_s$ of starts $a=3n-3+j$ at each
scale. Use one common strict gap $G$ satisfying the
[controlled-gap estimates](paired-gap-primes.md). Keep the same
two positions, signs and odd pairing at the two scales.
There are $Xm^{-O(1)}$ such pairs. Indeed use the groups at $X_+$,
discarding groups meeting the $O(1)$ centers lost at the boundary
of the center interval at $X_-$. In the
[odd-position construction](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position)
the intersection of the depth ranges loses $O(1)$ choices out
of $\gg X/\ln X$. The prescribed gap divisor at $X_-$ divides
the one at $X_+$, and the gaps are $o(X)$.

Choose the auxiliary primes $q_-,q_+$ independently from
the original admissible sets at the two scales, so
$m_s^3\le q_s\le 2m_s^3$ and $q_s\nmid G+e$ for $|e|\le3m_s$.
There are $\asymp m^3/B$ choices at either scale by the prime
number theorem and the $O(m^2)$ logarithm of the excluded product.
Put $q=q_+$ and
$$
 h_0=12\prod_{5\le l<p}l,\quad h=h_0q,\quad
                 h_-=\tau=h_0 q_-,\qquad h_+=ph ,
$$
where the product is over primes. Thus $h_s=3H_s$ at each scale.
For $\Delta_u f(a)=f(a+u)-f(a)$ define
$$
 Z_{s,k}(a)=\sum_{j=1}^k2^{-j}
                 (V_s(a+G+j)-V_s(a+j)),\qquad
 D_{s,k}(a)=\Delta_{h_s} Z_{s,k}(a).
$$
This is precisely the original difference at index zero. We may
use any index in the original progression by translating the
interval, at a cost $O(X^{-.2+.1/\ln 2+o(1)})$ in the means and
probabilities below. Write $e(y)=\exp(2\pi i y)$.

**First harmonic.** At one of the two scales, simultaneously
for every admissible auxiliary prime, every $L_s\le k\le m_s$
and also $k=\infty$,
$$
      \left|\mathbb E_{a\in I_s} e(D_{s,k}(a))\right|
                            \le 1-c/B^2                          \tag{1}
$$
with $c>0$ absolute. At one of the two scales, possibly a
different one, the bound improves to $1-c/B$ for all but an
$O(B^2/m)$ fraction of its admissible primes.
More precisely, at the selected scale every arc of a sufficiently
small fixed positive length misses a fraction at least $c/B^2$
of the starts, or $c/B$ for the indicated primes. The scale can
depend on the strict pair.

**Fine concentration.** Fix $0\le\epsilon\le .01$ and an integer
$1\le R\le m^{.01}$. There is a choice of scale, possibly
different from those in (1), such that for every admissible
auxiliary prime, every $L_s\le k\le m_s$ and every
union $J$ of at most $R$ arcs of radius $X^{-1+\epsilon}$,
$$
        \Pr_{a\in I_s}\{D_{s,k}(a)\bmod1\in J\}
                      \le 1/2+O(\epsilon+\ln(2R)/B).            \tag{2}
$$
For instance, $R=\lfloor\exp(.01\sqrt B)\rfloor$ and
$\epsilon=1/\sqrt B$ give $1/2+O(B^{-1/2})$.
The proof uses the integer labels on all four arguments in each
difference. The two bounds concern averages over consecutive
starts. They do not bound the additional comparison with a
reference at the same start.

## 2. A rectangle with the original two steps

Write $F(z)=\prod_{l<p,\ l\mid z}(1-1/l)$ over primes.
For $p\mid z$ the change of the cutoff is
$$
             V_+(z)-V_-(z)=-(z/p)F(z)+\chi_-(z),
$$
where $\chi_-$ indicates avoidance of the primes below $p$.
For $p\nmid z$ it is zero. This follows by
[the divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Translation by $ph$ fixes all the relevant divisibilities.
Consequently for any common length $K$,
$$
 \begin{aligned}
 R_K(a)&=h\sum_{\substack{1\le j\le K\\p\mid a+j}}
                                  2^{-j}F(a+j),\\
 T_K(a)&=R_K(a)-R_K(a+G)=\Delta_{ph}(Z_{+,K}-Z_{-,K})(a),\\
 \Delta_\tau D_{+,K}(a)-\Delta_{ph}D_{-,K}(a)&=\Delta_\tau T_K(a).
 \end{aligned}                                                   \tag{3}
$$
These are exact real identities. In particular $T_K(a+ph)=T_K(a)$,
and $hF(z)$ is always an integer. The rectangle uses four individual
intact differences, even when the two steps have nonintegral ratio.

We use $I=I_+$ throughout. Replacing either interval by $I$ and
translating by $O(m^2 ph)$ costs $O(X^{-1+.1/\ln2+o(1)})$ in
averages of bounded quantities since $h=\exp(p+o(p))$.

## 3. Varying a single prime in the rectangle

Take $K=\min(L_-,L_+)=m-O(B)$ and any independent choices of
length $k_s$ in the ranges of (1). For an infinite length first
truncate at $m+\lceil20 B\rceil$ at cost $O(m^{-12})$ in the angle
by $V_s(z)\le z$. Then
$$
          A(a)=\Delta_\tau D_{+,k_+}(a)-\Delta_{ph}D_{-,k_-}(a)
                        =\Delta_\tau T_K(a)+E(a),                 \tag{4}
$$
where $E$ is a sum of $O(B)$ terms $\beta V_s(a+w+j)$ with
$K<j\le m+\lceil20 B\rceil$, $X|\beta|\le m^{1+o(1)}$, and
$w=u\tau+v ph+bG$, $u,v,b\in\{0,1\}$.

Let $r\in[1,p]$ be defined by $p\mid a+r$, and consider only
$\lceil p/2\rceil\le r\le p$. On a fixed class for $r$ the
arguments of $\Delta_\tau T_K$ are known translations of $a$,
at most 40 labels. In particular $a+r$ occurs with coefficient
$-h2^{-r}$ on $F(a+r)$.

We can use independent uniform residues at all primes $l\le m^{12}$
other than $p$, holding $a\bmod p$ fixed, with a further
independent real variable uniform on the interval of starts in
the affine coefficients. This replacement holds to error
$O(m^{-7})$ in the average of $e(A)$. Here are details. Use
$F_Y(z)=\prod_{l\le Y,\ l\mid z}(1-1/l)$ for $Y=m^{12}$, replacing
$V_s(z)$ in $E$ by
$$
                     z(F_{P_s}(z)-F_Y(z))-\chi_s(z).
$$
The error in the angle is $O(Bm^{2+o(1)}/Y)$ since each integer
has $O(m)$ prime divisors. The resulting phase on a prime record
has total variation at most $m^{2+o(1)}$ on $I$, since only
$E$ involves the real variable. For the record comparison use
the [point mass expansion](paired-gap-correlation.md#keeping-the-late-offsets)
in a single group through $b_0=\lceil B^3\rceil$ differences.
The mean number of nonblank prime states in the independent model
is $O(B\ln B)$ by Mertens. The total absolute truncation error
at $n$ nonblank primes is bounded by
$3^{b_0+1}\binom n{b_0+1}$. Its independent expectation is
$\exp(-\Omega(B^3\ln B))$ by factorial moments. Both the expansion
and this error bound use single residue prescriptions of total
absolute coefficients $\le(1+O(B)Y)^{b_0+1}=\exp(O(B^4))$.
By the Chinese remainder theorem each frequency differs from its
independent probability by $O(p/X)$ on every subinterval, with
normalization by the whole class. Partial summation costs at most
the displayed variation plus a constant. This proves the
comparison including the affine dependence.

In the independent model use the band of primes
$$
                \mathcal P=\{l:p/10<l<p\}.
$$
Temporarily exclude from consideration the primes for which a
hit at $a+r$ would also hit another label. At most $O(B^2)$
primes are thereby excluded. Indeed both $h$ and $\tau$ are multiples of every
$l$ in the band. For an argument on the same side of $G$ a
collision needs $l\mid j-r$ with $j\ne r$, using $p\nmid\tau$
for the other low labels and $j>K$ for the high ones.
Across the sides it needs $l\mid G+j-r$, and the
[controlled-gap bound](paired-gap-primes.md) applies when
$|j-r|\le m$. This last condition holds even at the high labels
since $r\ge p/2$. There are $O(B)$ labels.

Condition on the real variable and the prime data outside the
whole band. Let $f$ denote the product for $F(a+r)$ with no
hits in the band and put
$$
                       x=h_0 2^{-r}f.
$$
The conditional probability $P_0$ of no hits in the band at
any label is bounded below by an absolute constant. Indeed
each prime has $O(B)$ nonblank residues and
$\sum_{l\in\mathcal P}1/l\ll 1/B$. For any nonexcluded $l$,
the event with just one hit in the band, at $l$ on $a+r$ alone,
has probability at least $P_0/l$. Its phase differs from the
no-hit phase by exactly
$$
                             qx/l.                              \tag{5}
$$
This comparison is independent of the other labels in the
no-hit phase. The distribution of $f$ is independent of $q$ and
$r$, because its argument has an independent uniform residue at
each prime below $p/10$.

For any fixed unit complex number $z$, if $z_0,z_l$ are the
values of the exponential on these events, then
$|z_l-z_0|^2\le2|z_l-z|^2+2|z_0-z|^2$. This gives, after averaging
over the model and using the comparison,
$$
 1-|\mathbb E_{I} e(A)|\gg
   \mathbb E_{r,f}\sum_{l\in\mathcal P}
         \frac{1-\cos(2\pi qx/l)}{l}
      -O(B^2/p+m^{-7}).                                        \tag{6}
$$
Here $r$ is uniform on the indicated half interval, independently
of $f$, and we used $\sum_{\mathcal P}1/l=O(1)$ to absorb the
no-hit event. Take $z$ in the direction of the mean.
Equivalently, to bound the fraction outside a fixed small arc,
condition in the same way. If the no-hit phase is inside the arc,
every single-hit phase separated from it by more than the arc
length is outside. If the no-hit phase is outside it already
supplies probability $P_0$. Thus any lower bound below on the
reciprocal mass with $\|qx/l\|\ge1/8$ applies also to escape
from all arcs of length $1/10$. For this last conclusion one may
use a Lipschitz majorant of the arc supported on an arc of length
$<1/8$, with absolute Lipschitz constant, in the model comparison.

## 4. A uniform loss and a larger typical loss

### Every auxiliary prime

For $\lceil .6p\rceil\le r\le\lfloor .9p\rfloor$ and fixed $f,q$,
let $n$ be nearest to $qx$. By Mertens and the prime number theorem,
$f\gg1/B$, $\ln h_0=p+o(p)$ and hence
$$
                  1\le n,\qquad \ln n\le .60p
$$
for large $p$. The band has logarithmic prime mass $(.9+o(1))p$.
Thus primes of the band not dividing $n$ have reciprocal sum
$\gg1/B$. For those primes $\|qx/l\|\ge1/(2l)$. For some
$0\le u\le\lceil\log_2(2p)\rceil$ we have $\|2^u qx/l\|\ge1/8$
by doubling up to the first such time. The quantity $2^ux$
is precisely the coefficient $x$ with $r$ replaced by $r-u$
at the same $f$. These offsets all lie in the range of (6).
Summing first over $r$ and then over $u$ therefore gives
$$
       \mathbb E_{r,f}\sum_{\substack{l\in\mathcal P\\
                            \|qx/l\|\ge1/8}}\frac1l\gg B^{-2}.  \tag{7}
$$

### Almost every auxiliary prime

For each $r,f$ in (6) there is a subset $\mathcal P'\subset\mathcal P$
of reciprocal sum $\gg1/B$ on which the frequencies $x/l$
are mutually separated modulo one by at least $1/(100p^3)$.
To prove this, each closer pair $l,l'$ would give
$$
                  |(l'-l)x-a l l'|<1/(100p)
$$
for some integer $a$. All the corresponding rational approximations
$a l l'/(l'-l)$ to $x$ are equal. Indeed two distinct ones would
differ by at least the reciprocal product of their displayed
denominators, exceeding the sum of their errors. In reduced form
the common numerator is divisible by both primes in every such
pair. It is nonzero since $x\gg h_0 2^{-p}/B$, and its logarithmic
magnitude is at most
$$
               \ln(p(x+1))\le (1-\tfrac12\ln 2+o(1))p .
$$
Deleting all primes in these pairs leaves the required reciprocal
sum, by the logarithmic mass of the band. If there are no such
pairs use the whole band.

The [large sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
in its separated-frequency form now gives
$$
 \sum_{m^3\le q\le2m^3}
  \left|\sum_{l\in\mathcal P'}\frac{e(qx/l)}l\right|^2
                  \ll m^3\sum_{l\in\mathcal P'}l^{-2}
                  \ll \frac{m^3}{pB}.
$$
Here the outer sum includes all integers. Restrict to the
admissible primes, normalize by their count and average over
$r,f$, whose law is fixed. Except for an $O(B^2/p)$ fraction
of the admissible primes, the mean square over $r,f$ is below
an arbitrarily small fixed multiple of $B^{-2}$. In particular
except on a small fixed fraction of $r,f$ for each such $q$,
the inner modulus is less than a tenth of the reciprocal sum
over $\mathcal P'$. Taking real parts shows that at least a fixed
positive fraction of that mass has $\|qx/l\|\ge1/8$.
This gives (7) with $B^{-1}$ for the stated auxiliary primes.

### From the rectangle to each difference

The losses $O(B^2/p+m^{-7})$ are negligible in both cases,
uniformly over the two choices of lengths. If each difference
lies in an arc of length $1/100$ with exceptional probability
at most $\rho_s$ at its scale, the four terms of (4) place $A$
in an arc of length $4/100$ except for probability at most
$2\rho_-+2\rho_++O(X^{-.8})$, including the harmless truncations
by a small enlargement of the arc. This contradicts the escape
bound when both $\rho_s$ are sufficiently small multiples of
the corresponding right side of (7). The lower prime $q_-$ was arbitrary throughout, since
(7) and the exceptional set for its improvement depend only on
the upper prime $q$. Taking the primes, lengths and centers
independently therefore gives the two asserted choices of scale.
Projection onto the direction of the mean then proves (1).

## 5. Circulations on a grid of differences

We prove (2) with the same $K=\min(L_-,L_+)$. For any finite
length in question,
$$
       2^{k-K}D_{s,k}(a)\equiv D_{s,K}(a+k-K)\pmod1,             \tag{8}
$$
since the dropped slots have integer weights. After translating
and replacing $I_s$ by $I$, at cost $O(m/X)$ in probability, the
chosen union of arcs thus gives a union with the same number of
arcs and radius at most $m^2 X^{-1+\epsilon}$ at length $K$.
The choices are independent at the two scales.

Put $d=\lceil B\rceil$. Use the square grid of vertices
$(x,y)$, $0\le x,y\le d$, representing the actual starts
$a+x\tau+yph$ for $a\in I$. Mark a horizontal edge when its
forward difference $D_{-,K}$ at the left endpoint belongs to
the lower-scale union, and a vertical edge when $D_{+,K}$ at
the bottom endpoint belongs to the upper-scale union.

For an oriented simple circuit $\Gamma$ let $n_x$ count its
upward steps minus downward steps in column $x$. Some $n_x$
is nonzero, since $\sum x n_x$ is the signed area by the
polygon area formula, and $|n_x|\le d$. Its circulation, the
sum of signed forward differences around the circuit, equals
$$
                    C_\Gamma(a)=\sum_{x=0}^{d} n_x T_K(a+x\tau).
                                                                  \tag{9}
$$
Indeed the differences of $Z_{-,K}$ along all edges sum to
zero. On vertical edges the excess is $T_K$ by (3), independent
of $y$ by periodicity.

### Prime data at the grid vertices

For a fixed class $a\bmod p$ use all the labels
$$
        z=a+x\tau+bG+j,\quad 0\le x\le d,\quad b\in\{0,1\},
                   \quad 1\le j\le K,\quad p\mid z .
$$
There are at most $20(d+1)$ labels. We give properties holding
simultaneously outside a proportion $O(1/B)$ of starts.
For divisibility by all primes below $p$ we may use independent
residues on this fixed class, with total variation error
$O(p\prod_{l<p} l/X)=X^{-1+.1/\ln2+o(1)}$, by counting a full
period. Here and below products indexed by $l$ use primes.

* The product of the distinct primes below $p$ dividing any
  one label is at most $\exp(B^3)$. For each label its expected
  logarithm in the model is $\sum_{l<p}(\ln l)/l=O(B)$, so
  Markov and the union bound suffice.
* No prime $B^8<l<p$ hits two labels, and for each $x$ at least
  one such prime hits a label with $b=0$ and $p\le j\le9p$.

To see the last assertion, temporarily exclude primes $B^8<l<p$
dividing a difference of labels. Since $l\mid\tau$, on the same
side of $G$ these must divide $j-j'$. This difference cannot
vanish for distinct labels on that side, since $p\nmid\tau$ and
$d<p$. Across sides the primes divide some $G+e$ with
$|e|\le m$, which has $O(B)$ such factors by the controlled-gap
condition. Thus $O(d^2 B)$ primes are excluded and the probability
of any excluded hit at any label is $O(d^3B/B^8)$. At the remaining
primes all hit residues are distinct. For each $x$ there are at
least eight labels with $b=0$ and $p\le j\le9p$ since $K>9p$.
The probability of missing all eight is at most
$$
                  \prod_{l\ {\rm remaining}}(1-8/l)
                                    \ll(\ln B/B)^8
$$
by Mertens. Sum over $x$ to obtain the claimed properties.

We now unmark every vertical edge in a column $x$ if some
label of this column has $j>m-2m(\epsilon+1/B)$. For each
column the probability of this event is $O(\epsilon+1/B)$ by
counting the last forbidden offsets on each side modulo $p$.
We charge this loss separately per column. In the rest of the
proof we consider circuits using vertical edges only in columns
that survive this step.

### A dyadic valuation for every surviving simple circuit

Call starts with both listed properties good. For every good start
and every surviving simple circuit, $C_\Gamma(a)$ is a nonintegral dyadic
rational with
$$
        v_2(C_\Gamma(a))=-j_*+O(d B^5)
        \quad\text{for some label offset } j_*\ge p.            \tag{10}
$$
We use $v_2$ for the two-adic valuation of a nonzero rational.

In (9) divide out $h$ and omit the columns with $n_x=0$.
The remaining terms are
$\pm n_x 2^{-j} F(z)$. Sort by $j$ and split into blocks at
every gap greater than $B^5$. Each block has width $O(dB^5)$.
Some block containing a label with $j\ge p$ has nonzero sum.
Indeed some such label in a contributing column has a prime above
$B^8$. In its block take the largest prime appearing in the products
$F(z)$. It occurs at exactly one label, exceeds $|n_x|$ for all
the coefficients, and cannot divide any smaller prime minus one.
Exactly one term therefore has valuation $-1$ at this prime, giving
nonvanishing.

For any block of nonzero sum and extreme offsets $j_0,j_1$,
the valuation of the sum is between
$$
                   -j_1-O(dB^3)\quad\text{and}\quad
                   -j_0+O(dB^3).
$$
In fact multiply by $2^{j_1}$ and clear the product of the odd
and even denominators in the factors $F$, at most $\exp(O(dB^3))$
by the first property. The resulting nonzero integer has magnitude
at most $2^{j_1-j_0}\exp(O(dB^3))$. This proves both inequalities.
The valuation ranges are disjoint by the gaps greater than $B^5$.
Thus the last nonzero block fixes the valuation. Taking $j_*$
to be its largest offset and restoring $v_2(h)=2$ proves (10).
The dyadic assertion follows from integrality of each $hF(z)$.

## 6. Counting the occupied edges

For any given simple circuit and any circle arc of radius
$2d(d+1)m^2 X^{-1+\epsilon}$, the fraction of good starts in $I$
for which the circuit survives the column restriction and
$C_\Gamma(a)$ belongs to that arc modulo one is $O(B^7/m)$.
Indeed, by that restriction the possible values lie on a grid
with spacing at least $2^{-m+2m(\epsilon+1/B)}$, so at most
one residue occurs in the arc. The nonintegral residue determines
the negative valuation in (10). This leaves $O(d B^5)$ choices
for $j_*$. Each choice and each of the $2(d+1)$ choices of
column and side put $a$ in one class modulo $p$, proving the bound.

Only short circuits are needed. Put
$$
                        g=\lfloor B/(4\ln(4R))\rfloor .
$$
We have $10\le g\le d$ for all sufficiently large $m$. If all
edges of a simple circuit of length $l\le g$ are still marked,
its circulation belongs to at most $R^l$ arcs of the displayed
radius, by adding the signed edge centers. There are at most
$(d+1)^2 4^l$ such oriented circuits by listing the first vertex
and successive directions. The combined number of arc tests is
at most $O(d^2(4R)^g)=O(B^2 m^{1/4})$. Thus the probability of
a surviving marked simple circuit of length through $g$ is
$O(1/B)$, after restoring all nongood starts.

Let $u_-,u_+$ be the masses of the two enlarged unions at
length $K$. The expected number of still marked edges is at least
$$
              d(d+1)\big(u_-+u_+-O(\epsilon+1/B)\big)
$$
by translation of the interval and the column restriction. A
planar graph with no simple circuit of length through $g$ has
at most $(1+O(1/g))$ times as many edges as vertices. Indeed
in each connected component containing a cycle every face has
boundary length at least $g$ counting repeated edges. Sum the
face lengths and use Euler's formula. In tree components the
bound is immediate. Here there are $(d+1)^2$ vertices, and the
exceptional starts cost at most $2d(d+1)$ edges each. Consequently
$u_-+u_+\le1+O(\epsilon+\ln(2R)/B)$. Taking suprema independently,
including the auxiliary primes at each scale, and using (8)
proves (2).

Both mechanisms measure a difference of the affine parts that
survive in the first progression difference. In particular (3)
remains unchanged on adding $(2^G-1)2^a\alpha$ to both $Z_{s,K}$
for a common arbitrary real $\alpha$, since the mixed differences
commute. The extra terms in (4) and the alignment (8) are also
unchanged or preserved under this operation. This is why the
results still permit rationality. In the test comparing $D_k$
with another progression index at that same scale, the common
affine increment cancels.

## 7. A common scale for all gaps in the selected groups

For (1) the scale choice can even be made **simultaneously over
the strict gaps**. One may choose groups at the two scales with
$Xm^{-O(1)}$ pairs each, such that (1) holds on one of the
scales for all their pairs, admissible primes and lengths. On
one scale, possibly different, the improved $1-c/B$ bound holds
for all pairs and all but an $O(B^2/m)$ fraction of auxiliary
primes per pair. The same applies to the macroscopic arc assertion.
We use a possibly smaller absolute $c$.

### The gaps

At $X_+$ also impose
$$
     \#\{l\text{ prime}: B^4<l\le m^2,\ l\mid 2G+e\}
                                         \ll B,\qquad |e|\le2m . \tag{11}
$$
This follows by the same deletions as for the [original prime
exclusions](paired-gap-primes.md#3-removing-the-remaining-bad-gaps).
On each surviving line the primes of this band outside the
$O(B)$ slope divisors are odd and hence still give just one root
of $2G+e$ in the line parameter. The factorial sum over products
of $\lceil B\rceil$ primes, with the same rounding errors, is
$m^{-\omega(1)}$ for each $e$. Summing over $O(m)$ shifts and the
original lines costs $Xm^{-\omega(1)}$ further deleted endpoints.
Group as before. No additional restriction is needed at $X_-$.

### Two orientations

Take arbitrary such pairs at the two scales, with gaps
$G_+,G_-$, now allowed to differ. Denote the corresponding
four-argument observations by $D_{s,k}$ as before. Write
$S_+ f(a)=f(a)$ and $S_- f(a)=-f(a-G_-)$ so that
$\Delta_{\sigma G_-}=S_\sigma\Delta_{G_-}$ for $\sigma=\pm1$.
For these two signs consider
$$
 \begin{aligned}
 A_\sigma &=
       \Delta_\tau\Delta_{\sigma G_-} D_{+,k_+}
               - S_\sigma\Delta_{ph}\Delta_{G_+} D_{-,k_-}\\
           &= -\Delta_\tau\Delta_{G_+}\Delta_{\sigma G_-}R_K
                                                    +E_\sigma . \tag{12}
 \end{aligned}
$$
This follows by commuting the four differences on the single
unsigned lists of length $K$. Translation by $ph$ of their
cutoff difference again gives $-R_K$. The corrections $E_\sigma$
are as in (4), with shifts
$w=u\tau+v ph+bG_++b'\sigma G_-$, $u,v,b,b'\in\{0,1\}$.
Use the same truncation for infinite lengths.
The signs in (12) combine entire intact measurements. The
original two signed positions of each measurement are unchanged.

Apply the argument of Section 3 to each $A_\sigma$.
The coefficient of the central $F(a+r)$ before combining
coincident labels is now $h2^{-r}$, so a single hit shifts
the phase by $-qx/l$. For the two orientations taken together
all but $O(B^3)$ primes of the band allow the single hit in at
least one orientation. Indeed collisions with terms involving at
most one gap cost $O(B^2)$ as before, since
$|j-r|\le m-1$ in our range. If a prime is also forbidden by
mixed terms in both orientations, then for some two offsets
$e_\pm=j_\pm-r$ it divides both
$$
                   G_++G_-+e_+,\qquad G_+-G_-+e_- .
$$
It therefore divides $2G_++e_++e_-$, and (11) bounds the total
number of such primes by $O(B^3)$ over all $O(B^2)$ choices.
This argument includes the case where a mixed shift vanishes
in one of the orientations.

The distribution of $r,f$ in the two applications is the same.
Add the two arc escape bounds before averaging in $r,f$, using
the allowed orientation for each prime in (7). The sum of the
two escape probabilities is thus $\gg B^{-2}$, or $\gg B^{-1}$
for the upper primes from Section 4. The extra cost $O(B^3/p)$
is negligible. For the stronger estimate the large sieve
exceptional set can be defined on all primes in $[m^3,2m^3]$
before any choices of gaps, since the separated frequencies
and the distribution of $r,f$ depend only on the scale.
Restricting to the admissible primes leaves the same order
of exceptional fraction.

If both chosen differences were in prescribed arcs of length
$1/100$ off sets of relative sizes $\rho_s$, each $A_\sigma$
would belong to an arc of length $8/100$ off a set of relative
size at most
$$
                      4\rho_-+4\rho_++O(m^{-1/24}).
$$
Indeed all translated starts in this comparison differ from the
original starts by $O(G_-+G_++ph+\tau)=O(X/m^{1/24})$. The
endpoint loss is $o(B^{-2})$. The preceding lower bounds give
a contradiction for sufficiently small $\rho_s$ at the asserted
rates. Since all parameters, including the strict pairs, were
chosen independently at the two scales, this proves the common
scale assertions.

## 8. More arcs at coarser precision

There are absolute constants $c_1,c_2,C>0$ with the following
property for the groups in Section 7. For any integer
$1\le R\le c_1m$, at one of the two scales, for every selected
strict pair, every admissible prime and every $L_s\le k\le m_s$,
a fraction at least $c_2/B^2$ of the starts lie outside any
union of $R$ arcs of radius $\exp(-C R)$ for $D_{s,k}$ modulo
one. This holds also for $k=\infty$ with a possibly different
scale. It gives a smaller escape probability than (2) and allows
more arcs and much larger radii.

The needed uniformity is in the comparison of two possibly bad
distributions. For any prescribed parameters at the two scales,
the lower bound from Section 7 on the **sum over the two orientations**
of the probabilities of escaping a fixed arc persists for $v A_\sigma$
in place of $A_\sigma$ in two ranges.

* For all lengths as in (1) one can take $1\le v\le m^{16}$.
  In the proof of Section 3 truncate at $m+\lceil60B\rceil$
  and take $Y=m^{40}$, so the phase errors after multiplication
  by $v$ are $O(m^{-7})$. There are still $O(B)$ labels, and
  the multiplied variation is polynomial in $m$. The estimates
  for the point mass expansion and the prime band therefore
  still apply. The logarithm of the nearest integer to $vqx$
  on the shorter $r$ interval of Section 4 is at most $.61p$
  for large $p$. The doubling proof of (7) is unchanged.
* For a common length $K=\min(L_-,L_+)$ one can take
  $1\le v\le\exp(.05p)$. In this case $E_\sigma=0$, so no
  approximation or variation estimate involving $v$ is needed.
  The nearest integer now has logarithm at most $.66p$, still
  leaving a fixed proportion of the logarithmic prime mass.
  For two infinite lists use a common truncation
  $K=m+\lfloor p/4\rfloor$ instead. The multiplied tail costs
  $O(\exp(.05p)2^{-p/4})=o(B^{-2})$, and the same collision
  argument works since $|j-r|\le m-1$ for $p/2\le r\le p$.

Fix any one union at each scale. If $R\le B$, simultaneous
approximation of the at most $2R$ centers gives an integer
$1\le v\le 1000^{2R}\le m^{16}$ mapping every center to
distance at most $1/1000$ from zero modulo one. This follows by
pigeonholing the successive multiples into boxes of side
$1/1000$. If $R>B$, first align the two finite lengths at the
common $K$ by (8), multiplying the radii by at most $m^2$ and
translating the intervals by $O(B)$. For two infinite lists no
alignment is needed. The same approximation now gives
$v\le1000^{2R}\le\exp(.05p)$ for $c_1$ sufficiently small.
Choosing $C=30$ suffices in both cases to put every multiplied
arc inside one arc of length $1/100$. The uniform rectangle
comparison at this common harmonic rules out simultaneous
concentration of more than $1-c_2/B^2$ at both scales, as in
Section 7. The two choices were independent.

For fixed $R$ this conclusion concerns arcs of fixed radius.
For example, with $R=\lfloor\ln m\rfloor$ it tests an increasing
number of arcs of radius a negative power of $m$. All angles
come from the intact original differences.
