# The order of magnitude for strict pairs at two low valuations

The [gcd grouping](chen-dense.md) already gives $\gg X/B$
disjoint strict pairs. A further factor of $\ln B$ is available.
Let
$$
 L=\ln X,\qquad B=\ln L,\qquad b=\sqrt{6B/\ln B},\qquad
 a=2B-b\big(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\big).
$$
Here $a$ is the location of the minimum that typically gives
the first nonzero bit of an individual prefix. A half-totient
at a specified index has probability of order $1/b$ of having
valuation this low. We reach the corresponding order $1/b^2$
for two consecutive values simultaneously, with the full
two-position pattern.

## 1. The result

Keep the definitions and fixed positive parameters in
[the statement of the gcd construction](chen-dense.md#1-statement),
including $0<\kappa<1$, $R=\lfloor\kappa B\ln B/\ln 2\rfloor$.
At each sufficiently large scale we can take
$$
                       \gg X/b^2\asymp X\ln B/B                 \tag{1}
$$
disjoint pairs with all its conclusions, and for **each**
of the two centers $i=n,v$,
$$
       v_2(\varphi(i))=a+O(b),\qquad v_2(\varphi(i+1))=a+O(b).           \tag{2}
$$
Section 4 gives a matching upper bound on the number
of such sites even without any of the return conditions.
We do not claim an upper bound of this order for arbitrary
strict pairs.

For these pairs the powers of two in the first increments
are individually low. A difference could have higher valuation,
but the matching still makes the entering level strictly higher
than the middle level. The two signed positions, visible
recovery, odd pairing, growing multiplicity at fixed gap and
vanishing tolerance in rounding are all retained.

## 2. Using both small-prime choices

Start with the large products of [Section 2](chen-dense.md#2-sampling-the-multipliers)
through (4) there. Replace the decreasing assignment by two
independent small products $l_1,l_2$. Each has squarefree
support in primes $P_0<p\le B^{C_0}$ omitting the one possible
exceptional prime, with $P_0$ sufficiently large. Allow all
choices with
$$
 (l_1,l_2)=1,\qquad l_1 l_2\le B^{C_3},\qquad
                       \sum_{p\mid l_1l_2}1/p\le\varepsilon .
$$
Here $C_3$ is a sufficiently large fixed constant. Their
reciprocal weight $\sum 1/(l_1l_2)$ is $\gg(\ln B)^2$.
Indeed start with independent probabilities proportional to
reciprocals as in the linked proof. The probability of overlap
and the expected reciprocal sum are $O(1/P_0)$. The expected
logarithm of the product is $O(C_0\ln B)$ by Mertens. Thus the
three restrictions retain a fixed proportion. The two new
products each contribute $O(\ln B)=o(b)$ to the valuation.

Multiply the two original odd products by $l_1,l_2$
respectively, ordering the resulting products $c,d/2$ as before
so that $s=v_2(\varphi(c))\le s'=v_2(\varphi(d))$.
The old products and the small products can still be recovered
up to a swap. In place of (6) there we now have
$$
                 \sum_{c,d}\frac1{cd}\gg L^2/b^2 .             \tag{3}
$$
The restrictions on $s,s'$ in (5) there persist. The common
factor $M$ still divides $G=(\varphi(c),\varphi(d))$.
The price is that $C_c=\varphi(c)/G$ can share primes with $c$
and $D_d=\varphi(d)/G$ with $d/2$. Any such common prime
divides $l_1l_2$. Indeed the new totient factors have no
prime divisors above $B^{C_0}$, and the original products
were coprime to their own totients.

Use the same grouping by $G,s,s'$, deletion (7), auxiliary
primes, Chen count and predecessor band as in
[Section 3 there](chen-dense.md#3-grouping-by-the-gcd).
These steps use no reduced coprimality of the two multipliers
with their own totients. In particular $\omega(C_c)\le2B^5$,
and the small reciprocal sum suffices for the auxiliary primes
and for the sieve. The predecessor argument permits small
prime factors of $cd$. They can contribute at $n-i$ only from
odd factors of $i(i+1)$ and from the power of two.

### The two middle valuations

Before choosing the more numerous type for $w$, delete centers
where $p$ or any prime factor of $w$ is $1\bmod 2^h$ with
$h=\lfloor b/5\rfloor$ in this paragraph. This loses
$o(X/(cd_*L^2))$ at each choice of multipliers.
Write $w=lq$ with $l=1$ or the smaller prime. For fixed $l$,
the two prime forms $p,q$ have steps $d_*l,c$ and determinant
of magnitude one. The extra restriction on $p$ or $q$ costs
a factor $O(2^{-h})$ by the [upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
in the remaining progression, since $2\Vert d_*l$, $c$ is odd,
and the length even after restriction is $\gg X^{.48}$.
More explicitly this bounds the count by
$O(2^{-h}X/(cd_*lL^2))$. The odd exceptional primes divide
$cd_*l$ and their reciprocal sum is bounded. Without this extra
restriction the bound is $O(X/(cd_*lL^2))$. Sum the first over
all eligible $l$ and the second only over primes $l=1\bmod 2^h$.
The reciprocal sums in $(X^{.09},2\sqrt X]$ are $O(1)$ and
$O(2^{-h})$ respectively, the latter by Brun–Titchmarsh on
dyadic intervals. This proves the deletion. Now the exact
formulas for the valuations are $s+v_2(p-1)$ and
$s'+9+v_2(\varphi(w))$, proving (2).

## 3. Recovering the line estimates

Use [the notation of the two collision estimates](chen-dense.md#4-the-two-collision-estimates)
including the subdivision by $l_0$ and the fixed value of $j$.
In particular
$$
 G_*=Gl_0,\quad C_*=C_c/l_0,\quad u=d\prod_{i\le j}z_i,\quad
 f=(D_d/l_0)\prod_{i\le j}(z_i-1),\quad
 A_0=2C_*u+cf,\quad H=A_0 t-cf.
$$
As there, $C_*,f$ are coprime integers, $(c,u)=1$,
$C_*,c$ are odd, $2\Vert u$ and $v_2(f)=3j+s'-s$.
Record two additional parameters
$$
         h_1=(C_*,c),\qquad h_2=(u,f)/2,\qquad
         h_1h_2\mid l_1l_2,\quad (A_0,cf)=4h_1h_2.             \tag{4}
$$
Here $u,c$ are squarefree. The auxiliary primes exceed all
earlier factors and $z_i-1$ avoids every odd prime of
$d\prod_{k<i}z_k$. Thus only the small factors identified
in Section 2 can enter $h_1,h_2$. The last identity follows
from $(C_*,f)=(c,u)=1$ and the valuations at two.

For the determinant consider
$$
  a_0=A_0/4,\qquad
  \mathcal R=2C_*(1+1/c)-2C_*uf/A_0
       =\frac{2C_*(c+1)a_0-cC_*uf/2}{ca_0}.
$$
Record also the gcd $h_3$ of the displayed numerator and
denominator. We have
$$
                     h_3\mid(h_1 h_2)^2.                      \tag{5}
$$
Indeed the denominator is odd. A prime dividing $c$ but not
$h_1$ cannot divide the numerator since it does not divide
$a_0$ or $C_*$. A prime of $a_0$ outside $h_1h_2$ is coprime to
$c C_*uf$ by (4). For an odd prime $p\mid h_1$, if
$v_p(a_0)\le1$ then $v_p(ca_0)\le2$. Otherwise $v_p(C_*)=1$
since $p\Vert c$ and $uf$ is a unit there. The first term
of the numerator has valuation at least three and the second
exactly two. For $p\mid h_2$ with $v_p(a_0)>1$ the same argument
gives $v_p(f)=1$, $p\Vert u$, and $c C_*$ a unit. If
$v_p(a_0)>2$ the second term has valuation two and the first
at least three. In the other cases at $h_2$ the denominator
itself suffices. This proves (5).

Subdivide by $(l_0,h_1,h_2,h_3)$ inside the original groups.
There are $B^{O(1)}$ subclasses. With $N_0=X\mathcal P/L^2$
as in the linked proof, discard the subclasses of size
$<N_0 B^{-C_4}$ for a sufficiently large fixed $C_4$. The
total cost per group is $o(N_0)$. We verify the changes to
the collision bounds (9)–(10) there inside any one remaining
subclass.

* **The roots.** In [the calculation with the four prime forms](chen-variable.md#2-a-uniform-collision-bound)
  a coincident $q$ root first gives $C_*/c=C_*'/c'$.
  The reduced denominators are $c/h_1,c'/h_1$, so $c=c'$.
  In the $p$ root case the prime $t$ still survives in the
  denominator since $t>f$ and $t$ is prime. It first gives
  $t=t'$ and then $f/u=f'/u'$. The reduced denominators are
  $u/(2h_2),u'/(2h_2)$. Thus the same factor recovery works
  for both roots. Mixed coincidences remain impossible since
  the two fractional corrections have opposite signs and
  absolute values $O(1/G_*)$.
* **The determinant.** In [the Laurent polynomial calculation](chen-variable.md#3-a-fixed-determinant-and-its-zero-set)
  equality of the two $\mathcal R$ gives $ca_0=c'a_0'$ by
  the reduced denominators and the common recorded $h_3$.
  The polynomial identities (7)–(8) there remain unchanged.
  Indeed they use the same value $U=ca_0$ on the two sides.
  The rational coefficients $D_d/l_0$ are allowed as in the
  gcd grouping. The height bounds at successive prime scales
  are the same. On evaluating at the penultimate prime
  variable equal to one we obtain equality of $C_*(1+1/c)$
  and $C_*'(1+1/c')$. Their reduced denominators, again
  $c/h_1,c'/h_1$, recover $c$. The remaining factors follow
  identically by the size ranges. Hence the fixed determinant
  is zero only on identical fixed tuples.
* **The gcd weight.** For a nonzero fixed determinant $D_0$
  and odd $m\mid D_0$, the requirement $m\mid H$ admits at
  most $h_1h_2$ classes of $t$ modulo $m$, by (4). Indeed
  $(m,A_0)$ must divide $cf$. Likewise for $H'$. Thus in
  [the progression weight sum](chen-variable.md#4-summing-the-progression-weights)
  for $g=(H,H')$ the extra cost is at most $(h_1h_2)^2$,
  a polynomial in $B$. The cost at two is unchanged.
  For identical fixed tuples divide both $H,H'$ by $4h_1h_2$
  before the divisor argument for (10) there. The resulting
  slope and intercept are coprime integers. The gcd of their
  two values divides $t-t'$, and the smaller divisor bound
  only improves. Restoring $4h_1h_2$ costs $B^{O(1)}$.
  The fixed power savings on this diagonal and on the other
  exceptional lines therefore persist.

This proves the same bounds (9)–(10) of the gcd grouping, with
possibly larger powers of $B$. In particular the estimate on
arbitrary real windows there is still applicable since the
four roots are distinct. The rest of
[the matching proof](chen-dense.md#5-matching-and-size)
uses only that $B^{O(1)}=2^{o(b)}$ and the lower bound on
$G\mathcal P/L^2$. Thus each group still gives $\gg N_0$
disjoint pairs. By (3) we get (1), since the loss from the
small groups in (7) of the gcd grouping is negligible here
too. The visibility and gap deletions are unchanged.

## 4. Counting sites with two low valuations

For fixed $C,C'>0$ and any $r\le4$ distinct integer offsets
$|j_i|\le B^{C'}$, the number of $x\in[2X,3X]$ with
$$
     v_2(\varphi(x+j_i))\le a+Cb\qquad(1\le i\le r)
$$
is $O_{C,C'}(X/b^r)$. In particular $r=2$ with offsets
$0,1$ proves the upper bound claimed in Section 1.

Keep only contributions from prime divisors in
$(\exp((\ln B)^2),X^{1/B^6}]$. All omitted marks are
nonnegative. At each such prime the $r$ roots are distinct.
The [record comparison and Poisson coupling](chen-typical.md#1-a-typical-set-for-individual-centers)
with no roughness tests compares these contributions with
independent compound Poisson variables of parameter $B$
and weights of law $2^{-j}$ at $j\ge1$. The errors in marks
are $O((\ln B)^2)=o(b)$ outside probability $O(B^{-4})$.
The comparison uses mean $O(B)$ and truncation at $B^3$,
so all CRT moduli through twice the truncation have size
$X^{o(1)}$. Replacing the disjoint hits at one prime by
independent Poisson counts costs $O(1/p^2)$ there, and the
weighted mean discrepancies sum to $O(\ln B)$ per offset by
[the weighted prime estimates](prime-poisson.md#1-weighted-prime-sums).
Now multiply the $r$ bounds $O_C(1/b)$ for the
[individual lower tail](poisson-extremes.md#1-a-single-exponential-tilt).

## 5. How many binary digits are tested?

Compare the sparse locations in
[the normal phase construction](chen-blind.md#1-statement).
Fix any choice of the matchings in (1)–(2), independently of
the phase to be tested. For each pair ask if a real number
$\theta\in[0,1]$ satisfies
$$
 \left\|(2^{n-2-R}-2^{v-2-R})\theta\right\|
                      \le 2^{-R-\beta b}.                     \tag{6}
$$
For the genuine $\theta=S-3/4$, this says exactly $2^R\mid J$.
Indeed
$$
    (2^{n-2}-2^{v-2})\theta=P+T,\quad
               2^R\mid P,\quad |T-J|\le2^{-\beta b},
$$
and $2^{-\beta b}<1/2$ eventually. The test is unchanged on
taking fractional parts of $\theta$.

**Claim.** At every large scale, phases passing (6) for at
least half the pairs occupy at most $2^{(1-\delta)N}$ binary
cylinders of length $N=\lceil 2.7X\rceil$, for a fixed
$\delta>0$. Thus phases doing so at infinitely many integer
scales have Hausdorff dimension at most $1-\delta$.
This restriction on a possible exceptional set does not
exclude the actual sum.

**Overlap bound.** Associate to each larger center $n$ the
block of $R$ digits ending at position $n-2$, starting with
position one after the point. In any subcollection of at least
half the matching these blocks cover $\gg X$ digits. To see
this let $w_i$ count the blocks covering digit $i$. Then
$$
 \sum_i w_i\gg RX/b^2,\qquad
 \sum_i w_i^2\ll R(X/b^2+X/b^3+RX/b^4).
$$
Pairs of centers one apart require three low valuations,
and those at distance $2\le j<R$ require four. Apply Section 4
to the larger centers, which are all distinct. Since
$R/b^2\to\infty$, Cauchy–Schwarz proves the coverage bound.
Greedily select $\gg X/R$ disjoint blocks, since blocks
meeting a chosen block lie within an interval of length $3R$.

**Encoding.** First specify the passing subset, which takes
$O(X/b^2)=o(X)$ bits even by a full list of flags. Use a
fixed greedy rule on this subset. On the other digits write
the given binary expansion literally, using terminating
expansions for dyadic numbers in $[0,1)$. Read the selected
disjoint blocks in increasing order. Put $g=n-v$ and
$k=n-2-R$. At a selected block all digits through $k$ are
already known, so write $2^k\theta=m+x$ with $m$ known and
$0\le x<1$. The condition is
$$
                 \|(1-2^{-g})(m+x)\|\le 2^{-R-\beta b}.
$$
The slope lies in $[1/2,1)$, so there are at most two intervals
of possible $x$, each of length $\le4\cdot 2^{-R-\beta b}$.
Thus only a bounded number of possibilities for the next $R$
digits remain, even if the two blocks of a pair overlap.
Each selected block costs $O(1)$ bits instead of $R$, proving
the claim after accounting for the flags. Include the endpoint
one separately. Summing the $s$-powers of cylinder lengths
over the integer scales converges for $s>1-\delta$, giving
the dimension bound.

## 6. Three observed returns on one fixed pair

The [finite search](experiments/adjacent/returns/frequency.cpp)
checks $X=2^{18},\ldots,2^{23}$ with $R=4,5,6$.
These small-scale choices test the arithmetic of the residue
criterion independently of the asymptotic parameter ranges.
Use all centers in $[2.4X,2.7X]$. Require $4\mid n-v$, equal
$W$, $A\ne0$, $m>R$, equal individual prefix valuations and
$|T-J|\le1/8$ with $J$ a nonzero even integer. The levels
through recovery must be certified by 64 low bits. Two bands
were tested.

* The narrow search takes both totient valuations at each
  center at most six, individual prefix valuations from one
  through $R-1$, and $r\le R-1$.
* The wide search takes both totient valuations at each
  center at most ten, individual prefix valuations from one
  through ten, and $r\le R$.

Process $n$ in increasing order, using the largest eligible
unused $v<n$ and removing both centers after a match.
The comparison of residues modulo $2^R$ is made **after**
this greedy matching. The [counts](experiments/adjacent/returns/frequency.tsv)
give all pairs, then the number of distinct repeated gaps,
pairs at those gaps, maximum multiplicity among them, pairs
there with $J$ nonzero modulo $2^R$, and gaps with two
different residues. For repeated gaps the program checks
odd pairing and legal positions at all the copied depths.
It computes the tails by downward integer recursion, rounding
down at $2^{-32}$ resolution. This gives the exact floor for
the truncated tail because the next step adds an integer in
scaled units and halves. The extra 96 terms beyond the largest
center bound the omitted tail by less than one scaled unit.
The error in the difference is less than two scaled units.

At $X=2^{23}$ the wide search at $R=5$ gave 3,444 disjoint
pairs. There were 16 repeated gaps, all with a residue split.
The narrow search at the same parameters gave only one repeated
gap, with a split. The wide search produced the following
three strict returns at the fixed signed positions
$+12540623,-12061823$, with gap $478800$.

| Depth | Levels | First increment $A$ | Rounded $J$ | $J\bmod32$ |
| ---: | :---: | ---: | ---: | ---: |
| 8388613 | 6, 4, 8 | 200136 | 105638 | 6 |
| 8983614 | 7, 2, 9 | 59994 | 70074 | 26 |
| 9978990 | 7, 5, 9 | −95760 | 6948 | 4 |

The [independent verifier](experiments/adjacent/returns/three_copies.py)
uses trial division, 96 terms per tail and exact rational bounds.
The counts at different parameters overlap and give no asymptotic
frequency of a residue split.
