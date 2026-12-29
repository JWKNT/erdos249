# Real linear twists for the whole block by counting equal sums

The whole-block entropy conclusion of
[Many Cofactors §11](paired-intact-many-cofactors.md#11-a-whole-block-with-real-linear-twists)
can hold for **every** permitted vector, even one repeatedly
using the same single mark. We choose slightly larger cofactors.
This gives success on almost all trials, permits larger menus
of real frequencies and retains the original odd pairing.
The intact gains remain conditional on information about the
other finite inputs.

## 1. Statement

Use the setup of [Many Cofactors §1](paired-intact-many-cofactors.md#1-marks-disclosures-and-results)
with $k=\lfloor\sqrt m/\ln m\rfloor$ and $w=\lfloor\epsilon m/k\rfloor$
for any fixed $0<\epsilon\le.01$. In its mark conditions (1)
replace the cofactor range by
$$
             2^{2.6w}\le a_d\le 2^{2.7w},\qquad
                        (b_d,\varphi(b_d))=1.                    \tag{1}
$$
Here $a_d=u_db_d$ with $u_d$ the part supported on primes through
$m$, as there. In particular $b_d$ is squarefree. Write $E$ for
the new success event. Use any one selection of $k$ marks on $E$
fixed through the block.

Keep the same record $\mathcal R$, including the row residue
modulo $D\le X^{.01}$ and the extra message. At each advance
$s$ use
$$
       P_s^*=\alpha_s r+\sum_{d=1}^k\ell_d 2^{s-j_d}V(z_d),
     \qquad |\ell_d|\le 2^{1.25w},
$$
with integer coefficients, at least one odd. Give a menu of
at most $T=m^{o(1)}$ arbitrary real frequencies at each advance
before seeing the row. The vector and choice $\alpha_s$ from
this menu can depend on $\mathcal R$ separately at each advance.

The following conclusions hold.

* For every origin, success has probability $1-o(1)$ under
  the central taper with an independent uniform row, even
  under the additional bounded weight.
* [Many Density (7)](paired-intact-many-density.md#8-conditional-uniformity-and-gains-on-the-whole-successful-set)
  holds for these twisted turns at every fixed nonzero harmonic.
  Explicitly in each full block, uniformly in menus, records
  and selections, for fixed nonzero integer $l$,
  $$
         \frac1w\sum_{s<w}
           \sup_{|f|\le1,\ell,\alpha_s}
              |\mathbb E_r\mathbf1_E f(\mathcal R)e(lP_s^*)|
                                      =o(1).                    \tag{2}
  $$
  Thus [Many Density (2)](paired-intact-many-density.md)
  holds with all these turns, including its bound $.242$.
* For arbitrary rotations $q_s$ from the record, let
  $B_s=\lfloor 2\{q_s+P_s^*\}\rfloor$. Include the identity of
  the start block in the record. On the successful trials
  under the central taper,
  $$
         \operatorname H((B_s)_{s<w}\mid\mathcal R,E)=w-o(w)     \tag{3}
  $$
  in bits. Consequently [Many Cofactors (15)](paired-intact-many-cofactors.md#10-a-single-word-from-the-remaining-finite-inputs)
  holds for the joint entropy of the **entire** remaining
  word, with $p_E=1-o(1)$.

## 2. Supply and denominators

In [Many Density §§2–7](paired-intact-many-density.md#2-reduction-to-short-intervals)
use for $W(p)$ the complete dyadic intervals in
$$
                    [8X2^{-2.7w},X2^{-2.6w}/2].
$$
There are still $\asymp w$ dyads on scale $X^{1-o(1)}$.
The cofactor bounds in that proof remain valid since
$2^w\le a\le e^{4w}$ on the new support for $X\le ap\le4X$.
In particular the same moments, cutoff for inclusion and
exclusion, and $\tau\asymp w^2/(m\ln m)\to\infty$ apply.
This gives a candidate in the new range in all but $o(X)$
windows of length $5w$, before imposing the gcd in (1).

The integers $a\le 2^{2.7w}$ failing this gcd have reciprocal
sum $O(w^2/m)$. Indeed some prime $p>m$ divides $a$ twice,
or both $p$ and a prime $q\equiv1\bmod p$ divide $a$.
The reciprocal sum is bounded by
$$
      O(w)\sum_{p>m}
        \left(\frac1{p^2}+\frac1p
          \sum_{1\le h\le 2^{2.7w}/p}\frac1{hp+1}\right)
                      \ll w^2/m.
$$
For each $a$ there are $O(X/(am))$ possible products $ap'$
in $[X,4X]$ with $p'$ prime. Hence windows containing any
such failed candidate number $O(Xw^3/m^2)=o(X)$. This proves
the supply by the same window argument.

For the affine extension on a possible list use
[Many Cofactors (5)](paired-intact-many-cofactors.md#3-a-progression-for-each-possible-list).
The coefficient of $z_d$ is
$$
          \beta_d=F_P(a_d)-\varphi(a_d)/a_d.
$$
Every prime dividing $b_d$ occurs in the reduced denominator
of $\beta_d$. Indeed it exceeds $m$, cannot divide
$\varphi(u_d)$, and does not divide $\varphi(b_d)$ by (1).
The denominator of $F_P(a_d)$ has only primes at most $m$.
This proves the claim. As before the $b_d$ are coprime in
pairs and the row lies in one class modulo
$M=\prod b_d\le 2^{2.7wk}\le X^{.027+o(1)}$. The sum of $1/M$
over possible lists is $\exp(O(k\ln m))=\exp(o(w))$.

## 3. Equal sums of menu frequencies

In one block fix all menus, padding to $T$ entries for each
advance. Use $K=\lceil B\rceil$ and $J=\lceil wB^2\rceil$
with $B=\ln m$. Let $\gamma$ range over integer combinations
of the $wT$ menu entries with coefficients between $-K$ and
$K$. A list fails the following test if
$$
      \left|\gamma+H\sum_d n_d 2^{-j_d}\beta_d-y\right|
                               <X^{-.7}                         \tag{4}
$$
for any such $\gamma$, nonzero integer vector $n$ with
$|n_d|\le 2^{2.26w}$, and rational $y$ whose denominator
divides $MD$ times a product of at most $J$ primes through
$m^6$. These cover the moduli required in the CRT expansion
of [Many Cofactors §3](paired-intact-many-cofactors.md#3-a-progression-for-each-possible-list).

**Claim.** The probability that the original row admits any
failing list is $\le 2^{-(.12-o(1))w}$.

Fix a position $d$ with $n_d\ne0$. Fix its $j_d,u_d$ and
all other marks. Thus the only open part of the list is
$b=b_d$. For every possible $b$ admitting (4) with $n_d\ne0$,
choose one witness including a menu coefficient vector.
Write $\mathcal B$ for this set of $b$ and
$$
        A=\sum_{b\in\mathcal B}1/b,\qquad
               t=\lceil TB^2\rceil=m^{o(1)}.
$$
A sum of $t$ chosen menu vectors has at most
$(1+2tK)^{wT}=2^{o(wt)}$ possible values since $\ln t=o(B)$.
By Cauchy the total weight $\prod_{i=1}^{2t}1/b_i$ over
two ordered $t$-tuples from $\mathcal B$ with equal vector
sums is at least $A^{2t}2^{-o(wt)}$.

For such a pair subtract the corresponding sums in (4).
Write $\sum_i^\pm$ for the sum on the first tuple minus the
sum on the second. The real menu terms cancel. The denominator
of $\sum_i^\pm y_i$ is at most
$$
   D\left(\prod_{d'\ne d} b_{d'}\right)
      \left(\prod_{i=1}^{2t}b_i\right)(m^6)^{2tJ}
                        \le X^{.037+o(1)}.
$$
Here all other marks are common and $tJ\ln m=o(m)$.
The remaining slope terms have sum of absolute values at
most $X^{-.25+o(1)}$ by $j_d\ge .4m$ and $H=X^{.1/\ln2+o(1)}$.
Hence $\sum_i^\pm y_i=0$ exactly.

Writing $n_{i,d'},\beta_{i,d'}$ for the entries at tuple
index $i$, we obtain a second exact relation
$$
           \sum_i^\pm\sum_{d'} n_{i,d'} 2^{-j_{d'}}
                                    \beta_{i,d'}=0.              \tag{5}
$$
Indeed the magnitude is at most $2tX^{-.7}/H\le X^{-.84}$
and a common denominator is
$$
    2^{\max j_{d'}}
      \left(\prod_{d'\ne d}a_{d'}\right)u_d
                    \prod_{i=1}^{2t}b_i\le X^{.777+o(1)}.
$$

If a prime $p$ occurs in exactly one $b_i$, it occurs in
the reduced denominator of $\beta_{i,d}$ and in no other
denominator in (5), by §2 and $p>m$. Thus $p\mid n_{i,d}$.
The product of primes occurring just once is at most
$2^{2.26w\cdot 2t}$. Since $\prod b_i\le 2^{2.7w\cdot2t}$,
the product of all distinct primes occurring is at most
$2^{(2.7+2.26)wt}$.

Given this product, there are only $2^{o(wt)}$ possible
tuples. Each $b_i$ is squarefree and the total number of
incidences of primes in the $b_i$ is $O(wt/B)$ since all
primes exceed $m$. In prime order, list the indices of
each prime, using separators between successive primes.
This costs $O((wt/B)\ln(2t))=o(wt)$ bits.

The weight per tuple pair is at most $2^{-5.2wt+o(wt)}$
since $b_i\ge2^{2.6w}/m^{1000}$. Comparing with Cauchy gives
$$
             A^{2t}\le 2^{-(.24-o(1))wt},
                \qquad A\le 2^{-(.12-o(1))w}.
$$
For each list the original probability is at most $2/M$.
Sum first over $b$ by this bound on $A$. Then sum over
the remaining marks by the same harmonic estimate as in
§2 and over the polynomially many choices of $d,j_d,u_d$.
The additional cost is $\exp(o(w))$, proving the claim.

## 4. Applying the test

On the remaining lists use the affine extensions as in
[Many Cofactors §§3–4](paired-intact-many-cofactors.md#3-a-progression-for-each-possible-list).
For any $\gamma,n$ as in §3 the exponential at the slope in
(4) has normalized mean $O(X^{-.1})$ on every progression
in the expansion. Indeed the modulus $Q$ divides one of the
products specified there, $Q\le X^{.037+o(1)}$, and the slope
times $Q$ has distance at least $QX^{-.7}$ from an integer.
The original interval has $N=\lfloor X^{.8}\rfloor$ rows.
The factorial remainder is $\exp(-\Omega(wB^2\ln B))$
and the CRT cost is $\exp(O(wB^3))=X^{o(1)}$ as there.

For (2) expand the product in Many Cofactors (8) with the
turn $lP_s^*$. In each nonconstant term the coefficients
of the menu entries are zero or $\pm l$, and the integer
vector has entries at most $|l|2^{2.25w}\le2^{2.26w}$ in
magnitude. It is nonzero by the first active advance after
removing the common factor $l$. Thus (4) was tested for
every term even with record-dependent choices. The estimates
above absorb the $3^w$ terms, so the same concentration
argument gives (2) after summing over lists and messages
and restoring the discarded rows. This also gives the
uniform-circle limit with rotations and omission factors
as in Many Density (8). The proof of its gain bounds in
§8 now applies with $P_s^*$ throughout.

For (3) use the smoothing and randomized guesses of
[Many Cofactors §9](paired-intact-many-cofactors.md#9-real-linear-twists-on-shorter-intervals)
with one chunk and smoothing order $K$. Each nonconstant
term has menu coefficients at most $K$ in absolute value,
and integer vector entries at most $K2^{2.25w}\le 2^{2.26w}$.
The vector is nonzero since each nonconstant smoothing
harmonic is odd. The $\exp(O(w\ln B))$ terms are absorbed
by the same bounds. This gives guessing probability at
most $2^{-w+o(w)}$ for the randomized word on success with
failing lists excluded. Conditioning on the discard indicator
in the entropy bound restores them at cost $o(1)$ by §3.
The uniform-circle limit from (2) permits the return to
deterministic bits as in Many Cofactors §9, proving (3).
Its §10 then gives the stated implication for intact gains.

## 5. Larger menus and rotations from trigonometric polynomials

We can use $T=\lfloor\sqrt m/B^7\rfloor$ frequencies per
advance if we also require
$$
                 \prod_{\substack{p\mid b_d\\p\le e^{B^2}}}p
                         \le 2^{w/B}                            \tag{6}
$$
at each mark. All the preceding conclusions hold with this
additional condition. In fact one can replace the factor
$e(\alpha_s r)$ by a record-dependent trigonometric polynomial
on such a menu, as detailed below.

### Larger menus

The reciprocal sum of $a\le2^{2.7w}$ failing (6) is
$O(B^3)$. Indeed weighting by the logarithm of the product
on the left costs at most
$$
               O(w)\sum_{p\le e^{B^2}}\frac{\ln p}p=O(w B^2).
$$
Divide by $(w/B)\ln2$. Accordingly the additional excluded
windows number $O(Xw B^3/m)=o(X)$ in §2.

Now take $t=\lceil TB^2\rceil$ as before. We still have
$tJ\ln m=o(m)$ and $(1+2tK)^{wT}=2^{o(wt)}$. For the coding
bound in §3, specify the part of each $b_i$ in (6) directly,
in $O(wt/B)$ bits overall. For primes above $e^{B^2}$ there
are only $O(wt/B^2)$ incidences, so the index lists cost
$O(wt\ln(2t)/B^2)=o(wt)$ bits. These were the only uses of
$t=m^{o(1)}$. This proves the same estimate for (4), hence
all conclusions at the larger menu size.

### Rotations

Use either menu size with its corresponding mark conditions.
At each advance let
$$
         g_s(r)=\sum_{j\le T}c_{s,j}(\mathcal R)e(\alpha_{s,j}r)
$$
on the menu $\alpha_{s,j}$ fixed before the row. Require
$\sum_j|c_{s,j}|\le m^C$ for a fixed $C$ and $|g_s(r)|\le1$
on the full row interval for each fixed record. For (2)
we may replace $e(l\alpha_s r)$ in the integrand by
$g_s(r)^l$ for $l>0$, or by $\overline{g_s(r)}^{|l|}$
for $l<0$. Indeed the product proof of (2) still uses menu
coefficients bounded by $|l|$, with at most $\exp(O_l(wB))$
terms and that much cost from the scalar coefficients for
fixed $C$. This is absorbed by §4.

Assume also $|g_s(r)|=1-o(1)$ uniformly at actual successful
rows and advances. Then all conclusions hold for the real
turn $\theta_s(r)$ given by $e(\theta_s)=g_s/|g_s|$ in place
of $\alpha_s r$. For (2) this follows from the preceding
power estimate. To prove (3), extend each smoothed half-circle
probability of Many Cofactors §9 harmonically to the closed
unit disk. Concretely replace $e(hy)$ in its Fourier expansion
by $z^h$ for positive $h$ and by $\bar z^{|h|}$ for negative
$h$. Evaluate at
$$
                 z=g_s(r)e\left(q_s+\sum_d
                              \ell_d 2^{s-j_d}V_d(r)\right)
$$
using the affine extensions on each list progression. The two
polynomials stay nonnegative by the minimum principle and
still sum to one. At nonzero Fourier indices their harmonics
in the marked turns remain odd.

Expanding the randomized guessing probabilities now uses
at most $\exp(O(w B^2))$ terms and that much cost from the
coefficients, again absorbed by §4. Each menu entry occurs
with multiplicity at most $K$, so (4) applies to every
nonconstant term. This proves the same guessing estimate
on retained lists. For the return to deterministic bits the
harmonic extension at radius $r_0<1$ is convolution with the
Poisson kernel
$$
                \frac{1-r_0^2}{|1-r_0 e(y)|^2}
$$
at the corresponding angle, by its geometric series.
The mass outside any fixed neighborhood of zero tends to
zero as $r_0\to1$. Thus on actual rows, away from a fixed
neighborhood of the half-integers, the probabilities still
converge uniformly to the binary answers. The uniform-circle
limit from (2) gives (3) as before. The gain comparisons
use the same new turn on both sides and are unchanged.

### Selecting a menu from the record

Even the array of menus for the whole block can be selected
from the record among at most $2^{.10w}$ arrays specified
before the row. Fix this selection rule for the block before
taking the separate suprema in (2). The bounds are uniform
in that rule. Indeed discard lists failing (4) for **any**
of these arrays, at a total probability cost at most
$2^{-(.02-o(1))w}$ by §3. The rest of the proof uses the
array only after fixing the record in the CRT expansion,
so needs no further union bound.
