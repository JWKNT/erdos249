# Every proper divisor supported through the early cutoff

At every earlier slot of the original odd pairing we can retain
**all admissible proper divisors** whose prime factors are at most
$Y=\exp(\lfloor c\sqrt{\ln X}\rfloor)$. This includes arbitrary prime
powers and products, in addition to the bands selected by the
complementary divisor. The first harmonic of this sublist is still
exponentially small against the true omissions. The same addition works
on the modified column in the three-column estimates, leaving the other
three columns intact.

A second conclusion concerns observations. One can tell at every earlier
slot whether the full $Y$-part is large, and whenever it is large one can
use its entire factorization to choose the sublist and the row frequency.
We prove this by expanding in sets of exceptional addresses **before**
applying a fixed-request harmonic estimate. This order permits a new
frequency on each hypothetical record.

## 1. The actual terms and the observations

Use [Scattered §§1–2](paired-intact-scattered.md) with its legal trials
and uniform $N\le r<2N$. Write
$$
 \begin{gathered}
 A=\ln X,\quad m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 W=\lfloor c\sqrt A\rfloor,\quad Y=e^W,\\
 x_\lambda=t+2rh+s+j,\qquad \lambda=(s,j),\qquad s\in\{0,h,G,G+h\}.
 \end{gathered}
$$
Keep the signs $+,-,-,+$ in that order, the weights $2^{-j}$, both
complete references and both true omissions $U_i$. For prime $q$ put
$$
 D_z(x)=\prod_{q\le z}q^{v_q(x)},\qquad
 V_z(x)=\sum_{\substack{1<d<x,\ d\mid x\\ q\mid x/d\ \Rightarrow\ q>z}}\varphi(d).
$$
At an earlier input $x=x_\lambda$, $1\le j\le L-W$, and $P\le z\le Y$,
put $D=D_z(x)$, $S=D_Y(x)/D$, $R=x/(DS)$. A useful choice of sublist is
$$
   C_z(x)=V_P(x)-V_z(x)
               +\sum_{\substack{e\mid S\\1<De<x}}\varphi(De).            \tag{1}
$$
The band takes exactly the terms of $V_P$ with a prime through $z$ in the
complement. Of the rest, the $Y$-smooth divisors are exactly the $De$
displayed. Thus there is no double counting. The added sum is bounded by
$D_Y(x)$, and for $R>1$ equals $\varphi(D)S-\mathbf1_{D=1}$.

For $.1\le a\le .13$ take all the observations of Scattered §1. These
include all earlier powers through $am$, further requests through $Y$
subject to
$$
        \sum_{am<q\le Y}h_q\frac{\ln q}{q}\le\delta A ,                  \tag{2}
$$
the prescribed row residue, and the whole $Y$-part at one arbitrary
designated input $n$. Here $h_q$ counts the further requests at $q$
before drawing the row. Use sufficiently small fixed $\delta,c>0$. Allow
the following extra disclosures outside (2), on **all four** columns.

* Give every power through $Y$ at $j\le\sqrt A$.
* At each remaining earlier input report the truth value of
  $$
      D_Y(x_\lambda)\ge e^{\theta t_j},\qquad
      t_j=\sqrt A\left(1+\tfrac12\ln(j/\sqrt A)\right),\qquad
      \theta=\tfrac12\ln 2.                                            \tag{3}
  $$
  On a yes give every power through $Y$ there.

Call the enlarged record $S^+$, and denote the powers at $n$ alone by $S_n$.

**Pointwise theorem.** Let $T$ be the signed sum of the full $V_P$ in the
final $W$ remote slots except $n$, as in Scattered (2). With
$e(u)=\exp(2\pi\mathrm i u)$, for integers $1\le|k|\le e^{.01W}$, fixed
real $|\ell_i|\le e^{.2W}$ and arbitrary real $\xi(S_n)$,
$$
 \mathbb E_{S^+}\sup_{\alpha\in\mathbb R}
  \left|\mathbb E_r\left[
      e(kT+\xi(S_n)V_P(n)+\ell_0U_0+\ell_1U_1+\alpha r)\mid S^+
                    \right]\right|\le e^{-\Omega(W)} .                   \tag{4}
$$
One may add to $T$ the following earlier terms with their original signs
and weights, excluding $n$ if it occurs there.

1. Use any groups allowed by Scattered (3) and its group formula, chosen
   from $S^+$ and using the primes disclosed at that input. In particular
   one may use $V_P-V_z$ through $am$ everywhere and through $Y$ at every
   full disclosure.
2. Add all still unselected $Y$-smooth terms of $V_P$, or any subset
   prescribed using $S^+$ and the local $Y$-part. This extra local
   information applies only to selecting these terms. It is not supplied
   to the other choices or to the optimizing slope.

In particular take (1) everywhere with $z=am$ or with $z=Y$ wherever
fully disclosed. Taking $\xi$ equal to the original signed coefficient
times $k$ retains the designated input in full. Both references are
constant rotations.

**Three columns and progressions.** The same enlargement applies to
[Scattered §6](paired-intact-scattered.md#6-full-prime-powers-in-the-three-column-estimate),
with $x$ in place of $X$, $.1\le a<.1+.8\ln 2$, its own small budget per
progression, and no designated input. Use the additional earlier reports
on all four columns and the new choices on the fourth column only. Keep
every terminal term and the original restriction on disclosures at
protected terminal addresses. With precisely the moduli, partitions and
cell normalization of
[Progressions §1](paired-intact-progressions.md#1-the-progression-and-record-tests),
its bound (5) and exceptional-gap count hold after decreasing $c,\kappa$.
In particular the simultaneous gain over $.034$ at more than $21\%$ of
starts in Scattered §6 holds for this family too.

**Earlier tests using the first slots.** In all three settings of
[Smooth terms §1](paired-intact-smooth-terms.md#1-the-enlarged-list), one
can replace the rule at every **intermediate** slot $W<j\le L-W$ by (1)
at the same cutoff $z$, with any subset of its displayed sum prescribed
from $D,S,e$. This includes the larger pointwise range of $a$ there
without a designated input and the Fourier energy estimate with its
original mask separation. For these tests retain the early and final
rules of Smooth terms and make the prescriptions in advance as there. The
adaptive observations in (4) are for the estimates using the full
terminal block.

## 2. Fixed requests used in the proof

We explain the uniform saving needed when additional sets of addresses
are prescribed in advance. In (4) work on the original row interval and
dualize with $w(S^+)e(\alpha(S^+)r)$, $|w|\le1$. This suffices by
optimizing and rotating separately on the finitely many records. In the
progression application work on one long separated intersection in
[Progressions §2](paired-intact-progressions.md#2-the-diagonal-and-the-intersection-of-four-progressions)
after fixing the four single-test selection rules. In both cases the
following estimate is available with fixed extra requests through $Y$ on
any $O(\sqrt A)$ earlier addresses. Its normalized bound is
$e^{-\gamma W}$ for some $\gamma>0$ independent of sufficiently small
fixed $c$, with the starting scale allowed to depend on $c$.

Indeed the log cost of these requests is $O(\sqrt A W)$ by
$\sum_{q\le Y}(\ln q)/q\ll W$. Reserve half the admissible budget in
Scattered for this cost. Apply Scattered (2) in the first case and the
separated four-test estimate of Scattered §6 in the second. The latter
proof permits a bounded weight on the joint earlier data and a slope
chosen from those data on this intersection. None of the extra addresses
is a protected terminal address. At each fixed record the chosen groups
are affine in the progression parameter. The upper endpoint for a
$Y$-smooth term is known from $D_Y$ since $R=1$ exactly when $D_Y\ge X$
on $[X,4X]$ for large $X$. Smooth terms at fully observed addresses are
consequently constant on the record.

Uniformity in $c$ follows directly from Scattered §§2–5. Fix the
group-order constant, then a small budget and an upper bound on $c$
ensuring the length and modulus inequalities. The terminal replacement,
caps and pattern errors have fixed positive exponential rates in $W$. The
inverse contraction uses a fixed fraction of $W$ slots with fixed saving
at each. The smooth-part error in
[One input §3](paired-intact-one-input.md#3-elementary-divisor-estimates-and-exceptional-sets)
is $O(W e^{-.20A/W})$ and the product argument loses only fixed roots and
polynomial factors in $A$. These give a common positive $\gamma$ after
decreasing it if needed. In the progression application it can depend on
$a,\epsilon$.

For the earlier tests in Smooth terms use that proof with an extra
bounded multiplier of the **intermediate** powers, through $am$
everywhere and through $Y$ at the fixed $O(\sqrt A)$ labels. In the
pointwise cases apply this on the original rows, with the designated
address deleted from these observations in One input. For Three columns
apply it on the long separated or diagonal progressions used in Smooth
terms §6. Here are the changes verifying the same uniform saving.

* At the added labels cap powers above $e^{.8W}$ at one as in Smooth
  terms §2, at cost $e^{-\Omega(W)}$ before product decompositions. The
  original steps in Smooth terms §2 contain only primes through $am$
  and at most two auxiliary primes of polynomial size. A union bound
  over $O(A)$ addresses suffices. This cap is only for the Smooth terms
  argument. The progression version of (4) uses Scattered instead, with
  arbitrary step factors. Extend bounded multipliers arbitrarily on
  impossible records.
* At $q>am$ the active count in Smooth terms §3 is now $O(\sqrt A)$,
  still below $q/2$. In its (3) and the subsequent log-modulus bound add
  $O(\sqrt A W)$. The same group orders and choice of sufficiently small
  $c$ give the same exponential accuracy. Include the extra offsets in
  the exclusions of proportional pairs. Their degree remains polynomial
  in $A$.
* The available-prime hits at the tested early slots are distinct from
  the extra addresses after the same slope and determinant exclusions.
  There are at most $O(A)$ addresses in all, so independent Poisson
  replacement costs $O(A^2\sum_{q>e^{.8W}}q^{-2})=e^{-\Omega(W)}$. The
  valuation check of Smooth terms §5 uses only the original tested slots,
  before the refinements, and transfers by its §4 with the enlarged
  count. The extra multiplier is independent of the tested names after
  replacement. The inverse and linear terms, number of good slots and
  mask separation in §§5–6 there are unchanged. Thus this case also has a
  fixed positive $\gamma$ for sufficiently small fixed $c$.

## 3. Detecting when the full part matters

On any of the intervals just specified the candidate inputs have form
$x_\lambda=C u+B_\lambda$ in a consecutive parameter $u$. There are a
bounded number of columns with consecutive intercepts and a common slope
within each column, with $\ln |C|=O(A)$. The interval has at least
$X^\epsilon$ terms for some fixed $\epsilon>0$, decreasing the exponent
if necessary. In the pointwise cases use $u=r$ before any factorization.
Repeated addresses can be merged. Use only intermediate inputs as
candidates when applying the last assertion of §1.

At an input with no full disclosure, (3) fails and $t_j\le j$. All the
extra $Y$-smooth terms there together are bounded by $D_Y(x_\lambda)$.
Omitting them changes the weighted phase by at most
$$
     O\left(e^{.01W}\sum_{j>\sqrt A}e^{-\theta j}\right)=e^{-\Omega(W)}.
$$
Here even an arbitrary subset satisfies this bound. For the earlier tests
of Smooth terms use (3) internally for this approximation. In the
progression application make this replacement only on
**selected single tests** in the separated product. Use the actual cell
norms and actual phases in the diagonal and the random selection of
Progressions §2.

Put $g_\lambda=(C,B_\lambda)$. For the proof always request the full
powers through $Y$ at $j\le\sqrt A$ and at $j>\sqrt A$ with
$\ln g_\lambda>\theta t_j/3$. These added requests concern only the
candidate range. There are $O(\sqrt A)$ of them. Indeed
$\sum_{j>\sqrt A}1/t_j\ll\sqrt A/\ln A$ up to the end of the column by
splitting at $A^{3/4}$. For each prime power dividing $C$ the sum
restricted to divisible intercepts is at most $1/\sqrt A$ plus the
unrestricted sum divided by that power, by monotonicity. Thus on a column
$$
      \sum_{j>\sqrt A}\frac{\ln g_\lambda}{t_j}
       \le \frac{\ln|C|}{\sqrt A}
            +\left(\sum_{q\mid C}\frac{\ln q}{q-1}\right)
                                         \sum_{j>\sqrt A}\frac1{t_j}
       \ll\sqrt A .                                                     \tag{5}
$$
Split the prime sum at $A^2$ to get $O(\ln A)$. In particular the step of
a long progression may have arbitrary prime factors.

Among the remaining candidates let $\mathcal A$ consist of those with
$$
        \sum_{am<q\le Y} v_q(x_\lambda/g_\lambda)\ln q
                                            \ge\theta t_j/3 .           \tag{6}
$$
Use the full powers on the always requested addresses and on $\mathcal A$
to compute the physical flags (3). Declare the other flags false. A
missed yes requires a part through $am$ of $x_\lambda/g_\lambda$ at least
$Z=\exp(\theta\sqrt A/3)$. By multiplying its prime factors up to the
first crossing we get a divisor in $[Z,amZ]$ coprime to $C/g_\lambda$.
Each such divisor $d$ occurs on at most a fraction
$1/d+O(X^{-\epsilon})$. The total probability is bounded by
$$
      Z^{-1/4}\prod_{q\le am}(1-q^{-3/4})^{-1}
                    +O(amZ X^{-\epsilon})=e^{-\Omega(\sqrt A)},
$$
since the log of the product is $O(A^{1/4})$. Take a union bound over the
$O(A)$ addresses. This error is charged once, before expanding anything.
The test still sees only its own allowed disclosures.

## 4. The total cost of active addresses

Write $w(J)=\sum_{\lambda\in J}t_j$ for a candidate set. For every $J$
with $w(J)\le 2W^2$ we have $|J|\le2W^2/\sqrt A\le2cW$. Uniformly on the
progression,
$$
 \Pr(J\subseteq\mathcal A)
       \le \exp\big(C_1|J|-\theta w(J)/(3W)\big)+e^{-W} .              \tag{7}
$$
To see this, compare just the tests in (6) at $J$ with a model of
independent uniform $q$-adic coordinates for $u$, one per prime. After
stripping the common powers any extra order at a nonunit reduced slope is
zero. Otherwise it is the order at a single root. At most $|J|$ roots are
needed per prime. In particular the active fraction is below $1/2$ and
their weighted count is $O(|J|W)=O(W^2)$.
[Scattered §3](paired-intact-scattered.md#3-a-weighted-count-of-prime-tests)
gives total variation error at most $e^{-W}$ for this marginal.
Explicitly, take the group-order constant large enough that the two group
errors there are below $e^{-3W}$. Both the largest modulus and the summed
expansion length are $\exp(O(W^2))$, below $X^{\epsilon/2}$ for small
$c$. Rounding, the discarded mass bound and the summed positive excess
give the stated precision. No simultaneous distribution theorem for all
the $Y$-parts is needed.

In the model write $V_{q,\lambda}=v_q(x_\lambda/g_\lambda)$. At every
$q>am$ at most a bounded number $C_2$ of these orders can be positive
simultaneously, since the original inputs must be multiples of $q$ and
the columns are consecutive. Therefore
$$
 q^{\sum_{\lambda\in J}V_{q,\lambda}/W}
      \le 1+\sum_{\lambda\in J}(q^{C_2 V_{q,\lambda}/W}-1).
$$
Each summand on the right has expectation at most
$$
        \frac{q^{C_2/W}-1}{q(1-q^{-1+C_2/W})}\ll\frac{\ln q}{Wq}
$$
by the geometric tail at a unit root. Multiply over primes and apply
Markov to obtain (7), with $C_1$ independent of $c$.

For any fixed $K\ge1$ and any $\eta>0$, by taking $c$ sufficiently small we have
$$
                  \sum_{w(J)\le2W^2} K^{|J|}\le e^{\eta W}.             \tag{8}
$$
Indeed put $v=b/W$ with $0<b<\eta/4$. The sum is at most
$\exp(2bW)\prod_{j>\sqrt A}(1+K e^{-v t_j})^{O(1)}$. For $v\sqrt A\ge4$,
integration gives
$$
       \sum_{j>\sqrt A}e^{-v t_j}
              \le e^{-v\sqrt A}\left(1+\frac{\sqrt A}{v\sqrt A/2-1}\right)
              \ll (1+b^{-1})e^{-b/c}W .
$$
This proves (8). Take $\eta<\min(\gamma/4,\theta/20)$ and apply (8) with
$K=2$ and $K=e^{C_1}$, choosing $c$ after $\eta$. Each
$t_j=O(\sqrt A\ln A)\le W^2$ eventually. If $w(\mathcal A)>W^2$, some
subcollection has cost in $(W^2,2W^2]$. Equations (7)–(8) and a union
bound give
$$
      \Pr(w(\mathcal A)>W^2)
       \le e^{(-\theta/3+\eta)W}+e^{(-1+\eta)W}.                     \tag{9}
$$

## 5. One estimate for each hypothetical record

For a set $I$ supply the always requested powers and the powers at $I$,
evaluating (3) there and declaring every other flag false. Keep the
original fixed reports. Let $F_I$ be the resulting test, including the
rotation and slope chosen from this hypothetical record, or the product
of the selected tests on a separated intersection. Extend the choice
functions boundedly at impossible records, preserving the restrictions on
their arguments. In particular $\xi$ depends only on $S_n$. The terminal
choices and true omissions remain unchanged. In the earlier tests of
Smooth terms only the additional intermediate terms use the hypothetical
disclosures.

After the errors of §3 the desired response is $F_{\mathcal A}$. Pointwise,
$$
    F_{\mathcal A}=\sum_J\mathbf1_{J\subseteq\mathcal A}
                    \sum_{I\subseteq J}(-1)^{|J|-|I|}F_I .             \tag{10}
$$
Indeed the coefficient of each $F_I$ is zero unless $I=\mathcal A$.
Truncate the outer sum at $w(J)\le W^2$. The error is zero off the event
of (9), and is bounded there by $1+e^{\eta W}$ by (8) and $|F_I|\le1$.
Its mean is exponentially small.

For each retained pair $I\subseteq J$ the factor
$\mathbf1_{J\subseteq\mathcal A}$ is a bounded function of the fixed
requests at $J$. This term of (10) uses only those and the always
requested addresses in addition to the original observations. The extra
count is $O(\sqrt A)$ by (5) and the bound on $|J|$. Thus §2 applies
separately with its own rotation and slope. In particular the positive
majorant step for a given record-dependent slope in
[Scattered §4](paired-intact-scattered.md#4-choosing-a-slope-after-the-observations)
is entirely inside one such estimate. The alternating signs are applied
outside it. By (8) the sum of the absolute bounds is at most
$e^{-(\gamma-\eta)W}$.

This proves (4) and the stated earlier tests. In the progression
application the auxiliary sets in §3 were chosen internally on each long
intersection. They need not be known on the four underlying progressions
when the tests are chosen. We have proved the exponential bound for the
separated product of four selected single tests. The randomization cost
$\Lambda^4$, short pieces, diagonal and exceptional-gap count are now
exactly those of Progressions §2, with $\kappa$ decreased if necessary.
In Smooth terms the same argument applies to the separated products and
to the different-mask diagonal. For the same mask the original frequency
orthogonality remains exact.

## 6. What remains in the intact comparison

At a slot using (1), the missing unsigned terms vanish for $R=1$. For
$R>1$ they sum to
$$
      V_P(x)-C_z(x)
       =\varphi(D)(S-\varphi(S))(R-1)
                        +\varphi(DS)(R-1-\varphi(R)).                 \tag{11}
$$
Indeed the first group uses $d=Def$ with $e\mid S$, $e<S$, $1<f\mid R$.
The second uses $e=S$ and $1<f<R$, $f\mid R$. Sum the totients using
pairwise coprimality of $D,S,R$. At $z=Y$ only the second group remains.
At smaller cutoffs the first can occur even for prime $R$. For example
when the part above $z$ is $pq$ with $z<p\le Y<q$ prime, the term at $Dq$
is still missing.

Both groups carry the original slot signs and weights. Their signed sum
could still cancel the retained phase modulo one against the omissions.
No strict separation for the intact comparison follows from the sublist
estimates alone.

For a precise necessary condition let $C_i$ be the pointwise reading of
(4) at frequency one with the original designated coefficient and full
reference, and put $R_i=A_i-C_i$ for its signed remainder. Then
$$
   \mathbb E_{S^+}\sup_\alpha
       \left|\mathbb E_r[e(R_i+\alpha r)\mid S^+]\right|
    \le e^{-\Omega(W)}+2\pi\mathbb E_r\|A_i-U_i\| .
$$
Here $\|\cdot\|$ is distance to the nearest integer. Replace $R_i$ by
$U_i-C_i$ using the chord bound and apply the conjugate of (4). Thus
exact agreement would require cancellation of the signed remainder even
after these disclosures.
