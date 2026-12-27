# A full proper-divisor input after disclosing totient digits

Consider a true remote input $z$ in any column and any slot
$.001m\le n\le .04m$ of the [original trial](paired-disjoint.md).
We prove cancellation of the full proper-divisor term even
after disclosing almost all of the low $n$ bits of the totient
at that same input. A second version discloses almost half the
bits of **both** the totient and the row number. Both allow
observations of many other inputs, including the data needed for
the actual omitted angle.

## 1. Results

Use the notation and row distribution of
[the rank estimate](paired-intact-slot-rank.md). Thus
$$
 z=z_*+d_0r,\quad N\le r<2N,\quad
 g=(z_*,d_0),\quad H=d_0/g,\quad W=z/g=x+Hr,\quad
 C=g F_P(g),\qquad V(z)=CW-\chi(g)-\varphi(z).
$$
Let $l$ be any nonzero integer with $n'=n-v_2(l)\ge .0009m$.
Only its residue modulo $2^n$ matters. Fix $0<\eta\le .0002$.
Take $J=\lfloor c\sqrt m\rfloor$ with $c>0$ sufficiently small
in terms of $\eta$. Let $\mathcal O$ record, at up to $100J$
prescribed integer affine forms of the row $r$, the valuations
at all **odd** primes $p\le2^J$, capped at
$1+\lfloor\log_p 2^J\rfloor$. Write $[a]_b=a\bmod 2^b$.

**Theorem.** At every physical start, every legal gap and step,
either of the records
$$
 \begin{aligned}
 \mathcal R_1&=(\mathcal O,[\varphi(z)]_{b_1}),
                          &b_1&=\lfloor n'-\eta m\rfloor,\\
 \mathcal R_2&=(\mathcal O,[\varphi(z)]_{b_2},[r]_{b_2}),
                          &b_2&=\lfloor(n'-\eta m)/2\rfloor
 \end{aligned}
$$
satisfies, uniformly,
$$
  \boxed{\displaystyle
  \mathbb E\left|\mathbb E\left[
      e(l V(z)/2^n)\mid \mathcal R_i\right]\right|=o_\eta(1).}    \tag{1}
$$
Here $e(y)=\exp(2\pi\mathrm i y)$. In particular $\mathcal R_2$
gives $[V(z)]_{b_2}$ too. To use one common record for every
fixed harmonic, take the displayed lengths at $l=1$ and use
$\eta/2$ in the proof.

For example, take the incoming labels at slots $L+1$ through
$L+2J$ in all four remote columns. Then **either** record predicts
the true omission in turns to error $o(2^{-J/4})$ by
[the tail calculation in §7](paired-intact-slot-rank.md#7-preserving-the-spectral-estimate).
The status of the prime 2 is fixed at each label. With
$\mathcal R_2$ one may include the first $20J$ labels in all
four columns as well, and so evaluate their entire low-divisor
contribution through $2^J$, with the tail past those labels
negligible. All assertions are for the $N$ genuine rows.
The small quantity in (1) is an average over the disclosed
data, with no uniform assertion on rare observed values.

## 2. Reduction to two types of factorization

We give the changes to the [rank proof](paired-intact-slot-rank.md).
Dualize (1) against any multiplier of modulus at most one
on the indicated record. Replace $l$ by its odd part $l_0$
and $n$ by $n'$ in the exponent. Use the exclusions in §§2–5
of that proof before any approximation, with the same order of
limits for the small prime cutoff, number of colors and box width.
They cost the same bounds for a bounded test. In particular, for
$$
 W=uv,\quad (gu,v)=1,\quad A_u=\varphi(gu),\quad B_v=\varphi(v)
$$
in the retained factorizations,
$$
 \varphi(z)=A_u B_v,\quad
 v_2(A_u)\ge v_2(C)+D_*,\quad D_*=\lfloor1.48\ln m\rfloor .
$$

Use the odd record truncation of §6 of the rank proof with
complexity $T=X^{\eta/40}$ and sufficiently small $c$.

* The positive error majorant there is independent of any extra
  parameters of the multiplier. Before Fourier inversion the
  expansion uses residue indicators times functions of those
  parameters of total supremum norm at most $T$, with odd
  moduli at most $T$.
* On any interval of length $P_0$ the sum of the positive
  errors is at most $P_0 e^{-\Omega(J)}+O(T)$ by rounding.
  In independent uniform prime residues the approximation has
  $L^2$ norm at most $1+o(1)$ for each choice of parameters.
  This works also for new affine forms, first removing all
  levels forced by the two coefficients of each form.

## 3. Rows with a very large prime

Take $.0009m\le n'\le .04m$ and fixed $0<\eta\le .0002$.
Use the notation and exclusions of
[the rank proof §§2–3](paired-intact-slot-rank.md#2-factorization-and-typical-powers-of-two).
Suppose
$$
              p=P^+(W)>X^{.735}/g^3,\qquad u=W/p .
$$
Discard also $2^{\lfloor D_*/2\rfloor}\mid W$ at cost $o(1)$
by the reduced progression. Fix $u$. The restrictions on $p$
are an interval in $[Y,5Y]$ of length $O(\tau Y)$, including
$p>P^+(u)$, and the class $p\equiv x/u\bmod H$, where
$$
      Y=X/(gu)\gg X^{.735}/g^3,\qquad
      R=\tau Y/H=N/u\gg X^{.535}/g^2 .
$$
Since $\varphi(z)=\varphi(gu)(p-1)$, the original phase up to
a constant is $e(l_0 D_u p/2^{n'})$, $D_u=Cu-\varphi(gu)$.
By the retained event $M(u)\ge D_*$ and (5) of the rank proof,
$v_2(D_u)=v_2(Cu)=o(m)$. As $l_0$ is odd, the step frequency
$l_0 D_u H/2^{n'}$ has reduced denominator
$$
                      Q=2^{n'-v_2(D_u H)}=2^{n'-o(m)} .
$$

Apply [the rank proof §6](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
to the odd record with $T=X^{\eta/40}$, taking $c$ sufficiently
small. Treat the disclosed dyadic data as a parameter. The same
positive majorant works for every parameter, so the mean error
on the actual rows is $o(1)$, charged once before summing over
$u$. In the retained expansion we may write each term as
$e(\alpha r)$ times a function of the dyadic parameter, with
$\operatorname{den}(\alpha)$ odd and at most $T$. The sum of
the **supremum norms** of these functions is at most $T$.
Indeed the mixed differences, residue choices and Fourier
expansions there use common indices and the same bounds uniformly
in the parameter.

Write $p=p_0+Hj$ on the class. Both $\varphi(gu)(p-1)$ and
$r=(up-x)/H$ are integral affine functions of $j$. Thus a
coefficient function with supremum norm one is periodic in
$j$ of period $D=2^{\lfloor n'-\eta m\rfloor}$ for the single
disclosure, or $D=2^{\lfloor(n'-\eta m)/2\rfloor}$ for both.
By Parseval its Fourier coefficient sum is at most
$\sqrt D\le 2^{(n'-\eta m)/2}$. The new phase is
$e(\beta p)$ up to a constant with
$$
             \theta=\beta H=l_0D_uH/2^{n'}+\alpha u+b/D .
$$
For large scales $D\mid Q/2$. Hence $q=\operatorname{den}(\theta)$
is a multiple of $Q$ and $q\le QT\ll X^{.040005}$.

We claim that uniformly for these frequencies the prime sum
over the indicated interval and class is
$\ll m^{O(1)} R/\sqrt Q$. Use the Vaughan identity of
[the rank proof §3](paired-intact-slot-rank.md#3-a-single-very-large-prime)
with $U=\lfloor X^{.245}/g\rfloor$. The short term is absent.
For the first two terms the initial product $d\le U^2$ is a
unit modulo $H$. The remaining progression sum costs
$$
                  \ll\min(R/d+1,\|\theta d\|^{-1})
$$
apart from logarithmic factors by partial summation, taking
the reciprocal as infinite at integers. Multiples of $q$
cost $O(mR/Q+U^2/q)$ in total. For the others each block of
$q$ consecutive indices costs $O(q\log(2q))$ by permutation
of residues. The resulting $O(m(U^2+q))$ is $O(mR/Q)$ since
$U^2/R\ll X^{-.045}$ and $qQ\ll R$.

In the last term take dyadic boxes $a\asymp A$, $b\asymp B'$
with $a,b>U$, $AB'\asymp Y$. Put $T_A=\tau A/H$ and
$T_B=\tau B'/H$, both $\gg X^{.045}$. After Cauchy in $a$,
for each $b$ the other index is $b'=b+Hk$, $|k|\ll T_B$.
The inner sum in $a$ is on one progression in an interval of
length $O(\tau A)$. Summing its absolute bound over $k$ gives
$$
 \sum_{|k|\ll T_B}\min(T_A,\|H\theta k\|^{-1})
 \ll (1+T_B/q')(T_A+q'\log(2q'))
 \ll T_A T_B/Q ,
$$
where $q'=q/(q,H)\ge Q/8$ and $q'\le q$. This uses the same
complete-block estimate including the zero residue. Thus the
squared box sum is $\ll m^2 AB'T_A T_B/Q\ll m^2 R^2/Q$.
Prime powers cost $O(m^2\sqrt Y)$, negligible since
$\sqrt Y/R\ll X^{-.1675}g^{1/2}$. Partial summation gives
the claim.

Finally $\sum_u R\ll mN$. Including both Fourier costs, the
normalized retained contribution is at most
$$
        m^{O(1)} T\,2^{(n'-\eta m)/2} Q^{-1/2}
                       \le X^{-19\eta/40+o(1)}=o(1).
$$

## 4. The remaining boxes with the longer totient residue

Use the separated boxes in §§4–5 of the rank proof. Their
progressions have the form $u=a+Hi$, $v=b+Hj$, with $ab\equiv x$
modulo $H$. Write $T_1,T_2$ for the two length bounds, both
$\gg X^{.05}$ with the box parameters fixed. Up to row and
column factors the affine exponential is $e(c'ij/q)$ where
$$
          q=2^{n'-v_2(CH^2)},\qquad c'\text{ odd}.
$$
Group the allowed $i$ by $A_u\bmod 2^{n'}$. There are at most
$$
         2^{n'-v_2(C)-D_*}\le 64 q\,2^{-D_*}                  \tag{2}
$$
groups. In each group the totient exponential is a column
factor. So is the whole residue of $\varphi(z)$ modulo $2^{n'}$.
We may supply **all** of this residue in this part of the proof.

For each column $j$ separately, truncate the odd record in
the variable $i$ using
$$
       r(i,j)=(ab-x)/H+bi+aj+Hij.
$$
Its error majorant is independent of the row group. Thus it
can be summed over the whole rectangle just once, before
using any group estimates. The total error per box and
progression pair is $O(T_2(T_1 e^{-\Omega(J)}+T))$.
For a fixed group the matrix, stripped of row and column
factors, now has columns
$$
        \sum_\beta c_{\beta,j} e((c'j/q+\beta)i),
           \qquad \sum_\beta |c_{\beta,j}|^2\le 1+o(1).
$$
The last bound is Parseval in the independent prime residues
using §2. Each $\beta$ has odd denominator at most $T$.
Different $j\bmod q$ therefore have disjoint frequency sets.
All distinct frequencies are separated by $1/(qT^2)$ or more.

The coefficient matrix mapping column weights to frequency
weights has squared norm $O(T_2/q)$. Indeed on each residue
class of $j$ its squared Hilbert–Schmidt norm is at most
$(1+o(1))$ times the number of columns there. Evaluation on
the $i$ interval has squared norm
$O(T_1+qT^2\ln(2qT))=O(T_1)$ by the geometric sum bound on
Gram row sums in §7 of the rank proof. Thus the operator norm is
$$
                          O(\sqrt{T_1T_2/q}).                 \tag{3}
$$
The estimates use the full intervals and so hold upon restriction
to the allowed subsets.

Let $E$ be the actual number of retained pairs in this cell
of the box, including the fixed progression classes and color
pattern. In one group containing $E'$ such pairs, the sum has
modulus $O(\sqrt{T_1 T_2 E'/q})$ by (3), since the two sets
of indices form a rectangle. By Cauchy over (2) the cell
therefore costs
$$
                        O(2^{-D_*/2}\sqrt{T_1 T_2 E}).         \tag{4}
$$

## 5. Two simultaneous residues

For $\mathcal R_2$ put $D=2^{b_2}$. Group rows and columns
by their respective $A_u,B_v$ modulo $D$. The number of pairs
of groups is at most $D^2/2^{v_2(C)+D_*}$ because
$b_2>v_2(C)+D_*$ eventually. On each group pair the disclosed
totient residue is constant. Truncate in the original variable
$r$ as in §§6–7 of the rank proof, paying the error once on
the retained rows. Its majorant is uniform in both residues.
The operator estimate (3) holds on each pair by §7 there,
since $D^2\mid q$ and $qT^2\ln(2qT)=o(\min(T_1,T_2))$.
In detail, on the finite groups the translation $i\mapsto i+q/D$
keeps $i\bmod D$ fixed and supplies distinct characters for
$j\bmod D$. Orthogonality permits the arbitrary dependence on
$r\bmod D$ without changing the bound.

Write $A_u=A_0+D a_u$, $B_v=B_0+D b_v$. Up to row and
column rotations the remaining totient matrix is
$$
                 e(-l_0 a_u b_v D^2/2^{n'}).
$$
Its rank is at most $2^{n'}/D^2$ by grouping equal residues
of $a_u$ modulo that integer. Its squared Frobenius norm is
the number of retained pairs in the group pair. Applying (3)
times the square root of the rank times the Frobenius norm,
then Cauchy over group pairs, gives (4) again. Indeed the
number of group pairs times the rank is at most the bound (2).

For both records sum (4) over cells. Uniqueness gives
$\sum E\le N$. Also $\sum T_1T_2\ll mN$ with the auxiliary
parameters fixed. There are $O(m/(\xi\tau))$ boxes,
at most $H$ class pairs per box and boundedly many color
patterns. The length parameters satisfy
$HT_1 T_2\ll \xi\tau N$ as in §5 of the rank proof.
This count also makes the approximation errors in §4 above
$o(N)$. Cauchy gives a normalized retained bound
$$
              O(\sqrt m\,2^{-D_*/2})=o(1)
$$
since $.74\ln 2>1/2$. Taking the outer limits for the
exclusions as there proves (1).

## 6. A test on the rest of the actual list

For either reference write $A$ for the finite turn, $Y$ for
the complete one and $U=A-Y$ for the
[true omission](paired-intact-point.md). Include the incoming
labels from §1 in the record, use its lengths at $l=1$, and
write $V_n=\pm 2^{-n}V(z)$ with the actual sign. Put
$$
         H_*(Z)=\mathbb E\left|\mathbb E[e(Z)\mid\mathcal R_i]\right|.
$$
If **either** original modulus is at least $.832$, then
$$
               \max\{H_*(A-V_n),H_*(Y-V_n)\}<.4193             \tag{5}
$$
at all sufficiently large scales. Even a rotation chosen using
the disclosed digits and prime records is allowed after
deleting any one of the indicated addresses. All other entries
of the actual comparison stay intact.

Indeed $U$ is known to $o(1)$, so $H_*(A)=H_*(Y)+o(1)$, also
after deletion. Apply the triangle inequality after separate
record-dependent rotations attaining the two conditional
moduli for $A$ and $A-V_n$. For $s=1.31$ we obtain
$$
       s H_*(A)+H_*(A-V_n)\le \int_0^1|s+e(x)|\,dx +o(1).
$$
The integral follows by uniform trigonometric approximation
and (1) at each fixed nonzero harmonic, since the difference
of rotations is also a record function. Now use
[the numerical bound in the shell estimate](paired-intact-shell.md#3-a-common-budget-including-the-uncut-trial).
If the complete readings are integral on all rows, (1) even
makes both quantities in (5) tend to zero. Neither (1) nor
(5) excludes this possibility for the original comparison.
