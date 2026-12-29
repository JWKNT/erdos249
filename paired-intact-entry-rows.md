# Prime entry at every step and every prescribed row

At the bit boundary where a prime enters the original sieve,
small signed gains in the two consecutive trials force positive
signed covariance of the intact remote odd difference with its
original reference. Both phases are used at frequency one.
The bound holds **at each fixed row** and with no report. In a
second version we may even give the whole start on any two fifths
of the rows at each start. The omission covariance is negligible.

The actual and reference readings can share a common rotation.
Thus this separates the two covariances, while leaving open the
gain after subtracting the reference in the original score.

## 1. A uniform alternative

Use [Entry Shift §1](paired-intact-entry-shift.md), with
$m=10p$, $p$ prime, $X_+=X=2^{m-1}$, $X_-=X-1$ and $B=\ln m$.
Fix any common legal strict gap $G$ with $p\nmid G$ and **any**
common legal step prime $q$. Put $\Pi_-=\prod_{\ell<p}\ell$
over primes, $h_-=2q\Pi_-$, $h_+=p h_-$. Use the central
taper at each scale. With $s=\pm$, set
$$
 \eta_{s,i}=\mathbb E_{t,r}
       \|D_{s,\infty}(t+2rh_s)-D_{s,\infty}(t+ih_s)\|,\qquad
 \eta_-=\min_{i=0,1}\eta_{-,i}.
$$
These means and all gains use the full original rows
$N_s\le r<2N_s$, $N_s=\lfloor X_s^{.8}\rfloor$.

Use $A,T_i,U,U_i^*$ of [One Sign](paired-intact-one-sign.md)
at the upper scale. In particular
$$
 A=D_{+,L}(t+2rh_+),\qquad T_i=D_{+,m}(t+ih_+)
$$
and $U,U_i^*$ are the same two readings less their respective
complete readings. For $e(x)=\exp(2\pi\mathrm i x)$ use
$$
 K_{\mathcal R}(V,W)=\mathbb E(e(V-W)\mid\mathcal R)-
   \mathbb E(e(V)\mid\mathcal R)
      \overline{\mathbb E(e(W)\mid\mathcal R)} .
$$

Use the function $C$ of [Entry Shift §3](paired-intact-entry-shift.md)
and define the explicit number
$$
 \begin{aligned}
 z(t)&=e(q(C(t+2h_-)-C(t))),\\
 D(a)&=1-\left|\mathbb E_{t\bmod p}z(t)\right|^2
             \quad(t\equiv a\bmod\Pi_-),\\
 \kappa&=\mathbb E_{a\bmod\Pi_-}D(a)\gg 1/B.                   \tag{1}
 \end{aligned}
$$
The two residue averages are uniform. The lower bound in (1)
is [Entry All §1](paired-intact-entry-all.md) at the two
coordinates $1,0$ and frequency one.

**Theorem.** At sufficiently large scales, for each $i=0,1$
at least one of the following holds.

* Both lower signed gains exceed $10^{-5}\kappa$.
* The upper signed gain at reference $i$ exceeds $10^{-5}\kappa$.
* For all the choices below, at the upper scale,
  $$
       \mathbb E\Re K_{\mathcal R}(A,T_i)>\kappa/150,\qquad
       \mathbb E|K_{\mathcal R}(U,U_i^*)|\ll 1/(mB).            \tag{2}
  $$

The first two alternatives use the bounded common weight at
each scale of [Four Advances](paired-intact-four-advances.md).
For (2) take either of the following.

1. Prescribe **any one row** $r_0$. Give no report, or give
   $\mathcal C=(t\bmod\Pi_-,\lfloor t/X^{.2}\rfloor)$. In the
   second case one may append the terminal table $\tau$ of
   One Sign §4. It lists the prime hits above $p$ through $m^6$,
   excluding $q$, at the four remote columns in slots
   $L+1,\ldots,L+\lceil10B\rceil$.
2. Use the whole uniform row law. Give $\mathcal C,r,\tau$ and
   the indicator of any event selecting at most $.4N_+$ rows
   per start. On that event one may give any additional data,
   including $t$ itself. For example one may give the entire
   literal list from One Sign §7 with width $.17 B/m$ relative
   to $\sqrt X\exp(-B^4)$. Indeed the same first moment there
   is $4\cdot.17 e^{-\gamma_E}+o(1)<.4$ at each start.

The upper bounds for the omission covariance are unconditional.

## 2. Proof

Write $Z=e(T_i)$ and
$V=\mathbb E(1-|\mathbb E(Z\mid\mathcal C)|^2)$. We have
$$
         V\ge \kappa/4-4\pi\eta_- -O(1/(mB)).                  \tag{3}
$$
Indeed for the complete reference, [Entry Shift (6)](paired-intact-entry-shift.md)
approximates its change of phase unit under $t\mapsto t+2h_-$
by $z(t)$ in mean chord within $8\pi\eta_-+O(X^{-.05})$.
Passing to the finite reference costs $O(1/(mB))$ by One Sign §2.
The mean squared chord between the translated and original
units is twice one minus twice the real part of their
mean ratio. For any complex $u$ of modulus at most one,
$2-2\Re u\ge 1-|u|^2$. Apply this to the mean of $z$ in (1)
at each old residue. Replacing the tapered start by a uniform
residue modulo $\Pi_+=p\Pi_-$ costs
$O(\Pi_+/X)$ by bounded variation and the plateau length.
The squared chord is thus at least
$\kappa-16\pi\eta_--O(1/(mB))$. Apply the translation test
in One Sign §3. The shift preserves the old residue and changes
the coarse cell on only $O(h_-/X^{.2})$ of the starts. This
proves (3), also valid with no report by Jensen.

For case 1 use One Sign §6. In fact the report without the table
permutes under $t\mapsto t+1$ except at coarse cell boundaries,
and $t\mapsto t+2uh_+$ preserves it except on a proportion
$O(\exp(B^3) h_+/X^{.2})$ for $|u|\le\lceil\exp(B^3)\rceil$.
Both errors decay by powers of $X$. For case 2 use One Sign §7.
Thus in both cases with $\rho=\exp(-1/(8\ln2))$,
$$
  \mathbb E\Re K_{\mathcal R}(A,T_i)
       \ge (\rho-.8-o(1))V-(32\pi+o(1))\eta_{+,i}
                           -m^{-1+o(1)}.                        \tag{4}
$$
If both gain alternatives fail, Four Advances gives
$\eta_-,\eta_{+,i}\le 10^{-5}\kappa$ since the boundary cost
is negligible. Now
$(\rho-.8)(.25-4\pi\cdot10^{-5})-32\pi\cdot10^{-5}>.0077$.
This proves (2), with its unconditional upper bound supplied by
One Sign §2.

## 3. Conditioning on each old residue

There is also a pointwise version. Restrict all start means
at both scales to $t\equiv a\bmod\Pi_-$, renormalizing each
taper. Denote the resulting discrepancies by
$\eta_-(a),\eta_{+,i}(a)$ and let $V(a)$ use this law. Keep the
report $\mathcal C$ in case 1, optionally with the table.
Then (3) and (4) still hold for **every** $a$, with $D(a)$
in place of $\kappa$ and all quantities conditional on $a$.
So does the omission bound. In particular if
$D(a)\ge B^{-2}$ and
$$
       \eta_-(a),\eta_{+,i}(a)\le10^{-5}D(a)
$$
then the signed covariance exceeds $D(a)/150$ in both cases.
By Entry All §1, $D(a)\ge B^{-1-o(1)}$ simultaneously for all
common legal primes outside a single set of old residues of proportion at most $\exp(-B^5)$.

Here are the details, since on this progression the unit-shift
doubling argument of One Sign §5 does not directly apply.
All translations used for (3) are multiples of $\Pi_-$.
Shifts of size $O(N_+h_+)$ still cost $O(X^{-.05})$ in total
variation by unimodality on the progression, whose plateau
has $\asymp X/\Pi_-$ points. The comparison of the two scales'
tapers has the same cost there. The residue modulo $p$ is
uniform up to $O(p\Pi_-/X)$ by interval counting. A shift by
$s$ preserving the residue costs $O((|s|+\Pi_-)/X^{.2})$
in probability of changing the coarse cell. The reference
tail estimate still holds by the same first moment over each
prime $\ell>p$ using density
$1/\ell+O(\Pi_-/X)$. Thus (3) holds as stated.

For (4) at fixed row, the overlap and translation estimates in
One Sign §6 apply unchanged. It remains to replace the use of
One Sign (6) when applying the short Poisson mean. For the
uniform row law in case 2 the same replacement is required
when estimating the first term of the final signed identity
in One Sign §7.

In either case take any interval $J$ of rows of length
$\ge\exp(B^3)$ and put $a_J(t)=\mathbb E_{r\in J}e(U)$.
Uniformly in $t$ there is a function of the retained report
satisfying
$$
    a_J(t)=b_J(\mathcal C(t))+O(m^{-1+o(1)}),
       \qquad b_J=\rho+o(1).                                    \tag{5}
$$
Indeed use the linearized model of One Sign §1, freezing
the size factors in the coarse cell and replacing the smooth
product through $p$ by the one through the old primes. The latter
change costs at most $1/p$ in the product. Its mean cost in
turns is at most
$$
    O\left(\frac{X 2^{-L}}p
            \sum_{p<\ell\le m^6,\ \ell\ne q}
                 \frac1\ell\left(\frac1\ell+\frac1{|J|}\right)\right)
                          \le m^{-1+o(1)} .
$$
The other approximation costs in One Sign §1 are unchanged
with $|J|$ in place of $N$. Thus the model unit $W$ read from
$\mathcal C,\tau$ has mean chord error at most $m^{-1+o(1)}$
at each start on these rows. The table law over $J$ is
independent of $t$ up to the error of One Sign §6. Take $b_J$
to be the mean of $W$ under the independent residue law and
use Poisson to get (5).

Consequently with $M_0=\mathbb E(Z\mid\mathcal C)$,
$$
 \mathbb E_t a_J(t)(1-Z\overline{M_0})
    =\mathbb E_t b_J(\mathcal C)(1-|M_0|^2)+O(m^{-1+o(1)})
    =\rho V(a)+O(o(1)V(a)+m^{-1+o(1)}).
$$
This is exactly the required replacement in both proofs.
The table test in One Sign §6 and the conditional variance
computation of §7 do not use the unit shift. This proves (4)
under the stated conditioning.
