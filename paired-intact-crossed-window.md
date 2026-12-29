# A Haar law at a prescribed prime product

Use [Crossed Steps §§1–4](paired-intact-crossed-steps.md).
We hold both the step prime $p_*$ and the cofactor
prime $q$ fixed. For all but a vanishing fraction of the
large primes $d$, a small discrepancy on the lower trial
forces each individual upper reading to have vanishing
first harmonic across its short window of depths. This
holds even against predictors using the lower residue.
The upper omission retains first harmonic $\rho$ for a
remote reading, and one for a reference.

## 1. Statement

As there, $m=10p$, $X=2^{m-1}$, $X_+=X$, $X_-=X-1$,
$B=\ln m$, $R=B^{6/5}$ and $p\nmid G$. Sample $d$ prime
with $qd\in I=[2.557X,2.633X]$ and use $x=qd-j$.
Write $\langle\cdot\rangle$ for the average on the same
set $J$ as there, namely the integers
$1\le j\le L=\min(L_+,L_-)$ with $T(x)=1$, where
$$
   T(v)=\mathbf1_{\{\exists u\in\mathcal K:
              v+\sigma+u\text{ odd and divisible by }p\}},
   \qquad
   \mathcal K=[\log_2(2\Pi_-)-2R,\log_2(2\Pi_-)-R]\cap\mathbb Z .
$$
Use the side $\sigma$ chosen in Crossed Steps §3.
Thus $J$ consists of a bounded number of intervals with
total size $\asymp R$.

Put $H_s=2h_s$, $N_s=\lfloor X_s^{.8}\rfloor$ and
$S=\lfloor N_-/10\rfloor H_-$. A predictor $P(x)$ is
an arbitrary function of $(\lfloor x/S\rfloor,x\bmod H_-)$
of modulus at most one, fixed before sampling $d$.
For either original cutoff $k=L_+,m$, use
$$
   z=x+a h_+,\qquad |a|\le 5N_+,\qquad
   F=e(D_{+,k}(z)),\qquad W=e(D_{+,k}(z)-D_{+,\infty}(z))
$$
with a prescribed integer $a$. Take
$\eta_-=\min_i\eta_{-,i}$ from
[Entry Rows §1](paired-intact-entry-rows.md) for this
step prime, using the whole lower trial and its central taper.

**Theorem.** For fixed integers $l\ne0$ and $b$,
uniformly in the indicated parameters,
$$
   \boxed{\displaystyle
    \mathbb E_d\left|\langle P(x)F^l W^b\rangle\right|
                           \ll_l m^2\eta_-+o(1).}              \tag{1}
$$
Unconditionally for each fixed $b\ne0$,
$$
    \mathbb E_d\left|\langle W^b\rangle-\rho_k\right|=o(1),
    \qquad
    \rho_{L_+}=\exp(-1/(8\ln2)),\qquad \rho_m=1.               \tag{2}
$$
In particular if $m^2\eta_-=o(1)$ then the empirical
law of $(F,W)$ converges in probability to the product
of Haar measure and $\rho_k\delta_1+(1-\rho_k)\mathrm{Haar}$.

This includes $a=0$ for the remote and $a=i-2r$ for
either reference at its original start $x-2rh_+$ and
any prescribed row $r$. The law concerns one such
reading at a time. A common rotation may cancel in
the original signed subtraction. If $m^2\eta_-$
stays bounded below, [Four Advances](paired-intact-four-advances.md)
gives both lower weighted signed gains $\gg m^{-2}$
since the boundary costs decay by powers of $X$.

## 2. Removing a predictor of the old residues

For $C$ in Crossed Steps §2 and each fixed integer $l\ne0$,
we first prove
$$
 \mathbb E_{v_0\bmod H_-}
 \left|\mathbb E_{v\bmod H_+:\ v\equiv v_0\bmod H_-,\ T(v)=1}
                       e(l p_* C(v))\right|=o(1).              \tag{3}
$$
Here both residue averages are uniform. Only $\Pi_-$
is needed in the outer average and $\Pi_+$ in the inner
one since $C$ is $\Pi_+$-periodic and
$(H_-,\Pi_+)=\Pi_-$. For each old residue the possible
new residues correspond bijectively to $u\in\mathcal K$
of the required parity.

Square away the modulus by Cauchy. This pairs two
independent $u,u'$ of the given parity at the same old
residue. Averaging over parity is equivalent, up to
$O(1/R)$ in total variation, to taking uniform pairs
$u,u'\in\mathcal K$ with $u\equiv u'\pmod2$ and the
corresponding parity of $v$, since each parity has
$R/2+O(1)$ choices.

Write $y=v+\sigma+u$. This target is odd, with
independent uniform residues modulo the odd old
primes. For the second list the target has the old
residues of $y+d'$ with $d'=u'-u$. Truncate both
series at $m$ with exponentially small error.

Use $\mathcal W$ of Crossed Steps §3. For each $d'$
remove primes which could hit both the first target
and any label in the second list. The possible relative
indices $n'-u'$ belong to a fixed set of bounded size
by the congruences at $p$. Thus each prime $w$ and
relative label exclude at most one $d'$ since
$|d'|\le R<w/2$. Each such value has probability
$O(1/R)$. The expected removed reciprocal mass is
$O((\ln B)/R)=o(1)$, so except for $o(1)$ of the
mass of $d'$ the retained sum is $\asymp\ln B$.

For each remaining $d'$ the conditional $u$ is
uniform on the interval where $u,u+d'\in\mathcal K$.
Partition it into $O(1)$ intervals on which all
relative indices in both lists are fixed. Choose a
retained prime with weights proportional to $1/w$
and set its residue to hit $y$. This changes the
law by $o(1)$ in total variation, as in Crossed
Steps §4. Indeed the new density is the number of
hits divided by its mean, and the variance of the
number of hits is at most that mean.

The chosen prime originally misses both lists except
with probability $o(1)$, and after the change it
misses the entire second list. Its effect on the first
is at the target and possibly a later companion,
since here only the unshifted list of Crossed Steps
is used and $p\nmid G$. Thus at fixed old residues
of $y$ and on each partition interval the character
of the difference gains a factor $e(D_*2^{-u}/w)$,
with $D_*$ independent of $u,w$ and with the bounds
of Crossed Steps §4. In particular the estimate
there for (6) applies since the target is odd, now
with probability $1/\ell$ of any label hit at an
odd old prime $\ell$. Use its Cauchy argument and
(7) there, with $1/w$ in place of $1/(w-1)$, a
change of total weight $o(1)$. This gives $o(1)$
on each interval for the sum normalized by $R$.
Sum over $O(R)$ differences using the original joint
weight $O(R^{-2})$ per pair. This proves (3).

## 3. Averaging across depths

We deduce that
$$
    \mathbb E_d\left|
       \langle P(x)e(l p_* C(x))\rangle\right|=o(1).            \tag{4}
$$
Group $qd$ in blocks of length $S$. Discarding the
$O(m)$ sites nearest each boundary costs $o(1)$
even by counting integers, so $x$ is in the same block.
In bounding the absolute mean, extend end blocks
to full length and use the predictor of the given
block throughout.

Brun–Titchmarsh bounds the number of primes $d$ per
unit class of $qd\bmod H_+$ in a block by
$O(S/(qm\varphi(H_+)))$, since $(q,H_+)=1$ and
$S/(q H_+)=X^{.8+o(1)}$. Thus it suffices to prove
$$
     \mathbb E_{n\bmod H_+}^{\rm units}
       \left|\frac1R\sum_{j=1}^L T(n-j)Z(n-j)\right|=o(1),
     \qquad Z(v)=P(v)e(l p_* C(v)),
$$
where $P$ now depends on $v\bmod H_-$ alone.

Replace $Z(v)$ inside the sum by the average of
$Z(v+r)$ over $1\le r\le D$ for fixed $D$. This costs
$O(D/R)$ since the selected indices form a bounded
number of intervals. By Cauchy, the squared mean is
bounded by a constant times the average with weight
$T/R$ of the squared modulus of this inner average.
The diagonal costs $O(1/D)$. Each off-diagonal
$r\ne r'$ gives
$$
 \frac L R\mathbb E_{v\bmod H_+}
    T(v) Z(v+r)\overline{Z(v+r')}\,
    \frac{\#\{1\le j\le L:(v+j,H_+)=1\}}
                             {L\varphi(H_+)/H_+}.              \tag{5}
$$

The last fraction differs from one by $o(1)$ in
mean absolute value even given $v\bmod 2p$. Indeed
after restricting to the prescribed parity, deletion
of the $O(1)$ positions forbidden by $p$ costs
$O(B/L)$ by Mertens. On the resulting parity progression
before these deletions, of length $M=L/2+O(1)$, the
test at odd primes $w\mid H_-$ divided by its density
has mean one. In the second moment of its average the
diagonal costs $O(B/M)$ and two positions at distance
$2a$ have joint normalized mean
$$
  \prod_{w}\left(1-\frac1{(w-1)^2}\right)
  \prod_{w\mid a}\left(1+\frac1{w-2}\right)
$$
over those primes. Expanding the last product,
a divisor $b$ requires $b\mid a$, at frequency
at most $1/b$ among all ordered pairs of positions
including the diagonal in the denominator and
excluding it from the numerator. Summing gives
an upper bound one for the off-diagonal by the
Euler product. This proves the assertion.

Since $\mathbb E T=O(R/m)$ and $T$ is fixed modulo
$2p$, the resulting error in (5) is $o(1)$.
Now $C(v+1)=2C(v)$ modulo one because the coefficients
before the dyadic weights are integral. Apply (3)
with frequency $l(2^r-2^{r'})$, using that the
two predictors depend only on the old residue and
$T$ has probability $O(R/m)$ there. This gives
$o(1)$ for each off-diagonal. Let $D$ tend to infinity
after the scale limit to obtain (4).

## 4. Inserting the actual omission

For each fixed integer $b\ne0$ the argument for
[Crossed Steps (8)](paired-intact-crossed-steps.md)
gives, for any coefficients $c_j$ of modulus at most
one fixed on each block of $qd$ and residue of
$d\bmod H_+$,
$$
          \mathbb E_d
          |\langle c_j(W^b-\rho_k)\rangle|=o(1).              \tag{6}
$$
For $k=m$ the uniform tail estimate there suffices.
For $k=L_+$ the translation $a h_+=o(X)$ may have
either sign. All hit bounds in §5 there are unchanged,
as are differences of labels, and $S<X^{.95}$ so
freezing costs no more. At a fixed block and residue
the set $J$ is fixed. Multiplying the centered summands
by $c_j$ leaves the resampling estimate (10) there
unchanged, giving model variance $O(B/R)$.
There are $\asymp S/(q H_+)\gg X^{.79}$ integer
values of $d$ per full block and residue. Omit
$p_*$ also from the sieve square since it divides
$H_+$ and exceeds the tested prime band. The sieve
mean remains $O(B/m)$, and the rounding exponent
$-.68$ there may be replaced by $-.67$. Thus the
same variance transfer proves (6), including (2)
at $c_j=1$. In particular we can insert any fixed
power of $W$ in (4) by taking
$c_j=P(x)e(l p_* C(x))$ away from block boundaries.

## 5. Projecting the lower contribution

Write $f=D_{-,\infty}$ and $g(y)=\sum_{c=0}^{p-1}f(y+c h_-)$.
Crossed Steps §2 and telescoping give
$$
         F=W\,e(g(z)+p_* C(x)),
$$
since $C$ has period $\Pi_+$. We project $e(lg(z))$
onto a predictor of $x$ by averaging it over the cell
of $x$. For $|u|\le N_-/5$ we have
$$
   \frac1X\sum_{v\in I'}\|f(v+uH_-)-f(v)\|
       \ll \eta_-+X^{-.05},                                  \tag{7}
$$
where $I'$ enlarges $I$ by $O(N_+h_+)$ on each side
and $\|\cdot\|$ denotes distance to an integer.
Indeed average over rows $r$ for which $r,r+u$ both
belong to the lower trial. At start $v-rH_-$ compare
both complete remote readings to the same complete
reference with smaller discrepancy. The rows available
number $\gg N_-$, and their restricted sum of errors
is bounded by the whole sum. Replacing $I'$ after
translation by the lower plateau costs $O(X^{-.05})$
by $N_+h_+=X^{.94427\ldots+o(1)}$, and the plateau
sum is bounded by the tapered one.

Each site $x$ has sampling probability
$O(m^2 T(x)/(RX))$, since $q>L$ makes $j$ unique
modulo $q$, there are $\asymp X/(qm)$ primes $d$,
and $|J|\asymp R$. For every integer $v$ we have
$$
          \sum_{c=0}^{p-1}T(v-a h_+-c h_-)\ll R
$$
since $p\nmid h_-$. Thus for each allowable $u$,
changing variables to $v=z+c h_-$ gives
$$
 \mathbb E_d\langle\|g(z+uH_-)-g(z)\|\rangle
 \ll\frac{m^2}X\sum_{v\in I'}\|f(v+uH_-)-f(v)\|
 \ll m^2(\eta_-+X^{-.05}).
$$
All comparisons in a cell use these shifts, and
their total number is at most a constant times the
number of sites per cell. The projection therefore
costs $O_l(m^2\eta_-)+o(1)$ in mean chord. Multiply
the resulting predictor by $P$ and apply (4) with
$W^{l+b}$ inserted as in §4. This proves (1).

## 6. Removing overlaps of translated prime products

In (1) one can improve $m^2\eta_-$ to
$m^2\eta_-/R$. Thus the Haar law holds whenever
$m^2\eta_-=o(R)$.

Call $x$ isolated if there is no second sample site
$x'=q d'-j'$ with $x'-x=b h_-$, $0<|b|<p$.
We claim that the probability of a nonisolated
sample is $O(R B^2/m)=o(1)$.
Indeed $T(x)=T(x')=1$ requires
$b h_-\equiv u-u'\pmod p$ with $u,u'\in\mathcal K$.
Thus there are $O(R)$ possible $b$. For each $b,j$
at most one $j'$ is possible since $q>L$, and then
$$
            d'=d+\Delta,\qquad
            \Delta=(b h_- +j'-j)/q\ne0 .
$$
There are $O(R)$ classes of $d\bmod 2p$ allowed
by $T(x)$. In each class primality of the two
arguments excludes two roots modulo every odd prime
$\ell\le X^\alpha$ not dividing $p\Delta$, for
small fixed $\alpha>0$.

The two-root sieve of
[Odd Valuations §1.1](odd-valuations.md) with all these
primes bounds the number in one class by
$$
   \ll \frac{X}{qpm^2}
       \prod_{\substack{\ell\mid\Delta\\\ell>2}}
                 (1-2/\ell)^{-1}
   \ll \frac{X B^2}{qpm^2} .
$$
Here $\ell$ runs over primes. Apply the sieve at
scale $X/m$ since $d\in[X/m,2X/m]$, shrinking
$\alpha$ if needed. The rounding term is negligible,
and Mertens bounds the product through $m$ by
$O(B^2)$. Primes above $m$ contribute a bounded
factor by $\ln|\Delta|=O(m)$. Summing over the
$O(R^2m)$ choices of $b,j$ and residue class, then
using probability $O(qm/(RX))$ per sample, proves
the claim.

Discard the nonisolated sites in the projection error
of §5, before applying the triangle inequality to the
$p$ terms of $g$. This costs $o(1)$ since the units
are bounded. For each $v$ at most one site
$v-a h_+-c h_-$, $0\le c<p$, can now contribute.
Using one in place of $O(R)$ in the last estimate
of §5 proves the improvement.
