# A joint gain test on every consecutive prefix near the cutoff

The last $C\sqrt{\ln m}$ changes of the actual prefix admit a
simultaneous test. Center each change using a real scalar and
measure its largest row Fourier energies. Their **sum** gives
a lower bound for the weighted signed gains at frequency one.
We have no positive lower bound for this sum on the actual lists.

## 1. Statement

Use [Critical Spectrum §1](paired-intact-critical-spectrum.md)
at any original start $t$, strict gap $G$ and legal step $h$.
Keep all rows, the odd pairing and both references. Put
$B=\ln m$, $x=t+2hr$, $e(y)=\exp(2\pi\mathrm i y)$ and
$$
 F_u=e(D_{L-u}(x)),\qquad z=e(D_\infty(x)),\qquad
 \mathcal L_S(f)^2=\max_{|E|\le S}\sum_{s\in E}
          |\mathbb E_r f(r)e(-sr/N)|^2 .
$$
Fix $C>0$, $0<\delta<1$, and take
$K=\lfloor C\sqrt B\rfloor$, $S=\lfloor m^{1-\delta}\rfloor$.
For $1\le u\le K$ put
$$
      q_u=\exp\left(-\frac{\sqrt B+4(u-1)\ln2}{B}\right),
 \qquad
      \mathcal D(t)=\sum_{u=1}^K
        \frac{\mathcal L_S(F_u-q_u F_{u-1})^2}{1-q_u^2}.
$$
The frequency sets may be chosen independently at every slot.
Uniformly in the trial,
$$
 \boxed{\displaystyle
      \max\{\mathcal L_S(F_0)^2,\mathcal L_S(z)^2\}
                              +\mathcal D(t)\le1+o(1).}          \tag{1}
$$

For the original signed gains $g_i$, let $[\,\cdot\,]$ denote
uniform scan average and $\langle\cdot\rangle$ the normalized
central tapered average. Use $\langle\cdot\rangle_\omega$
with the common finite weight of
[Cosine Loss](paired-intact-cosine-loss.md). Then
$$
 \boxed{\displaystyle
   [g_i]\ge\rho-1+[\mathcal D]-o(1)\quad (i=0,1),\qquad
   \left\langle\frac{g_0+g_1}2\right\rangle_\omega
                     \ge .48455\langle\mathcal D\rangle-o(1).} \tag{2}
$$
Here $\rho=\exp(-1/(8\ln2))$. Under exact agreement $z$
is constant on the rows, so $\mathcal D(t)=o(1)$ uniformly.

## 2. Pairings with sparse Fourier tests

We use the following elementary estimate. Let $f$ be any
function of modulus at most one of the prime hits through
$m^8$ at $O(B)$ prescribed translates of $x$ in $[X,5X]$.
Use one independent uniform residue of $r$ per prime not
dividing $2h$, and keep all stride factors fixed. Denote
this model mean by $\mathbb E_*$. For any two row vectors
$a,b$ of normalized $L^2$ norm one supported in Fourier
space on at most $S$ frequencies each,
$$
 \mathbb E_r f a\overline b=
         (\mathbb E_* f)\mathbb E_r a\overline b
                                      +O(m^{-\delta/2}).       \tag{3}
$$

Merge coincident hit classes. There are at most $O(B)$ classes
per random prime $p>m/10$. Let $H$ count random primes hit
and $J=\lceil B^2\rceil$. In either law,
$$
       \mathbb E\binom HJ\le 2(C_1 B)^J/J! .
$$
Indeed the reciprocal prime sum is bounded by Mertens, and
each joint hit class has relative rounding error at most
$m^{8J}/N$ by CRT. At the actual list $R$ of hit primes
with their classes, interpolate $f$ by
$$
   T(R)=\sum_{\substack{A\subseteq R\\ |A|\le J}}
                 \sum_{E\subseteq A}(-1)^{|A|-|E|}f(E),
$$
where $f(E)$ uses misses elsewhere. This is exact for $H\le J$.
For $H>J$ the absolute cost is at most
$\sum_{j\le J}2^j\binom Hj\le3^J\binom HJ$.
Thus $\mathbb E|T-f|\le e^{-B^2}$ in both laws for large $X$,
sufficient even with $|a\overline b|\le S$.

By CRT the frequencies of $T$ are reduced fractions with
squarefree denominators $D\le m^{8J}$. At nonzero frequency
the coefficient is bounded by
$$
           e^{-B^2}+\prod_{p\mid D}\frac{O(B)}p
                           \le m^{-1+o(1)}.
$$
Indeed use the model error and compute the exact coefficient
of $f$. With other primes fixed, expand by differences on
$p\mid D$. Only the full difference survives since each
character has mean zero. Its modulus is at most $2^{\omega(D)}$
with $\omega(D)$ the number of prime factors. Each hit class
costs $1/p$ and $D>m/10$.
The fractions have spacing $\ge m^{-16J}$, so against any
one additive twist the absolute row means of their exponentials
sum to $O(1+m^{16J}\ln(2N)/N)=O(1)$ by the geometric bound.
Paying at most $\sqrt S$ for the Fourier coefficient sum
of each test proves (3).

## 3. The slot means

In pairings among $F_0,\ldots,F_K,z$ divide all vectors by
$F_0$. Write $R_u=F_u/F_0=\tau_1\cdots\tau_u$, with
$\tau_u=F_u/F_{u-1}$ the unit of the negative slot at
$j=L-u+1$, and $W=z/F_0$. Use frozen reports for these
quotients. Namely retain the next $\lceil 8B\rceil$ slots
after $L$ in $W$, and in every turn replace $V(n)$ by
$$
    n^0\big(E_P(n)-E_{m^8}(n)\big),\qquad
    E_Y(n)=\prod_{p\mid n,\ p\le Y}(1-1/p)
$$
with $n^0$ the first-row input and $P=m/10$.
The total uniform error is $O(m^{-2})$ by the product
formula of [Disjoint](paired-disjoint.md). Indeed the
tail costs $O(X2^{-L-8B})$, and prime truncation, endpoint
and freezing together cost
$O(X2^{-L+K}(m^{-7}+X^{-1}+Nh/X))$, with
$X2^{-L+K}=m^{1+o(1)}$ and $Nh/X\le X^{-.05}$.
Use the same notation for the model vectors of these reports.

In the model keep all random primes through $m B^{100}$
as a common low record $\mathcal R$. At higher random primes
replace the tests by independent Bernoulli hits per label
of probability $1/p$. This costs $O(B^{-90})$ in total
variation. The $O(B)$ inputs are distinct by Disjoint.
Primes dividing differences contribute
$O(B^3 m/(m B^{100}))$ by counting all hits at those primes
in both models. At other primes the disjoint classes differ
from independent tests at cost $O(B^2/p^2)$ per prime,
by bounding multiple hits and changes in single hits.

Conditional on $\mathcal R$ in this modified model, the
$\tau_u$ and $W$ are independent. Let $I_u$ indicate any
random low hit at slot $u$. We claim
$$
     \mu_u=\mathbb E(\tau_u\mid\mathcal R)
       =q_u+O(\ell+I_u),\qquad \ell=\frac{\ln B}{B}.            \tag{4}
$$
It suffices to check this with no low hits in the slot.
For one of its four labels put $d=\ln(X2^{-j})$,
so $d-B=\sqrt B/4+(u-1)\ln2+O(1)$.
Discard random primes with $|\ln p-d|\le 100\ln B$ at
probability cost $O(\ell)$ by Mertens. Primes above
$e^d B^{100}$ cost $O(B^{-100})$ in mean absolute
turn by the reciprocal-square sum. The fixed step
prime costs $O(e^d/m^3)$. On the remaining interval
$m B^{100}<p<e^d B^{-100}$ the reciprocal mass is
$(d-B)/B+O(\ell)$, and multiple hits cost $O(1/B)$.

The one-hit contribution is $o(1/B)$ by the argument of
[Poisson §4](paired-poisson.md). Indeed after factoring
the all-miss probability we sum $e(w/p)/(p-1)$, with
$e^d/B\ll |w|\ll e^d$ by Mertens. Replacing $1/(p-1)$
by $1/p$ is harmless. The prime counting estimate there
costs $O(\exp(O(\sqrt B)-c B^{.55}))$ by partial summation.
In the main integral substitute $y=|w|/p$ and integrate
by parts with weight $1/(y\ln(|w|/y))$. Since $y\gg B^{99}$
the result is $O(B^{-100})$. Thus the no-hit probability
gives the mean up to $O(\ell)$. Multiplying the four
means proves (4).

Also
$$
       \mathbb E I_u\ll\ell,\qquad
              \sum_{v=1}^K\mathbb E I_u I_v\ll\ell .           \tag{5}
$$
The reciprocal mass of the low primes is $O(\ell)$.
For different primes in the last sum use independence,
costing $O(K\ell^2)$. At a common prime any residue
hits at most one slot per column since $p>P>K$.
Thus these terms cost at most four times the expected
number of low hits in slot $u$, proving (5).

## 4. Joint orthogonality

Put $\sigma_u=\sqrt{1-q_u^2}\asymp B^{-1/4}$.
In the modified model the vectors
$$
           R_{u-1}(\tau_u-\mu_u)/\sigma_u
$$
are mutually orthogonal and orthogonal to both $1$ and $W$
by conditional independence and centering. Their squared
norms are
$(1-\mathbb E|\mu_u|^2)/\sigma_u^2=1+O(\sqrt B\,\ell)$
by (4)–(5). Replacing $\mu_u$ by $q_u$ introduces error
vectors whose Gram matrix has absolute row sums at most
$$
          O\left(\sqrt B\sum_{v=1}^K
                   \mathbb E(\ell+I_u)(\ell+I_v)\right)
                   =O(\sqrt B\,\ell)=o(1).
$$
Hence any linear combination with squared coefficient sum
at most one has error $o(1)$ in norm. The Gram matrix
of $(R_u-q_uR_{u-1})/\sigma_u$, together with **either**
$1$ or $W$, has norm at most $1+o(1)$.

On the rows take $(F_u-q_u F_{u-1})/\sigma_u$ together
with either $F_0$ or $z$, and multiply each by its own
normalized $S$-sparse Fourier test. By (3) the resulting
Gram matrix equals the entrywise product of the preceding
model matrix and the test Gram matrix up to operator
error $o(1)$. Indeed each entry costs
$O(\sqrt B(m^{-\delta/2}+B^{-90}))$ including the model
replacement, and there are $O(\sqrt B)$ entries per row.
Entrywise multiplication by a Gram matrix with unit
diagonal preserves a positive matrix upper bound by a
scalar multiple of the identity, since the product of
two Gram matrices entry by entry is a Gram matrix of tensor
products. Thus the row Gram norm is at most $1+o(1)$.
Choose each test to realize the corresponding $\mathcal L_S$
in absolute mean. Bessel against the constant vector proves (1).

## 5. Passage to signed gains

Use the block space $V$ of [Critical Spectrum §§4–5](paired-intact-critical-spectrum.md#4-the-unweighted-comparison)
for fixed $J$ equal-length intervals of $\lfloor N/J\rfloor$
rows, ignoring fewer than $J$ rows. Every unit vector in $V$
has grid coefficients $O_J(1/(1+|s|))$ for representatives
$|s|\le N/2$ by geometric summation. Keeping $S$ central
frequencies gives uniform $o(1)$ error in row $L^2$.
Consequently
$$
   \|\mathrm{pr}_V z\|_2^2\le\mathcal L_S(z)^2+o(1)
                        \le1-\mathcal D(t)+o(1).
$$
The same bound holds for the squared full row means of
$F_0$ and $z$ by (1).

For clarity write $\mathcal A$ for either uniform or tapered
scan averaging. Put $M_f(t)=\mathbb E_r f(r)$ for $f=F_0,z$
at start $t$, and
$$
      Z(t)=\frac1R\sum_{s=0}^{R-1}e(D_\infty(t+2sh)),
          \qquad R=\lfloor N/J\rfloor.
$$
Translating by $O(Nh)$ costs $o(1)$ in these bounded
averages since $Nh=o(X)$ and the taper has bounded variation.
Thus $\mathcal A |Z|^2=\mathcal A\|\mathrm{pr}_V z\|_2^2+o(1)$
by summing the block means squared. Also
$|M_f(t+2sh)-M_f(t)|\le2s/N$. Averaging these translations
and using Cauchy therefore gives
$$
  \left|\mathcal A\left(M_f(t)e(-D_\infty(t+ih))\right)\right|
     \le 1-\mathcal A\mathcal D+O(1/J)+o(1).
$$
Let $J$ tend to infinity. For $F_0$ use the $o(1)$ reference
tail of Disjoint and the omission mean $\rho+o(1)$ from
Poisson to get the uniform scan assertion of (2).
For $z$ this bounds the tapered mean of $e(Y_i)$ with
$Y_i=D_\infty(x)-D_\infty(t+ih)$. Apply
[Cosine Loss (1)](paired-intact-cosine-loss.md)
in its normalized form to obtain the weighted assertion.
