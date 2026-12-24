# Predicting the one-sided residue from small factors

For the [one-sided exterior test](chen-exterior-drop.md), the
residue forced by rationality has almost $h$ bits of uncertainty
as the prime $w$ varies. An arbitrary list of guesses based on
the small prime divisors of a block of forward inputs has at
most a constant times the success probability of blind guessing.

We prove this for the **predicted** residue unconditionally.
Transferring the conclusion to the **measured** residue uses
rationality. We do not prove that the observed success probability
exceeds this bound. Sections 3–4 give separate extensions to
localized observations and exponential sums.

## 1. The list bound

Take the [parameters of the drop](chen-exterior-drop.md#1-parameters-and-claims),
in particular
$$
 X=2^{\lfloor n/16\rfloor},\quad h=\lfloor c\sqrt n\rfloor,\quad
 t=3h,\quad N=6nw,\quad Q=\text{odd part of }
                      (\lfloor\sqrt{\log_2 n}\rfloor)! .
$$
Fix $K\ge 1$ and take $c>0$ sufficiently small in terms of $K$.
Write $a_m=\varphi(m)/2$ and
$$
 C=6Q a_n\prod_{p\mid6,\ p\nmid n}(1-1/p),\qquad
 \ell=v_2(C)=O(\log n),\qquad M=2^{h-2-\ell}.
$$
Use the [two congruence classes](chen-exterior-drop.md#3-choosing-multipliers-by-congruences)
with joint modulus at most $X^{.001}$, decreasing $c$ as needed.
Take the class $b\bmod 4R$ with the guaranteed prime count
$\gg X/(\varphi(4R)\ln X)$, where $R$ is odd and $b\equiv3\bmod4$.
Choose $w$ uniformly among its primes in $(X,2X]$. We can also
restrict the sample to the visible drops satisfying
[the untreated predecessor bound (5)](chen-exterior-drop.md#4-just-one-untreated-predecessor),
since this retains a proportion $1-o(1)$.

Specify at most $J=\lceil10(K+2)h\rceil$ integers of the form
$uw+v$, with fixed integer coefficients. Let $\mathcal D$ record
which primes through $Y=2^{2J}$ divide each. For example, use the
first $\lfloor J/2\rfloor$ arguments in each of the two windows
below. We allow any function of the joint record. It can also
use the full residues of $w$ modulo odd primes through $4J+4$.

**Theorem.** For any list $\mathcal L(\mathcal D)$ of at most
$m$ residues modulo $2^h$, $m\ge1$, uniformly in the choices,
$$
    \Pr\{Z(w)\in\mathcal L(\mathcal D)\}\ll_K m/M,
           \qquad Z(w)=-C(w-1)\bmod 2^h.                       \tag{1}
$$
This has the right order for $1\le m\le M$ since $Z$ has only
$M$ possible values and the $m$ most frequent cover at least
a proportion $m/M$.

Now put
$$
 \begin{aligned}
 D&=\lceil\log_2(128QN)\rceil-t,\\
 U(w)&=\sum_{i=0}^{D-1}2^{-1-i}
           (a_{9N+t+1+i}-a_{8N+t+1+i}),\qquad E(w)=Q2^{-t}U(w).
 \end{aligned}                                                   \tag{2}
$$
If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational, then
$\operatorname{dist}(E(w)-Z(w),2^h\mathbb Z)\le1/8$ eventually
for every such prime, by
[the one-sided prediction](chen-exterior-drop.md#2-the-shorter-observation).
Thus the nearest integer to $E(w)$ reduced modulo $2^h$ must obey
(1). Even the probability of predicting $E(w)/2^h$ on the circle
to within $\epsilon$ would be $O_K(\epsilon+1/M)$, since the
possible $Z(w)/2^h$ lie on a grid of spacing $1/M$.

## 2. Proof

On the product of reduced residue groups modulo $2^h$, $R$ and
the odd primes through $Y$ not dividing $R$, take uniform probability.
Write $\mathcal A$ for the event $w\equiv b\bmod 4R$.
Conditional on $\mathcal A$, the dyadic residue of $w$ is uniform
among the $3\bmod4$ classes and independent of the other coordinates.
The divisibility data at the prime two are fixed, so $Z$ is uniform on its $M$ values
independently of $\mathcal D$. In particular the model probability
of $\mathcal A$ and list success together is at most
$m/(M\varphi(4R))$.

To transfer this upper bound use a fixed nonnegative smooth
majorant $W$ of $1_{[1,2]}$, supported inside $(1/2,3)$.
The [smoothed twist estimate (1)](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
applies to this support by the same proof. Thus for a function
$G$ bounded by one in absolute value of the dyadic coordinate
and the records,
$$
 \left|\frac1X\sum_{w\ {\rm prime}}(\ln w)W(w/X)1_{\mathcal A}G(w)\right|
 \ll_W \max_\chi|\mathbb E_{\rm model}1_{\mathcal A}G\overline\chi|
                 +e^{-3J}/\varphi(4R).                         \tag{3}
$$
Here $\chi$ ranges over characters of the product group.

Indeed use [the record polynomials (3)](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
on just the odd primes not dividing $R$. Each form at each prime
gives a constant test or one reduced root, so the hit count
bound per prime applies. Removing primes does not increase the
means in the dyadic blocks of that proof. The $2^h$ and $R$
coordinates can be treated as parameters. Multiply the approximant
and the nonnegative error majorant by $1_{\mathcal A}$. Their
Fourier conductors are at most
$$
                 2^h R\exp(C_3 J\ln Y)\le X^{.01},
$$
by reducing $c$ once since $J\ln Y=O_K(c^2n)$ for large $n$.
The majorant has model mean $O(e^{-3J}/\varphi(4R))$, by its
uniform conditional bound at every choice of the two parameters.
All primes sampled exceed all the primes in the group, so the
smoothed estimate applies directly to the Fourier expansions.
Every coefficient of the error majorant costs at most its
mean, giving (3).

Apply (3) with $G$ the indicator of list success. Every model
coefficient is bounded by the model probability computed above.
Positivity and the sample lower bound give (1), since
$e^{-3J}\le 1/M$. Restricting to the visible sample costs only
a bounded factor.

## 3. Localization of the list bound

One can also reveal $\lfloor w/X^{2/3}\rfloor$ and choose the
forms separately in each cell. We detail the additional estimates
to handle complex tests on the full sample, before deleting any
exceptional predecessors.

Write $\rho=X^{-1/3}$ and $\eta=\rho X^{-.005}$. Let $W_0$ be
a smooth weight on $[1/2,3]$, supported in an interior interval of
length $O(\eta)$, with $W_0^{(j)}\ll_j\eta^{-j}$. Then
$$
 \sum_{q\le X^{.01}}\sum_{\chi\bmod q}^{*}
 \left|\frac1X\sum_{w\ {\rm prime}}(\ln w)W_0(w/X)\chi(w)\right|
 \ll\eta,                                                       \tag{4}
$$
where the star selects primitive characters. Follow
[the proof of the smoothed twist bound](prime-transfer.md#1-a-summable-estimate-for-primitive-twists).
The Mellin transform on $-1/2\le\Re s\le1$ is
$\ll_j\eta(1+\eta|\Im s|)^{-j}$ by repeated integration by parts.
In the explicit formula the vertical line at $-1/2$ thus costs
$O(X^{-3/2}\ln X)$ per character, and the residue at zero
costs $O(X^{-1}\ln(2qX))$. The total prime power cost is
$O(X^{.02-1/2}\ln^2 X)=o(\eta)$.

Truncate the zero sum at $T=X^{.35}$ with total cost $o(\eta)$
by the local zero count and the transform estimate with $j=100$,
since $\eta T\ge X^{.011}$. Below this height the contribution
from $\Re s<1/2$ is $O(\eta X^{.02+.35-.5}\ln X)$. For larger
real parts apply the [log-free density estimate, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
as in the linked proof. For $j\le(1-\Re s)\ln X<j+1$ the count
is $O(\exp(.925(j+1)))$ since $(2\cdot .01+.35)(5/2)=.925$.
Each term costs $O(\eta e^{-j})$, giving (4) on summing and
including the main term for the principal character.

The proof of (3) therefore gives an extra factor $O(\eta)$ on
the right for each such weight. Use a nonnegative smooth
partition of unity in $u=w/X$ by translates of a fixed bump
scaled to spacing $\eta$, retaining only those supported
within one cell of the indicated partition of $[1,2]$. Multiply
by $\ln X/\ln(Xu)$ to remove the logarithmic weights. There
are $O(1/\eta)$ pieces overall. Uncovered strips cost
$O(\eta/\varphi(4R))$ per cell on the scale of (3), by smooth
majorants and (4) applied to the progression indicator. After
normalizing by sample mass this costs
$O(\eta/\rho)=O(X^{-.005})=o(2^{-h})$.

Thus for $G$ as in (3), now chosen separately in each cell,
the ordinary average over the full prime sample satisfies
$$
 |\mathbb E G|
 \ll_K \varphi(4R)\sup_{\text{cells},\chi}
     |\mathbb E_{\rm model}1_{\mathcal A}G\overline\chi|
         +O_K(e^{-3J}+X^{-.005}).
$$
This proves the claimed extension of (1), also on the visible
sample by positivity.

## 4. Fourier bound and a frequency band for the actual sum

Write $e(x)=\exp(2\pi i x)$. On the full sample take any
$|F(\mathcal D)|\le1$, including location as in Section 3.
For any nonzero integer $j$ with $s=h-\ell-v_2(j)\ge3$,
$$
 \left|\mathbb E F(\mathcal D)e(j Z/2^h)\right|\ll_K 2^{-s/2}.
$$
Indeed the dyadic part of each model coefficient factors off.
Use the two characters modulo four to impose the class and
average on units modulo $2^h$. The phase has reduced denominator
$2^s$. On averaging over lifts the sum vanishes unless the
character descends to $2^s$. There the unnormalized Gauss sum
has magnitude at most $2^{s/2}$ by squaring and taking the
ratio $z$ of the two units. For odd $a$ the inner sum
$\sum_{u\bmod 2^s,\ u\ {\rm odd}}e(a(z-1)u/2^s)$ is supported on
$z=1,1+2^{s-1}$, of magnitude $2^{s-1}$. The odd-coordinate
factor is bounded by $1/\varphi(R)$, proving the estimate after
normalization and Section 3.

If $S$ is rational, then on the full sample
$$
 \sup_{\substack{1\le |j|\le 2^{h/3},\ j\in\mathbb Z\\|\xi|\le 2^{Kh}}}
 \left|\mathbb E e\left(\left(\frac{jQ}{2^{4h}}+
                    \frac{\xi}{nX}\right)U(w)\right)\right|
 \ll_K 2^{-h/3+O(\log n)}.                                     \tag{5}
$$
Include the first $\lfloor J/2\rfloor$ arguments at each endpoint
in (2). To approximate $U(w)/(nX)$, omit the rest, use the left
endpoint of the cell for $w$ in each size factor and retain only
primes through $Y$ in each Euler product. This gives
$V(\mathcal D)$ satisfying uniformly
$$
 |V-U(w)/(nX)|\ll 2^{-J/2}+X^{-1/3}+n/Y .
$$
Indeed the discarded terms have geometric weights, the change
in size is $O(nX^{2/3})$ and each argument has $O(n)$ prime
factors. Thus $F=e(\xi V)$ approximates the shift in frequency
to $O(2^{-2h})$. By rationality the other phase differs from
$jZ/2^h$ by $O(|j|2^{-h})$ modulo one, and
$s\ge2h/3-O(\log n)$, giving (5).

The list test can likewise use $\lfloor 2^{\lfloor Kh\rfloor}
U(w)/(nX)\rfloor$ in addition to the data with these reserved
arguments. The approximation leaves at most two possible bins,
so take the union of the two corresponding lists in (1).

After the visible deletion the Fourier bounds hold with an
additional $O_A(n^{-A})$ for every fixed $A$ by
[the predecessor estimate](chen-exterior-drop.md#4-just-one-untreated-predecessor).
A full-sample absolute mean above $2^{-h/4}$ in (5) at unbounded
$n$ would prove irrationality. We have no such lower bound.
