# Exact early rotations and small true omissions in the odd pairing

This is a working proof of estimates on a prefix of the original
trial. Strict separation of the intact means is still open.

At suitable starts an initial segment of the actual proper-divisor
sum contributes exactly half a turn to every row at both references.
Translating the start along the same progression places the half-turn
on one specified remote row instead. We give two constructions.

* The fixed-length construction works with the same centers across
  gaps, apart from boundedly many exceptions for each gap.
* The growing construction prescribes a sequence of dyadic rotations
  at consecutive starts. It makes the **true omissions** exponentially
  small at all vertices of a specified row and on a fraction arbitrarily
  close to $\rho=\exp(-1/(8\ln 2))$ of the rows at the central start.
  Here $\rho$ is about $.835$.

Both leave a long intervening sum of actual proper divisors. We give
bounds for the original signed comparison in terms of this middle.
Exact compensation by the middle remains possible.

## 1. Notation and results

Use the cells of [Fixed count §1](paired-intact-fixed-count.md#1-the-trial-and-the-count).
Write $X$ for the first scale of the cell, $x$ for any scale in it and
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{q\le P}q,\quad H=2\Pi,\quad M=m^3,\\
 N=\lfloor x^{.8}\rfloor,\quad Z=m\exp(\sqrt B/4),\quad
 L=\lfloor\log_2(x/Z)\rfloor,\qquad L_0=\min_x L .
 \end{gathered}
$$
Products and sums indexed by $q$ use primes. Keep the original strict
gap $F$, positions, signs and odd pairing. Legal steps are $h=pH$
for primes $M\le p\le2M$ with $p\nmid F+j$ for $|j|\le3m$.
The interval $I=[2.56X,2.63X]\cap\mathbb Z$ works throughout the cell.
Write $e(z)=\exp(2\pi\mathrm i z)$, $\|z\|$ for distance to the
nearest integer and $\Delta_d f(t)=f(t+d)-f(t)$. Put
$$
 \begin{aligned}
 V(z)&=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),\\
 Z_j(t)&=\sum_{k=1}^j 2^{-k}\Delta_F V(t+k),&
 D_j(t)&=\Delta_h Z_j(t),\\
 P^j_{r,i}(t)&=D_j(t+2rh)-D_j(t+ih),&
 Y_{r,i}(t)&=P^\infty_{r,i}(t),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 U_{r,i}(t)&=A_{r,i}(t)-Y_{r,i}(t).
 \end{aligned}
$$
Here $N\le r<2N$, $i=0,1$. The superscript of $P^j$ denotes a
common cut. The actual angle $A$ keeps the two different cuts.
The true omitted angle $U$ always uses those same cuts. The gains
at frequency one are
$$
 g_{i,p}(t)=\mathbb E_r[\cos(2\pi U_{r,i}(t))-\cos(2\pi A_{r,i}(t))]
$$
with the uniform mean over all $N$ rows.

### The exact half-turn

Call $u$ a center for $(n,K)$ when the following holds for every
legal step, scale, row, reference and integer $|a|\le5N$.
At $t=u+ah$ the prefix $P^j_{r,i}(t)$ is integral for $j<n$,
and for $n\le j\le K$ one has
$$
 P^j_{r,i}(u+ah)\equiv
 \tfrac12\left(
     \mathbf1_{\{a+2r\in\{-1,0\}\}}+
     \mathbf1_{\{a+i\in\{-1,0\}\}}\right) \pmod1 .              \tag{1}
$$
In particular $a=-1$ gives a half-turn on every row at both
references. Taking $a=-2r_0$ or $-2r_0-1$ gives it at both
references on row $r_0$ alone. All centers below belong to
$[2.59X,2.60X]$. All starts used are in the interior of $I$
since $NMH=X^{.8+.1/\ln2+o(1)}=o(X^{.95})$.

**Theorem A.** Fix $3\le n\le K$. In every sufficiently late cell
there is a set of $\asymp_{n,K}m^{n-2}$ integers at distances
greater than $X^{.96}$, independent of the gap, such that for
each original legal gap all but $O_{n,K}(1)$ of them are centers.
Here it suffices that $m^{1.08}\le F\le .076X$ and
$\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)\mid F$.

### Growing cuts with prescribed rotations

For the next statement use the retained strict pairs of
[Fixed linear §§2–6](paired-intact-fixed-linear.md#6-fourier-bound-in-the-normalized-gap).
For a given row $r$ consider the three placements
$$
  a=-1,-2r,-2r-1,\qquad t=u+ah-s,\qquad
  \theta_{a,i,s}=\frac b{2^{s+1}}
   \begin{cases}
       (-1)^i & a=-1,\\
       1 & a=-2r,\\
       -1 & a=-2r-1.
   \end{cases}
$$
The first placement gives a common start for all the rows.
In the last two the start varies with $r$.

**Theorem B.** Fix $\epsilon>0$. For suitable small constants
$\kappa,c,c_\epsilon>0$ put
$$
 \begin{gathered}
 T=\text{largest odd integer at most } B/(10\ln B),\qquad
 A_*=\lfloor\kappa\sqrt{\ln B}\rfloor,\qquad
 n=TA_*+5,\quad K=2n,\\
 w=\lfloor c_\epsilon\sqrt B\rfloor,\qquad J_0=L_0-w,\qquad
 D_*=\lfloor\exp(cB^2/\ln B)\rfloor .
 \end{gathered}
$$
In every sufficiently late cell a $1-o(1)$ fraction of retained
pairs have the following property. Prescribe any legal step,
any row $r_*$ occurring in the cell and any odd
$b\bmod 2^{w+1}$. There are at least $D_*$ centers satisfying
(1) with the following additional properties for the prescribed
step. The centers can depend on all the prescriptions. Distinct
centers, even from different prescriptions of $b$, have separation
greater than $X^{.96}$.

At each center, the following two bounds hold for row $r_*$
at all three placements, whenever that row is present, for
both references and all $0\le s\le w$.
$$
 P^j_{r,i}(t)\equiv\theta_{a,i,s}\pmod1
                     \qquad(n+s\le j\le K),                    \tag{2}
$$
$$
 |Z_j(t+vh)-Z_\infty(t+vh)|\le e^{-w}
        \qquad(j\ge J_0,\quad v=0,1,2,2r,2r+1).               \tag{3}
$$
In (2) every slot other than $n+s$ contributes an integer.
Bound (3) holds in the reals.

Furthermore at each center there is a set $\mathcal R$ of rows
for which (2)–(3) hold at $a=-1$, and a set $\mathcal R'$ for
which they hold at all three placements, with
$$
 \frac{|\mathcal R\cap[N,2N)|}{N}\ge\rho-\epsilon,\qquad
 \frac{|\mathcal R'\cap[N,2N)|}{N}\ge\rho^3-\epsilon .          \tag{4}
$$
The sets may depend on the center and step. They work throughout
the cell, including any change of cutoff.

## 2. Consequences for the intact comparison

Define the actual middle and its discrepancy from the rotation
needed to cancel the prefix by
$$
 \mathcal M_{r,i}(t)=P^{J_0}_{r,i}(t)-P^K_{r,i}(t),\qquad
 d_{r,i}(t)=\|\mathcal M_{r,i}(t)+\theta_{a,i,s}\|.
$$
On each row and placement with (2)–(3),
$$
 |U_{r,i}|\le4e^{-w},\qquad
 |Y_{r,i}-P^{J_0}_{r,i}|\le4e^{-w},\qquad
 |A_{r,i}-P^{J_0}_{r,i}|\le8e^{-w}.
$$
In particular the original summand of the gain satisfies
$$
 \boxed{\displaystyle
  \cos(2\pi U_{r,i})-\cos(2\pi A_{r,i})
       \ge 4d_{r,i}^2-O(e^{-2w}).}                              \tag{5}
$$
Use $1-\cos(2\pi x)\ge8\|x\|^2$ and
$(x-y)_+^2\ge x^2/2-y^2$ for nonnegative $x,y$.

At $t=u-h-s$ put $\alpha=|\mathcal R\cap[N,2N)|/N$.
Using the uniform [true omission law](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation)
on all the rows and bounding the actual cosine by one off
$\mathcal R$ gives
$$
 \boxed{\displaystyle
 g_{i,p}(t)\ge
 \alpha\left(1-\Re\left[
    e((-1)^i b/2^{s+1})\,\mathbb E_{\mathcal R}
                        e(\mathcal M_{r,i}(t))\right]\right)
                 -(1-\rho)-o(1) .}                             \tag{6}
$$
The mean on the right is over $\mathcal R\cap[N,2N)$.
At $s=0$, if both middle cosine means on this set are at least
$-.80$, then both original gains exceed $.001$ for small enough
fixed $\epsilon$ and late cells, since $1.2\rho-1>.0019$.

There is also a bound involving the middle of just one prescribed
row. Fix a scale, pair, legal step $qH$ and row $r_*$ at that
scale. Choose $D_*$ centers $\mathcal V_b$ for each odd $b$ as
in Theorem B. Put
$$
 \mathcal D(q,r_*)=
     \sum_b\sum_{u\in\mathcal V_b}
     \sum_{a\in\{-1,-2r_*,-2r_*-1\}}\sum_{s=0}^w
       \big(d_{r_*,0}(u+aqH-s)-4e^{-w}\big)_+ .
$$
The sets for different $b$ are disjoint by (2) at $s=w$,
and all the starts here are distinct by separation and $qH>w$.
Each summand is at most $\|Y_{r_*,0}(u+aqH-s)\|$ for that step.
Consequently [Excess (1)](paired-intact-excess.md) gives, for
all but an arbitrarily small fixed fraction of legal primes $p$,
$$
 \sup_{q,r_*}\mathcal D(q,r_*)\ll
   \sum_{t\in I}(\min_i g_{i,p}(t)-1/N)_+ + O(2^{-c_0 X})       \tag{7}
$$
with some $c_0>0$. Indeed the starts all lie in the middle
third of $I$ and $|I|\gg m^2NMH$. This use of Excess is
independent of the proof of Theorem B.

The unresolved term in (5)–(7) is the sum over $K<j\le J_0$.
For example, rationality of $\sum_{n\ge1}2^{-n}\varphi(n)$
would make all $Y_{r,i}$ integral at late scales by
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).
It would require $d_{r,i}\le4e^{-w}$ at every indicated row and
placement. Neither this compensation nor the possibility of zero
gains is excluded here.

## 3. Isolation at a smooth integer and proof of Theorem A

The pointwise identity from [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
is
$$
 V(z)=zF_P(z)-\mathbf1_{(z,\Pi)=1}-\varphi(z),\qquad
 F_P(z)=\prod_{\substack{q\mid z\\q\le P}}(1-1/q).             \tag{8}
$$
Along $z+dH$ the first two terms are affine in $d$.
Their contributions to $P^j_{r,i}$ therefore cancel at each slot.

We seek an odd $y=u+n$ with all its prime divisors through $P$
and $v_2(\varphi(y))=n-1$. Denote its prime support by $S$.
For nonzero $|dH|\le X^{.95}$ suppose $y+dH$ has a prime
outside $S$. Since it contains all of $S$ and is odd,
$2^n\mid\varphi(y+dH)$. Suppose also that
$2^n\mid\varphi(y+dH+F)$ at every required address, and that
all unmarked slots $1\le j\le K$, $j\ne n$, on both sides
have $2^K\mid V$. Then (8) gives (1) immediately. Only the
vertex $y$ contributes a half-turn, once for each incident
edge of the comparison. This description uses the cancellation
in (8). In the original proper-divisor sums $V(y)=0$ exactly.

### Fixed support

For fixed $n,K$, take distinct primes $q_j>K$ with
$q_j\equiv1\bmod 2^K$ for $1\le j\le K$, $j\ne n$. Let
$L_*=\operatorname{lcm}_{j\ne n}(q_j-1)$.
Choose $n-1$ distinct odd primes $s_i\equiv3\bmod4$, disjoint
from the $q_j$, with $\prod s_i\equiv n-j\bmod q_j$ for all
these $j$. Dirichlet's theorem and CRT give the last prime
after fixing the others. Use
$$
      y=\prod_{i=1}^{n-1}s_i^{1+L_*e_i},\qquad e_i\ge0,\qquad
                         2.591 X\le y\le2.599 X .
$$
There are $\asymp_{n,K}m^{n-2}$ choices. For a lower bound
vary the first $n-3$ exponents freely up to a small constant
times $\ln X$ and the penultimate exponent in a further such
range. Multiples of $L_*\ln s_{n-2}$ are equidistributed
modulo $L_*\ln s_{n-1}$ by the irrational ratio of the logs.
Uniformity for translated intervals follows by a fixed finite
mesh. A fixed positive fraction admit a last exponent and
it is nonnegative. The upper bound follows by fixing all
but the last exponent.

All chosen primes eventually divide both $H$ and $F$.
Thus $q_j\mid u+dH+j+vF$ for $v=0,1$. Every divisor counted
in $V$ at that address contains $q_j$, proving the desired
divisibility. Every marked address contains $S=\{s_i\}$.
It remains to exclude other integers supported on $S$.

For this fixed $S$, distinct integers supported on $S$ in
$[2X,4X]$ are more than $X^{.97}$ apart for large $X$.
The same holds for two distinct values of differences of two
such integers. Indeed, any nonzero sum $\sum b_j x_j$ with
a fixed number of these inputs and fixed nonzero rational
coefficients has magnitude greater than $X^{.97}$. If false,
take a counterexample sequence with a minimal number of terms,
at least two. Use the [$p$-adic Subspace Theorem, Theorem 2.1](https://arxiv.org/pdf/1807.09646#page=5)
with the coordinate forms at the primes in $S$, and at infinity
the given sum and all coordinates other than the first. Their
product of absolute values is
$$
               \frac{|\sum b_jx_j|}{x_1}\ll X^{-.03}.
$$
An exponent $.02$ gives a fixed rational dependence on a
subsequence. Eliminating one variable and dropping zero
coefficients contradicts minimality.

This proves separation of the centers and excludes other
$S$-supported integers $y+dH$ on the near side. On the far
side an $S$-supported $z=y+dH+F$ would give a difference in
$[F-X^{.95},F+X^{.95}]$. The difference is nonzero since
$d$ is a multiple of the legal prime $p\nmid F$.
Only one difference $D$ is possible by separation. There are
$O_S(1)$ ordered pairs with that difference, uniformly in $D$,
by the [unit equation bound of Evertse, Schlickewei and Schmidt](https://arxiv.org/abs/math/0409604)
applied to $D^{-1}z-D^{-1}y=1$ in rank at most $2|S|$.
Discard these centers once per gap. This proves Theorem A.

## 4. Arithmetic construction for Theorem B

The growing construction uses different primes on the two
sides of the gap. We first describe the congruences. Section 5
proves the distribution needed to impose them while leaving
enough freedom to control the true omissions in §6.

### Congruences at the early slots

Use a distinct prime $q_j\equiv1\bmod 2^K$ for each
$1-w\le j\le K$ other than $n$, and a distinct prime
$q'_j\equiv1\bmod 2^K$ for **every** such $j$ including $n$.
All are in $[2^K,\exp(C_1K)]$ for a fixed $C_1$. Each can
be selected from a pool of $2^K$ primes by
[Linnik's theorem](https://arxiv.org/abs/2401.17570) on the
classes $1+2^K b'\bmod 2^{2K}$ separately. Since $K=o(B)$
these primes eventually divide $H$. We prescribe
$$
       y\equiv n-j\pmod{q_j},\qquad
       y\equiv n-j-F\pmod{q'_j}.                                \tag{9}
$$
As in §3 this forces $2^K\mid V$ on all unmarked labels on
the near side, and at every label on the opposite side.
The latter also have $2^K\mid\varphi$.

For the primes fixed in §5 the targets in (9) are units for
a $1-o(1)$ fraction of retained pairs. Indeed the first
targets are nonzero modulo $q_j$. For the others let $\alpha$
be the fraction of pairs realizing any one residue of $F$
modulo $q'_j$. By [Fixed linear §6, (9)](paired-intact-fixed-linear.md#6-fourier-bound-in-the-normalized-gap)
the collision probability of two independent sums of a fixed
number $k$ of normalized gaps is $O(1/R)$, with normalized
range $[1,O(R)]$ and $R=X^{1+o(1)}$. Its normalizing divisor
$Q$ has no prime above $\sqrt{\ln((m+1)\ln2)}$ for large $m$,
so is coprime to $q'_j$. With probability $\alpha^k$ all
$k$ terms are from the specified residue, giving a sum in one
class of size $O(R/q'_j)$. Cauchy gives
$\alpha^{2k}\ll1/q'_j$. Sum over the $O(K)$ opposite labels.

For the prescribed $p,r_*$ define
$$
 \mathcal B(r)=
 \{0,1,-1,2r-1,2r,-2r,-2r+1,-2r+2,-2r-1\}.
$$
The vertices of all three placements before shifting by $s$
are $u+dh$ for $d\in\mathcal B(r)$. For each nonzero
$d\in\mathcal B(r_*)$ take a separate prime
$P^4<Q_d\le P^{C_2}$, congruent to $1\bmod 2^K$, coprime to
$d$, and impose
$$
                         y\equiv-dh\pmod {Q_d}.                 \tag{10}
$$
These are unit classes since $p<P^4$. The primes are selected
from pools of at least $P^4$ primes, again by Linnik, using
classes above $P^4$ that are $1\bmod 2^K$ modulo a power of
two between $P^6$ and $2P^6$. This time the primes need
not divide $H$. They ensure $2^K\mid\varphi(y+dh)$ at the
prescribed noncentral vertices. Let $D$ be the product of
all the primes used in (9) and (10). Choose $\kappa$ so small
that for all large $m$
$$
           \ln(DP^4)\ll C_1K^2+(C_2+1)B,\qquad
           \ln(DP^4)\le 10^{-6} TB .                            \tag{11}
$$

### Realizing the rotation

Let $R_2=2^{A_*+w+1}$, $A=P/2$, $A'=A(1+10^{-4}/T)$.
Choose positive integers $e_5,e_{13}$ with
$$
           2.593X<5^{e_5}13^{e_{13}}A^T<2.596X .
$$
The irrational rotation argument of §3 works since $T\ln A=o(\ln X)$.
Take
$$
       y=5^{e_5}13^{e_{13}}\prod_{j=1}^T s_j
$$
with distinct primes $A<s_j\le A'$ in a common class
$1+2^{A_*}z\bmod R_2$ for an odd $z$. Thus $2.591X<y<2.599X$
and
$$
  -\frac{\varphi(y)}{2^{n-1}}\equiv
    -3\cdot5^{e_5-1}13^{e_{13}-1}z^T\pmod {2^{w+1}} .
$$
Choose $z$ so the right side equals $b$, possible because
$T$ is odd. Conditions (9)–(10) prescribe a single unit class
of the product modulo $D$. For every such $y$, set $u=y-n$.

To check isolation, any two different integers in $[2X,4X]$
supported on at most $T+2$ primes each through $P$ differ
by at least $X^{1-o(1)}$. Indeed apply
[Matveev's bound in degree one](https://math.colgate.edu/~integers/n33/n33.pdf#page=3)
to their ratio minus one. With at most $v=2T+4$ bases and
exponents of size $O(m)$, the negative logarithm of its
absolute value is at most
$$
          O(30^{v+3}v^{4.5}(1+B) B^v)
             \le\exp((1/5+o(1))B)=o(\ln X).
$$
In particular a nonzero translation $y+dH$ in the range of §3
has a prime outside the support of $y$. Thus (1) holds for
**every** legal step. For the prescribed row and step, use
(8) at slot $n+s$. Only $\varphi(y)$ can survive modulo
$2^{n+s}$ at its vertices by (9)–(10). In the first reference
at $a=-1$ the contribution is $-\varphi(y)/2^{n+s}$, in the
second it has the opposite sign. At the two remote placements
the coefficients are respectively negative and positive for
both references. This proves (2), using the extra labels in
(9) for the first $s$ slots.

## 5. Selecting the primes and counting the products

Here the pool selection ensures cancellation for the characters
needed to prescribe a product of primes modulo $D$. We need this
also when testing one additional prime divisor of a later label.

### Selection

Write $\lambda_0=B^{-1/2}$. Choose the primes of (9)–(10) so
that no primitive character satisfying both conditions below
has a zero with $\Re s\ge1-\lambda_0$ and $|\Im s|\le2P$.

* Its conductor divides $R_2D\ell$ for some prime $P<\ell\le P^4$.
* Its conductor is divisible by a prime of $D$.

To see this, sample independently and uniformly from the pools
in §4. Let $j\ge1$ be the number of distinct prime factors of
$D$ occurring in a candidate conductor. These primes all occur
to the first power. The conductor is bounded by
$U=R_2\exp(C_1Kj)P^{4+8C_2}$. By
[Montgomery's density theorem as stated in Inoue, Lemma 1](https://www.numdam.org/item/10.5802/jtnb.1162.pdf#page=11)
the total number of zeros in that region for all primitive
characters of conductor at most $U$ is
$$
       \ll (U^2\,2P)^{3\lambda_0}\ln^{13}(2UP)
             =\exp(o(Kj)).
$$
Here $\lambda_0 B=\sqrt B=o(K)$, and this count already
allows every extra prime $\ell$. The three prime ranges
in (9), (10) and $(P,P^4]$ are disjoint. For a given
conductor the probability that the specified $j$ primes
are selected is at most $(O(K)2^{-K})^j$ by a union bound
over assignments to the pools. Sum over $j$. Failures of
the desired exclusion and collisions among the pool choices
together have probability $o(1)$.

The small primes of (9) can therefore be fixed so that the
conditional failure probability over the eight large-prime
choices is $o(1)$. Fix them before the gap and row prescriptions.
For any prescribed $r_*$ each nonzero $d$ in (10) has at
most $O(m/B)$ prime divisors above $P^4$, since $\ln|d|=O(m)$.
Avoiding these primes costs $o(1)$ in the large pools, so the
same small primes work for every prescription. In particular
the gap exclusions in §4 apply simultaneously.

### Prime sums

Draw independent primes $s_j$ from $(A,A']$ in the class of
§4 modulo $R_2$, with weights proportional to $\ln s_j$.
Write $\omega$ for this probability measure. For $c_\epsilon$
sufficiently small the normalizing weight satisfies
$$
                 W\sim (A'-A)/\varphi(R_2).
$$
Here is a sharp endpoint argument for this normalization.
Set $T_0=\exp(\sqrt B)$ and initially take $\ln R_2\le\sqrt B$.
For any $\psi\bmod R_2$ let $\psi^*$ be its primitive character.
By the zero-free regions of [Petrow, Theorems 9.1 and 9.3](https://www.homepages.ucl.ac.uk/~ucahpet/IANTnotes2018.pdf#page=69)
there is an absolute $c_2>0$ such that $L(s,\psi^*)$ has no
zeros for
$$
           \Re s\ge1-c_2/\sqrt B,\qquad |\Im s|\le2T_0.
$$
Indeed the only possible exceptions come from real primitive
characters, whose two-power conductors are at most eight.
Their fixed real zeros are bounded away from one.

At either endpoint take $x_0$ equal to its integer part plus
$1/2$, and put $\sigma_0=1+1/\ln P$. Truncated Perron gives
$$
 \sum_{v\le x_0}\Lambda(v)\psi^*(v)
  =\frac1{2\pi\mathrm i}
   \int_{\sigma_0-\mathrm iT_0}^{\sigma_0+\mathrm iT_0}
    -\frac{L'}{L}(s,\psi^*)\frac{x_0^s}{s}\,ds
     +O(PB^2/T_0).
$$
Indeed the truncation error is bounded by a constant times
$\sum_{v\ge2}(\ln v)(x_0/v)^{\sigma_0}
\min(1,(T_0|\ln(x_0/v)|)^{-1})$. This follows by integrating
the tails of the Perron kernel by parts when
$T_0|\ln(x_0/v)|>1$. Otherwise pair the two halves of the
truncated integral and bound the sine by its argument.
On $x_0/2<v<2x_0$
use the harmonic sum in $|x_0-v|$ and elsewhere use absolute
convergence. Shift to $\Re s=1-c_2/(2\sqrt B)$, picking up
$x_0$ only for the principal character. On all three new
sides the logarithmic derivative is $O(B)$ by the
[local zero counts and partial fractions, Petrow (8.3)–(8.4)](https://www.homepages.ucl.ac.uk/~ucahpet/IANTnotes2018.pdf#page=63)
and Stirling's formula. There are $O(\sqrt B)$ zeros within
unit vertical distance, each at horizontal distance at least
$c_2/(2\sqrt B)$, and any pole at one is also that far away
on these three sides. Thus the horizontals cost $O(PB/T_0)$ and the
vertical integral costs $O(P^{1-c_2/(2\sqrt B)}B\ln T_0)$.
Passing to $\psi$ changes only powers of two. After removing
prime powers of exponent at least two, the weighted prime sum
at either endpoint therefore has error per character
$$
          O\left(PB^2\big(e^{-\sqrt B}
                         +e^{-c_2\sqrt B/2}\big)\right).
$$
Orthogonality and subtraction give the stated asymptotic for
$W$ since $A'-A\asymp P/T$ and we can take
$\ln R_2\le\min(1/10,c_2/4)\sqrt B$ by decreasing $c_\epsilon$.

Use an odd modulus $D'=D$ or $D\ell$, with $P<\ell\le P^4$.
For each nonprincipal $\chi\bmod D'$ let $\lambda_\chi$
be the minimum of $1/4$ and all $1-\Re\rho'$ for nontrivial
zeros $\rho'$ up to height $2P$ of the primitive characters
inducing the twists $\chi\psi$, $\psi\bmod R_2$.
For $\lambda_\chi\ge\lambda_0$ we claim
$$
    |\mathbb E_\omega\chi(s_j)|
        \le R_2 B^{10}\exp(-\lambda_\chi B/2)
        \le\exp(-\lambda_\chi B/3).                            \tag{12}
$$
The last inequality uses $\ln R_2\le\sqrt B/10$.

For completeness use orthogonality at $R_2$ and estimate each
primitive twist. Apply truncated Perron to its negative
logarithmic derivative at height $P$, at each endpoint rounded
to a half-integer giving the same sum. On $\Re s=1+1/\ln P$
the truncation costs $O(\ln^2 P)$ by the harmonic sum near
the endpoint and $|\Lambda(v)|\le\ln v$. Shift to
$\Re s=1-\lambda_\chi/2$ without crossing a pole. In the
rectangle the local partial-fraction formula bounds the
logarithmic derivative by
$$
 O\big(\lambda_\chi^{-1}\ln(R_2D'(2P+2))\big)=O(B^3),
$$
since zeros within unit vertical distance are at least
$\lambda_\chi/2$ away horizontally. The vertical integral
is $O(B^4 P^{1-\lambda_\chi/2})$, the horizontals $O(B^3)$.
Removing prime powers costs $O(\sqrt P B^2)$. All prime sums
on the interval are unchanged by induction to $R_2D'$.
Divide by $W$ to get (12).

### Relative error for the product

Take $b'=T$ or $T-2$ samples. The sum of
$|\mathbb E_\omega\chi(s_j)|^{b'}$ over nonprincipal
characters with $\lambda_\chi\ge\lambda_0$ is $o(1)$ uniformly.
Indeed, for $\lambda_0\le\lambda\le1/4$ the number with
$\lambda\le\lambda_\chi<2\lambda$ and $\lambda_\chi<1/4$
is at most
$$
      O\big(((R_2D')^2\,2P)^{6\lambda}
                             \ln^{13}(2PR_2D')\big).
$$
Apply the same zero-density theorem. Different $\chi$ cannot
give the same primitive twist since induction to $R_2D'$
recovers its odd component. Equations (11)–(12) bound the
sum on this band by $\exp(-TB\lambda/5)$ for large $m$.
Sum dyadically from $\lambda_0$. The value $1/4$ costs at most
$D'\exp(-b' B/12)=o(1)$.

At $D'=D$ there are no other nonprincipal characters by the
selection. Fourier inversion gives probability
$(1+o(1))/\varphi(D)$ at **each** unit for either number
of samples. Now condition the $T$ samples on their required
product class modulo $D$. At $D'=D\ell$ the only nonprincipal
characters with $\lambda_\chi<\lambda_0$ must have a primitive
twist with odd conductor part exactly $\ell$. Counting each
such character trivially in Fourier inversion and dividing
by the probability of the conditioning event gives
$$
 \Pr(y\equiv z'\bmod\ell)\le
        \frac{1+o(1)+b_\ell}{\ell-1},\qquad
        b_\ell\ge0,\qquad \sum_{P<\ell\le P^4} b_\ell\le\exp(o(B)).
                                                                    \tag{13}
$$
Indeed take twice the number of exceptional characters for
$b_\ell$. The density bound at conductor limit $R_2P^4$
gives the sum estimate since the prime $\ell$ is recovered
from the primitive twist. Nonunit residues have probability
zero.

The conditional probability of repeated primes is $o(1)$.
For two equal coordinates, fix their common prime and use
the product estimate at $D$ for the remaining $T-2$ samples.
This costs $O(T^2\max\omega(s_j))=o(1)$ over all coordinate
pairs. Finally any event of conditional probability bounded
below, restricted to distinct primes, gives at least
$$
 \frac{\exp(T(B-O(\sqrt B)))}{O(1)\varphi(D)\,T!}
                \ge\exp(TB/2)\ge D_*                           \tag{14}
$$
distinct $y$, by the maximum unconditioned tuple weight and
(11), taking $c$ small. Thus only a fixed positive probability
of (3) for the specified row is needed.

## 6. The true tails and the remaining rows

### All vertices of the prescribed row

For $d\in\mathcal B(r_*)$, each side $v=0,1$ and
$-2w\le k\le10B$ consider the label
$$
     u+dh+vF+L_0+1+k,\qquad
     R_k=P\exp((1/4+2c_\epsilon)\sqrt B)\,2^{-k}.
$$
A hit means a prime $P<q\le R_k$ dividing this label.
In every tail of (3) the index $k$ starts at or above $-2w$.
Throughout this range the actual weight times the label size
is at most $O(Z2^{-k})$ since the predecessor shifts the
slot index by $+s$. Terms past $10B$ cost $O(Z2^{-10B})$
in total by $V(z)\le z$.

By (13) and Mertens' theorem with the classical prime number
theorem error, the expected number of hits at each fixed
vertex and side is at most
$$
 \sum_{k\ge-2w}
    \frac{((1/4+2c_\epsilon)\sqrt B-k\ln2)_+}{\ln P}+o(1)
       \le \frac{(1/4+2c_\epsilon+2c_\epsilon\ln2)^2}{2\ln2}
              +o(1).                                           \tag{15}
$$
Denote the constant on the right by $\mu_\epsilon$.
Indeed sum $1/(q-1)$ over $(P,R_k]$, using
$\ln(\ln R_k/\ln P)\le\ln(R_k/P)/\ln P$ when $R_k>P$.
The exceptional terms cost $O(B\exp(o(B))/P)$.
There are at most eighteen vertex and side combinations.
As $18/(32\ln2)<1$, the probability of no hits is bounded
below for sufficiently small $c_\epsilon$.

For the remaining primes use
$$
            V(z)\le z\sum_{\substack{q\mid z\\q>P}}1/q         \tag{16}
$$
from [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
At this label the expected ordinary part in (13) from primes
$\max(P,R_k)<q\le P^4$ after scaling is at most
$$
              O\left(\frac{Z2^{-k}}{\max(P,R_k)\ln P}\right)
$$
by partial summation over primes. This sums over $k$ to
$O(\exp(-2c_\epsilon\sqrt B))$. The exceptional contribution
is $O(Z2^{2w}\exp(o(B))/P^2)$. Above $P^4$ the deterministic
bound is $O(mZ2^{2w}/P^4)$ since each label has $O(m)$ prime
factors. These estimates concern a common upper bound for
all cuts and predecessors. Markov at $e^{-w}$ therefore
discards only a vanishing probability. Together with no hits
and distinct coordinates, this proves (3) for the specified
row with positive conditional probability. Apply (14).

### The other rows

Fix one such center. The vertices $u-s,u\pm h-s$ already
satisfy (3). The other vertices are $u+dh-s$ with
$$
 \begin{array}{ll}
   d=2r-1,2r
       & \text{for the central placement},\\
   d=2r-1,2r,-2r,-2r+1,-2r+2,-2r-1
       & \text{for all three placements together}.
 \end{array}
$$
Write $b_0=2$ or $6$ for the number of functions of $r$.
Apply the same hit exclusions to these labels on both sides.
At each prime the excluded rows form a union of $h_q=O(\sqrt B)$
residue classes modulo $q$, since $R_{-2w}<p$ and the slopes
are invertible. The bound of (15) gives
$$
       \sum_{q>P} h_q/q\le2b_0\mu_\epsilon+o(1),\qquad
                          \max_{q>P}h_q/q=o(1).
$$
For a uniform row in $[N,2N)$ the probability of avoiding all
exclusions equals $\prod_{q>P}(1-h_q/q)+o(1)$ uniformly.
At each fixed order of inclusion and exclusion the total
rounding error is $m^{O(1)}/N$ by CRT. The Bonferroni error
in the independent model is bounded by $O(1)^j/j!$ at
order $j$, so take $j$ large after fixing the tolerance.
The product is at least $\exp(-2b_0\mu_\epsilon)-o(1)$,
which is at least $\exp(-b_0/(16\ln2))-\epsilon/2$ for
sufficiently small $c_\epsilon$.

For the other primes the mean cost at each label in (16)
after scaling is at most
$$
 O\left(Z2^{-k}\left[
  \frac{1}{\max(P,R_k)\ln P}
               +\frac1p+\frac{P^4}N+\frac m{P^4}\right]\right).
$$
Use the residue counts for $q\le P^4$ except $p$, where the
trivial bound suffices. As before this proves (3) outside
$o(N)$ additional rows. The same definition of the exclusions
works throughout the cell using the common bound for the
tail sums.

Finally (2) needs the marked near labels $y+dh$ at the moving
vertices to have $2^{n+w}\mid\varphi(y+dh)$. Each such label
contains all the primes of $y$. Except at $O(N/B)$ rows each
also has at least $B/2$ additional prime factors in
$(P,N_{\min}^{1/5})$, excluding $p$, where $N_{\min}$ is the
minimum row count in the cell. In fact the number of these
prime factors has mean $B-\ln B+O(1)$ by Mertens' theorem
and variance $O(B)$ by CRT, with aggregate rounding error
$O(N_{\min}^{2/5}/N)$ for pairs. Apply Chebyshev and use
$w=o(B)$. As in §4 only the vertex $y$ survives in (8) at
the marked slot. This proves (2) and leaves the densities
in (4), completing the construction.
