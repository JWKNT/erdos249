# How many denominator factors can occur across all depths?

The [dual structure theorem](dual_structure.md) bounds the least common
multiple of the reduced denominators of accurate integer approximations at
a **single** depth. Here we include all depths up to $X$. The key step
is to transfer relations from different depths to a common, shorter
interval using the [polynomial approximation lemma](slope-jump.md).
The result constrains how many different factors may occur. A fixed
factor such as $2-x$ could still persist indefinitely.

All logarithms are natural. Put $a_n=\varphi(n)/2$ for $n\ge3$ and let
$E$ denote forward shift. Fix $c>0$. At depth $K$ use the integer interval
$I_K=[K+3,N_K]$ and all pairs

$$
 P\in\mathbb R[x],\quad \deg P\le K,\quad \|P\|_\infty\le1/2,\quad
 b\in\mathbb Z^{I_K},\qquad
 \max_{n\in I_K}|(P(E)a)_n-b_n|\le e^{-cK}.
$$

The norm on polynomials here is the maximum absolute coefficient. Take
either $N_K=\lfloor K^A\rfloor$ for fixed $A\ge4$ or
$N_K=\lfloor e^{\sqrt K}\rfloor$. At each sufficiently large $K$, the
reduced denominator of the pair is defined by restriction to
$[K+3,K^4]$ as in [dual_structure.md](dual_structure.md). Normalize its
sign by making the leading coefficient positive. For a fixed sufficiently
large starting depth $K_0$, let $\mathcal Q(X)$ be the primitive least
common multiple of all these denominators for $K_0\le K\le X$. The
least common multiple of an empty family is $1$.

**Theorem.** Write $M$ for Mahler measure. As $X\to\infty$,

$$
 \log M(\mathcal Q(X))\le (\gamma+o(1))\log X,\qquad
 \deg\mathcal Q(X)\le (\gamma/c+o(1))\log X,
 \tag{1}
$$

where $\gamma=A/(A-1)$ for $N_K=\lfloor K^A\rfloor$ and $\gamma=1$
for $N_K=\lfloor e^{\sqrt K}\rfloor$. In particular the original
$K^4$ intervals give $\gamma=4/3$. The initial finite set of depths
included by the choice of $K_0$ has no effect on the asymptotic bounds.
The constant $1$ for the longer intervals is an upper bound, with
no assertion that equality is attained.

## 1. Exact relations on the longer intervals

For each pair the dual theorem gives coprime $Q,U\in\mathbb Z[x]$
over $\mathbb Q[x]$, with $Q$ the primitive reduced denominator,
$d=\deg Q=O_c(\log K)$, $\deg U\le K+d$ and

$$
 M(Q)\le K^{1+o(1)},\quad \|Q\|_1\le K^{O_c(1)},\qquad
 \|QP-U\|_\infty\le e^{-cK+o(K)}.
$$

Here $\|\cdot\|_1$ is the sum of absolute coefficients. The identity

$$
 Q(E)b=U(E)a
 \tag{2}
$$

holds for $K+3\le n\le N_K-d$. In fact the integer discrepancy is
bounded by
$\|Q\|_1 e^{-cK}+(K+d+1)(N_K+K+d)e^{-cK+o(K)}=o(1)$
because $\log N_K=o(K)$. This proves the extension even for
$N_K=\lfloor e^{\sqrt K}\rfloor$.

For every nonconstant irreducible $R$ dividing $Q$, we have

$$
 \sigma(R)=\frac{\log M(R)}{\deg R}\ge c-o(1).
 \tag{3}
$$

This is the factor estimate in Section 7 of the dual theorem. All
estimates at a given depth are uniform in the pairs.

## 2. A common interval for a block of depths

Set $t=\lceil X\log X\rceil$, $B=t+3$,
$H=\lceil t(\log t)^6\rceil$. Consider only the depths $K\le X$ with

$$
 N_K\ge H+t.
 \tag{4}
$$

Let $Q_{\rm block}$ be the least common multiple for this block. We claim

$$
 \log M(Q_{\rm block})\le (1+o(1))\log X .
 \tag{5}
$$

The smallest depth satisfying (4) tends to infinity, so (3) holds with
$c-o(1)$ uniformly in this block.

Take a maximal prime polynomial power $R^m$ in $Q_{\rm block}$, meaning
that $R$ is primitive irreducible and $m$ is its multiplicity. Choose
a depth and pair with that multiplicity in (2). Write $Q=JR^m$,
$\ell=\deg J$, $d_0=m\deg R$. Thus $d=\ell+d_0$. Use $b_0=J(E)b$
and $P_0=JP$. The resulting approximation has error at most
$\|J\|_1 e^{-cK}$ through $N_K-\ell$, and $R^m(E)b_0=U(E)a$
through $N_K-\ell-d_0$. Here $\|J\|_1\le2^\ell M(Q)=X^{O_c(1)}$.

Apply [Section 2 of slope-jump.md](slope-jump.md) to $R^m$ with
$\Delta=t-K-\ell$. Its hypotheses hold since
$d_0+\log M(R^m)=O_c(\log X)$ and
$2d_0\le\Delta\le t\le\lfloor X\exp(\sqrt{\log X})\rfloor$
for large $X$. This gives $v\in\mathbb Z[x]$ and $V,W\in\mathbb R[x]$
with

$$
 v-V=R^m W,\qquad R\nmid v,\qquad
 \deg v,\deg V\le\Delta,\quad \deg W\le\Delta-d_0,\qquad
 \|V\|_1\le\exp(-\sigma(R)\Delta+O_c((\log X)^2)).
$$

On $[B,H]$ define $b'=v(E)b_0$ and take $P'=VP_0+WU$.
Then $\deg P'\le t$ and

$$
 b'-P'(E)a=V(E)(b_0-P_0(E)a),\qquad
 R^m(E)b'=(vU)(E)a.
 \tag{6}
$$

The first identity is valid through $H$ and the second through $H-d_0$
since $H+\ell+\Delta\le N_K$. The first gives an error at most
$\exp(-ct+o(t))$ by (3), with uniform error terms. The second
has numerator degree at most $t+d_0$ and numerator coprime to $R$.
This transfer uses only the original exact relation on its own interval.
No assertion that a phase extends to $N_t$ is needed.

## 3. Combining powers without a circular degree bound

For any subset of the distinct maximal powers in the block with product
$D$ of degree $d_1=O_c(\log X)$, sum the corresponding rows and real
polynomials in (6). This uses at most $d_1$ pairs. The sum has error at
most $e^{-ct/2}$ for sufficiently large $X$. Its integer row $b_*$ and
real polynomial $P_*$ obey

$$
 D(E)b_*=U_*(E)a\quad(B\le n\le H-d_1),\qquad
 \deg P_*\le t,\quad \deg U_*\le t+d_1,\quad (D,U_*)_{\mathbb Q[x]}=1 .
 \tag{7}
$$

Indeed the numerator is the sum of the numerators in (6) multiplied
by the respective $D/R^m$. Modulo each $R$ only its own term survives,
and it is nonzero. Subtracting an integer polynomial from $P_*$ and the
corresponding combination of rows from $b_*$ reduces the real coefficients
to $[-1/2,1/2]$ and preserves coprimality.

We will show in Section 4 that, if also $\log M(D)=O_c(\log X)$, then

$$
 \log M(D)\le(1+o(1))\log t .
 \tag{8}
$$

This will imply (5) without assuming the degree bound for the full
block. Indeed if $M(Q_{\rm block})>X^2$, multiply distinct maximal
powers until the product first exceeds $X^2$ in Mahler measure.
Every individual power has Mahler measure at most $X^{1+o(1)}$ by
Section 1. Thus this product has $\log M(D)\le4\log X$ and
$d_1=O_c(\log X)$ by (3). Equation (8) gives a contradiction.
We now have $M(Q_{\rm block})\le X^2$ and the required degree bound
for the whole block. Applying (8) once more proves (5).

## 4. The estimate on the combined relation

This is the counting argument of
[dual_structure.md, Section 5](dual_structure.md), included to specify
the shorter interval it requires. Put

$$
 J_0=\lceil t\log t\rceil,\quad n=t+J_0+1,\quad
 H_0=\lceil t(\log t)^5\rceil .
$$

Form the matrix $A'$ with $n$ rows $(a_{i+j})_{B\le i\le H_0}$ for
$0\le j<n$. The first $n+d_1$ shifts are independent even through
$H_0-d_1$ by [integer interpolation](interpolation.md). In detail,
the endpoint there for this number of shifts and starting point $B$
is $O(t(\log t)^3(\log\log t)^2)=o(H_0)$.
Also $H_0+J_0<H$ for large $X$.

The set $\mathcal F=\{w\in\mathbb R^n:\|(A')^{\mathsf T}w\|_\infty<1/4\}$
embeds injectively in $\mathbb R^n/\mathbb Z^n$ and has volume at least
$t^{-(1+o(1))n}$. Indeed an integral difference in this set maps to an
integral vector of norm below $1/2$ and so is zero by full rank.
By Cauchy–Binet and the [minor estimate](determinants.md), the volume
factor of $(A')^{\mathsf T}$ is at most $t^{(1+o(1))n}$, since
$H_0+n=n^{1+o(1)}$ and $\binom{H_0}n=t^{o(n)}$. The cube section in
the image has volume at least $(C\sqrt{\log H_0})^{-n}$ for some
constant $C$. To see this, use a standard Gaussian in the image.
Each ambient coordinate has variance at most one. A union bound puts
at least half the mass in the cube of radius $\sqrt{4\log H_0}$
for large $X$. Its density is at most $(2\pi)^{-n/2}$, and rescaling
to radius $1/4$ gives the stated bound.

Take $L=\lfloor e^{ct/2}/(4(J_0+1))\rfloor$. Among the
$(L+1)^{J_0+1}$ integral polynomials $q$ of degree at most $J_0$ with
coefficients in $[0,L]$, some translate of $\mathcal F$ on the torus
contains at least $(L+1)^{J_0+1}\operatorname{vol}(\mathcal F)$ points
$qP_*$ with multiplicity, by averaging. Subtract one fixed polynomial
in this set. This gives at least that many distinct integral differences
$q$ with $\|q\|_\infty\le L$ and $qP_*-V_*\in\mathcal F-\mathcal F$
for some integral $V_*$ of degree below $n$. Thus $q(E)b_*=V_*(E)a$
through $H_0$, because the discrepancy is integral of magnitude below
$1/2+(J_0+1)L e^{-ct/2}<1$. Cross multiplication with (7) gives

$$
 qU_*=V_*D
$$

by independence of the $n+d_1$ shifts through $H_0-d_1$. The
polynomial $q$ is therefore an integral multiple of $D$ by
coprimality and primitivity.

Let $l=J_0+1-d_1$. The multiplication matrix with columns
$D,xD,\ldots,x^{l-1}D$ has column volume at least $M(D)^l$,
by Gram–Schmidt as in the polynomial approximation lemma.
Cauchy–Binet gives an $l$-row projection with determinant of absolute
value at least $M(D)^l/\sqrt{\binom{J_0+1}l}$. Map disjoint half-open
unit cubes at the integral multiplier vectors through this projection
of the multiplication matrix. Each image lies in the cube of radius
$L+\|D\|_1$, hence

$$
 (L+1)^{J_0+1}\operatorname{vol}(\mathcal F)
 \le \sqrt{\binom{J_0+1}l}
      \left(\frac{2(L+\|D\|_1)}{M(D)}\right)^l.
$$

Since $\|D\|_1\le2^{d_1} M(D)=X^{O_c(1)}$, taking logarithms gives
$d_1\log L+l\log M(D)\le (1+o(1))n\log t$.
Now $l\sim n$, proving (8).

## 5. Summing the blocks

For $N_K=\lfloor K^A\rfloor$ fix any $\beta$ with $1/A<\beta<1$.
All $K\in[X^\beta,X]$ satisfy (4) for large $X$, since
$H+t\ll X(\log X)^7$. Therefore for $f(X)=\log M(\mathcal Q(X))$,

$$
 f(X)\le f(X^\beta)+(1+o(1))\log X .
$$

Here $X$ may be real and only integer depths up to it are used.
For any $\eta>0$ iterate the inequality with $1+\eta$ in place of
$1+o(1)$ until the argument drops below the fixed threshold where
this bound begins. The final term is bounded independently of $X$.
Summing the geometric series yields
$\limsup f(X)/\log X\le 1/(1-\beta)$ after $\eta\downarrow0$.
Taking $\beta\downarrow1/A$ gives $A/(A-1)$.
For $N_K=\lfloor e^{\sqrt K}\rfloor$ the same proof works for every
$0<\beta<1$, giving the constant $1$.

Finally, after discarding a fixed finite set of initial depths,
(3) holds with $c-\eta$ in place of $c-o(1)$.
All new irreducible powers satisfy the corresponding degree bound.
The discarded finite product costs $O_\eta(1)$ in degree.
Letting $\eta\downarrow0$ gives the second part of (1).

## 6. Consequences for variation and parity

The number of distinct primitive irreducible factors up to sign that
have ever occurred at depths $K_0\le K\le X$ is

$$
 O_c\left(\frac{\log X}{\sqrt{\log\log X}}\right).
$$

Indeed take $h=\eta\sqrt{\log\log X}$ with $\eta>0$ small. Factors
of degree or log Mahler measure greater than $h$ cost at least $h$
in one of the two bounds in (1). All other factors are among the
integer polynomials of degree at most $h$ and coefficient norm at
most $2^h e^h$. There are $\exp(O(h^2))$ of these, which is at most
$\sqrt{\log X}$ on choosing $\eta$ small.

For a parity phase $P(0)=1/2$, its reduced denominator has nonzero
even constant coefficient by [the dual theorem](dual_structure.md).
Writing $v_2$ for the exponent of $2$, we have the additional bound

$$
 \sum_{R^m\parallel\mathcal Q(X)} m\,v_2(R(0))
 =v_2(\mathcal Q(X)(0))
 \le \frac{\log M(\mathcal Q(X))}{\log 2}
 \le (\gamma+o(1))\log_2 X.
$$

The sum uses distinct irreducibles up to sign with their full
multiplicities. Here $R(0)\ne0$ follows from the dual theorem, and
$|R(0)|\le M(R)$ follows from the product formula for Mahler measure.
Thus the history bound limits how many different even-constant factors
can be used. It leaves open repeated returns to old factors and
does not imply persistence of any single factor.
