# Twelve individually strict pairs per row

[Section 6](#6-twelve-pairs-by-changing-the-sieve-parameters) gives twelve pairs.
We first prove fourteen with the earlier sieve parameters.

The multiplicative lines in [the 22-pair construction](chen-22.md)
give its conclusions with **seven edges in the label count and
fourteen edges per resulting row**. We keep Sections 1–3, including
the restriction $\ell\le X^{.47715}$, but use a second moment in
place of two of the pointwise minor-arc bounds. The second moment
uses a second factorization, now at fixed value of the increment.

Use $L=\ln X$, $Y=UU'\le X^{.9543}$, $V=(X/Y)L^{C_1}$,
$D(e)=p-p'=D_*+bz$, and all the fixed data in Section 3 there.
The original sample $\mathcal E$ is a matching with
$|\mathcal E|\ge XL^{-O(1)}$. For each line allow the whole real
interval $I\subset[-V,V]$ with both sites in $[2.4X,2.7X]$.
For integer $z\in I$ we use the affine expression $D_*+bz$,
including off the prime sample. The two prime variables $p,p'$
here just denote their integral affine extensions. The real
observable is always the actual difference of the two entrance
tails, divided by $X$. We will prove the label bound
$$
  \#\{(A(z_*),\lfloor e^{D_0}T(z_*)/X\rfloor)\}
            \gg Xe^{D_0}L^{-O(1)}
$$
for sums $z_*$ of seven distinct edges, where $D_0=c_0\sqrt L$
for a sufficiently small absolute constant $c_0>0$.

## 1. How often a single increment can occur

For every integer $d_0$, over all the unsieved lines and their
integer parameters, the number of solutions of $D_*+bz=d_0$ is
$$
                       \le X^{.47715+o(1)}.                     \tag{1}
$$
The case $\ell=\ell'=1$ is immediate. In the active case, set
$a=dc'$, $a'=d'c$, $h=a-a'\ne0$, $r(t)=1-1/t$ and
$f_d(t)=t-1-r(t)/d$. With $t=\ell$, $u=\ell'$ the
[progression identities](chen-collision.md#3-four-distinct-forms-and-the-step-of-the-progression)
give
$$
 \big((c/d)r(t)-(c'/d')r(u)\big)p
       = f_d(t)-f_{d'}(u)-(2+(c'/d')r(u))d_0 .
$$
Indeed the common weighted expression $2W/F+2$ on the sample is
$(2+(c/d)r(t))p-f_d(t)$ on the first side.
Multiply by $dd'tu$. The coefficient of $p$ is then
$at-(ht+a')u$ and the right side is an integer polynomial
$G(t,u)$ of degree at most two in $u$. Consequently, for fixed $t$,
$$
 at-(ht+a')u\quad\text{divides}\quad
 B(t)=(ht+a')^2 G(t,at/(ht+a')).
$$
The denominator $ht+a'$ is nonzero for the primes in question.
This polynomial $B$ has bounded degree and is nonzero as a
polynomial. Indeed as $t\to\infty$ with all coefficients fixed,
$at/(ht+a')\to a/h\ne0$, so the unscaled right side above
grows as $t+O(1)$. For each of the boundedly many exceptional
$t$ with $B(t)=0$ allow every $u$. Otherwise $|B(t)|\le X^{O(1)}$
on our range, since $|d_0|\le X^{O(1)}$ whenever it occurs.
The divisor bound leaves at most $X^{o(1)}$ choices of $u$.
In every case $b\ne0$ leaves at most one $z$. This proves (1).

## 2. The unsieved finite measure

Let $J=\lceil 100D_0\rceil$, $Z=e^{100D_0}$. On each line
truncate $T(e)/X$ to $0\le j<J$ at the two sites, using the
Euler products through $Z$ and the actual linear prefactors at
$z$. Denote the result by $R(z,r)$ on divisibility record $r$.
The error on a true record is $o(e^{-D_0})$.
Use [the band majorants and their squared error bound (4)](chen-joint.md#2-a-nonnegative-majorant-with-record-labels)
for these $2J$ slots, with **no prime requirements**. Thus at
each $z\in I\cap\mathbb Z$ put mass $U_r(z)/X$ at
$(D_*+bz,R(z,r))$ for each record. Sum over the lines to get
$\nu$. These masses are nonnegative. The parameters with overflowing
true records total $o(XL^{-C})$ for every fixed $C$, so on deleting
them $\nu$ dominates $1/X$ times the retained sample counting
measure at its truncated labels.

For precision choose $c_0$ small enough that the expanded tests,
including their multiplicities, number at most $X^\xi$ per line
and have moduli $\le X^\xi$, where $\xi=10^{-6}$.
This is possible by the $\exp(O(D_0^2))$ bound there, also for
the overflow tests. Thus the total overflow bound follows by
summing $O(V e^{-50D_0}+X^\xi)$ over $O(Y)$ lines.
In particular $\|\nu\|_1\ll L^{O(1)}$ by the same rounding
and the model bound. Since each expanded term is a single
residue test of coefficient of absolute value one, the total
unnormalized mass at any one line parameter is $\le X^\xi$.
By (1) and Parseval, uniformly in real $t$,
$$
    \int_0^1 |\widehat\nu(\alpha,t)|^2\,d\alpha
     \ll X^{-.52285+\xi+o(1)} .                                 \tag{2}
$$
Here $\alpha$ is dual to the integer increment $D$, $t$ to $R$.

## 3. Minor arcs

For $|t|\le e^{D_0}$ the transform satisfies
$$
 |\widehat\nu(\alpha,t)|
 \ll X^{o(1)}\frac1Y\sum_{m\le X^\xi} X^\xi
       \sum_{\rm lines}\min\left(1,\frac1{V\|m b\alpha\|}\right).
                                                               \tag{3}
$$
Indeed on each expanded progression of modulus $m$ use geometric
summation and partial summation. The change of the real phase
costs $O((1+|t|)L^{O(1)})$ by the affine slope bounds.
For each line and modulus we used the full bound on the number
of terms. The factors $YV/X$ cost only powers of $L$.

Take the [Dirichlet approximation and multiplicity bounds](chen-22.md#4-counting-the-integer-equation-without-sieving),
$\alpha=u/q+x/X$ reduced in $u/q$ with
$q\le X^{.9544}$ and $|x|\le2X^{.0456}/q$.
Thus $|mbx|/X=o(1/q)$.
In the active case, for $q\ge X^{.0456}$ group the $b$ into
intervals of $q$ consecutive integers. The multiplication by
$m$ costs at most $m$ in the geometric bound there. By the
$X^{o(1)}$ multiplicity of each individual $b$, (3) gives
$$
       |\widehat\nu|\le X^{-.0456+3\xi+o(1)}.
$$
Together with (2) this gives a power saving beyond $X^{-1}$ for
the integral of the 14th power, since
$.52285+12\cdot.0456>1.07$.

For $q<X^{.0456}$ each residue of $mb$ has multiplicity
$\le m Y L^{O(1)}\tau(q)/q$. The nonzero classes of $umb$ cost
the harmonic sum as in the cited proof. The zero class keeps
the real displacement $mbx/X$. Hence
$$
 |\widehat\nu|\le X^{3\xi+o(1)}
                 \left(V^{-1}+\frac1{q(1+|x|)}\right).
$$
The same estimates for both denominator ranges apply when
$\ell=\ell'=1$ by using $V\ge X$ and $0<|b|\le L^{O(1)}$.
In fact a nonzero class costs $O(q/V)$ then, at most
$X^{-.0456}$ in the large range. In the smaller range
$q(1+|x|)\ll X^{.0456}$, so $q/V$ is absorbed by the second
term of the displayed bound.
A zero class requires $q\mid mb$, hence $q\le X^{\xi+o(1)}$
and the factor $q^{-1}$ can be inserted at cost $X^{\xi+o(1)}$.

Thus outside $q\le X^{.01}$, $|x|\le X^{.01}$ the small-denominator
arcs cost $O(X^{-1-.01})$ for the 14th moment. Indeed the
$V^{-1}$ term need only be integrated on a set of length
$O(X^{-1+.0912})$. For the other term use $d\alpha=dx/X$ and
sum over at most $q$ numerators, with
$\sum_{q>X^{.01}} q^{-13}\ll X^{-.12}$ and
$\int_{|x|>X^{.01}}(1+|x|)^{-14}dx\ll X^{-.13}$.
All these power savings absorb the $t$ range.

## 4. Major arcs

Here are details to avoid a loss of $X^{o(1)}$ on the major arcs.
Let $w=2+|t|$. For each line set $h=(q,b)$ and $d=q/h$, and
reduce $ub/q$ to $u'/d$. As in
[the one-line transform (6)–(7)](chen-joint.md#3-the-transform-on-one-major-arc),
after removing a constant phase the contribution of this line is
$V/X$ times
$$
 F_d(u')=\frac1V\int_I e(xbz/X)\,
  \mathbb E\left[e(u'Z_*/d)\sum_r U_r(Z_*)e(tR(z,r))\right]dz
$$
up to an error inside the normalization of size
$O(X^\xi q(1+|x|+|t|)L^{O(1)}/V)=O(X^{-.025})$.
Here $e(x)=\exp(2\pi i x)$ and $Z_*$ denotes independent uniform
prime-power residues. The error follows by splitting each expanded
term into classes modulo $d$ and rounding by partial summation.
Even summed over lines the error in the transform is
$O(X^{-.024})$ and its 14th power is negligible on arcs of total
length $O(X^{-1+.03})$.

Use $B_j(d)=\mathbf1_{d\ \mathrm{squarefree}}
 \prod_{p\mid d}\min(1,C j/p)^{1/2}$,
$j_l=\lceil16\ln w\rceil+l$. Uniformly in the line one has
$$
 \begin{split}
  \sum_{u'\bmod d}^{*}|F_d(u')|^2&\ll L^{O(1)},\\
  |F_d(u')|&\ll L^{O(1)}\sum_{l\ge0} e^{-l/4} B_{j_l}(d),\\
  |F_d(u')|&\ll L^{O(1)}\min(1,w/|x|),\\
  |F_d(u')|&\ll L^{O(1)} w^{-4}.
 \end{split}
$$
The first two are exactly the Parseval and conditional-character
arguments of the cited proof, now with all residues allowed and
no large-prime sieve. The $L^2$ error $e^{-50D_0}$ for the record
majorant gives the term $e^{-50D_0}B_J(d)$ as there. The third
follows by integrating each affine phase using $|b|V/X\ge L^{-O(1)}$
and $|\partial_z R|\le L^{O(1)}/V$.
For the fourth it suffices to consider $w\ge L^{C_0}$ with
$C_0$ arbitrarily large fixed. If $\ln d>w^{\alpha/2}$ for a
sufficiently small fixed $\alpha>0$, the second bound suffices
by the same large-denominator argument there. Otherwise omit
the primes of $d$ from the free band $(w^\alpha,w^{1/2}]$ at
cost $O(w^{-\alpha/2})$ in reciprocal mass. The additive
character is now fixed outside this band. Use
[the unsieved marked-prime proof](chen-22.md#a-window-for-several-affine-forms)
on the two forms, retaining $\lceil14\ln w\rceil$ slots to
make the truncation error $O(w^{-7})$ and taking the missed-hit
and factorial bounds $O(w^{-6})$ and enough marks for a saving
greater than six. The forms are distinct since the line supports
a genuine edge. The proof uses only that frozen prefactors lie
in $[2,3]$ up to negligible shifts, so it applies at every $z$
of integration. The omitted-prime and $L^2$ errors are handled
as in the cited transform.

Call the resulting sum of main terms $G(u)$. By the residue bound
of Section 3, the fraction of the $O(Y)$ possible lines with
$h\mid b$, measured relative to $Y$, is
$\ll L^{O(1)}\tau(h)/h$. This also holds in the inactive case
because $|b|\le L^{O(1)}$. Each $u'$ occurs at most $h$ times.
The triangle inequality in Euclidean norm over reduced $u$ and
the first estimate therefore give
$$
   \sum_{u\bmod q}^{*}|G(u)|^2
       \ll L^{O(1)}\left(\sum_{h\mid q}\tau(h)h^{-1/2}\right)^2
       \le L^{O(1)}\tau(q)^4 .
$$
The second estimate gives
$$
    |G(u)|\ll L^{O(1)}\sum_{l\ge0}e^{-l/4}U_{j_l}(q),\qquad
    U_j(q)=\sum_{h\mid q}\frac{\tau(h)}h B_j(q/h).
$$
As in [the summability estimate (12)](chen-joint.md#4-minor-arcs-and-the-joint-moment),
$$
 \sum_q\tau(q)^4\left(\sum_{l\ge0}e^{-l/4}U_{j_l}(q)\right)^8
                 \ll w^{1/10}.
$$
Indeed $U_j(p^a)=(a+1)p^{-a}+a p^{1-a}B_j(p)$ for $a\ge1$,
so the Euler factors at $p\le Cj$ are bounded absolutely,
and the others are $1+O((j/p)^4)$. This bounds the fixed-$j$
sum by $\exp(O(j/\ln(2j)))$ and weighted convexity gives the
assertion. Use two powers for the sum of squares, eight for
summability, two for $x$ decay, one for $w^{-4}$ and the
remaining one trivially. Integrating $\min(1,w/|x|)^2$ costs
$O(w)$, and $w^{1/10+1-4}$ is integrable. We have proved
$$
    \int_{-e^{D_0}}^{e^{D_0}}\int_0^1
      |\widehat\nu(\alpha,t)|^{14}\,d\alpha\,dt
          \ll L^{O(1)}/X .
$$

## 5. Extraction

Use integer orthogonality and the squared sinc majorant at
$e^{D_0}/5$ as in [the joint count](chen-joint.md#5-distinct-increments-in-the-same-narrow-tail-bin).
A label collision of two ordered seven-tuples requires equality
of their $D$ sums and difference at most $2e^{-D_0}$ for their
truncated real sums. The number of such collisions is at most
$X^{14} e^{-D_0} L^{O(1)}/X$ by the last display. This upper
bound already counts overlaps. There are $X^7 L^{-O(1)}$
ordered distinct selections on the surviving matching, also
after deleting any $O(\sqrt L)$ sites. Cauchy–Schwarz gives
the asserted label bound. The subtraction and bit comparisons
in [the tiny-error argument](chen-tiny.md#3-matching-and-avoiding-used-bits)
now use at most fourteen individually strict pairs per row.

## 6. Twelve pairs by changing the sieve parameters

The same proof in fact gives **six edges in the label count and
twelve per row** with the following parameters. In
[the restriction on the smaller factor](chen-22.md#2-a-quantitative-restriction-on-the-smaller-factor)
take $u=21/2$, $v=5/16$, $z=x^{1/u}$, $y=x^v$ and exclude
balanced semiprimes with both primes at least $x^{.47605}$.
Here $1/u+3v>1$ and the two factors in the switched triple
proof remain in $[x^{.29},x^{.71}]$ up to the same slack,
since the product of the first two is at least $x^{1/u+v}$
and at most $x^{2/3+o(1)}$. Normalize using $u$ in place
of 11. At the limiting sieve level the margin is
$$
 \begin{aligned}
  4f_*(u/2)&-\int_{1/u}^v\frac{F_*(u(1/2-a))}{a(1/2-a)}\,da
  -2\int_{1/u}^v\frac{\ln((1-a-v)/v)}{a(1-a)}\,da\\
  &-4\int_v^{1/3}\frac{\ln((1-2a)/a)}{a(1-a)}\,da
  -4\ln(.52395/.47605)> .001 .
 \end{aligned}
$$
Both triple integrals now contribute. These expressions follow
by integrating the second factor in the two regions of
[the switched calculation](chen-uniform.md#2-two-distribution-estimates).
The [integer certificate](experiments/adjacent/returns/chen_margin.py)
checks both parameter choices. Its second lower bound is
$0.001398958063$.

The same outward rounding applies with integration variable $ua$.
Both logarithms decrease with $a$, so their left endpoints give
the upper bounds. At scale $10^{12}$ the first term is at least
5890026266152 and the four subtractions are at most 4120292182837,
1349580852920, 35260795568 and 383493476764. This proves a
positive margin for sufficiently small positive sieve tolerances.

We may therefore require $\ell\le X^{.4761}$, giving $Y\le X^{.9522}$,
$V\ge X^{.0478}$. In the proof above replace $.47715$ by $.4761$,
$.52285$ by $.5239$, $.9543$ by $.9522$, $.9544$ by $.9523$, $.0456$ by $.0477$,
and $.0912$ by $.0954$. The multiplicity estimates in
[the integer count](chen-22.md#4-counting-the-integer-equation-without-sieving)
apply through $q\le X^{.0477}$ since this is still below both
active lower endpoints. The large-denominator saving in the
12th moment is sufficient because
$$
       .5239 + 10\cdot .0477 -31\xi =1.000869>1 .
$$
For smaller denominators the bound outside the major arcs
still saves a power beyond $X^{-1}$, using the tails of
$\sum q^{-11}$ and $\int(1+|x|)^{-12}dx$. On the major arcs
use two powers for the sum of squares, **six** for the Euler
product, two for $x$ decay, one for $w^{-4}$ and one trivially.
The Euler factors beyond $Cj$ are now $1+O((j/p)^3)$, giving
the same bound. Taking six edges instead of seven in Section 5
proves the improved assertion.
