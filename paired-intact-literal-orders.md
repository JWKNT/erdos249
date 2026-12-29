# Deterministic orderings in a short divisor interval

The first two incidence estimates of
[Literal Incidence](paired-intact-literal-incidence.md)
extend to **every subset** of the short interval when we
sum over depths. In particular they hold simultaneously
for all prefixes of every ordering of the divisor indices.
The ordering may be chosen with knowledge of the trial and
row, before averaging over starts. The key extra average is
over the difference of the two depths. It removes local
dependence even for subsets chosen using the factorizations
of the divisors.

## 1. Statement

Keep the original odd pairing of [Disjoint](paired-disjoint.md)
and the ordinary consecutive scan or central taper of
[Literal Incidence](paired-intact-literal-incidence.md).
Write
$$
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{p\le P}p,\quad
 v=\varphi(\Pi)/\Pi,\quad D=\sqrt X\exp(-B^4).
$$
Take $1\le\Lambda\le m/B^2$ and put
$$
       \eta=\Lambda B/m,\quad
       \mathcal D=[D(1-\eta),D(1+\eta)]\cap\mathbb N.
$$
For any $E\subseteq\mathcal D$ put
$$
      \mu_E=v\sum_{d\in E}1/d,\qquad
      H_E(n)=\sum_{d\in E,\ d\mid n}\mathbf1_{(n/d,\Pi)=1}.
$$
These count actual proper-divisor terms, since the inputs
throughout lie in $[X,5X]$.

Use any bounded number of columns with offsets $b$ and
depths $1\le j\le 3m$, with the physical addresses $b+j$
distinct. In particular one can use the four remote columns
and the four reference columns at a fixed row and reference.
Let $I,I'$ be collections of addresses given by a bounded
number of intervals of depths per column, and write
$R_E(I)=\sum_{z\in I}H_E(t+z)$. The following estimates hold
uniformly in the indicated data and arbitrary subsets $E,F$:
$$
 \begin{aligned}
  \mathbb E R_E(I)&=|I|\mu_E+O(X^{-.3}),\\
  \mathbb E\sum_{\substack{z\in I,\ z'\in I'\\z\ne z'}}
             H_E(t+z)H_F(t+z')
       &= |I||I'|\mu_E\mu_F+O(\Lambda^2 B^4/m),\\
  \mathbb E R_E(I)R_F(I')
       &= |I||I'|\mu_E\mu_F+|I\cap I'|\mu_{E\cap F}
                                      +O(\Lambda^2/B).
 \end{aligned}                                                   \tag{1}
$$
The omitted diagonal correction in the second line costs
$O(\Lambda^2/m)$, since $\mu_E\ll\Lambda/m$. In particular
if $\Lambda$ is fixed then the errors in all three lines
tend to zero in absolute terms.

The first line follows by complete periods modulo $d\Pi$
for each $d$ and $\Pi=X^{.1/\ln2+o(1)}$. We prove the
second line in §§2–3 and treat the diagonal in §4.

## 2. Expanding the local probabilities

Fix one column and depth interval per collection, with
lengths $L,L'\le3m$. Write $\Delta=b'-b+j'-j$ for
the difference of the physical addresses. For any integer
$q\ge1$, the number of depth pairs satisfying
$q\mid\Delta$, $\Delta\ne0$, is
$$
                    LL'/q+O(m).                                \tag{2}
$$
Indeed count the second depths for each first depth, allowing
one further loss for $\Delta=0$.

Write $d=ga$, $d'=gc$, $g=(d,d')$, so $(a,c)=1$.
As in [Literal Incidence §3](paired-intact-literal-incidence.md),
the probability of this pair at distinct addresses is zero
unless $g\mid\Delta$. When $g\mid\Delta$ it equals
$$
          \frac g{dd'}\left(V+O(m^{-10})\right),\qquad
                    V=\prod_{p\le P}V_p.
$$
In fact the progression of starts has length
$\gg g\exp(2B^4)$. There are at most two forbidden residues
per prime, or $V=0$ due to an impossible test. In the former
case use Bonferroni through degrees $2\lceil B\rceil$
and $2\lceil B\rceil-1$. The independent probabilities
differ by at most $(O(\ln B))^{2\lceil B\rceil}/(2\lceil B\rceil)!$
by Mertens. There are $\exp(O(B^2))$ residue classes counted
in all, each with rounding error $O(1)$ in the counts,
also for the central taper by summation by parts.
This gives the stated precision.

Put $r_p=\mathbf1_{p\mid\Delta/g}$. The local probabilities
from Literal Incidence are equivalently
$$
 \frac{V_p}{(1-1/p)^2}=
 \begin{cases}
      \dfrac p{p-1}(1-r_p),& p\mid ac,\\[4pt]
      1-\dfrac1{(p-1)^2}+\dfrac{p}{(p-1)^2}r_p,&p\nmid ac.
 \end{cases}
$$
Each expression has value one at $r_p=1/p$. Expand their
product as $\sum_{\ell\mid\Pi}c_\ell\mathbf1_{\ell\mid\Delta/g}$,
with coefficients depending on $a,c$. Then
$$
   \sum_{\ell\mid\Pi}\frac{c_\ell}{\ell}=1,\qquad
   \sum_{\ell\mid\Pi}|c_\ell|
      =v^{-1}2^{\omega_P(ac)},                                 \tag{3}
$$
where $\omega_P$ counts distinct prime divisors through $P$.
Indeed each local absolute sum is $p/(p-1)$ times two
or one respectively. The formula includes $p=2$.

Sum the probabilities over depth pairs with $\Delta\ne0$
at fixed $d,d'$ using (2) for $q=g\ell$ and then (3).
For $g\le m$ the result is
$$
        \frac{LL'v^2}{dd'}+
          O\left(\frac{mvg}{dd'}2^{\omega_P(ac)}\right).
$$
To sum the error over arbitrary subsets, use the whole
ambient interval. Write $Y=D/g$. Over
$a\in[Y(1-\eta),Y(1+\eta)]$ the sum of
$2^{\omega_P(a)}=\sum_{\ell\mid(a,\Pi)}1$ is $O(\eta Y B)$,
since $\sum_{\ell\mid\Pi}1/\ell\ll B$ and the number of
divisors of $\Pi$ is $X^{o(1)}$. The same holds for $c$.
Dropping coprimality now costs nothing for the upper bound.
The total error is
$$
        \ll mv\eta^2 B^2\sum_{g\le m}1/g
        \ll\Lambda^2 B^4/m .                                   \tag{4}
$$

## 3. Large common divisors

In the main term, restoring all pairs with $g>m$ costs
$O(\Lambda^2/m)$. Indeed for $d\ne d'$ one has
$g\le2D\eta$ by divisibility of $d-d'$, leaving
$O(\eta D/g)$ choices per index. Sum $1/g^2$ for $g>m$.
The case $d=d'$ is negligible by the size of $D$.

For the actual joint probabilities at $\Delta\ne0$, use
the upper bound $O(g/D^2)$ per pair, with $g\mid\Delta$.
Equal indices cost only $X^{-1/2+o(1)}$ per depth pair
by the divisor bound for $\Delta$. The other pairs with
$g>m$ cost altogether at fixed depths
$$
              \ll\eta^2\sum_{g\mid\Delta,\ g>m}1/g.
$$
Each such $g$ has a divisor $m<d_0\le m^2$, or a prime
factor above $m^2$. For the first alternative multiply
prime factors until first crossing $m$, if all are at
most $m$. A prime factor in $(m,m^2]$ itself works.
Using $\sum_{d\mid\Delta}1/d\ll B$ as in Literal Incidence,
we bound the last divisor sum by
$$
      \ll B\sum_{m<d_0\le m^2,\ d_0\mid\Delta}1/d_0
              + B\sum_{p>m^2,\ p\mid\Delta}1/p .
$$
The second term is $O(1/m)$ as there are $O(m/B)$ primes.
By (2) the first term summed over all depth pairs is
$$
        \ll B\sum_{m<d_0\le m^2}(m^2/d_0^2+m/d_0)
        \ll m B^2 .
$$
Multiplication by $\eta^2$ gives the same bound as (4).
This proves the second line of (1).

## 4. Pairs at the same address

In fact the diagonal has a sharp estimate for full intervals.
Let $U,U'$ be fixed finite unions of intervals in $[-1,1]$
and set $E=D(1+\eta U)\cap\mathbb N$, $F=D(1+\eta U')\cap\mathbb N$.
Then at each input
$$
   \mathbb E\big(H_E(n)H_F(n)-H_{E\cap F}(n)\big)
         =\big(|U||U'|+o(1)\big)\eta^2 v^3\ln D.                \tag{5}
$$
For arbitrary subsets the same quantity is nonnegative
and bounded by the result for $U=U'=[-1,1]$. Summing
this bound over all common addresses and using the
first line of (1) for equal indices proves its last line.

To prove (5), write $d=ga$, $d'=gc$, $(a,c)=1$ and
$n=gacu$. Exactly $a,c,u$ must be coprime to $\Pi$.
Put $Y=D/g$ and $W=\eta Y$. Distinctness forces
$g\le2D\eta$, so $W\ge1/2$. The probability for fixed
$g,a,c$ is $O(1/(gac))$ since $X/(gac)\gg g$. Each $g$
therefore costs $O(\eta^2/g)$ by interval counting.
Keep $g\le D\eta\exp(-B^2)$. The loss $O(B^2\eta^2)$
is negligible. The one-variable sieve of
[Literal Incidence §4](paired-intact-literal-incidence.md)
gives the probability $(1+o(1))v/(gac)$ after the
restriction on $u$, since $X/(gac)\gg\exp(2B^4)$.
Likewise $W\ge\exp(B^2)$ gives the reciprocal sum
$(|U|+o(1))\eta v$ for admissible $a$, and similarly for
$c$. In the bounding rectangle the diagonal $a=c$ costs
$O(W)$ pairs. Away from it any common prime must divide
$a-c\ne0$ and hence is at most $2W$. Thus coprimality
above $P$ costs at most
$$
       \ll\sum_{P<p\le2W}(W/p+1)^2\ll W^2/P=o(W^2v^2)
$$
pairs. Equation (5) follows since the retained harmonic
sum is $(1+o(1))\ln D$. In the expected pair mass, the
normalized logarithm $\ln g/\ln D$ consequently tends to
uniform on $[0,1]$ when $|U||U'|>0$.

The estimates concern the original arithmetic incidence.
They do not determine the signed gain on the unmodified lists.

## 5. Quantitative estimates for single indices

Restrict $I$ to depths $1\le j\le M=\lfloor m/2\rfloor$.
Give each column its fixed sign $\sigma_b=\pm1$. For
$z=b+j$ put
$$
  R_d=R_{\{d\}}(I),\qquad
  T_d(k)=\sum_{z\in I}H_{\{d\}}(t+z)
                    e(k\sigma_b\varphi(d)/2^j),
  \qquad e(y)=\exp(2\pi\mathrm i y).
$$
Thus the sign refers to the original paired turn at the
given divisor and depth. Let $F(t)$ be arbitrary with
$|F|\le1$, the same function for all indices. For every
fixed $C_0>0$, uniformly in $1\le |k|\le m^{C_0}$, $k$
an integer, we have
$$
 \boxed{\begin{aligned}
   \sum_{d\in\mathcal D}
      |\mathbb E F(R_d-|I|v/d)|
       &\ll \sqrt{\Lambda}+\Lambda m^{-\delta+o(1)},\\
   \sum_{d\in\mathcal D}|\mathbb E F T_d(k)|
       &\ll \sqrt{\Lambda}+\Lambda m^{-1/4+o(1)},\\
             \delta&=1-\frac{1+\ln\ln 2}{\ln2}
                         =.08607\ldots .
 \end{aligned}}                                                \tag{6}
$$
These bounds give relative savings when $|I|\asymp m$
and $\Lambda\to\infty$, since the sum of the single-index
means is then $\asymp\Lambda$. The test $F$ can in particular
use the intact comparison at frequency one.

## 6. Truncating the multiplicity

Put $H=H_{\mathcal D}$ at one input. Write
$$
     Z=\exp(m/B^4),\quad
     A(n)=\sum_{m^3<p\le Z}\nu_p(n),\qquad
     I_c(\alpha)=c-\alpha+\alpha\ln(\alpha/c).
$$
For fixed $2<\alpha<4$ we claim
$$
 \begin{aligned}
   \mathbb E H\mathbf1_{A(n)>\alpha B}
      &\le \eta m^{-I_2(\alpha)+o(1)},\\
   \mathbb E H(H-1)\mathbf1_{A(n)\le\alpha B}
      &\le \eta^2 m^{1-I_4(\alpha)+o(1)} .                      \tag{7}
 \end{aligned}
$$
For the first line of (7) upper-bound the scan by summing
over $n=dq$ in the rectangle of the $d$ band
(enlarged to one interval of length $\asymp D\eta$) and
$1\le q\le10X/D$, dropping the roughness test. The total
normalized cost is $O(\eta)$. In this independent rectangle
the probability of $p^2\mid dq$ for some $m^3<p\le Z$ is
$O(m^{-3})$ by the three elementary divisibility bounds,
since both lengths exceed $Z^3$. Apart from this, $A(n)$
equals the sum $N$ of distinct tested primes dividing the
two coordinates, counted separately. Put $z=\alpha/2>1$
and $K=\lceil\alpha B\rceil$. Then
$$
  \mathbf1_{N>\alpha B}
       \le z^{-\alpha B}\sum_{i\le K}\binom Ni(z-1)^i.
$$
For $N\ge K$ the polynomial is at least its value $z^K$
at $K$. Every joint divisibility probability in these moments
is at most twice the product of $1/p$ over its tests, since
$Z^K=X^{o(1)}$. By Mertens the expectation of the right side is
$$
    \le 2z^{-\alpha B}\exp\big(2(z-1)(B+o(B))\big)
          =m^{-I_2(\alpha)+o(1)} .
$$
As $I_2(\alpha)<3$, this proves the first line.

For the second line put $w=\alpha/4\in(1/2,1)$. We will use
the elementary estimate
$$
   \frac1{|J|}\sum_{k\in J\cap\mathbb N}w^{A(k)}
                 \ll m^{o(1)}(1+\ln T)^{w-1}                 \tag{8}
$$
for any interval of length $|J|\gg1$ with
$T/m^3\le |J|\le T$ and $1\le T\ll X^2$.
For $\ln T\le B^8$ use the trivial bound. Otherwise restrict
the count to the distinct primes between $m^3$ and
$\min(Z,\exp((\ln T)/B^4))$. Their reciprocal sum is
$\ln\ln T+O(\ln B)$ by Mertens. Expand the product of
$1-(1-w)\mathbf1_{p\mid k}$ through even degree
$2\lceil B^2\rceil$ as a pointwise Bonferroni upper bound.
The sum of rounding errors in averages is at most
$T^{O(1/B^2)}/|J|$ since all monomials have distinct moduli
at most $T^{O(1/B^2)}$. In the independent model the tail
costs at most $(O(B))^{2\lceil B^2\rceil}/(2\lceil B^2\rceil)!$
by Bonferroni. The independent product now gives (8).

Return to $n=gacu$ as in §4. Ignore all roughness and
coprimality. On a dyad $G\le g<2G$ set $Y=D/g$ and use
intervals enclosing the $a,c$ bands of lengths $\asymp\eta Y$.
They have lengths $\gg1$ on the relevant dyads. For each
$g,a,c$ sum over $1\le u\le 10X/(gac)$.
Here $X/(gac)\asymp g \exp(2B^4)\gg G$ and $\ln Y$ differs from
$\ln(D/G)$ by $O(1)$. Since $w^{A(n)}$ factors exactly across
the four variables, (8) on $u,a,c,g$ in that order bounds
the normalized weighted count in this dyad by
$$
   \ll \eta^2 m^{o(1)}
       (1+\ln G)^{2w-2}(1+\ln(D/G))^{2w-2}.
$$
For the finitely many interval types needed one may take $T$
a constant times the larger of the variable scale and one.
Summing on dyads costs $O(m^{4w-3})$ for the product of the
two log weights, by separating $G\le\sqrt D$ from the rest
and using $2w-2>-1$. Multiply by $w^{-\alpha B}$, since
on the lower tail $w^{A(n)-\alpha B}\ge1$. This yields
the second line of (7).

For the first line of (6), it suffices to bound
$\mathbb E|R_E(I)-|I|\mu_E|$ by the given quantity for
arbitrary $E\subseteq\mathcal D$, by separating the real
and imaginary parts of the summands on the left into their
two signs. Use $\alpha=2/\ln2$, so
$I_2(\alpha)=I_4(\alpha)=2\delta$. Write $R^*$ for
$R_E(I)$ retaining only contributions at $n$ with
$A(n)\le\alpha B$. By (7),
$$
  \mathbb E(R_E(I)-R^*)\le \Lambda m^{-2\delta+o(1)}.
$$
In $\mathbb E(R^*)^2$ equal occurrences cost $O(\Lambda)$,
same-address distinct pairs cost $\Lambda^2m^{-2\delta+o(1)}$
by (7), and the distinct-address contribution is at most
the uncut one of (1). Subtracting the square of the mean
leaves variance at most $O(\Lambda)+\Lambda^2m^{-2\delta+o(1)}$.
Cauchy and the discarded first moment prove the result.

One other consequence comes from taking $\alpha=\exp(1)$
in (7), where $I_4(\alpha)=2I_2(\alpha)=2(2-\alpha\ln2)$.
Writing $\delta'=2-\exp(1)\ln2$ gives
$$
 \sum_{z\in I}\mathbb E H(t+z)\mathbf1_{H(t+z)\ge2}
              \le \Lambda m^{-\delta'+o(1)}
                     +\Lambda^2m^{-2\delta'+o(1)} .
$$
In particular a typical scan point has no collision at any
one input even when $\Lambda=m^\theta$ for fixed
$0<\theta<\delta'$.

## 7. Two angles at distinct addresses

Choose constants $|c_d|\le1$ so that
$c_d\mathbb E F T_d(k)=|\mathbb E F T_d(k)|$.
By Cauchy it suffices to prove
$$
       \mathbb E\left|\sum_{d\in\mathcal D}c_dT_d(k)\right|^2
                \ll\Lambda+\Lambda^2m^{-1/2+o(1)}.             \tag{9}
$$
An identical occurrence paired with itself costs at most
$O(\Lambda)$ by (1). For distinct addresses we detail
the quantitative use of
[Literal Digits §§2–4](paired-intact-literal-digits.md).
Fix the two columns and the lag $s=j'-j$, and freeze
$y=t+j$ on the original scan as there. This costs
$X^{-1+o(1)}$ per choice of labels by bounded variation and
the divisor bound. At fixed lag the two inputs have fixed
distinct offsets from $y$. Their distance in absolute
value is denoted by $\Delta$.

The resulting measure counting the representations of
this pair has mass $O(\Lambda^2/m^2)$. Indeed repeat
[Literal Incidence §3](paired-intact-literal-incidence.md)
with $[D(1-\eta),D(1+\eta)]$. For $g=(d,d')\le X^{.05}$
the two intervals for $a=d/g,c=d'/g$ have lengths
$\gg X^{.44}$. Even dropping coprimality above $P$,
averaging $V$ as there gives an upper bound for their
contribution at fixed $g\mid\Delta$ of
$$
       \ll \frac{\eta^2}g
          \left(v^2\prod_{\substack{p\le P\\p\mid\Delta/g}}
                               (1-1/p)+X^{-.25}+m^{-10}\right).
$$
The Euler sum from that section and the crude
$X^{-.05+o(1)}$ cost of larger $g$ give the assertion.

The restriction to $g\le\exp(B^3)$ and the preimage
bounds from Literal Digits §3 apply with no change.
They discard mass $O(m^{-10})$ per lag, as the estimates
there use only $d,d'\le2D$ and the bound $O(g/D^2)$ per
pair. If the remaining measure has mass below $m^{-4}$,
discard it. Otherwise normalize to probability. The two
totients fit in $2M$ bits together and each vector has
probability at most
$$
       m^4\exp(O(B^3))D^{-2}\le 2^{-2M}\exp(O(B^4)).
$$
As a record use $c_d,c_{d'}$ each rounded to mesh
$m^{-3}$ on the complex disk. This costs $O(B)$ bits,
and rounding in (9) costs $O(\Lambda^2m^{-3})$ summed
over all pairs by (1).

The conditional entropy deficit of these bits given the record
is $O(B^4)$ in nats. For $w=\lceil(C_0+5)\log_2m\rceil$,
use the leading $w$ fractional bits of each marked turn
$\varphi(d)/2^j,\varphi(d')/2^{j+s}$ before signs and
multiplication by $k$. For depths at least $w$, this gives
the unit in (9) to error $O(m^{-5})$, and its value on
the uniform grid has mean zero. The joint blocks are
disjoint for depths $j$ in any residue class modulo $w$.
Thus by conditional subadditivity their entropy deficits
sum over $j$ to $O(wB^4)$. Pinsker and Cauchy bound the
sum over depths of conditional total variation from the
uniform grids, averaged over the record, by
$O(\sqrt{mwB^4})$. The $O(w)$ smaller depths also fit.
Multiply by the mass $O(\Lambda^2/m^2)$ and sum over
$O(m)$ lags to obtain the asserted
$\Lambda^2 m^{-1/2+o(1)}$ bound for distinct addresses.

## 8. Two angles at one address

Here the joint entropy of the two totients can be small
because of their large common divisor. Instead consider
the single signed integer
$$
              R=\varphi(ga)-\varphi(gc),
$$
in the notation of §4. Again freeze $y=t+j$, so the
measure on ordered pairs of distinct indices at this
one input is independent of $j$. By (5) it has mass
$O(\Lambda^2/(mB))$.

Discard $g>D\eta\exp(-B^3)$ using the crude bound of §4,
at cost $O(B^3\eta^2)$ before summing depths. We may
also suppose each of $g,a,c$ has $\Omega$ at most
$100B$ and each prime $p$ dividing it has
$\Omega(p-1)\le100B$, where $\Omega$ counts prime
factors with multiplicity. Indeed for integers through
$T\le2D$ there are $O(Tm^{-30})$ exceptions by Literal
Digits §3. Use the bound $O(g/D^2)$ per pair, the
unrestricted $O(D/g)$ choices for each of $a,c$, and
dyadic summation in $g$ to obtain cost $O(m^{-29})$.
Consequently each of $g,ga,gc$ has multiplicity at most
$\exp(O(B^2\ln B))$ for a prescribed value of its totient,
by the factor assignment of Literal Digits §3.

For fixed $g$, the mass at each integer $R$ is at most
$\exp(O(B^2\ln B))/D$. Indeed $a$ has $O(D/g)$ choices
and then $\varphi(gc)$ is determined. For $R=0$ the sum
over the retained $g$ is negligible by the cutoff.
For $R\ne0$ the key fact is
$$
           \varphi(g)\mid R
$$
since $g$ divides both indices. Thus there are at most
$\tau(|R|)\exp(O(B^2\ln B))$ possible $g$, where $\tau$
is the divisor count. Discard $R$ with
$\tau(|R|)>\exp(B^3)$ at cost
$$
   \ll D^{-1}\exp(O(B^2\ln B)-B^3)
            \sum_{1\le l\le2D}\tau(l)^2
   \ll \exp(-B^3/2).
$$
For the last estimate use $\tau(l)^2\le\tau_4(l)$ by
checking prime powers and count ordered quadruples with
product at most $2D$ by three harmonic sums.

Every remaining atom therefore has mass
$\le\exp(O(B^3))/D$. Encode $R$ by its residue modulo
$2^{M+2}$, which determines it. If the remaining mass
is below $m^{-4}$ discard it. Otherwise normalize as in
§7, with the same rounded record and conditional entropy
deficit $O(B^4)$, now for $M+2$ bits. The same block
argument applies to the single unit $e(k\sigma_b R/2^j)$.
The contribution is bounded by
$$
      \ll \frac{\Lambda^2}{mB}\sqrt{mwB^4}
                  +m B^3\eta^2 + O(m^{-2})
      \ll \Lambda^2m^{-1/2+o(1)} .
$$
This proves (9) and hence (6).
