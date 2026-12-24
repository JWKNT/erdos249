# Averaging Chen's sieve over equal-totient multipliers

Let $L=\ln X$. There is an absolute $\eta>0$ for which the following
holds whenever $Y\to\infty$, $Y\le X^\eta$. In particular one may use
a small **fixed power** of $X$. We use the sieve calculation in
[Chen's sieve for unequal slopes](chen-uniform.md).
Both distributions needed there can be averaged over multiplier
families. The key is to thin each family so that **every divisor**
occurs in a small proportion of its members.

There is a family $\mathcal C$ of $N=Y^{\alpha+o(1)}$ odd squarefree
integers $c$, all with the same totient $F=Y^{1+o(1)}$, where
$c/F=1+o(1)$ uniformly. Two choices are available.

* For $\alpha=5/7$ we have $v_2(F)=o(\ln Y)$.
* For some absolute $a_*>8/3$ and any fixed $5/2\le a\le a_*$ we may take $\alpha=1-1/a$
  and $v_2(F)=(1+o(1))\ln Y/(a\ln\ln Y)$.

For any fixed $H>0$ and any interval $I\subset[2.4X,2.7X]$ of
length at least $X/L^H$, all but $O_{C,H}(N^2 L^{-C})$ of the
**coprime** pairs $c\in\mathcal C,d\in2\mathcal C$ satisfy
$$
 \#\{n\in I:n=cp,\quad n+1=d\ell q\}
                    \gg_H \frac{|I|}{cd L^2}                 \tag{1}
$$
for every fixed $C>0$. Here $p,q$ are prime and $\ell$ is either
one or a prime with $X^{.09}<\ell<q$. We can impose
$\ell\le X^{1/2-\delta}$ for some fixed $\delta>0$, decreasing
$\eta$ if necessary. The number of coprime pairs is $(1-o(1))N^2$.
Each $n$ determines the entire representation by removing the prime
factors below $X^{.05}$ and ordering the rest. Thus the total supply
is $\gg_H |I|N^2/(F^2 L^2)$. This is an unconditional statement.

## 1. The two families and the divisor condition

Put $a=1/(1-\alpha)$, $y=(\ln Y)^a$. Use a pool of $P=y^{1-o(1)}$
primes in $[y,5y]$ whose predecessors have all prime factors below
$y^\beta$ for a fixed $\beta<1/a$. For $a=7/2$ use
[Lichtman's Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
with $15/(32\sqrt{\mathrm e})<\beta<2/7$ and the small two-part
restriction in [the product construction](chen-collision.md#1-the-product-family).
For $5/2\le a<8/3$ use [the partial smoothness argument, Section 1](partial-smooth.md)
with parameter $A=a$ there and
$1-1/a<\sigma<\sigma'<\sigma''<5/8$. We may require
**all these primes to be $3\bmod4$**. Indeed in that argument
choose $h$ large enough that $h\sigma''/\sigma'\ge h+4$.
Apply [Pascadi, Theorem 1.3(i)](https://arxiv.org/pdf/2505.00653#page=2)
both to the indicated set of odd moduli $d$ and to their multiples
$4d$. Both indicators are triply well-factorable at level
$Q=y^{\sigma''}$. For the latter, given $Q_1Q_2Q_3=Q$, assign
the factor four to a largest $Q_i$ and divide that capacity
by four. The sum of the three integer capacities for prime
intervals remains at least
$h\sigma''/\sigma'-3-h\ln4/(\sigma'\ln y)\ge h$.
The same unique product representation therefore works. Subtract
the two prime counts in residue one. The second main term is
exactly half the first since $\varphi(4d)=2\varphi(d)$.
As there, each $p-1$ has only a bounded number of the witnessing
divisors. We obtain $\gg_a y/\ln y$ primes $p\equiv3\bmod4$
with a divisor of $p-1$ at least $y^\sigma$ supported on primes
at most $y^{1/(2a)}$. The remaining part is at most $5y^{1-\sigma}$,
so we may take $\max(1/(2a),1-\sigma)<\beta<1/a$.

We can go slightly past $8/3$. Fix a small constant
$\lambda>0$, put $\beta=3/8-\lambda$, and use
$5/8-\lambda=\sigma<\sigma'<\sigma''<5/8$ in the preceding
argument. Take $8/3\le a\le a_*$ with $a_*>8/3$ sufficiently
close to $8/3$ that $1/a_*>\beta$. All prime factors of the
witnessing $d$ are below $y^\beta$. To count exceptions to
smoothness for each $d$, write
$$
            p=drq+1,\qquad q>y^\beta\text{ prime},\qquad
            r\le5y^{2\lambda}.
$$
By the [two-form upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
on $q,drq+1$ the number for fixed $d,r$ is at most
$$
        \ll \frac{y}{dr(\ln y)^2}
                    \left(\frac{dr}{\varphi(dr)}\right)^2
$$
with an **absolute** implied constant. One may use an interval
of length $\asymp y/(dr)\gg y^{.3}$, count only primes above
the sieve threshold, and retain the actual local losses at
primes dividing $2dr$. We have $d/\varphi(d)=1+o(1)$ uniformly
and $\sum_{r\le z}(r/\varphi(r))^2/r\ll1+\ln z$ by expanding
the Euler factors as $1+O(1/p)$ and summing over squarefree
divisors. Thus summed over the $d$ the loss is at most
$$
   O(\lambda+1/\ln y)\frac y{\ln y}\sum_d\frac1{\varphi(d)} .
$$
Before bounding the multiplicity of the witnessing divisors the
main term of the subtracted prime counts is
$(3/2+o(1))(y/\ln y)\sum_d1/\varphi(d)$. Choose $\lambda$
small enough and then let $y$ tend to infinity. The multiplicity
bound still gives $\gg_a y/\ln y$ suitable primes.

Take products of $s=\lfloor\ln Y/\ln(5y)\rfloor$ different pool
primes and retain one largest totient class. The loss relative to
$\binom Ps$ is at most $\exp(O(y^\beta\ln\ln Y))=\exp(o(s))$
by counting exponent vectors. Put $\theta=.55$. Whenever some
integer $f>1$ divides a proportion greater than $f^{-\theta}$
of the current products, restrict to its multiples and divide
each out by $f$. This preserves a single totient by squarefreeness.
The resulting family satisfies
$$
      \#\{c\in\mathcal C:f\mid c\}\le N f^{-\theta}
                             \qquad(f\ge1).                  \tag{2}
$$
For $2\mathcal C$ the same bound holds with an absolute constant
by replacing $f$ by $f/(2,f)$.

Indeed if the current products use $s'\le s$ primes and $f$
uses $j$ primes, then
$$
 \frac{\binom P{s'-j}}{\binom P{s'}}
    \le\left(\frac{s}{P-s}\right)^j\le f^{-\alpha+o(1)}.
$$
Thus each operation increases the density among all products of
the new length by at least $f^{(\alpha-\theta)/2}$ for large $Y$.
The total log of the removed factors is $o(s)$ and the final
length is $s-o(s)$. This proves the size estimates, including
$v_2(F)=s-o(s)$ when all primes are $3\bmod4$, and
$c/F=1+o(1)$ follows from $s/y=o(1)$. For any member, the
proportion sharing a prime with it is $\ll s y^{-\theta}=o(1)$
by (2).

We also have, uniformly in unit classes, the estimate
$$
 \#\{c\in\mathcal C:c\equiv b\bmod m\}
      \le N\exp(o(s))m^{-\theta},\qquad 1\le m\le 10Y.       \tag{3}
$$
Split off $j=\lfloor\ln m/\ln(5y)\rfloor$ primes from each
product in this class, as in [the residue count](chen-collision.md#1-the-product-family).
They are determined as a product by the remaining factors.
If the final length is $s'\ge j$, the last binomial ratio bound
and the density $\ge\exp(-o(s))$ give (3), absorbing
$(5y)^{O(1)}=\exp(o(s))$ from rounding. If $s'<j$, there is
at most one product in the class and (3) follows from $\theta<\alpha$.

## 2. Moduli with a specified conductor

Use the common scale $Z=X/F$ for the prime and the switched sums.
Fix $0<\epsilon<.01$ small enough for the numerical margin of
[Chen's sieve, Section 3](chen-uniform.md#3-sieve-and-numerical-margin).
Choose $\eta>0$ small enough that $2Y\le Z^{\epsilon/8}$.
Set
$$
 z=Z^{1/10},\qquad y_0=Z^{1/3-\epsilon},\qquad
 D=Z^{1/2-\epsilon},\qquad Q=Z^{1/2-\epsilon/2}.
$$
Let $\mathcal U$ be either $\mathcal C$ or $2\mathcal C$.
We will average over $u\in\mathcal U$ and $r\le D$,
so $q=ur\le Q$. For every $f\ge1$,
$$
 W_f=\sum_{u\in\mathcal U}\sum_{r\le D,\ f\mid ur}
       \frac1{\varphi(ur)}
        \ll \frac N F L^2 f^{-1/2}.                            \tag{4}
$$
Indeed $f/(f,u)\mid r$, so the bound
$m/\varphi(m)\ll\ln(2m)$ gives
$$
 W_f\ll\frac{L^2}{Ff}\sum_u(f,u)
 \ll \frac{N L^2}{F f}\sum_{v\mid f}v^{1-\theta}
 \ll \frac{N L^2}F f^{-1/2}
$$
by (2) and the divisor bound $\tau(f)\ll f^{.05}$.
For very large conductors it suffices instead that each $q$
has at most $\tau(q)=Z^{o(1)}$ representations.

## 3. Averaged distribution for primes and switched triples

Use any interval $J$ in $[Z/2,4Z]$. Take $b(v)$ either the prime
indicator or the number of ordered prime triples $v=p_1p_2p_3$ with
$p_3\ge z$ and one of the following two sets of restrictions.
$$
 \begin{array}{ll}
  1:& z\le p_1<y_0,\quad y_0\le p_2\le\sqrt{4Z/p_1},\\
  2:& y_0\le p_1\le p_2\le\sqrt{4Z/p_1}.
 \end{array}
$$
Use a fixed choice among the three weights. For every fixed $C$,
$$
 \sum_{u\in\mathcal U}\sum_{r\le D}
  \max_{(a,ur)=1}\left|
     \sum_{v\in J,\ v\equiv a\bmod ur} b(v)
        -\frac{1}{\varphi(ur)}\sum_{v\in J} b(v)
  \right|\ll_C \frac{NZ}{F} L^{-C}.                          \tag{5}
$$
The estimate is uniform in $J$, which is fixed inside the sum.
The same assertion holds replacing the unrestricted prime total by
$\int_J dt/\ln t$ by the prime number theorem and (4) at $f=1$.

Expand in characters. The coprimality restriction on the principal
total can be discarded at a cost $O(W_1 Z^{.9})$ since a represented
integer has bounded multiplicity, every prime factor is at least $z$
and there are $O(1)$ prime divisors of $q$ that large. For
$1<f\le Z^{.03}$ the imprimitive characters can likewise be replaced
by their primitive versions at cost $O(W_1 Z^{.96})$, using at most
$Z^{.06}$ characters per modulus. Each primitive character of conductor
$f$ enters with total weight at most $W_f$.

For the triple sums write $v=mn$, $m=p_1p_2$, $n=p_3$.
As in [the switched sum proof](chen-uniform.md#2-two-distribution-estimates)
we have $Z^{.29}\le m,n\le Z^{.71}$ for large $Z$,
since $zy_0\le m\le(4Z)^{2/3}$.
Use boxes in $m,n$ with endpoint ratios $1+L^{-B}$, $B>C+10$.
Discard boxes crossing either product boundary **before** expanding
the discrepancy in characters. Indeed the products lost are within
$O(ZL^{-B})$ of either endpoint and each has multiplicity at most
six. The total cost in (5) is
$O(W_1 Z L^{-B}+ND)$, by the trivial count in one class and
the corresponding principal bound. The preceding coprimality
estimates apply also to all retained boxes combined. In a retained
box the two coefficients $\alpha_m,\beta_n$ are independent,
with $|\alpha_m|\le2$ and $\beta_n$ a prime indicator on an
interval. The number of boxes is $L^{O(B)}$.
For $1<f\le L^R$, $R$ any fixed constant, the
[Siegel–Walfisz bound](https://arxiv.org/pdf/1309.2730#page=2)
on the prime variable gives arbitrary log savings, also after
summation over the boxes and characters using (4). The prime-only
case is the same with no boxes.

For larger conductors consider $U<f\le2U$ dyadically. In the
prime-only case the total absolute primitive sums, before weights,
are bounded by
$$
 L^{O(1)}\left(Z+Z^{1/2}U^2+Z^{2/3}U^{3/2}+Z^{5/6}U\right).    \tag{6}
$$
This follows from [Vaughan's inequality, Akbary and Hambrook,
Theorem 1.2](https://arxiv.org/pdf/1309.2730#page=2) and partial
summation, removing higher prime powers for
$O(U^2 Z^{1/2} L^2)$. In this case all primes exceed $q$, so that
primitive sums apply unchanged at every conductor.

For a triple box of upper endpoints $M_1,M_2$ we have $M_1M_2\asymp Z$.
Even with any common restriction to integers coprime to a fixed $s_0$
on both variables, the absolute primitive sums satisfy
$$
 \begin{aligned}
 \sum_{U<f\le2U}\sum_{\chi\bmod f}^*
 \left|\sum_{(m,s_0)=1}\alpha_m\chi(m)\right|
 \left|\sum_{(n,s_0)=1}\beta_n\chi(n)\right|
 &\ll\sqrt{(M_1+U^2)(M_2+U^2)M_1M_2}\\
 &\ll Z+U Z^{.86}+U^2 Z^{1/2}.                                \tag{7}
 \end{aligned}
$$
Use Cauchy–Schwarz and the [multiplicative large sieve](shifted-large-sieve.md).
Up to $Z^{.03}$ use $s_0=1$. Both (6) and (7) are
$\ll Z L^{O(1)}$ in this range, so (4) yields the required
bound on $L^R<f\le Z^{.03}$ for $R$ large enough in terms
of $C,B$.

Above $Z^{.03}$ group by $s_0=q/f$. An induced character is
the primitive one restricted to integers coprime to $s_0$.
For each $s_0$ in the dyadic conductor range the weight per
primitive character is at most $Z^{o(1)}/(Us_0)$, using
the divisor bound for the multiplicity of $q$. Apply (6) or (7)
and sum $1/s_0$ through $Q$. The contribution, including all
boxes and dyadic ranges, is bounded by
$$
 Z^{1+o(1)}\max_{Z^{.03}/2\le U\le Q}
 \left(U^{-1}+Z^{-1/2}U+Z^{-1/3}\sqrt U+Z^{-.14}\right)
 \ll Z^{1-\epsilon/2+o(1)}.
$$
This is negligible in (5) since $F\le Z^{\epsilon/8}$.
This completes the distribution estimate.

## 4. The averaged lower bound

For a coprime pair $c,d$ use the forms and densities of
[Section 1 of the unequal-slope argument](chen-uniform.md#1-linear-forms-and-local-densities),
$$
 P(t)=dt+p_0,\qquad W(t)=ct+w_0,\qquad dw_0-cp_0=1 .
$$
Use the full real interval $J_{c,d}$ cut out by $cP(t)\in I$,
of length $T=|I|/(cd)\gg Z/(F L^H)$. Its two images are
$$
       P(J_{c,d})=I/c,\qquad W(J_{c,d})=(I+1)/d .
$$
Both lie in $[Z/2,4Z]$ for large $X$. Importantly, each is
independent of the multiplier we average in (5).

For fixed $c$, count primes in $I/c$ subject to $r\mid W(t)$.
For squarefree $r$ coprime to $c$ this imposes one reduced class
modulo $dr$ and the main term is
$$
 h_1(r)X_1,\qquad
 h_1(r)=\frac{\varphi(d)}{\varphi(dr)},\qquad
 X_1=\frac{d}{\varphi(d)}\int_{J_{c,d}}\frac{dt}{\ln P(t)} .
$$
When $(r,c)>1$ the count and local density vanish.
Apply (5) with $u=d$. For fixed $d$, switch to either triple
weight on $(I+1)/d$ and impose $r\mid P(t)$. If $(r,d)=1$ the
class is reduced modulo $cr$, with main term
$$
 h_2(r)X_{2,j},\qquad
 h_2(r)=\frac{\varphi(c)}{\varphi(cr)},\qquad
 X_{2,j}=\frac1{\varphi(c)}\sum_{v\in(I+1)/d} b_j(v) .
$$
When $(r,d)>1$ both sides vanish. Apply (5) with $u=c$.
Summing, the absolute errors for these three tests, over
$r\le D$ squarefree and all coprime pairs, total
$\ll_E N^2 Z F^{-1} L^{-E}$ for every fixed $E$.
Hence outside $O_{C,H}(N^2 L^{-C})$ pairs all three errors
summed over $r$ for a given pair are $O(TL^{-10})$.
Here take $E>C+H+11$.

We spell out why the remaining sieve calculation is unchanged
despite the size of $c,d$. Write $\mathcal L=\ln Z$.

* The local products of [equation (2) there](chen-uniform.md#1-linear-forms-and-local-densities)
  and the dimension-one upper product condition hold as before.
  All prime factors of $cd$ are below the sieve cutoffs
  $z$, $Z^{1/6}$ and $\sqrt{D/p_1}$ for $z\le p_1<y_0$.
* Both $\ln P(t)$ and $\ln W(t)$ are $\mathcal L+O(1)$.
  Each interval $(I+1)/(dp_1p_2)$ for an allowed pair has
  relative length $\gg L^{-H}$ and lies above $z$.
  Consequently the same prime number theorem calculation as
  [equation (7) there](chen-uniform.md#2-two-distribution-estimates)
  gives $\sum_{v\in(I+1)/d} b_j(v)=(\delta_j+o(1))cT/\mathcal L$.
  The fixed cutoff $4Z$ in the upper bound on $p_2$ alters
  the logarithmic integration limits by $O(1/\mathcal L)$ only.
* We have $zy_0^3>4Z$. Thus the two triple weights cover every
  rough squarefree $W(t)$ with at least three prime factors and
  at most one below $y_0$. The total possible overcount from
  nonsquarefree rough $W(t)$ is $O(Z/z+\sqrt Z)=o(T/L^2)$
  even by counting all multiples of prime squares in $[1,4Z]$.
  In the middle sieve sum a modulus used at level $D$ still has
  only boundedly many prime divisors above $z$.

Accordingly apply the [same Chen combination and linear sieve](chen-uniform.md#3-sieve-and-numerical-margin)
with the three levels $D,D/p_1,D$ as there, using
$\min(z,\sqrt{D/p_1})$ in the middle term. After dividing by
$T V(z)/\mathcal L$ we obtain precisely the positive lower
bound of (9) there. This proves (1) before the upper cutoff
on $\ell$, since $z>X^{.09}$.

Finally remove $\ell>X^{1/2-\delta}$. For fixed $\ell$ the
two prime forms in $cp+1=d\ell q$ have steps $d\ell,c$ and
determinant of absolute value one. Their parameter interval has
length $|I|/(cd\ell)\gg X^{.49}$ after taking $\eta$ sufficiently
small, since $\ell<q$ implies $\ell\le\sqrt{(2.7X+1)/d}$.
As in [the upper sieve in Section 2](two-unit-return.md#2-many-prime-and-almost-prime-blocks)
their count is $O(|I|/(cd\ell L^2))$ with bounded constant since
the reciprocal Euler product over primes dividing $2cd\ell$ is
bounded. The discarded prime reciprocals sum to $O(\delta)+o(1)$.
Taking $\delta$ sufficiently small proves the stated restriction.
