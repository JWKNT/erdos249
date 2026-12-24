# An exact two-step return that dilates to an exact three-step return

Write $a_j=\varphi(j)/2$, $P_j=2P_{j-1}+a_j$ for $j\ge3$, $P_2=0$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$, and
$W_h(i)=\sum_{j=0}^{h-1}2^{h-1-j}a_{i+j}$.
We use the [smooth shifted prime input](equal-fibers.md)
as stated there, without independently verifying the preprint.
Explicitly, assume for each fixed $\alpha>0$ that there are
$y^{1-o(1)}$ primes in $(2y,5y]$ with no prime factor of the
predecessor above $y^\alpha$. The distribution estimate below
uses the multiplicative large sieve. The [dispersion argument](dilated-dispersion.md)
extends the conclusions of Sections 1 and 5 to $0<\delta<13/48$
under the same hypothesis.

## 1. Two returns at once

For every fixed $0<\delta<1/4$ and all large $X$ there are
$X^{1-o(1)}$ disjoint pairs of odd integers $n>v$ in
$[2.4X,2.7X]$ with
$$
 W_2(n)=W_2(v),\qquad a_{2n+1}=a_{2v+1},\qquad W_3(2n)=W_3(2v).
$$
In fact **one common value** of $a_{2n+1}$ works for the entire
sample. For $d=a_n-a_v\ne0$ the two increment lists are respectively
$$
                         (d,-2d),\qquad(d,0,-4d).
$$
Thus the second return has an equal-totient step exactly between
two nonzero increments. The entering prefix differences
$p=P_{n-1}-P_{v-1}$ and $r=P_{2n-1}-P_{2v-1}$ give level sequences
by taking $1+v_2$ of the respective lists
$$
         (p,2p+d,4p),\qquad(r,2r+d,4r+2d,8r).               \tag{1}
$$
At the two ends of each list the signed normalized errors coincide.
For every fixed $b,\rho\ge0$ with $2b+2\rho<\delta$ we can impose
$$
 2^{\lfloor b\log_2 X\rfloor}\mid p,r,\qquad
 |s_{n-1}-s_{v-1}|,\ |s_{2n-1}-s_{2v-1}|\le X^{1-\rho}.
$$
The [joint pairing calculation](paired-dilation.md) gives odd
current pairing simultaneously at $K$ and $2K+1$ for
$\gg X/\ln X$ choices of $K$.
A strict drop below the start occurs on at least one of these two
returns precisely if $v_2(d)<\max(v_2(p),v_2(r))$, which is open
even without the extra divisibility or size conditions.

Indeed when $n$ is odd,
$a_{2n}=a_n$ and $a_{2n+2}=2a_{n+1}$. This gives the exact
identity $W_3(2n)=2W_2(n)+2a_{2n+1}$ and both lists.
We prove the following supply statement, for arbitrarily small
fixed $\epsilon>0$.

* There are at least $X^{1-\epsilon}$ odd centers, with the
  ordered pairs $(a_n,a_{n+1})$ all distinct, and with one
  common value of $a_{2n+1}$.
* All $a_n,a_{n+1}$ in this sample are divisible by a single
  odd integer $G=X^{\delta+o(1)}$.

Given this supply, group by $W_2(n)$, both low labels and both
real bins of width $X^{1-\rho}$. This costs at most
$X^{1-\delta+2b+2\rho+o(1)}$ groups. Pairing within each group
loses at most one center. Joint injectivity ensures $d\ne0$.
Choose $\epsilon$ sufficiently small and then diagonalize.
This proves Section 1.

## 2. Smooth factors on both sides of one smooth product

Fix $t>0$ sufficiently small in terms of $\epsilon,1/4-\delta$.
Put $\lambda=(1-t)/2$, so $2\delta<\lambda$.
Use the [smooth products construction](power-returns.md#2-coprime-products-in-a-single-totient-class)
with $y=(\ln X)^A$ for a sufficiently large fixed $A$.
Split the prime pool into three disjoint portions of comparable size.
From the first portion form a family $\mathcal C$ of odd squarefree
products of size $X^{\delta+o(1)}$, all with common totient $F$,
having $\gg|\mathcal C|^2$ ordered coprime pairs and
$$
 |\mathcal C|\ge X^{\delta(1-1/A)-o(1)},\qquad
                   G=F/2^{v_2(F)}=X^{\delta+o(1)}.
$$
The coprime-pair deletion and small two-part restriction there are
needed only on this first portion. Use the other two portions to
form families $\mathcal U,\mathcal V$ of sizes
$\ge X^{\lambda(1-1/A)-o(1)}$, each separately in one totient class.
Restrict them to intervals $(U,1.01U]$, $(V,1.01V]$ respectively
with $U,V=X^{\lambda+o(1)}$ by geometric partition at subpower cost.
Any $u,v$ from the last two families are coprime to one another
and to every product in $\mathcal C$.

Take $T=5X/(UV)=X^{t+o(1)}$, $T<w\le1.01T$.
For each ordered coprime pair $c,d'\in\mathcal C$ impose
$$
     2n+1=uvw\equiv 3\pmod4,\quad
           uvw\equiv 1\pmod c,\quad uvw\equiv-1\pmod {d'}.
                                                               \tag{2}
$$
Then $n$ is odd in the required interval, with
$n=c x$, $n+1=d' z$. Count these tuples with main term
$$
      Z=|\mathcal U||\mathcal V|(.01T)
                 \sum_{(c,d')=1}\frac1{4cd'}
        \ge X^{1-(1-t+2\delta)/A-o(1)}.                     \tag{3}
$$
The summation is over the indicated ordered pairs in $\mathcal C$.

## 3. Distribution for an arbitrary residue

Here we prove the count $Z+O(X^{1-\gamma})$, for some fixed
$\gamma>0$ independent of $A$. We need also the upper bound
$Z/\ell+O(X^{1-\gamma})$ with the extra condition $\ell\mid x$
or, separately, $\ell\mid z$, for any odd prime $\ell\le X^\tau$
with $\tau>0$ sufficiently small. For $\ell\mid x$, replace $c$
by $c\ell$ in (2), omitting inconsistent pairs, and remove products
$u,v$ divisible by $\ell$. This gives a unit class modulo
$4cd'\ell$ and the analogous change works on the other side.
The product restrictions on $u,v$ depend on $\ell$, not on
$c,d'$. In the unmodified count read the extra factor as one.

For every modulus $q$ so obtained, all the retained products are
units. A given $q$ occurs at most $X^{o(1)}$ times by the divisor
bound, and $q\le X^{2\delta+\tau+o(1)}$. Expand the unit residue
condition by multiplicative characters. The principal contribution
per pair is
$$
        |\mathcal U'| |\mathcal V'| (.01T/q)
                     +O\left(X^{2\lambda+o(1)}/q\right)
$$
by inclusion-exclusion in $w$, primes here denoting the retained
subsets. The total principal error is $O(X^{1-t+o(1)})$.

For characters of conductor $1<f\le X^\xi$ the sum over $w$
is $O(f\tau(q))$ by excluding nonunits and using complete periods.
Here $\tau(q)$ denotes the divisor function. There are at most
$X^{2\xi}$ such characters per modulus, so the total is
$O(X^{1-t+3\xi+o(1)})$. Fix $0<\xi<t/5$.

For the remaining conductors $H<f\le2H$ bound the $w$ sum by
$O(T)$. Each primitive character induces at most one character
at each multiple, and
$\sum_{q:f\mid q}1/\varphi(q)\le X^{o(1)}/f$
in this modulus range, including repetitions. Its two product
sums are the primitive sums since their arguments are units.
By Cauchy-Schwarz and the [multiplicative large sieve](shifted-large-sieve.md),
equation (4), the total is
$$
 \ll X^{o(1)}\frac{T}{H}
       (H^2+X^{\lambda+o(1)})X^{\lambda+o(1)}
 \ll X^{1+o(1)}
       \big(H X^{-\lambda}+H^{-1}\big).
$$
This saves a fixed power since $X^\xi\ll H\le X^{2\delta+\tau+o(1)}$.
For example choose $\gamma<\min(\xi,\lambda-2\delta)/4$ and
$0<\tau<\gamma/4$. Summing dyadic ranges gives the asserted bounds.

## 4. Keeping enough distinct pairs

Choose $t<\epsilon/4$ and $A$ large enough that
$(1-t+2\delta)/A<\min(\epsilon/4,\gamma/4)$.
Sum the extra-divisibility estimates through $X^\tau$.
Mertens' bound and the fact that each integer under consideration
has $O_\tau(1)$ larger prime factors give average
$\omega(x)+\omega(z)\ll_\tau\ln\ln X$. Thus keep a positive
fraction of the tuples with this bound pointwise.

For each value of $\varphi(n)/F$ there are $X^{o(1)}$
possible $x$ on this sample. Indeed
$$
        \varphi(cx)/F
             =x\prod_{p\mid x,\ p\nmid c}(1-1/p).
$$
This integer is a product of a residual factor and the
$p-1$ for the nonshared primes $p\mid x$, of which there are
$O_\tau(\ln\ln X)$. The [ordered factorization bound](double-fiber-count.md#3-counting-and-keeping-the-middle-argument-simple)
gives only $X^{o(1)}$ lists. A list recovers $x$ by replacing
each designated $p-1$ by $p$. The same holds for $z$.
Since $(x,z)=1$ and $xz=X^{2-2\delta+o(1)}>3X$, the two
cofactors determine $n$ uniquely by CRT. Each $n$ has only
$X^{o(1)}$ tuple representations by the divisor bound.

Finally $\varphi(uv)$ is constant and
$\varphi(uvw)/\varphi(uv)$ is an integer between one and $w$.
Thus there are at most $X^{t+o(1)}$ central totients. Restrict
to one, and retain a single representative per ordered pair of
outer totients. This proves both parts of the supply statement.

## 5. Either a drop or branching in both copies at the same anchors

Fix $b,\rho\ge0$ as in Section 1 and
$0<\sigma<\delta-2b-2\rho$. At every large scale either
$X^{1-o(1)}$ disjoint pairs as there exhibit a drop below the
start in at least one list of (1), or there are $X^{1-o(1)}$
anchors $n$ with the following property. In **each** list at
least $\lfloor\sigma\log_2 X\rfloor$ distinct entering levels
are realized by partners $v$ of $n$. The partners may be
different between the lists and may be on either side of $n$.
Each such partner gives both returns, both real bounds and
visible endpoint levels in both lists. All its entering levels
lie in
$$
  \lfloor b\log_2 X\rfloor < m\le(1-\delta+o(1))\log_2 X.
$$

Indeed take a maximal matching of pairs having a drop in
either list, always within the groups used at the end of
Section 1. If at least half the centers are covered, this is
the first conclusion. Otherwise remove those covered. Within
a remaining group both entering valuations are at most
$v_2(d)\le\log_2(2X/G)$ since $G$ is odd and $G\mid d\ne0$.
Consequently the two label lists $P_{n-1}$ and $P_{2n-1}$
are separately injective even modulo
$2^{1+\lfloor\log_2(2X/G)\rfloor}$.
Read each list in its binary tree from low bits upwards. Every
branching node on the path to a leaf gives a partner at a
different entering level. In each tree fewer than $2^w$ leaves
have fewer than $w$ branching nodes on their path, by contracting
unary edges and using the prefix code inequality. For
$w=\lfloor\sigma\log_2 X\rfloor$ the loss from the union of
these two exceptions over all groups is at most
$X^{1-\delta+2b+2\rho+\sigma+o(1)}=o(X^{1-\epsilon})$
for sufficiently small $\epsilon$. This proves the assertion.
