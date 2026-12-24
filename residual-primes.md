# Residual prime factors in a product of shifted primes

Here is a strict improvement in the error exponent of
[partial smoothness](partial-smooth.md), using no assumption about
smooth shifted primes. The improvement is small. For some fixed
$\eta>0$, at every sufficiently large $X$ we obtain at least
$X^{1-\eta}$ disjoint pairs as in
[the two-coordinate argument](double-fiber.md#2-the-two-possible-splits),
with a growing common midpoint level, odd pairing, full order and
absolute error
$$
                     \le X^{127/128-\eta}.
$$
For all but $o(X)$ starting depths $K\in[X,1.05X]$ we can take a
list at one common depth in $\{K,K+2\}$. Both neighboring
totients agree within each pair. The price for
a fixed exponent improvement here is a fixed power loss in the number
of centers. The constants in this proof give no practical numerical
improvement. For a different approach to beating the stronger
$11/16$ exponent, see the [conditional middle-prime test](middle-translates.md#4-a-sufficient-large-prime-threshold-for-the-middle).

## 1. Saving factors outside the smooth part

Fix $A$ sufficiently large and $\sigma=5/8-1/A$.
Take $y=(\ln X)^A$ and form the divisors $d\in\mathcal D$
of [the shifted-prime argument](partial-smooth.md#1-many-primes-with-a-large-smooth-divisor-of-the-shift)
with $y^\sigma<d\le y^{\sigma'}$, $\sigma<\sigma'<5/8$ and
$P^+(d)\le y^{1/(2A)}$. In particular, by
[Pascadi, Theorem 1.3(i)](https://arxiv.org/pdf/2505.00653#page=2),
the number of pairs $d,v$ with $p=dv+1$ prime in $(2y,5y]$ is
$$
             (3+o(1))\frac{y}{\ln y}
                         \sum_{d\in\mathcal D}\frac1{\varphi(d)}.
$$
The sum is bounded below by a positive constant depending on $A$.
We show that at least half the main term survives when we require $v$
to have at least $H=\lfloor(\ln A)/4\rfloor$ distinct prime factors
above $y^{1/A}$.

Fix an absolute small $\xi>0$. At each prime $l\le y^\xi$
not dividing $d$, forbid the class $dv+1\equiv0\pmod l$.
For $y^{1/A}<l\le y^\xi$ independently forbid $v\equiv0\pmod l$
as well with probability $1/2$. These classes are distinct and all
primes in the latter range are coprime to $d$. Let $E(v)$ count
the distinct prime divisors of $v$ in the latter range. A $v$ with
$dv+1$ prime in the required interval survives with probability
$2^{-E(v)}$. Applying the
[elementary Selberg upper bound](odd-valuations.md#11-a-sieve-in-one-progression)
before averaging gives
$$
 \sum_{\substack{2y<dv+1\le5y\\dv+1\ \mathrm{prime}}}2^{-E(v)}
 \ll \frac yd
  \prod_{\substack{l\le y^\xi\\l\nmid d}}(1-1/l)
  \prod_{y^{1/A}<l\le y^\xi}(1-1/(2(l-1)))+(y/d)^{0.06}
 \ll \frac{y}{\varphi(d)\ln y\sqrt A}.
$$
Indeed the proof there works unchanged with one or two classes
depending on $l$, replacing $r/l$ by $r_l/l$ in the local weights.
Use interval length $3y/d\ge y^{3/8}$ and $\xi$ small enough
for that proof. The last inequality follows from Mertens, with
an absolute implied constant for $A$ large and then $y$ sufficiently
large depending on $A$. Multiplying by $2^H$ bounds the count
with $E(v)<H$ and $2^H/\sqrt A\to0$. Thus the sieve loss is small
**relative to the main term for the sum over the same divisors**.

As in the original construction each prime $p$ occurs for at most
$O_A(1)$ divisors in $\mathcal D$. Keep one good $d_p$ per surviving
prime and put $v_p=(p-1)/d_p$. We have $\gg_A y/\ln y$ primes.

For fixed $\beta>0$ and a squarefree product $w$ of
$k=\lfloor\beta\ln X/\ln(5y)\rfloor$ such primes, the first factor
of $\varphi(w)=(\prod_{p\mid w}d_p)(\prod_{p\mid w}v_p)$
has $X^{o(1)}$ possibilities. The second factor $V$ is bounded by
$X^{\beta(1-\sigma)+o(1)}$ and has at least $kH$ prime factors
above $\ln X$, counted with multiplicity. Set
$z=\ln X/(\ln\ln X)^2$. The number of possible $V$ is at most
$$
 X^{\beta(1-\sigma)+o(1)} z^{-kH}
  \prod_{l\le\ln X}(1-1/l)^{-1}
  \prod_{\ln X<l\le 5y}(1-z/l)^{-1}
   \le X^{\beta(1-\sigma-H/A)+o(1)}.
$$
In fact each candidate contributes at least one when the Euler
products are expanded with the prefactor. The second Euler product
has logarithm $O_A(z)$ by Mertens. This counts repeated factors too.
The gain in compression per product is $H/A$, whereas the binomial
coefficient loss in forming the products is $1/A$.

## 2. Tracking the exponent in the triple convolution

We need the error exponent $\delta$ in
[the triple-convolution estimate](double-fiber-count.md#1-parameters-for-the-triple-convolution)
to be at least a fixed multiple of $u$, for $\epsilon=u/200$.
Here only the case $a_1=2,a_2=1$ and squarefree $bc$ is needed.
The claim follows by tracking the margins in
[Pascadi, proof of Proposition 6.3](https://arxiv.org/pdf/2505.00653#page=38)
and [Drappeau, Sections 3.1–3.4 and 3.6](https://arxiv.org/pdf/1307.7554#page=11).
To make the dependence explicit let $K=NL$ in the dispersion argument,
and take $\zeta=\epsilon/10^5$. Write $x=MNL$ as there.

* The second and third dispersion sums have errors
  $O(x^{1-\epsilon}K/R)$ by Drappeau (3.8)–(3.10). The combination
  of main terms before multiplication by $\widehat f(0)\ll M$ is
  $O(K^2 R^{-1}x^{-\epsilon/2})$ by the large sieve calculation
  [at the end of Section 3.6](https://arxiv.org/pdf/1307.7554#page=25).
  These use $K\le x^{2/3-5\epsilon}$ and $R\le Kx^{-\epsilon}$.
* In the first dispersion sum use $\eta=\zeta$ on page 38 of
  Pascadi. The error before the remaining exponential sums is
  $O_\zeta(x^{1-\zeta/4}K/R)$. Only the gcd $v\le x^\zeta$
  remains in that display since both $k_1,k_2$ there are squarefree
  and $a_2=1$. To see directly that the exponential sums cost less,
  divide $k_1,k_2$ by $v$ and split $v=v_1v_2$ according to
  $v_1\mid b$, $v_2\mid c$ in $k_2=bc$. Then in
  [Lemma 6.2](https://arxiv.org/pdf/2505.00653#page=35) take
  $d_1=d_2=1$, lengths $K/v,N/v_1,L/v_2$, parameter $2\zeta$
  in place of its $\epsilon$, and the $v$ in its inverted
  phase equal to this gcd. The coprimality with $v$ follows
  from squarefreeness and may be included in the sequences.
  For the divided $k_1$, $|u_{v k_1'}|\le1$ since the
  disjoint prime pools give at most one representation. The divided $k_2$ still has two separate coefficients,
  because the prime pools are disjoint. The argument also works
  after restricting each of $b,c$ to a residue class.
  All of (6.5) follow from (6.9), with losses much smaller than
  the margins. In detail, $K/v=(N/v_1)(L/v_2)$, $R\le Kx^{-\epsilon}$,
  $L\le M x^{-\epsilon}$ and $N\ge x^\epsilon$. Before division
  the last two inequalities of (6.5) use
  $K^2/(MNR)\le x^{-\epsilon}$ and
  $K^{3+\theta}N^{2-3\theta}/(M^{2-2\theta}R^{2+\theta}L)
  \le x^{-\epsilon}$, directly from (6.9). The length changes
  cost at most $x^{10\zeta}$ in either ratio.
  The phase parameter and the dyadic lengths of $h$ obey the
  bounds shown on page 38. Thus the estimate is
  $O_\zeta(x^{-20\zeta}xK/R)$ per piece, more than enough
  for $x^{\zeta+o(1)}$ pieces and the bounded integral. Concretely
  $H_j\le x^\zeta R/M$ and $H_j|\omega|\ll x^\zeta$ in the
  notation on page 38, so the same phase works for each piece.
* Taking the square root after multiplication by $MR$ as in
  Drappeau (3.7), the error terms above give $O_\epsilon(x^{1-\zeta/10})$.
  We may take $\delta=c_0u$ with $c_0=1/(2\cdot 10^8)$ for the
  1-bounded coefficients. Divisor-bounded weights cost $x^{o(1)}$.

## 3. Choice of parameters

Fix a constant $C>10^8/c_0$ and then take $A$ sufficiently large
that $H\ge 10C$, $u=C/A<1/100$ and all the preceding estimates
apply. Use [the product count](double-fiber-count.md#2-four-sets-of-products-and-one-free-interval)
with $r=5/8-3u/2$, $t=u/2$, the prime pools from Section 1,
and no thinning to common totients. As in [partial smoothness](partial-smooth.md#2-counting-without-fixing-the-totients)
the total power loss in density is $(1-t+r)/A<\delta/4$, so the
convolution estimate and middle multiplicity argument give an
injective set $\mathcal E$ with
$$
 |\mathcal E|\ge X^{1-W/A-o(1)},\qquad W=1-t+r=13/8-2u .
$$
Section 1 bounds the two neighbor counts exactly as in the original
argument with $\sigma$ replaced by $\sigma+H/A$. In particular the
number of pairs of values is at most $X^{2-W(\sigma+H/A)+o(1)}$.
The exponent gap from the size of $\mathcal E$ is at least
$$
 W\left(5/8+(H-2)/A\right)-1
 =1/64-5u/4+W(H-2)/A > 1/64+5u.
$$
Thus the grouping of [Section 2 of the two-coordinate argument](double-fiber.md#2-the-two-possible-splits)
with real saving $1/128+u$ and lower bit fraction $u$ leaves
negligibly few unmatched centers. To keep odd pairing near almost
every starting depth, avoid thinning the middle totients to an
injective set until after counting prime translates. Specifically
use [the weighted argument](fiber-depths.md#2-the-counting-measure-before-thinning)
with
$$
   r_0=1/128+u,\qquad b_0=u,\qquad
   \zeta_{\rm gap}=u/2,\qquad\kappa=c_0u/10^4 .
$$
Indeed $2r_0+2b_0=1/64+4u$, so the number of groups before
spacing is at most $X^{1-\zeta_{\rm gap}}$ for large $X$.
The choice of $C$ ensures $W/A<\kappa/10$. All four pools have
$y^{1-o(1)}$ primes. We keep a most populated size interval in
each pool, as needed for the frequency estimate. The convolution
error applies to the restricted coefficients too. This verifies
the hypotheses for Sections 2–5 of that argument with $A$ fixed,
giving $X^{1-W/A-o(1)}$ or more disjoint pairs at one of the
two depths outside the stated exceptional set. This proves the
claim with $\eta=u$. In particular the normalized error is at most
$X^{127/128-2u}/2$, which still grows.
