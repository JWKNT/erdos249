# Many two-position witnesses in every short block of depths

For fixed $1/15<\gamma<1$ and every sufficiently large integer
$X$, take any interval $\mathcal H$ of $h=\lceil X^\gamma\rceil$
consecutive integer depths inside $[X,1.05X]$. Use the labels
$W_K(n)$ on $K+3\le n\le2K+2$. For $\sigma=\pm1$ let
$D_\sigma(K,M)$ count the different residues
$$
          W_K(p)+\sigma W_K(n)\pmod M
$$
with $p\equiv3\bmod4$ prime and $\varphi(n)/2$ even.
Both coefficients have absolute value one and the current pairing is odd.

**Theorem.** For each sign, at $\gg_\gamma h$ depths in
$\mathcal H$, simultaneously for all powers of two $K\le M\le 2^K$,
$$
        D_\sigma(K,M)\ge K^{b_\sigma-o(1)},\qquad
         b_-=\frac{19}{25},\qquad b_+=\frac{17}{25}.         \tag{1}
$$
The sets of depths for the two signs can differ. In particular
this gives a positive lower density for each estimate. The
conclusion is unconditional on the series. It counts outputs
without prescribing the target residue.

## 1. The sample and the prime marks

Write $L=\ln X$, $J=[2.4X,2.7X]$, and $M_0$ for the least
power of two at least $X$. For $i\in J$ the label
$A_i=W_K(i-K)\bmod M_0$ is independent of $K\in\mathcal H$.
All higher precisions preserve distinctions at $M_0$.

Fix a small constant $0<\epsilon<1/100$. As in the
[joint Dickman sample](joint-edges.md#1-a-dense-graph-at-every-scale)
there are at least $c\epsilon^2 X$ centers $j$ with
$j-2,j-1,j,j+1\in J$ and
$$
             j=mp,\qquad j+1=m'p',\qquad m,m'\le X^\epsilon
$$
for primes $p,p'$. Here $c>0$ is absolute and the threshold
in $X$ may depend on $\epsilon$. Indeed use exponent
$1-\epsilon/2$ on the large prime factors. The limiting joint
proportion is $\ln^2(1/(1-\epsilon/2))$, since
$\rho(u)=1-\ln u$ for $1\le u\le2$. Work with these centers
**before** fixing a multiplier pair.

Say $i$ is marked at $K$ if $i-K$ is prime $3\bmod4$.
All but $o(X)$ endpoints of $J$ have at least $c_\gamma h/L$
marks in $\mathcal H$, with $c_\gamma>0$ independent of $\epsilon$.
Indeed use [Koukoulopoulos, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3)
with $Q=4$, $x=3X$, length $h$ and the distinct initial
points $i-\max\mathcal H-1$ as in [the short-prime argument](short-prime.md).
This exceptional bound is uniform in the location of $\mathcal H$.

## 2. Few depths cannot carry most marks of the sample

For $a=-2,-1,0,1$ let $Z_a(K)$ count sample centers with
$j+a$ marked at $K$. Put
$$
       G(t)=\prod_{\ell\mid t,\ \ell\ {\rm prime},\ \ell\ge5}
                                      (1-3/\ell)^{-1}.
$$
We claim, uniformly in the depth,
$$
 Z_a(K)\ll \frac{\epsilon^2 X}{L}\,G(K-a)G(K-a+1).            \tag{2}
$$

For fixed coprime $m,m'$ the centers lie in one class modulo
$mm'$. At primes $\ell\ge5$ up to a sufficiently small power
of $X$ omit divisors of $mm'(K-a)(K-a+1)$. At all remaining
primes $j$ avoids the three distinct residues $0,-1,K-a$
because $p,p',j+a-K$ are all large primes. The
[progression sieve](odd-valuations.md#11-a-sieve-in-one-progression)
therefore gives at most
$$
 \ll \frac{X\,G(m)G(m')G(K-a)G(K-a+1)}{mm'L^3}+O(X^{6/100})
$$
such centers. The same proof works with three forbidden classes
since $3/\ell<1$, the weighted mean of $\ln m$ in the sieve
is still $O(\ln y_0)$, and $3^{\omega(d)}\le d$ on the sieving
primes. Here $mm'\le X^{1/8}$. Mertens' product estimate gives
the factor $L^{-3}$. By expanding $G$ over squarefree divisors,
$\sum_{m\le Y}G(m)/m\ll\ln(2Y)$, since the additional Euler
factors are $1+O(\ell^{-2})$. Summation gives (2), absorbing
$O(X^{6/100+2\epsilon})$ and using $\epsilon L\ge1$.

For any interval of $h$ integers of size $\asymp X$ one has
$\sum_t G(t)^4\ll h$. Indeed expand into nonnegative divisor
weights with prime weights $g(\ell)=(1-3/\ell)^{-4}-1$
for $\ell\ge5$. The $h/d$ term in counting multiples gives a
convergent product after removing $h$. The rounding errors
contribute at most $\prod_{5\le\ell\le 4X}(1+g(\ell))\ll L^{12}$
over primes by Mertens' theorem, which is $o(h)$.
Twice using Cauchy–Schwarz now gives, for
$\mathcal B\subset\mathcal H$, $|\mathcal B|\le\delta h$,
$$
         \sum_{K\in\mathcal B}\sum_a Z_a(K)
               \ll \sqrt\delta\,\epsilon^2 Xh/L.             \tag{3}
$$
The factor $\epsilon^2$ is needed for a uniform proportion of depths.

## 3. Removing depths before selecting representations

Choose $\delta>0$ sufficiently small depending only on $\gamma$.
Remove the depths $\mathcal B$ of (3). Discard all centers
touched by the exceptional endpoints of Section 1, then all
centers at which at least one of the four endpoints has lost
more than $c_\gamma h/(2L)$ marks. By (3) at least
$c\epsilon^2X/2$ centers remain for all sufficiently large $X$.

Let $A$ consist of the labels at the four endpoints of those
remaining centers. Now fix $m,m'$ and the lift parameters,
and thin out totient repetitions as in the
[dense graph construction](joint-edges.md#1-a-dense-graph-at-every-scale).
The elementary exceptions there cost $o(X)$ before pigeonholing.
The resulting graph has $N\ge X^{1-2\epsilon-o(1)}$ edges and
all four labels at each edge in $A$. Thus the
[neighborhood estimate and frequency reduction](neighbor-energy.md#4-what-this-gives-for-the-columns)
give $|A+\sigma A|\gg N^{b_\sigma}$. The constants are
independent of the affine coefficients. Keep one representation
on distinct endpoints $(i,i')$ per output, losing at most
a constant factor by [the pair argument](joint-edges.md#4-sums-and-the-odd-pairing).

Each representation has $\gg_\gamma h/L$ depths outside
$\mathcal B$ marking $i$. At only $o(h/L)$ of these can
$\varphi(i'-K)/2$ be odd. Indeed for $i'-K$ prime or twice a
prime the [two-form sieve](seven.md#1-prime-endpoints-with-even-current-entries)
on the interval of length $h$ costs
$O_\gamma(h(\ln\ln X)^2/L^2+h^{6/100})$. The nonzero
difference $i-i'$ is $O(X)$, so the omitted prime factors
have the same bound as there, and $\ln h\asymp_\gamma L$.
Higher powers or their doubles cost $O((1+h/\sqrt X)L)$
by spacing for each exponent.

Averaging the surviving representations gives **some**
$K\in\mathcal H\setminus\mathcal B$ with
$$
           D_\sigma(K,M_0)\gg_\gamma N^{b_\sigma}/L.
$$
For any fixed $\tau>0$ choose $\epsilon$ small enough that this
exceeds $K^{b_\sigma-\tau}$ eventually. Since $\mathcal B$
could have been the entire set of successful depths if that
set had size $\le\delta h$, the asserted proportion follows.
The constant $\delta$ is independent of $\tau$. Taking $\tau$
to zero sufficiently slowly proves (1).
