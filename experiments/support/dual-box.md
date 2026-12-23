# A larger initial interval by differencing in two frequencies

The second assertion of [the prefix note](prefix.md) holds for
$$
            0<c<\sqrt{2\cdot 0.4736\cdot 41/61}=0.79789888\ldots .
$$
Thus at all but $o(X)$ depths in $[X,1.05X]$ at least
$X^{1-c^2/2-o(1)}$ positive prime anchors work for **all** midpoint
levels through $\lfloor c\sqrt{\log_2 X}\rfloor$. One further
positive even column suffices, with the option of a fixed third
positive even column. This still leaves a gap to levels proportional
to $\log X$.

The ingredient is a variant of the modular hyperbola bound used in
[Counting blocks](../../crt-density.md#2-a-modular-hyperbola-estimate-for-the-products-in-6).
We apply three van der Corput steps jointly in both Fourier variables.
This gives a larger family of shifts while retaining cancellation in
a complete sum in just one variable.

## 1. Rectangle estimate

Let $q\to\infty$ be odd and squarefree with largest prime factor
$q^{o(1)}$. Fix $B$ and $\eta>0$, shrinking $\eta$ to at most $1/82$
if needed. Put $Y=q^\beta$, $61/41+\eta\le\beta\le B$.
For any intervals $I,J$ of $U,V$ consecutive integers, $UV\ll Y$,
and any unit $a\bmod q$, we claim
$$
 \#\{(u,v)\in I\times J:uv\equiv a\bmod q\}
 =\frac{\varphi(q)}{q^2}UV+
 O\left(\frac Yq q^{-\eta/8}+(U+V)q^{-1+o(1)}\right).
 \tag{1}
$$

This replaces (4) of the
[rough endpoint sieve](../../rough-endpoint.md#2-a-sieve-in-one-residue-class).
With its additional assumption $\sum_{p\mid q}1/p=o(1)$, the entire
sieve proof goes through with $61/41$ in place of $82/55$, taking
$\delta=\eta/8$ and decreasing $\kappa$ as there. The only use of
the old exponent threshold is in obtaining (4). In
[prefix, Section 2](prefix.md#2-consecutive-companions), choose
$\alpha>1/0.4736$ with $2/(\alpha c^2)>61/41$. This suffices for
the new threshold with a fixed margin, independent of the constant
valuation cutoff. Section 3 there applies unchanged since
$\alpha c^2/2<1$. This proves the announced consequence once (1)
is established.

## 2. A sum over a box of frequencies

Write $e(x)=\exp(2\pi i x)$ and $e_p(x)=e(x/p)$. For $p$ prime put
$$
 K_p(t)=p^{-1/2}\sum_{x\in\mathbb F_p^\times} e_p(x+t/x).
$$
This is real by negating $x$, has $K_p(0)=-p^{-1/2}$ and satisfies
$|K_p(t)|\le 2$ by the Weil bound. For arbitrary nonzero
$\alpha_p\bmod p$ at $p\mid q$ set
$$
                    T(h,k)=\prod_{p\mid q}K_p(\alpha_p hk).
$$
Choose $0<\sigma<1/82$, $\rho_*=\tfrac12+\sigma$ and define
$$
 \lambda(\rho)=\sigma-\tfrac12(\rho_*-\rho)_+
              =\min\{\sigma,(\rho-\tfrac12+\sigma)/2\}.
$$
For any box $D$ of integer points with side lengths $H,N\ge1$,
$\rho=\log_q(HN)$, and arbitrary real $\mu,\nu$, we have
$$
 \left|\sum_{(h,k)\in D}T(h,k)e(\mu h+\nu k)\right|
 \ll HN q^{-\lambda(\rho)+o(1)}. \tag{2}
$$
All factors $C^{\omega(q)}$ for fixed $C$ are $q^{o(1)}$ by
squarefreeness. We may assume $H\ge N$.

Factor $q=q_0q_1q_2q_3$ with $q_i=q^{x_i+o(1)}$ where
$$
 x_i=\rho_*/2-2^{i-1}\sigma\quad(1\le i\le3),\qquad
 x_0=1-\sum_{i=1}^3 x_i=\tfrac14+\tfrac{11}2\sigma.
$$
These exponents are positive, so greedy selection of prime factors
works by the smoothness hypothesis. At step $i$ take shifts
$$
 w_i=q_i(h_i,k_i),\qquad
 |h_i|\le H/q_i,\quad |k_i|\le N/q_i,\qquad
 L_i=(1+\lfloor H/q_i\rfloor)(1+\lfloor N/q_i\rfloor).
$$
Even if one coordinate is forced to be zero we have
$L_i\ge HN/q_i^2$.

Let $E_0$ be the left side of (2) divided by $HN$. After $i$ steps
write $E_i$ for the absolute sum divided by the same $HN$, over
the intersection of $D-\Delta_\epsilon$ for
$\Delta_\epsilon=\sum_{j\le i}\epsilon_j w_j$,
$\epsilon\in\{0,1\}^i$. Its summand is the product over these
vertices of $T((h,k)+\Delta_\epsilon)$ with all primes dividing
$q_1\cdots q_i$ omitted. The original linear phase disappears
up to a constant at the first step. For each previous choice of
shifts,
$$
 E_{i-1}^2\ll q^{o(1)}\left(L_i^{-1}
                       +L_i^{-1}\sum_{w_i\ne0} E_i\right).
$$
Indeed average the preceding sum over translations by shifts with
both coordinates nonnegative, extending the indicator of its box
by zero. All translated supports fit in a box of size at most
$4HN$. The factor from $q_i$ is periodic under these translations,
so it can be removed at cost $q^{o(1)}$ by Cauchy–Schwarz on this
box. Expand the remaining square and group by the difference
$w_i$ of the translations. Each difference occurs at most $L_i$
times, and zero difference gives the first term by the Weil bound.
A change of variables gives the stated intersection for every
other difference.

The normalized sums over nonzero shifts have total mass at most
four each. Hence iteration using Cauchy–Schwarz gives
$$
 E_0\ll q^{o(1)}\left[
 \sum_{i=1}^3 L_i^{-1/2^i}+
 \left(\frac{\sum_{w_1,w_2,w_3\ne0}E_3}{L_1L_2L_3}\right)^{1/8}
                  \right]. \tag{3}
$$
The notation here requires every vector $w_i$ to be nonzero.
Each diagonal cost is at most
$q^{-\sigma+(\rho_*-\rho)_+/2+o(1)}$ by $L_i\ge HN/q_i^2$.

## 3. Completing the last sum

Fix $k$ and consider the complete Fourier coefficients in $h$ of
the last product, modulo $q_0$. Write
$\Delta_\epsilon=(a_\epsilon,b_\epsilon)$. For $p\mid q_0$, if
some $k+b_\epsilon$ vanishes modulo $p$, one factor is
$-p^{-1/2}$ so each unnormalized local coefficient is $O(\sqrt p)$.
Otherwise the eight arguments are invertible affine maps
$$
               h\longmapsto \alpha_p(k+b_\epsilon)(h+a_\epsilon).
$$
Two agree exactly when their shift vectors agree modulo $p$.

For $p>3$ with every $w_i\ne0$ modulo $p$, some shift vector
has odd multiplicity. To see this, take a linear functional
$f:\mathbb F_p^2\to\mathbb F_p$ nonzero on all three vectors,
possible since the three excluded lines have size at most $3p$ in
total. Let $\zeta$ be a primitive $p$th root of unity in an
algebraic closure of $\mathbb F_2$. Then
$$
      \sum_\epsilon\zeta^{f(\Delta_\epsilon)}
               =\prod_i(1+\zeta^{f(w_i)})\ne0,
$$
which precludes all multiplicities being even.
[Fouvry, Kowalski and Michel, Corollary 3.3](https://arxiv.org/pdf/1405.2293#page=18)
with $r=2$ now bounds the local coefficient by $O(\sqrt p)$ for
every additive twist. Their overall sign has no effect on the
eightfold product and any convention at argument zero changes
only a bounded number of summands. At remaining primes use $O(p)$.

By the Chinese remainder theorem every unnormalized complete
coefficient is therefore
$$
 \ll q^{o(1)}\sqrt{q_0}\prod_{i=1}^3(q_0,h_i,k_i)^{1/2}.
$$
Here $(q_0,h_i,k_i)$ is the common gcd since each $q_i$ is a unit
modulo $q_0$, and $p=3$ costs a bounded factor. Completing the
$h$ interval by full periods and the usual geometric-series
bound on the remaining interval gives
$$
 E_3\ll q^{o(1)}
       \left(q_0^{-1/2}+\frac{\sqrt{q_0}}{H}\right)
       \prod_{i=1}^3(q_0,h_i,k_i)^{1/2}.
$$
For each $d\mid q_0$ there are $O(L_i/d)$ nonzero shifts with
$d\mid h_i,k_i$, by counting according to a nonzero coordinate.
Expanding the gcd bound by the sum of $\sqrt d$ over such divisors
shows its normalized average is at most
$O(\sum_{d\mid q_0} d^{-1/2})=q^{o(1)}$ at each step. Finally
$$
 \frac{x_0}{2}\ge8\sigma,\qquad
 \frac{\rho_*}{2}-\frac{x_0}{2}=\frac18-\frac94\sigma\ge8\sigma .
$$
Using $H\ge q^{\rho/2}$, the eighth root in (3) is at most
$q^{-\sigma+(\rho_*-\rho)_+/16+o(1)}$. This proves (2).

## 4. From the box sum to the rectangle

Let $S(h,ak;q)=\sum_{x\bmod q}^* e_q(hx+ak/x)$, with $x$ ranging
over units. Taking $\alpha_p=a\overline{(q/p)}^2\bmod p$,
the Chinese remainder theorem gives
$$
 q^{-1/2}S(h,ak;q)=
   \sum_{d\mid(h,k,q)}\sqrt d\prod_{p\mid q/d}K_p(\alpha_p hk).
$$
Indeed the local normalized factor is $K_p(\alpha_p hk)$ unless
both $h,k$ vanish modulo $p$, in which case it is
$K_p(0)+\sqrt p$.

For any subbox of $H\le |h|<2H$, $N\le |k|<2N$ with fixed
signs, (2) still holds for this normalized sum with the bound
in terms of $HN$, including arbitrary linear twists. In fact for
each $d$ with nonempty contribution restrict to
$h=dh',k=dk'$. The resulting lengths are $O(H/d),O(N/d)$ since
neither coordinate is zero. If $t=q/d\ge\sqrt q$, its largest
prime factor is $t^{o(1)}$ uniformly. Apply (2) with modulus $t$
and multipliers $\alpha_p d^2$. The bound for area $A$ uses the
increasing function
$$
      A t^{-\lambda(\log_t A)}
         =\max\{At^{-\sigma},\sqrt A\,t^{1/4-\sigma/2}\}.
$$
Thus after multiplying by $\sqrt d$ the two terms cost at most
$$
 O\left(HN d^{-3/2} t^{-\sigma}
       +\sqrt{HN}d^{-1/2}t^{1/4-\sigma/2}\right)q^{o(1)},
$$
within the claimed bound. For $t<\sqrt q$ the trivial bound
$HN d^{-3/2} q^{o(1)}$ suffices. Summing over divisors is harmless.

By Fourier inversion the left side of (1) equals
$$
 \frac1{q^2}\sum_{h,k\bmod q}
       \widehat I(h)\widehat J(k)S(h,ak;q),\qquad
 \widehat I(h)=\sum_{u\in I} e_q(-hu)
$$
and similarly for $J$. The zero pair gives the main term. Other
axis terms cost $O((U+V)q^{-1+o(1)})$ using
$|S(h,0;q)|\le(h,q)$ and
$|\widehat I(h)|\ll q/|h|$ on signed representatives. Indeed
$\sum_{1\le h\le q}(h,q)/h\le\tau(q)(1+\ln q)$ where $\tau$
counts divisors.

Split the rest into signed dyadic boxes as above. On each,
$\widehat I(h)$ is a sum of at most two linear twists times
weights of supremum plus total variation $O(\min(U,q/H))$.
If $UH\le q$ remove the starting phase and differentiate the
remaining sum, giving derivative $O(U^2/q)$. Otherwise split
the numerator of the geometric series into its two endpoint
phases and use the reciprocal denominator, with derivative
$O(q/H^2)$. The same argument works for $J$. Two applications
of partial summation with the subbox estimate bound the
contribution of a box by
$$
 \ll q^{1/2-\lambda(\rho)+o(1)}
       \min(1,UVHN/q^2)
 \ll q^{1/2-\lambda(\rho)+\min(0,\beta+\rho-2)+o(1)}.
$$
Since $\lambda$ is nondecreasing with slopes at most one, the
exponent is bounded above by its value at $\rho=2-\beta$ even
when that number is negative. Take $\sigma=1/82-\eta/2$.
Then $2-\beta\le\rho_*$ and
$$
 \tfrac12-\lambda(2-\beta)
   =\beta-1-\tfrac12(\beta-\tfrac32+\sigma)
   \le\beta-1-\eta/4 .
$$
Absorbing the logarithmic number of boxes proves (1).
