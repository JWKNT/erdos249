# The angular error on the original odd pair

The [corrected two-factor formula](paired-mobius-correction.md#6-applying-the-correction-on-the-original-pair)
has an exceptional fraction of order at most $r^3/(\ln X)^2$.
We compute its first-order error law including both sides and all
offsets. The main contribution comes from two large primes and a
small multiplier. A sieve on a modular hyperbola allows the full
range $r=o(m^{2/3})$.

## 1. Results

Take $m=\lfloor\log_2 X\rfloor+1$, $L=\ln X$, $b=\ln 2$,
$$
 (\ln m)^2\le r=o(m^{2/3}),\qquad
 Y=\sqrt X e^{-r/2},\qquad \lambda=r^3/L^2 .
$$
Keep the strict pair, gap $G$, both signs and original odd pairing
in the [disjoint test](paired-disjoint.md#1-the-statistic).
Average over the consecutive interval $I$ of $t=3n-3+j$ in that test,
of size $M=.078X+O(1)$. For $F^*$ in the corrected formula put
$$
 C(t)=\sum_{h=1}^{2m}2^{-h}
           \big(F^*(t+G+h)-F^*(t+h)\big),\qquad
 E(t)=2^t(2^G-1)S-C(t)\pmod 1 .
$$
Here $S=\sum_{n\ge1}2^{-n}\varphi(n)$, and $\|x\|$ denotes distance
to the nearest integer.

**Theorem.** Uniformly in the pair, for every fixed Lipschitz
function $f$ on the circle,
$$
 \mathbb E_t f(E(t))=f(0)+\frac{2\lambda}{3b}
           \left(\int_0^1 f(u)\,du-f(0)\right)+o_f(\lambda).       \tag{1}
$$
In particular the first harmonic has mean $1-2\lambda/(3b)+o(\lambda)$.
For any fixed $0<\epsilon<1/2$,
$$
 \Pr_t(\|E(t)\|>\epsilon)
        =\left(\frac{2(1-2\epsilon)}{3b}+o(1)\right)\lambda .    \tag{2}
$$
At exponential precision, for every fixed $\alpha>0$,
$$
 \Pr_t(\|E(t)\|>e^{-\alpha r})
       =\left(\frac{2}{b}\left(\alpha+\frac13\right)+o(1)\right)
           \lambda .                                            \tag{3}
$$
For the original accuracy $e^{-r}$ the coefficient is $8/(3\ln2)$.

The law is unconditional for the **error**. If $S$ is rational,
$2^t(2^G-1)S$ is eventually integral by the gap prescription.
Then (1)–(3) would apply to $C$ itself by reflection. We have no
independent estimate showing a different law for $C$.

## 2. Two inputs at any fixed separation

Let $\mathcal P$ consist of the integers in $[X,4X]$ of the form
$DPQ$ with $P,Q>Y$ prime, allowing equality. Uniformly for integers
$0<|h|\le4X$ we have
$$
       \#\{n\in\mathcal P:n+h\in\mathcal P\}
                    \ll X(r/L)^4.                              \tag{4}
$$
The dependence of the sieve on the prime divisors of the shift
will cancel when we sum over the two small factors.

Write $n=DPQ$, $n+h=D'P'Q'$ and set
$$
 Z=4e^r,\qquad g=(D,D'),\qquad D=ga,\quad D'=gc,\quad H=h/g .
$$
Then $D,D'\le Z$, $g\mid h$, $(a,c)=1$ and
$$
                     cP'Q'-H=aPQ .
$$
Since $Z<Y$, this implies $(ac,H)=1$. Discard $n$ divisible by
any prime above $Y$ dividing $h$. There are at most two such
primes and this costs $O(X/Y)$ integers.

Fix $D,D',P$. Put $A=aP$, so $(cH,A)=1$. Cover $P'$ by the
$O(r)$ dyadic ranges $U<P'\le2U$ starting at $U=\lfloor Y\rfloor$
and meeting $(Y,4X/(D'Y)]$. In each range count integer pairs
$$
       U<u\le2U,\quad 1\le v\le V=\lfloor4X/(D'U)\rfloor,
       \qquad uv\equiv Hc^{-1}\pmod A .
$$
Here $u=P'$, $v=Q'$ for a pair of interest, and they determine
$Q$. We have $A,U,V=X^{1/2+o(1)}$ uniformly.

### A sieve on the modular hyperbola

Sieve by primes $\ell\le z=X^{.0001}$ outside $2ac$, forbidding
$\ell\mid uv(cuv-H)$. This is necessary since $P,Q,P',Q'>Y$.
The density of forbidden residue pairs is
$$
 \alpha(\ell)=
  \begin{cases}
       2/\ell-1/\ell^2,&\ell\mid H,\\
       3/\ell-2/\ell^2,&\ell\nmid H .
  \end{cases}                                                     \tag{5}
$$
The two axes account for $2\ell-1$ pairs. For $\ell\nmid H$
the equation $cuv=H$ contributes $\ell-1$ more. In particular
we still sieve the two coordinates at primes dividing $H$.

For any squarefree product $d\le X^{.01}$ of sieving primes,
the number in the box satisfying the congruence modulo $A$ and
one specified pair of classes modulo $d$ is
$$
             \frac{T}{d^2}+O(X^{1/4+o(1)}),
              \qquad T=\frac{\varphi(A)}{A^2}UV .
$$
Indeed $(d,A)=1$. Divide each coordinate progression by $d$
modulo $A$ to obtain two translated intervals of lengths
$U/d+O(1),V/d+O(1)$ with product congruent to $Hc^{-1}d^{-2}$.
Apply [Shparlinski, *Modular Hyperbolas*, (10)](https://arxiv.org/pdf/1103.2879#page=14)
after splitting into $X^{o(1)}$ boxes of side lengths below $A$.
For these fixed rectangles one can also check the bound directly.
Expand both interval indicators on the residue group modulo $A$.
The normalized coefficients are $O(1/(1+|j|))$ for centered
frequencies $j$. The zero pair gives the main term. Among the
other pairs with $(j,k,A)=v$ the sum of absolute coefficient
products is $O((\ln A)/v+(\ln A)^2/v^2)$, including the axes.
The [Kloosterman bound (1)](https://arxiv.org/pdf/1103.2879#page=3)
gives $A^{1/2+o(1)}\sqrt v$ per complete sum. Summing over
$v\mid A$ gives $A^{1/2+o(1)}$. The rounding of the main term costs
$O((1+U+V)/A)$. Extending $\alpha$ multiplicatively, the count
for forbidden pairs at all primes dividing $d$ is therefore
$T\alpha(d)+O(d^2X^{1/4+o(1)})$.

Use the [Selberg square](odd-valuations.md#11-a-sieve-in-one-progression)
with support $W=X^{.005}$. On squarefree products of the sieving
primes set $\beta(\ell)=\alpha(\ell)/(1-\alpha(\ell))$,
extended multiplicatively, and $J=\sum_{j\le W}\beta(j)$.
The mean of $\ln j$ under the unrestricted normalized weights is
$\sum_\ell\alpha(\ell)\ln\ell\le(3+o(1))\ln z<\frac12\ln W$.
Thus $J\ge\frac12\prod_\ell(1-\alpha(\ell))^{-1}$.
Define weights by
$$
       \sum_{\substack{j\le W\\t\mid j}}\lambda_j\alpha(j)
                          =\mu(t)\beta(t)/J \qquad(t\le W)
$$
on these products. Inversion gives $\lambda_1=1$ and
$|\lambda_j|\le1/\alpha(j)\le j$. The square of the sum of the
weights over $j$ whose primes all see forbidden pairs majorizes
the survival indicator. Its main term is
$$
 T\sum_{j,k\le W}\lambda_j\lambda_k\alpha([j,k])
     =T\sum_{t\le W}\frac1{\beta(t)}
           \left(\sum_{\substack{j\le W\\t\mid j}}
                    \lambda_j\alpha(j)\right)^2=T/J
$$
by $1/\alpha((j,k))=\sum_{t\mid(j,k)}1/\beta(t)$, with $[j,k]$
the least common multiple. Each modulus $d=[j,k]$ is at most
$W^2$. The $O(W^2)$ pairs of weights of product at most $W^2$
therefore give total error $O(W^8X^{1/4+o(1)})=O(X^{.29+o(1)})$
per box.

### Summing the small factors

Write $w(j)=j/\varphi(j)$ for $j\ge1$. The survival factor is
$(1-1/\ell)^2$ at primes dividing $H$ and at most
$(1-1/\ell)^3$ at the other sieving primes. Thus Mertens' theorem
and $UV\le4X/D'$ give
$$
         \frac T J\ll
            \frac{X}{gacP L^3}\,w(a)^3w(c)^3w(|H|).
$$
There are only $X^{1/2+o(1)}$ boxes in all, including the choices
of $D,D',P$. The sum of errors is $O(X^{.79+o(1)})$.
For the main term the $O(r)$ ranges of $P'$ and the bound
$\sum_{Y<P\le4X/Y}1/P\ll r/L$ by dyadic prime counting give
$$
 \ll \frac{Xr^2}{L^4}
     \sum_{g\mid |h|}\frac{w(|H|)}g
       \left(\sum_{\substack{a\le Z\\(a,H)=1}}
                          \frac{w(a)^3}{a}\right)^2 .
$$
Here we dropped $(a,c)=1$ after retaining $(ac,H)=1$.
For each $H$ the inner sum is at most
$$
 \prod_{\substack{p\le Z\\p\nmid H}}
       \left(1+\frac{(1-1/p)^{-3}}{p-1}\right)
       \ll (\ln Z)\prod_{\substack{p\le Z\\p\mid H}}(1-1/p)
       \ll \frac r{w(|H|)} .
$$
Indeed each factor is $(1-1/p)^{-1}(1+O(p^{-2}))$ and the
primes above $Z$ dividing $H$ have reciprocal sum $O(m/Z)=o(1)$
since $r\ge(\ln m)^2$. Finally
$$
       \sum_{g\mid |h|}\frac1{g\,w(|h|/g)}
         =\frac1{|h|}\sum_{g\mid |h|}\varphi(|h|/g)=1 .
$$
This proves (4) without averaging over $h$.

## 3. Reduction to individual errors

Fix $\alpha>0$ (use $\alpha=1$ for (1)) and put
$J=\lceil(4+2\alpha)r\rceil$. The dropped prefixes in the definition
of $E$ are integral. By [the single-input calculation](paired-mobius-correction.md#7-the-leading-constant-at-the-full-cutoff)
the error $\varphi(n)-F^*(n)$ through $J$ is zero except for

* $n=DPQ\in\mathcal P$ with distinct $P,Q$, when the error is
  $d_D=2\varphi(D)$,
* multiples of squares of primes above $Y$, and integers with all
  prime factors through $4e^r$.

The second group costs $O_\alpha(Xr(1/Y+(r/L)^3))=o(X\lambda)$
starts by the third moment there, valid also up to $4X$.
The remaining weighted error beyond $J$ has mean absolute value
$$
       O(m^{15}2^{-J}e^r+X2^{-2m})=o(\lambda e^{-\alpha r})
$$
by the [absolute tail estimate](paired-mobius-error.md#3-passing-to-the-original-pair).
Thus an error above $e^{-\alpha r}/4$ here costs $o(X\lambda)$ starts.

For each $t$ let $N_t$ count occurrences of $\mathcal P$ at
$t+\nu+h$, $\nu=0,G$, $1\le h\le J$. All these arguments are distinct
since $G\ge m^{1.08}$. Equation (4) gives
$$
      \sum_{t\in I}N_t(N_t-1)
            \ll_\alpha X r^2(r/L)^4=O_\alpha(X\lambda^2).         \tag{6}
$$
Thus all starts with multiple occurrences, even counted with
multiplicity, cost $o(X\lambda)$. For the other exceptional starts
we need charge at most one occurrence each.

Uniformly for fixed $D\le 4e^r$ and any of the $2J$ slots the
proportion of starts with that $D$ and distinct $P,Q$ is
$$
            \frac{2}{DL^2}\big((r-\ln D)_++o(r)\big).           \tag{7}
$$
Indeed, for $Y<P\le X/(DY)$ the prime number theorem gives
$(2+o(1))M/(DPL)$ choices of $Q$ placing the product in
$I+\nu+h$. Its endpoints are comparable to $X$ and separated by
$\asymp X$, and the prime arguments have log $L/2+O(r)$.
The reciprocal prime sum on $P$ is
$(2/L)((r-\ln D)_++o(r))$ by partial summation, with the empty
sum understood. The remaining $P$ up to $4X/(DY)$ have reciprocal
sum $O(1/L)$. Removing equal primes costs at most $4X/Y$ products
for each $D$, negligible even compared with $M/(DL^2)$. Divide by
two for the orientations.

Consequently the mean of $f(E)-f(0)$ differs by $o_f(\lambda)$ from
$$
 \frac{2}{L^2}\sum_{D\le e^r}\frac{r-\ln D}{D}
   \sum_{\pm}\sum_{h=1}^J\big(f(\pm d_D2^{-h})-f(0)\big).        \tag{8}
$$
Here the Lipschitz property handles the absolute tail. The uniform
$o(r)$ in (7) suffices after summing since $\sum_{D\le4e^r}1/D=O(r)$.
For (3), substitute the indicator of
$\|x\|>c e^{-\alpha r}$ for $f$ in (8). The resulting quantities at
$c=2$ and $c=1/2$ give lower and upper bounds respectively up to
$o_\alpha(\lambda)$ by the preceding exclusions.

## 4. The digits that survive averaging over offsets

On $2^{k-1}\le D<2^k$, the mean over $D$ of
$$
 \left|\frac1k\sum_{h=1}^k F(\{d_D2^{-h}\})-\int_0^1 F(x)\,dx\right|
$$
tends to zero as $k\to\infty$ for each fixed Riemann integrable
function $F$. To prove this first take an indicator of one dyadic
interval of fixed level $a$. For $h\ge a$ it tests $a$ consecutive
bits of $d_D$. Among all $2^k$ binary words of length $k$, the
fraction for which the frequency differs from $2^{-a}$ by any
fixed positive tolerance is $O(e^{-c k})$ for some $c>0$. Indeed
group the windows by the end position modulo $a$. Within each
group the blocks are independent and the binomial tail bound
applies. The first $a-1$ tests cost $O(a/k)$.

Since $d_D<2^{k+1}$, each word of low bits specifies at most two
possible integers $d_D$. The [inverse totient estimate](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
at scale $2^k$ with parameter $\sqrt k$ gives multiplicity $2^{o(k)}$
after removing $o(2^k)$ inputs. Thus the exceptional words occur
on $o(2^k)$ inputs in this block. Boundedness and then approximation
by dyadic step functions prove the assertion.

For fixed Lipschitz $f$, the contribution of $h>k$ to the inner
difference sum in (8) is $O_f(1)$ by geometric summation, and
$k=(\ln D)/b+O(1)$. For either sign, therefore, we may use
$$
       \frac{\ln D}{b}\left(\int_0^1 f(u)\,du-f(0)\right)
$$
in place of that sum with total error $o_f(\lambda)$ in (8).
Indeed the mean absolute error is $o_f(k)$ on each dyadic block,
whose total harmonic mass is bounded. The same estimate applies
on a partial last block by summing absolute errors over its full
block. Now
$$
 \sum_{D\le e^r}\frac{(r-\ln D)\ln D}{D}\sim r^3/6,\qquad
 \sum_{D\le e^r}\frac{r-\ln D}{D}\sim r^2/2
$$
by integral comparison. This proves (1). Lipschitz upper and lower
approximations vanishing near zero give (2).

For (3) count the offsets satisfying $\|d_D2^{-h}\|>c e^{-\alpha r}$
for either $c=2$ or $c=1/2$. Among $h\le k$ the mean count is
$k+o(k)$ on each block as $k\to\infty$, uniformly for
$r\ge(k-1)b$. Indeed for every fixed $\epsilon>0$ the proportion
missed is at most $2\epsilon+o(1)$ by the first part of this
section once $2e^{-\alpha r}<\epsilon$. Then let $\epsilon$ decrease.

For $h\ge k+2$ the norm is just $d_D2^{-h}$ since $d_D<2^{k+1}$.
The test becomes $h<(\ln d_D+\alpha r-\ln c)/b$. This endpoint
is below $J$ for $D\le e^r$ and large $r$. Since
$\ln d_D=\ln D+O(\ln(2r))$ by Mertens' product bound, this range
adds $\alpha r/b+O(\ln(2r))$ offsets. The one intermediate slot
costs at most one. Thus in the two bounds from (8) we may use
$(\ln D+\alpha r)/b$ per sign with total error $o_\alpha(\lambda)$.
The same two harmonic sums give
$$
       \frac{4}{bL^2}\left(\frac{r^3}{6}
                    +\frac{\alpha r^3}{2}\right)+o_\alpha(\lambda),
$$
proving (3).

For example, conditional on $\|E\|>e^{-r}$ the error tends in
distribution to one quarter uniform measure and three quarters
point mass at zero. This follows by subtracting $f(0)$ in (1)
and bounding the contribution of the complementary event by
$O_f(e^{-r})$ before dividing by (3).

## 5. Finite arithmetic check

Run `python3 -B experiments/paired_mobius_law.py` from the repository
root. The [check](experiments/paired_mobius_law.py) takes $X=65536$,
$Y=128$ and the original strict pair of gap $360$ in the finite
data. It forms $F_Y$ by two explicit convolutions and applies the
correction using only $D$. Among all $196609$ inputs from $X$ through
$4X$, the two-prime formula gives $10838$ cases of distinct primes
and $208$ squares. The finite weighted differences agree exactly with
the signed sums of individual errors at all $5112$ scan starts,
including $349$ with exactly one nonzero term. The illustrative cutoff
and counts do not test the asymptotic error terms.
