# Two neighboring totients from partial smoothness

Here is a version of [the double fiber count](double-fiber-count.md)
using only [Pascadi's paper](https://arxiv.org/pdf/2505.00653)
for the distribution estimates. It dispenses with the smooth
shifted primes preprint, at the cost of a smaller exponent.

For every sufficiently large $X$ there is a set
$\mathcal E\subset[2.4X,2.7X]$ of $X^{1-o(1)}$ integers with
distinct middle totients $\varphi(n)$ such that
$$
 |\varphi(\mathcal E-1)|\le X^{39/64+o(1)},\qquad
 |\varphi(\mathcal E+1)|\le X^{3/8+o(1)}.                         \tag{1}
$$
Thus there are at most $X^{63/64+o(1)}$ ordered pairs of
neighboring totients. The [two-coordinate counting argument](double-fiber.md#2-the-two-possible-splits)
applies with $\lambda=1/64$, giving absolute error
$X^{127/128+o(1)}$ with a growing split level. Its fixed-neighbor
list can have size $X^{1/64-o(1)}$.

## 1. Many primes with a large smooth divisor of the shift

Fix $0<\sigma<5/8$ and $A>2$. For all sufficiently large $y$
there are $\gg_{\sigma,A} y/\ln y$ primes $2y<p\le5y$ for
which $p-1$ has a divisor $d_p\ge y^\sigma$ supported on
primes at most $y^{1/(2A)}$.

To prove this choose
$$
 \sigma<\sigma'<\sigma''<5/8
$$
and a fixed positive integer $h$ so large that
$\sigma'/h<1/(2A)$ and $h\sigma''/\sigma'\ge h+3$.
Partition $(\sigma/h,\sigma'/h]$ into $h$ equal half-open
intervals $(l_i,u_i]$. Let $\mathcal D$ be the set of products
of one prime from each $(y^{l_i},y^{u_i}]$. Representations
are unique and the reciprocal sum satisfies
$$
 \sum_{d\in\mathcal D}\frac1{\varphi(d)}
 \ge\prod_{i=1}^h\sum_{y^{l_i}<p\le y^{u_i}}\frac1p
 \longrightarrow\prod_{i=1}^h\ln(u_i/l_i)>0
$$
for the product on the right, by Mertens' theorem.

The indicator of $\mathcal D$ is triply well-factorable at
level $Q=y^{\sigma''}$ in the sense of
[Pascadi, Definition 1.1](https://arxiv.org/pdf/2505.00653#page=2).
For every $Q_1Q_2Q_3=Q$ with $Q_j\ge1$ the capacities
$$
  c_j=\left\lfloor\frac{h\ln Q_j}{\sigma'\ln y}\right\rfloor
$$
sum to at least $h$. Allocate the $h$ prime intervals to
three groups with sizes at most $c_j$. Each group produces
a set of products at most $Q_j$, using $\{1\}$ for an empty
group. The convolution of the three indicators is precisely
the desired indicator by unique factorization.

Apply [Pascadi, Theorem 1.3(i)](https://arxiv.org/pdf/2505.00653#page=2)
at $5y$ and $2y$ to this same weight, residue $1$, log saving
of exponent $3$ and any fixed $0<\epsilon'<5/8-\sigma''$.
By the prime number theorem
$$
 \sum_{d\in\mathcal D}(\pi(5y;d,1)-\pi(2y;d,1))
  =(\pi(5y)-\pi(2y))\sum_{d\in\mathcal D}1/\varphi(d)
     +O_{\sigma,A}(y/(\ln y)^3)
  \gg_{\sigma,A} y/\ln y .
$$
Each $p-1<5y$ has $O_{\sigma,A}(1)$ prime factors above
$y^{\sigma/h}$, hence only $O_{\sigma,A}(1)$ divisors in
$\mathcal D$. This proves the assertion. Fix one witnessing
$d_p$ for each such prime.

## 2. Counting without fixing the totients

Use [Sections 1–3 of the double fiber count](double-fiber-count.md)
with the same $u,\mu,\nu,\ell,r,t,\epsilon,\delta,A$ and
$y=(\ln X)^A$. Use Section 1 above to supply the four disjoint
prime pools. At product exponent $\beta\in\{r,\mu-t,\nu,\ell\}$
take the squarefree products of
$\lfloor\beta\ln X/\ln(5y)\rfloor$ factors as there. Thin
only to the interval of ratio $1.01$, **omitting** the thinning
to a common totient. Each resulting set still has size at least
$X^{\beta(1-1/A)-o(1)}$. No constant-totient property is used
to count tuples or bound the multiplicity of middle totients.
In particular the four pools give $(abc,q)=1$, the weights
for [Pascadi, Proposition 6.3](https://arxiv.org/pdf/2505.00653#page=37)
are unchanged in size and the free variable $v$ gives the same
small-conductor estimates. This yields
$$
 |\mathcal E|\ge X^{1-(1-t+r)/A-o(1)},\qquad
 n-1=qj,\qquad n+1=(abc)v
$$
with distinct middle totients, $j\ll X^{1-r+o(1)}$ and
$v\le X^{t+o(1)}$.

For each squarefree product $w$ in the pool of exponent $\beta$,
write
$$
 \varphi(w)=\left(\prod_{p\mid w}d_p\right)
             \left(\prod_{p\mid w}\frac{p-1}{d_p}\right).
$$
The first factor has $X^{o(1)}$ possibilities since its prime
support is at most $\sqrt{\ln X}$ and all exponents are
$O(\ln X)$. The second factor is a positive integer at most
$$
 (5y^{1-\sigma})^{\lfloor\beta\ln X/\ln(5y)\rfloor}
 \le X^{\beta(1-\sigma)+o(1)} .
$$
Consequently the totients of $q$ take at most
$X^{r(1-\sigma)+o(1)}$ values, and those of $abc$ at most
$X^{(1-t)(1-\sigma)+o(1)}$ by disjointness.

Passing from $q$ to $qj$ costs at most $\sum_j\tau(j)$ choices
over the indicated range, since the correction to
$\varphi(q)\varphi(j)$ is $g/\varphi(g)$ with $g=(q,j)\mid j$.
The same applies to $abc$ and $v$. This proves the bounds
$$
 |\varphi(\mathcal E-1)|\le X^{1-r\sigma+o(1)},\qquad
 |\varphi(\mathcal E+1)|\le X^{1-(1-t)\sigma+o(1)} .
$$
Let $u\downarrow0$, $\sigma\uparrow5/8$ and choose $A$
sufficiently large at each stage, tending to infinity. Taking
$X$ sufficiently large for each fixed set of parameters before
passing to the next gives (1) for all large $X$, since
$r\to5/8$, $t\to0$ and $(1+5/8)\cdot5/8=65/64$.
