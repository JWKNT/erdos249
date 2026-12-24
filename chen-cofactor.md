# Large equal-totient products with a prescribed two-part

The [averaged Chen argument](chen-average.md) uses products of
primes with smooth predecessors. Here we require only a **large
smooth divisor** of each predecessor, then choose a single common
value for the remaining factor **before taking products**. This
permits more information in the odd part of the totient for a given
two-part. The cost is a smaller exponent for the number of products.

Let $B\to\infty$, fix $C,\sigma>0$ and let
$$
  a\to\infty,\qquad a\le C\frac{\ln\ln B}{\ln\ln\ln B},
  \qquad y=B^a,\qquad Y=\exp(a\sigma B\ln B).
$$
In particular one can take $a\sim C\ln\ln y/\ln\ln\ln y$.
Fix $1/2<\theta<\tau<5/8$, for example
$\theta=.55$ and $\tau=.61$.

**Claim.** There is a family $\mathcal C$ of $N=Y^{\tau+o(1)}$
squarefree integers $c\le Y$, with all prime factors in $(2y,5y]$
and a common totient $F$ satisfying
$$
 F=Y^{1+o(1)},\qquad v_2(F)=(\sigma+o(1))B,\qquad
 c/F=1+O_\sigma(B/y).
$$
One can exclude any given prime from the construction. Uniformly,
$$
 \begin{aligned}
 \#\{c\in\mathcal C:f\mid c\}
     &\le N f^{-\theta} &&(f\ge1),\\
 \#\{c\in\mathcal C:c\equiv b\pmod m\}
     &\le N\exp(o(B))m^{-\theta} &&((b,m)=1,\ 1\le m\le10Y).
 \end{aligned}                                                     \tag{1}
$$
In particular each $c\in\mathcal C$ is coprime to a proportion
$1-o(1)$ of $2\mathcal C$.

## 1. Fixing the cofactor

Choose fixed $\tau<\tau'<\tau''<5/8$. Put $h=\lceil a\rceil$.
As in [partial smoothness, Section 1](partial-smooth.md#1-many-primes-with-a-large-smooth-divisor-of-the-shift),
divide $(\tau/h,\tau'/h]$ into $h$ equal intervals $(l_i,u_i]$.
Let $\mathcal D$ consist of products of one prime from each
$(y^{l_i},y^{u_i}]$. In particular
$$
    y^\tau<d\le y^{\tau'},\qquad
    P^+(d)\le B^{\tau'}\qquad (d\in\mathcal D).
$$
The reciprocal mass has a lower bound by a fixed negative power
of $\ln y$. Indeed Mertens' formula gives
$$
   \sum_{y^{l_i}<p\le y^{u_i}}\frac1p
       =\ln(u_i/l_i)+O(1/\ln B)\gg_{\tau,\tau'}1/h,
$$
since $l_i\ln y\gg\ln B$ and $h=o(\ln B)$. Thus
$$
 \sum_{d\in\mathcal D}\frac1{\varphi(d)}
   \ge \exp(-h\ln h-O(h))\ge (\ln y)^{-C-2}
$$
for large $B$, using $h\ln h\le(C+o(1))\ln\ln B$.

Both indicators $1_{\mathcal D}$ and $1_{4\mathcal D}$ are
triply well-factorable of level $Q=y^{\tau''}$ in the sense of
[Pascadi, Definition 1.1](https://arxiv.org/pdf/2505.00653#page=2).
For $Q_1Q_2Q_3=Q$, $Q_j\ge1$, reserve the factor four in a
largest $Q_j$, dividing that capacity by four, if it is needed.
The resulting capacities $Q'_i\ge1$ satisfy
$$
 \sum_{i=1}^3\left\lfloor\frac{h\ln Q'_i}{\tau'\ln y}\right\rfloor
 \ge h\tau''/\tau'-3-\frac{h\ln4}{\tau'\ln y}\ge h
$$
eventually. Assign all $h$ prime intervals to three groups within
these integer capacities. Unique factorization, the disjointness of
the intervals and their odd prime support give the exact convolution
of the three group indicators, with the factor four restored when
needed.

Apply [Pascadi, Theorem 1.3(i)](https://arxiv.org/pdf/2505.00653#page=2)
to these two weights at $2y$ and $5y$, with residue one, fixed
$0<\epsilon<5/8-\tau''$ and fixed log saving exponent $C+6$.
The estimate is uniform in the weights. Subtract the counts for
$4d$ from those for $d$. Since $\varphi(4d)=2\varphi(d)$,
the number of incidences
$$
    2y<p\le5y,\quad p\ \text{prime},\quad p\equiv3\pmod4,
    \quad d\in\mathcal D,\quad d\mid p-1
$$
is
$$
 (3/2+o(1))\frac{y}{\ln y}
        \sum_{d\in\mathcal D}\frac1{\varphi(d)}
       \gg y(\ln y)^{-C-3}.
$$
Discarding a prescribed prime costs at most $y^{\tau'}$ incidences.

There are at most $5y^{1-\tau}$ possibilities for $r=(p-1)/d$.
Choose a single $r$ occurring at least $\gg y^\tau(\ln y)^{-C-3}$
times. **At fixed $r$ these incidences have distinct primes**, since
$p$ determines $d$. Take a pool of exactly
$P=\lfloor y^\tau(\ln y)^{-C-5}\rfloor$ of them. Each satisfies
$$
        p-1=r d_p,\qquad d_p\in\mathcal D,\qquad v_2(r)=1 .
$$

## 2. Products and the two regularity estimates

Set $s=\lfloor\ln Y/\ln(5y)\rfloor=(\sigma+o(1))B$.
Take products of $s$ distinct pool primes. Their totients are
$r^s\prod_{p\mid c}d_p$. The second factor is supported on primes
through $B^{\tau'}$ with exponents at most $s$. Consequently there
are at most $(s+1)^{B^{\tau'}}=\exp(o(B))$ different totients.
Retain a largest class, of density at least $\exp(-o(B))$ among
the $\binom Ps$ products.

To prove (1) apply the thinning in
[the averaged proof](chen-average.md#1-the-two-families-and-the-divisor-condition).
For completeness, if some $f>1$ divides a proportion greater
than $f^{-\theta}$ of the current products, retain its multiples
and divide them all by $f$. Squarefreeness preserves distinctness
and equality of totients, now divided by $\varphi(f)$. At a step
with $s'$ factors remaining and $j$ factors in $f$,
$$
 \frac{\binom P{s'-j}}{\binom P{s'}}
  \le \left(\frac{s}{P-s}\right)^j
  \le f^{-\tau+o(1)} .
$$
Indeed $f\le(5y)^j$ and $\ln(P/s)=(\tau-o(1))\ln y$ since
$a\to\infty$. Thus the density among all products of the new
length increases by a factor at least $f^{(\tau-\theta)/2}$.
All removed factors together have log product $o(B)$ and we
stop with $s'=s-o(B)$ factors and the first bound in (1).
The density is still at least $\exp(-o(B))$. In particular
$\ln N=(\tau+o(1))\ln Y$ by the binomial coefficient bounds.
Each retained product has
$v_2(\varphi(c))=s'$, $\ln c=(1+o(1))\ln Y$ and
$c/\varphi(c)=1+O(s/y)$. The proportion failing coprimality
with any one member is at most $s(2y)^{-\theta}=o(1)$.

Finally, for a unit class modulo $m\le10Y$ set
$j=\lfloor\ln m/\ln(5y)\rfloor$. When $j\le s'$ split off
$j$ prime factors of each product in this class. The remaining
$s'-j$ factors determine the missing product modulo $m$, hence
exactly since it is at most $m$. Thus the count is at most
$$
 \binom P{s'-j}\le N\exp(o(B))(5y)^{-j\theta}
       \le N\exp(o(B))m^{-\theta},
$$
using the same binomial ratio and $\ln y=o(B)$. For $j>s'$
there is at most one member and $N(10Y)^{-\theta}\to\infty$.
This proves the second bound in (1).

With $B=\ln\ln X$, these multipliers have $Y=X^{o(1)}$ and
$5y<(\ln X)^{20}$ eventually. For the [key count](chen-tradeoff.md#2-the-supply-and-the-available-number-of-keys)
the available factor before spending bits or window width becomes
$$
             \frac{N^2}{F(\ln X)^2}
       =\exp\big((2\tau-1+o(1))a\sigma B\ln B\big).
$$
The two-part of $F$ remains at the same scale as in that argument.
