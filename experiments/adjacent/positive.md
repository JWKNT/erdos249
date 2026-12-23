# A nonnegative approximation for the translated prime

Keep the notation of [the adjacency proof](adjacent.md), including
$d=\lfloor c\sqrt{\log_2 X}\rfloor$, $L=\ln X$, $\theta=0.4736$,
$X\le K\le1.05X$ and the endpoint interval $[2.4X,2.7X]$.
Fix $A>0$ and
$$
            0<c<\sqrt{2\theta\cdot55/82}=0.79706\ldots .
$$

**Proposition.** There is a fixed $C=C(c)$ such that at all but
$O_{c,A}(X/L^A)$ depths, for some integer $v=v(K)\in[0,C]$ there are
at least $X\,2^{-d^2/2-O_{c,A}(d\ln d)}$ primes
$p\equiv3\pmod4$ with both of the following properties.

* At $K$, $W_K(p)\equiv0\pmod{2^d}$ and for **every**
  $C+1\le m\le d$, $n=p-(d-m+1+v)$ has $a_n$ even and
  $W_K(p)-W_K(n)\equiv2^{m-1}\pmod{2^m}$.
* At $K'=K-v$, $W_{K'}(p)\equiv0\pmod{2^d}$ and the same
  conclusion holds for $n=p-(d-m+1)$.

All endpoints are in the required interval. In particular the
gap at $d$ is bounded at $K$ and exactly one at $K'$.
Discarding $O(C)$ initial depths, almost every interval
$[K-C,K]$ thus contains a gap-one success. This gives at least
$(0.05X-o(X))/(C+1)$ successful depths at the original scale.

**Smaller constant.** For $c<\sqrt{2\theta\cdot13/30}=0.64066\ldots$
all conclusions of the adjacency proof hold, including gap one
at all but $O_{c,A}(X/L^A)$ depths. See Section 4.

The key is replacing the prime indicator by a nonnegative sieve
weight before counting its coincidences with filtered endpoints.
The precision is still below that in [the irrationality test](first_bit.md).

## 1. Uniform Fourier approximation

Put $F=4A+100$, $y=L^F$, $J=[1.3X,1.8X]$,
$P(y)=\prod_{\ell\le y}\ell$ over primes and $e(t)=e^{2\pi it}$.
For $x\in J\cap\mathbb Z$ compare
$$
       H(x)=(\ln x)\mathbf1_{x\text{ prime}},\qquad
       G(x)=\frac{P(y)}{\varphi(P(y))}
                        \mathbf1_{(x,P(y))=1},
$$
setting both to zero elsewhere. With the positive sign for
Fourier transforms,
$$
           \|\widehat H-\widehat G\|_\infty
                         \ll_F XL^4/\sqrt y .                  \tag{1}
$$
Use the arcs $\xi=a/q+t$, $(a,q)=1$, $q\le y$, $|t|\le y/X$.
On these arcs
[Siegel–Walfisz and partial summation](../../typical-four.md#3-prime-translates-at-almost-every-depth)
give
$$
        \widehat H(\xi)=\frac{\mu(q)}{\varphi(q)}
              \int_J e(tx)\,dx+O_F(Xy^{-10}).
$$
Off the arcs use [Vaughan's estimate](../../shifts.md#32-mean-square-errors)
for the bound in (1).

For $G$, expand by inclusion-exclusion and truncate at
$D=\exp((\ln L)^3)$. Uniformly
$$
 \sum_{r\mid P(y),\ r>D}\frac1r
    \le D^{-1/\ln y}\prod_{\ell\le y}
           (1+\ell^{-1+1/\ln y})\ll_F y^{-20},
$$
by Mertens, since the first factor is
$\exp(-(\ln L)^2/F)$ and the product is polynomial in $\ln y$.
This bounds the total Fourier error after multiplying by
$O(X\ln y)$, using $\#\{x\in J:r\mid x\}\le2X/r$.
On a major arc the sum over multiples of each $r\le D$ is
$$
       \mathbf1_{q\mid r}\frac1r\int_J e(tx)\,dx+O(q(1+y)).
$$
This follows by complete periods and partial summation.
Restoring the full $r$-sum in the main term gives
$\mu(q)/\varphi(q)$ by multiplication of local factors, including
zero for nonsquarefree $q$. The error fits in $O_F(Xy^{-10})$.

Off the arcs take $|\xi-a/q|\le q^{-2}$ with $y<q\le\lceil X/y\rceil$
by Dirichlet approximation. A geometric sum bounds the truncated
transform by
$$
     O\left((\ln y)\sum_{1\le r\le D}
                   \min(X/r,\|r\xi\|^{-1})\right).
$$
In each consecutive block of $\lfloor q/2\rfloor$ integers the
points $r\xi\bmod1$ are $1/(2q)$-separated. In the first block
this also holds from zero. Thus each block costs $O(q\ln q)$
apart from its closest point to zero, which for blocks after
the first costs $O(X/(jq))$ in block $j+1$. This gives
$O((\ln y)((q+D)L+(X/q)L))$ overall, proving (1).

## 2. Transfer to filtered endpoints

Use an integer $h=O(d)$ and an endpoint $T\in I=[2.45X,2.65X]$
such that $p=T+h-K$. For each fixed class of $K\bmod4$ require
$T\equiv u=K+3-h\pmod4$. Use any of the progression measures
$\nu$ of [the adjacency proof](adjacent.md#1-the-arithmetic-progression-and-its-weight),
with $Z=y$, or the version in Section 3 below. Let $\rho$ be a
positive measure fixed before sampling $K$, with
$$
 \rho\ll L\nu,\quad \rho(I)\ll1,\quad
 \|\rho\|_\infty\le X^{-1}2^{d^2/2+O_{c,A}(d\ln d)} .
$$
The only Fourier condition is
$\|\widehat\nu-\widehat\nu_0\|_\infty\ll y^{-3}$ for some
probability $\nu_0$ with $\|\nu_0\|_\infty\ll1/X$.
Then
$$
 \sum_{z\in\mathbb Z}\left|
      \sum_T\rho(T)(H-G)(T-z)\right|^2\ll XL^9/y .              \tag{2}
$$
Indeed apply the duality proof of (7) in
[Section 2 there](adjacent.md#2-a-fourier-estimate-for-the-two-measures),
using $f=g\overline{(\widehat H-\widehat G)}$ on the whole circle.
For $\|g\|_2=1$, (1) gives $\|f\|_2\ll XL^4/\sqrt y$, and
$\|f\|_1\ll\sqrt X L$ follows from the trivial pointwise bounds
on $H,G$ by Parseval. This proves (2).

For $z=K-h$, $I-z\subset J$ and $T-z\equiv3\pmod4$. It now
suffices to prove, uniformly in those $z$,
$$
            \rho\{T:(T-z,P(y))=1\}\gg1/\ln y .                \tag{3}
$$
Then the coefficient for $G$ is $\gg1$ by Mertens. Equation (2)
gives prime marks of $\rho$-mass $\gg1/L$ outside
$O(X/L^{A+2})$ depths. The last moment argument of
[the adjacency proof](adjacent.md#3-counting-and-retaining-prime-anchors)
deletes marks with any odd $a_{p-g}$, $1\le g\le h$,
with the same exception bound. The mass bound gives the desired
number of distinct anchors.

## 3. Bounded gap with a rough cofactor

Take $\alpha>1/\theta$ with $\alpha c^2/2<55/82$ and put $h=d$.
For a sufficiently large fixed integer $C$ specified below, impose
$$
 v_2(\varphi(T+j))\ge
    \begin{cases}
       C+2&-C-1\le j\le-1,\\
       j+C+2&1\le j\le d.
    \end{cases}                                                \tag{4}
$$
Use the same $P_j$ pools as in the adjacency proof with these
exponents, splitting the first repeated pool into $C+1$
disjoint parts. The padding $C_1$ in those pools can be chosen
independently large. Use no exceptional deletions, no $R$,
and write $T=bU$ with $b=4,1,2,1$ according to $u=0,1,2,3$.
Fix $U\equiv u'\pmod4$, where $u'=u$ for odd $u$ and $u'=1$
otherwise. This gives the required $T\bmod4$. The congruences
$T\equiv-j\pmod{P_j}$ give a reduced class for $U$ modulo
$Q=\prod P_j$. The progression modulus for $T$ is $4bQ$ and
$\log_2 Q=\alpha d^2/2+O_{c,A}(d\ln d)$.
Define $\nu$ as before. The Fourier bound and point mass estimate
follow as in the adjacency proof since $4bQ<X^{1-\epsilon}$.

Put $Y=X/b$, $Z_0=Y/Q$. The ratio $\ln Y/\ln Q$ stays in
a fixed compact subinterval of $(82/55,\infty)$ depending only
on $c$. Also $Q$ is odd and squarefree with $P^+(Q)=Q^{o(1)}$,
$\sum_{\ell\mid Q}1/\ell=o(1)$ and no prime factor $\le y$.
Choose a sufficiently small fixed $\kappa>0$, then a large fixed
power of two $D_0$. Define $\rho$ by multiplying each contribution
to $\nu$ by $L$ times the indicator that every prime divisor of
$U$ is at least $Y^\kappa$ and none is $1\bmod D_0$.
We prove $\rho(I)\ll1$ and (3) together.

We give the modifications of
[the rough endpoint sieve](../../rough-endpoint.md#2-a-sieve-in-one-residue-class)
needed for the extra linear form $bU-z$. Write
$$
    V_z=\prod_{2<\ell\le y,\ \ell\nmid z}
                       (1-1/(\ell-1))\gg1/\ln y .
$$
All products indexed by $\ell$ are over primes. Use the
fundamental lemma cited there in dimensions at most three,
taking its fixed parameter $s_0$ sufficiently large. All local
densities below are bounded away from 1 and at most $3/\ell$,
giving the required product bound on every subinterval by
Mertens. The constants in what follows are independent of
$D_0$ when $X$ is sufficiently large depending on it.

**Lower sieve.** First require $U$ free of primes below
$Y^\kappa$, also $bU-z$ free of odd primes $\le y$.
The latter number is automatically odd. On odd $\ell\nmid Q$
below the first cutoff, the excluded fraction is
$(1+\mathbf1_{\ell\le y,\ \ell\nmid z})/\ell$.
The omitted factors of $Q$ cost $1+o(1)$ in the product.
In the progression for $U$, at a squarefree index $m$ there
are at most $2^{\omega(m)}\le m$ classes to count, each with
rounding error $O(1)$. Choose $\kappa$ so small that
$Y^{2\kappa s_0}=o(Z_0/L^4)$. Thus the lower bound is
$\gg Z_0 V_z/L$. Omitting the extra form gives the upper
bound $O(Z_0/L)$ for rough $U$ alone, proving $\rho(I)\ll1$.

**Upper sieve for the losses.** Suppose a prime $p_0\mid U$
is $1\bmod D_0$. If $U=p_0$, the same upper sieve in the
progression modulo $D_0Q$, dropping the class modulo four,
gives $O(Z_0 V_z/(D_0 L))$ losses. The sieve still uses only
odd primes. Otherwise write $U=p_0v'$ with $p_0,v'\ge Y^\kappa$,
and enlarge to the pairs
$$
      R\le r<2R,\qquad 1\le v'\le 3Y/R,\qquad
      r\equiv1\pmod{D_0},\qquad rv'\equiv a\pmod Q
$$
where $a$ is the required class for $U$ and
$Y^\kappa/2\le R\le3Y^{1-\kappa}$ is dyadic.
At odd primes $\ell\nmid Q$ below $w=Y^{\kappa/(8s_0)}$
exclude $\ell\mid rv'$, and also $\ell\mid brv'-z$ for
$\ell\le y$. The surviving fraction is
$$
       (1-1/\ell)^2
       (1-\mathbf1_{\ell\le y,\ \ell\nmid z}/(\ell-1)).
$$
Indeed among the nonzero pairs the product is uniform on
the units. For squarefree $m\le w^{s_0}$ supported on the
sieving primes, every specified pair of classes modulo $m$
has count
$$
    \frac{3Y\varphi(Q)}{D_0 Q^2m^2}
            +O(Z_0Y^{-\kappa+o(1)}).
$$
To see this, parameterize $r,v'$ in progressions of steps
$D_0m,m$ and translate the remaining variables modulo $Q$.
The congruence becomes a modular hyperbola on intervals of
lengths $R/(D_0m)+O(1)$ and $3Y/(Rm)+O(1)$.
Use (4) of the linked sieve proof. The lengths have product
$O(Y)$ and maximum $O(Y^{1-\kappa})$, so the rounding and
the discrepancy have the stated size on taking $\kappa$ small
enough that $Q^{-\delta}\le Y^{-\kappa}$ there.
There are at most $m^2$ pairs of classes for the simultaneous
bad events at all primes dividing $m$. The summed errors
are $O(Z_0 Y^{-5\kappa/8+o(1)})$.

The dimension-three upper sieve gives
$O(Z_0 V_z/(D_0 L^2))$ pairs per dyadic interval.
Summing over $O(L)$ intervals including the earlier prime
case gives total loss $O(Z_0 V_z/(D_0 L))$.
Choose $D_0$ so large that at least half the lower bound
survives. This proves (3) in each assignment separately.

Finally each retained $U$ is odd with at most $2/\kappa$
distinct prime factors. Thus $v=v_2(\varphi(T))-1$ lies
between zero and $C=\lceil(2/\kappa)\log_2D_0\rceil+1$.
The choices of $\kappa,D_0$ only used fixed bounds on the
limiting exponent and the interval ratios, independent of $C$.
By (4), $A_T$ has valuation $v$ and the subsequent valuations
are $v+j$ through $j=d$, using labels modulo $2^{d+C+1}$.
Therefore both $T+d$ and $T+d-v$ have zero labels at
precision $d$, and $T+m-1-v$ has label $2^{m-1}$ at
precision $m$. Section 2 supplies the prime and all required
current parities. Retain a most frequent $v$ among the
surviving primes. At $K'=K-v$ the endpoint $K'+p$ equals
$T+d-v$, proving the two claims.

## 4. Exact adjacency with a prime cofactor

Follow Section 1 of the adjacency proof with $h=d-3$ and
$\alpha>1/\theta$ chosen to make $\alpha c^2/2<13/30$.
Replace its $B<5/12$ by $B<13/30$ above $\alpha c^2/2$.
Keep the measure $\rho$ defined by the weighted primality of
$P=T/(bR)$. Replace the exceptional-conductor deletion and
prime estimate there as follows.

Write $B_1=\ln L$ and $\Delta=\sqrt{\ln B_1}/L$. List the
conductors $\le 4X$ of primitive characters with a zero of real
part $\ge1-\Delta$ at height $\le4X$ in absolute value.
The [log-free density bound](../../prime-center.md#2-removing-possible-exceptional-conductors)
gives $\exp(O(\sqrt{\ln B_1}))=B_1^{o(1)}$ conductors.
Each has radical $>L^{10}$ by the
[small-radical argument](../pair_translation/README.md#1-short-intervals-outside-exceptional-conductors),
since the region here is narrower than the one excluded there.
Consequently its largest prime factor exceeds $B_1$ for large
$X$, by the prime number theorem. Put all those largest factors
in a set $\mathcal B$. Then $\sum_{\ell\in\mathcal B}1/\ell=o(1)$.
Delete these primes from every pool. The pool and Fourier bounds
are unchanged.

For any $W$ supported on the odd primes $\le\sqrt L$ outside
$\mathcal B$, with $W$ squarefree, and any squarefree product
$m$ of a bounded number of primes in $(\sqrt L,y]$ outside
$\mathcal B$, consider the modulus $M=4QWm$. In every reduced
class modulo $M$ the sum of $\ln P$ for primes $P\in I/(bR)$ is
$$
                   (1+o(1))\frac{|I|}{bR\varphi(M)}.           \tag{5}
$$
Indeed $W\le\exp(O(\sqrt L))$ and $m=L^{O(1)}$, so $M\le
X^{13/30-\epsilon}$ with fixed margin and $P^+(M)=X^{o(1)}$.
The listed conductors cannot divide $M$. Thus $\Delta\ln(X/(bR))$
tends to infinity in the zero-free assertion at the required
heights. The [Chen–Gupta–Li argument](../../prime-center.md#3-primes-in-the-retained-classes)
applies with prime scale $X/(bR)=X^{1-o(1)}$ and interval of
proportional length. All estimates are uniform since the margins
are fixed. In particular $\rho(I)=1+o(1)$ by $W=m=1$.
The Fourier comparison of $\nu$ to $\nu_0$ is unchanged since
only the strict upper bound $N<X^{1-\epsilon}$ is needed.

For (3), fix the assignment. At an odd prime $\ell\le y$ a
fraction $g(\ell)=\mathbf1_{\ell\nmid z}/(\ell-1)$ of the
reduced $P$ classes fails $\ell\nmid bRP-z$. Take $W$ the
product of all the permitted small primes. In the normalized
conditional measure, the mass passing the $W$ exclusions and
failing at every prime of $m$ is
$$
     (1+o(1))V\prod_{\ell\mid m}g(\ell),\qquad
     V=\prod_{\ell\mid W}(1-g(\ell))\gg1/\ln y ,
$$
by summing (5) over the indicated classes. The sum of
$g(\ell)$ over $\sqrt L<\ell\le y$ is $O_F(1)$ by Mertens.
Hence on those primes outside $\mathcal B$ the product of
$1-g(\ell)$ is bounded below by a fixed positive constant.
Truncate inclusion-exclusion at a sufficiently large fixed odd
order for a lower bound. The discarded tail in the product is
bounded by the corresponding tail of the exponential series of
that bounded sum, and the total error in (5) is $o(V)$ after
normalization and summation. We retain $\gg_F V$ mass.

Finally for each omitted odd $\ell\le y$ in $\mathcal B$, the
mass passing the $W$ exclusions but failing at $\ell$ is
$O(Vg(\ell))$ by [Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
in the same classes modulo $4QW\ell$. The fixed power margin
makes this upper bound uniform even for excluded conductors.
Their total is $o(V)$. This proves (3) and the smaller-constant
assertion. All estimates remain uniform for the shorter runs
as in the last paragraph of the adjacency proof.
