# Recovering the phase from shorter blocks and earlier pairs

The [half-index test](half-index.md) uses two short blocks and saves
a diverging number of terms at the end of the later block. Here one
can save a **fixed fraction** of its length. The cost is many earlier
blocks. All the earlier starts have size comparable to the current
start, and all the labels are at the same length.

The extra blocks encode congruence information. The choice of their
starts involves only tables of progressions and two-root sieving.
In particular it can be prepared without any totient values.
This does not claim a computational speedup over direct summation
or that the earlier probes are independent of small-factor data
at omitted positions.

## 1. Statement

Use $a_v=\varphi(v)/2$, $s_n=\sum_{v\ge1}2^{-v}a_{n+v}$
and $S=\sum_{v\ge1}\varphi(v)2^{-v}$. Let $X$ run through large
dyadic integers and take $X\le n\le4X$. Write $L=\ln X$ and
$B=\ln L$. Choose
$$
     q=\lfloor\sqrt B\rfloor!,\qquad
     d=\lfloor(1-\alpha)\log_2 X\rfloor,\qquad M=2^d+1,
     \qquad Z(i)=\frac qM\sum_{v=1}^d 2^{d-v}a_{i+v}\pmod1 .
$$
Here $\alpha$ is any sufficiently small positive constant.
Write $\|\cdot\|$ for distance to the nearest integer.

**Theorem.** There is a prescribed integer combination $D(n)$
of earlier $Z(i)$, uniform in the sense that the same construction
works at every $n$, such that
$$
             \|Z(n)+D(n)-q s_n\|=o(1)                         \tag{1}
$$
uniformly throughout the interval. The earlier terms have the following
properties.

* The starts lie in $[n/9,2n/3]$, and their total absolute coefficient
  sum is at most $X^{\alpha+o(1)}$.
* They occur in pairs of consecutive starts. The unions of the
  two blocks at the different pairs can be required to be disjoint.
* No totient beyond $n+d$ is used. In particular, the omitted part
  relative to $n+\log_2 X$ has length $\alpha\log_2 X+O(1)$.

Consequently $S$ is irrational if and only if, at unbounded scales,
$$
             \|Z(n)+D(n)\|>1/4\quad\text{for some }n.         \tag{2}
$$
In (2) the current label $Z(n)$ need only be read to four bits
and the earlier ones to $(\alpha+o(1))\log_2 X$ bits, as specified
below. In particular there is just **one** later four-bit letter
whose prediction from much earlier pairs has to be accurate at every
start under rationality.

## 2. Separating the contributions of prime factors

Put
$$
       R=\lfloor X^{\alpha+1/\sqrt B}\rfloor,\qquad
       H=\lfloor X/R^2\rfloor,\qquad
       J=\lceil\log_2 R\rceil .
$$
For odd squarefree $j\le R$ set
$$
 f_j(x)=\prod_{p\mid 2j,\ p\mid x}(1-1/p),\qquad
 c_j=\sum_{\substack{l\le R,\ j\mid l\\ l\ \mathrm{odd\ squarefree}}}
                                   \mu(l/j).
$$
All products indexed by $p$ are over primes. Then
$$
 \sum_j|c_j|\le R(1+\ln R),\qquad
 f(x):=\frac{\varphi(x)}x
   =\sum_j c_j f_j(x)+O(\tau(x)/R).                           \tag{3}
$$
Indeed expansion gives, for odd squarefree $l$,
$$
 \sum_{j\mid l}\mu(l/j) f_j(x)
    = f_1(x)\frac{\mu(l)}{l}\mathbf1_{l\mid x}.
$$
Sum over the indicated $l$, bounding the omitted terms by the
divisor count $\tau(x)$ times $1/R$. The absolute coefficient bound
follows by summing $R/j$. For $x\le10X$ we have
$\tau(x)\le\exp(O(L/B))$. For example, bound the divisor factor
at each prime up to $\sqrt L$ by $O(L)$. The total number of larger
prime factors with multiplicity is $O(L/B)$ and $a+1\le2^a$.

## 3. A supply of earlier arguments

For every $1\le t\le J$ put $x=n+t$. For each $j$ in (3)
choose two integers $m^-=m^-_{t,j}$, $m^+=m^+_{t,j}$ from intervals
of length $H$ beginning at
$$
           n/8\qquad\text{and}\qquad n/8+2^{-t}x
$$
respectively. In both choices impose
$$
           m\equiv x\pmod {2j},\qquad
       p\nmid m(m+d)\quad(3\le p<R^2,\ p\nmid j).             \tag{4}
$$
One can use the first eligible integer avoiding all previously
used blocks, in a fixed order of $(t,j,\pm)$. Thus even the
choices can be formulated using just the current residue class
$x\bmod 2j$ and a list of earlier sifted integers. No condition
on the unknown large prime factors of $x$ or $x+d$ is imposed.

For existence use the [fundamental lemma of sieve theory as
in the two-dimensional progression argument](rough-endpoint.md#2-a-sieve-in-one-residue-class).
On either progression of length $N=H/(2j)+O(1)$ in its progression
variable, each permitted prime has one or two excluded residues.
Its density $g(p)$ is therefore $\le2/p$ at odd primes and zero
at the omitted primes. For squarefree $b$ the exclusions at all
$p\mid b$ have count $N g(b)+O(2^{\omega(b)})$ with multiplicative
$g$, by the Chinese remainder theorem. The dimension-two hypothesis
holds uniformly by comparison with $\prod_{3\le p<z}(1-2/p)$
and Mertens' product estimate. Indeed
$(1-2/p)/(1-1/p)^2=1-O(1/p^2)$ at odd primes.
For an absolute fixed sufficiently large sieve parameter $s$
the number of choices is therefore at least
$$
    c N/(\ln R)^2-O\left(\sum_{b\le R^{2s}}2^{\omega(b)}\right)
       \gg X/(R^3 L^2).
$$
The sum is $O(R^{2s}(1+\ln(R^{2s})))$ by the divisor bound in
mean. Take $s\ge 3$ and $(2s+3)\alpha<1$. Then the estimate holds
uniformly for large $X$, and the $O(dJR)$ starts possibly excluded
to keep the length-$(d+1)$ pairs disjoint are negligible. Both
starts $m-1,m$ are in $[n/9,2n/3]$ eventually.

By (4) we have simultaneously
$$
  f(m)=f_j(x)+O(L/R^2),\qquad
  f(m+d)=f_j(x+d)+O(L/R^2).                                  \tag{5}
$$
The omitted primes are all at least $R^2$, and either argument
has $O(L)$ prime factors. Congruence supplies the local factors
at every prime of $2j$, including two. In particular the case of
odd $d$, when at least one of each pair of arguments must be even,
requires no change.

## 4. Exact cancellation of the earlier phases

Taking differences in (5) with the argument factors put back gives
$$
  (a_{m^+}+a_{m^++d})-(a_{m^-}+a_{m^-+d})
       =\frac{x}{2^{t+1}}\big(f_j(x)+f_j(x+d)\big)
             +O(H+XL/R^2).
$$
Here $m^+-m^-=2^{-t}x+O(H)$ and
$(m^++d)-(m^-+d)$ has exactly the same difference.
Replacing $x$ by $x+d$ in the second main term costs $O(d2^{-t})$.
Define
$$
  Y(m)=Z(m)-2 Z(m-1),\qquad
  D(n)=\sum_{t=1}^J\sum_j c_j
                   \big(Y(m^+_{t,j})-Y(m^-_{t,j})\big).
$$
The point of the consecutive pair is the exact identity
$$
                   Y(m)\equiv\frac{q(a_m+a_{m+d})}{M}\pmod1 ,
$$
since $2^d\equiv-1\pmod M$. There is no assumption on the binary
phase at any earlier start.

Now sum with (3), using $J,d=O(L)$. Up to multiplication by $q/M$
and reduction modulo one, the main term of $D(n)$ is
$\sum_{t=1}^J2^{-t}(a_{n+t}+a_{n+d+t})$, and the total error, including
the two omitted tail ends, is at most
$$
 O\left(\frac{XL^3}{R}+\frac{X\exp(O(L/B))}{R}
             +L R(1+\ln R)+X2^{-J}\right).
$$
The last two terms allow even the absolute coefficient bound when
replacing the argument factors. The estimate is uniform. Multiplying
by $q/M\ll q X^{\alpha-1}$ gives $o(1)$ by the extra
$X^{1/\sqrt B}$ in $R$. Since
$$
 Z(n)\equiv q s_n-\frac{q(s_n+s_{n+d})}{M}\pmod1 ,
$$
this proves (1). The absolute coefficient sum for the earlier
labels is at most $6JR(1+\ln R)$.

## 5. Equivalence and rounding

When $S$ is rational its odd denominator part eventually divides
$q$, giving $q s_n\in\mathbb Z$ since
$s_n\equiv2^{n-1}(S-3/4)\pmod1$. Thus (2) eventually fails.
Conversely, if (2) eventually fails, (1) gives
$\|q s_n\|<.3$ throughout $[X,4X]$. As $s_{n+1}=2s_n-a_{n+1}$,
the centered values then double exactly, because $3\cdot .3<1$.
Thus $\|q s_n\|\le2^{-X}$ throughout $[X,2X]$ at every large
dyadic scale. For each integer $n$ choose $q_n$ from $X\le n<2X$.
The ratio $q_{n+1}/q_n$ is an integer $O(1+\sqrt B)$, so the
centered errors of $q_n s_n$ must again double times that ratio
exactly, by exponential smallness. This forces eventual zero
and rationality of $S$.

For the rounded version use the midpoints of the first four binary
places of $Z(n)$. Use the same convention with
$\lceil\log_2(6JR(1+\ln R))\rceil+\lceil 2\log_2 L\rceil$
bits for all earlier labels. This costs at most $1/32+o(1)$ in
the comparison, including (1). Since $1/4+1/32<.3$, the same
criterion with threshold $1/4$ follows.

The theorem shortens each block by spreading information among
many earlier pairs. The progressions in (4), taken together,
convey arithmetic information about all small factors of the
omitted arguments. This does not give an obstruction to the
predicted agreement for the actual totients.

## 6. A smaller list if preliminary congruence masks are allowed

There is a different tradeoff with the **same fixed fractional
saving** $\alpha$. Fix a dyadic scale and any interval $I$ of at most
$\lceil L\rceil$ consecutive possible starts in $[X,4X]$. Before
the comparisons, retain the following list of odd squarefree integers.
$$
 \mathcal L=\{l\le R:\text{ for some }n\in I,\ 1\le t\le J,
                    \ l\mid n+t\ \text{or}\ l\mid n+t+d\}.
$$
Thus it suffices to know whether each progression of multiples
meets one of two small intervals. The list is the same for every
start in $I$. No assignment of its divisors to individual integers
is needed for the coefficient formula.

Use instead
$$
                 c_j^*=\sum_{l\in\mathcal L,\ j\mid l}\mu(l/j).
$$
The identity from Section 2 shows that every omitted $l$ contributed
**zero** to the approximation to $f(x)$ and to $f(x+d)$ for all
these starts. Its subterms need not vanish individually. Thus the
same error estimate applies after this common pruning. Moreover
$$
    |\mathcal L|\le 2|I|J\max_{v\le10X}\tau(v),\qquad
    \sum_j|c_j^*|\le |\mathcal L|\max_{v\le R}\tau(v)
                         \le \exp(O(L/B)).
$$
With the mask one therefore needs only $X^{o(1)}$ earlier labels,
and $O(L/B)$ bits of each suffice by the same rounding argument,
using $6J\sum_j|c_j^*|$ for the coefficient bound. The later
four-bit label stays unchanged. This version makes the dependence
on small factors in the omitted range explicit. Neither version
gives the fixed saving with just the two queries of the half-index
test.
