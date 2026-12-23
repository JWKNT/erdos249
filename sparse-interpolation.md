# Sparse exact interpolation with signs

Put $a_n=\varphi(n)/2$ for $n\ge3$ and
$F_j(y)=\sum_n y_n a_{n+j}$. Fix $0<a<b$ and $C>0$.

**Theorem.** For every fixed $d\ge1$ and all sufficiently large
$X$, every list of integers $|t_j|\le CX$, $0\le j\le d$, occurs as
$$
       F_j(y)=t_j\quad(0\le j\le d),\qquad
       y_n\in\{-1,0,1\},\quad\operatorname{supp}y\subset[aX,bX].
                                                               \tag{1}
$$
The number of nonzero terms is bounded **independently of $X$**.
In particular one may take $F_0=1$ and $F_1=\cdots=F_d=0$.

More precisely, for $0<c<(\ln 2)/2$ the result holds uniformly for
$$
       1\le d\le \exp\left(c\frac{\ln\ln X}{\ln\ln\ln X}\right)
$$
with a term bound $B(d)$ satisfying
$$
          \ln B(d)\le (4/\ln 2+o(1))\ln d\,\ln\ln d
                               \qquad(d\to\infty).            \tag{2}
$$
In this range $B(d)\le(\ln X)^{4c/\ln 2+o(1)}$. One may exclude
any $X^{1-1/(4(d+2))}$ positions in advance.

The [quadratic-residue interpolation](quadratic-residues.md) gave
more room in target size, without this sparsity conclusion. We
use its projection idea with **prime** multipliers, isolate prime
values one coordinate at a time and express their differences
using boundedly many summands. An elementary replacement argument
removes all multiplicities. The [application to the halfway
residue](sparse-halfway.md) also allows the distant shift $K+1$.

## 1. A replacement lemma

Let $v_n$ be vectors indexed by a finite set. Let $s,V$ be positive
integers. Suppose sums over $s$ distinct indices take at most
$V$ different values in
an abelian group. Call an index bad if there is some set of at
most $L$ other indices whose removal prevents expressing $v_n$
as a signed sum of at most $2s-1$ vectors at distinct **other** indices.
Then the number of bad indices is at most
$$
                    (2L+1)s V^{1/s}.                        \tag{3}
$$
Indeed, on the bad indices draw edges from each to its chosen
blocking set, ignoring endpoints outside the bad indices. Every
induced subgraph has average undirected degree at most $2L$.
Greedy deletion and reinsertion give a coloring with $2L+1$
colors. In each color class all $s$-sums are distinct. Otherwise
cancel the common indices and solve for one remaining vector,
contradicting its blocking set. Now use
$\binom{m}{s}\ge(m/s)^s$ for $m\ge s$.

In particular, an integer combination using at most $U$ copies
of good vectors, counted with multiplicity, can be replaced
by a ternary combination of at most $(2s-1)U$ vectors if
$L\ge 2sU$. Process each copy in turn, excluding all original
indices other than its own and all positions already used as
replacements. The replacements are disjoint and avoid the
original indices. One can work from the beginning in the set
remaining after any initial exclusions.

## 2. The projection and the allowed shifts

Let $k=d+2$. We allow $J=\{0,\ldots,d\}$ and optionally one more
shift $j'\in(d,2X]$ under a condition below. Write
$v_n=(a_{n+j})_{j\in J}$. In Sections 2–5 we construct an
integer combination realizing any prescribed vector bounded by
$CX$ coordinatewise, of total absolute coefficient sum
$$
                           O(k^2N^2),                       \tag{4}
$$
still allowing $X^{1-1/(5k)}$ excluded indices. Here $N$ is
specified next. Constants may depend on $a,b,C,c$.

For the construction take $k$ at least a large fixed constant
in the formulas defining $R,m,H,N$ below, replacing smaller
$k$ by that constant just in those formulas. Put
$$
 R=\left\lceil\frac{2\ln k+6\ln\ln k}{\ln 2}\right\rceil,
 \quad m=\prod_{i=1}^R p_i,\quad H=\lceil(\ln m)^4\rceil,
 \quad N=mH,
$$
where $p_i$ are the odd primes in increasing order. The
[prime number theorem](https://dlmf.nist.gov/27.12) gives
$$
   \ln N=(2/\ln2+o(1))\ln k\,\ln\ln k,\quad
   N\le(\ln X)^{1-\delta}
$$
for some fixed $\delta>0$ and large $X$. We also have
$k=(\ln X)^{o(1)}$.

Take $A$ the first odd integer above $C_0 N$ for a sufficiently
large constant $C_0$ depending on $a,b$. Use the labels
$$
    x=w+mu,\qquad z_x=(w^2\bmod m)+mu j',\qquad
    0\le w<m,\quad 0\le u<H
$$
with least nonnegative remainder and $j'=0$ in the absence of
the extra shift. Keep the labels $E_0$ with $e_x=A+2x$ prime.
There are $\gg N/\ln N$ of them by the prime number theorem.
Our optional condition is
$$
          e_x\nmid j'-j\qquad(x\in E_0,\ 0\le j\le d) .     \tag{5}
$$
Thus no prime multiplier divides a nonzero shift difference.
We will delete at most one more label for the prime estimate.

On the remaining set $E$ there are $\lambda_x\in\{-1,0,1\}$,
not all zero, with
$$
            \sum_{x:z_x-jx=t}\lambda_x=0
                   \qquad(j\in J,\ t\in\mathbb Z).          \tag{6}
$$
Indeed, for fixed $u$ and $0\le j\le d$ the projected values
modulo each odd prime $p\mid m$ lie in a translate of the
quadratic residues, including zero. Lifting from $m$ to the
integer range costs at most $d+2$ copies. The number of values
for each such $j$ is at most
$$
       (d+2)N\,2^{-R}\prod_{p\mid m}(1+1/p)
                     \le kN\,2^{-R}(R+1).
$$
For $j'$ the digit $u$ drops out, leaving at most $m$ values.
Record subset counts on all of these lines. The logarithm of
the number of records is at most
$$
      \big(k^2 N\,2^{-R}(R+1)+m\big)\ln(N+1)=o(N/\ln N).
$$
This is smaller than $|E|\ln 2$, so subtract two subsets
with the same record. The lower cutoff on the construction
size ensures this argument also works for small $d$.

## 3. A uniform prime estimate and isolation

Before selecting $\lambda$ set
$Q_0=2(\prod_{x\in E_0}e_x)^2$. We have
$\ln Q_0=O(N\ln N)\le(\ln X)^{1-\delta/2}$ eventually.
Use the zero-free region and Theorem 1.1 of
[Thorner and Zaman](https://arxiv.org/pdf/2108.10878v2#page=1).
If there is an exceptional real character modulo $Q_0$ with
zero $\beta\ge1-1/(13\ln(3Q_0))$, delete a label whose prime
divides its conductor. Such an odd prime exists because the
2-part of $Q_0$ is only 2 and the character is nonprincipal.

Let $h$ be twice the square of any product of surviving primes.
For every reduced class modulo $h$, on any interval with endpoints
and length comparable to $Y=X^{1-o(1)}$, the prime count is
$$
                       \gg Y/(h\ln X).                     \tag{7}
$$
Indeed $h\mid Q_0$. Any exceptional real zero for $h$ satisfies
$1-\beta\ge 1/(13\ln(3Q_0))$ by induction of characters to
$Q_0$ and the deletion. Thus the factor $\lambda$ of the cited
theorem is $1+o(1)$. The main term of the log-weighted estimate
is $Y^{1-o(1)}$, above $Y^{32/37+1/20}$ even with an exceptional
zero. The relative error tends to zero since $\ln h=o(\ln Y)$.

After (6) retain just the nonzero labels. Put $D=\prod_x e_x$
over these labels, $h=2D^2$, and choose $0\le B<D$ by
$B\equiv2z_x\bmod e_x$. As in the
[isolation argument](quadratic-residues.md#3-isolating-one-shifted-totient)
use the indices
$$
   m_x=D/e_x,\qquad M_x(n)=m_x n+(B-2z_x)/e_x .
$$
Take $X$ large. Fix one label $*$ with $\lambda_*=1$, reversing
all signs if needed, and let $p=e_*$. Restrict $m_*n$ to the
middle third of $[aX,bX]$. Every $M_x(n)$ lies in $[aX,bX]$
since $m_x/m_*=1+O(1/C_0)$ and
$|(B-2z_x)/e_x|\le D+O(X/C_0)$ with $D=X^{o(1)}$.
For each $j\in J$ the quantity $e_x(M_x(n)+j)$ equals
$Dn+B+Aj-2(z_x-jx)$, so (6) gives
$$
                    \sum_x\lambda_x a_{e_x(M_x(n)+j)}=0.
$$

Fix the target coordinate $i\in J$. Write
$$
   g=\gcd(m_*,(B-2z_*)/p+i),\qquad
   M_*(n)+i=g(qn+r),\qquad q=m_*/g,\quad(q,r)=1.
$$
Prescribe $qn+r\equiv p\bmod p^2$ and $qn+r$ odd. These are
possible since $(q,2p)=1$. For every other retained prime
$e_x$ require that it divide none of $M_x(n)+j$ for $j\in J$
and not divide $qn+r$. At most $k+1<e_x$ classes are forbidden
since $e_x\nmid m_x$ and $(q,r)=1$. Fix an allowed class for
each prime. The Chinese remainder theorem yields a progression
of $n$ modulo $2p^2(D/p)$. On this progression
$$
             \ell=(qn+r)/p
$$
runs over a reduced class modulo $2qD$. Indeed $\ell$ is
odd, is one modulo $p$ and is coprime to $D/p$. We can further
restrict $\ell$ to one class modulo $h=2D^2$, since $q\mid D$
and the prime factors are the same. Its interval has length
and endpoints comparable to $Y=X/(gp)$.

When $\ell$ is prime it is large and coprime to $gp$.
By (5), the only noncoprime multiplication by $e_x$ is at
$(*,i)$. There the multiplying factor is $p$ instead of $p-1$,
leaving precisely $a_{gp\ell}$. With $\mathbf u_i$ the unit
vector at $i$, this gives
$$
       \sum_x\lambda_x(e_x-1)v_{M_x(n)}
          =-B_i a_\ell\,\mathbf u_i,\qquad
       B_i=(p-1)\varphi(g)\asymp gp.                       \tag{8}
$$
Indeed all factors of $gp$ are among at most $N$ distinct
primes larger than $C_0N$. The left side costs $O(N^2)$ terms
counted with multiplicity.

Put $T=Y/h$. We may discard parameters using any excluded
index. For each $x$ the map $n\mapsto M_x(n)$ is injective,
so the loss is at most $N X^{1-1/(5k)}=o(T/\ln X)$. Here we
use $k\ln Q_0=o(\ln X)$ with a fixed power saving in $\ln X$.
By (7) there remain $\gg T/\ln X$ prime values.

## 4. Many different prime differences

Write the surviving primes as $\ell=u+ht$ with $0\le u<h$
fixed. Their parameters $t$ lie in an interval of length
$O(T)$. For $s>0$ let $r(s)$ count pairs with parameter
difference $s$. The [two-residue upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
applied to $u+ht,u+h(t+s)$ gives
$$
      r(s)\ll\frac{T}{(\ln X)^2} f(s),\qquad
      f(s)=\prod_{\substack{p'\mid s\\p'>2\ {\rm prime}}}
                         (1-2/p')^{-1}.
$$
In fact sieve on the parameter interval, with two distinct
forbidden classes at every odd prime not dividing $hs$,
up to a sufficiently small fixed power of $T$. Both desired
primes are larger. The product over omitted odd factors
of $h$ costs $O(1)$ since they are distinct primes above
$C_0N$ and there are at most $N$ of them. Mertens' product
estimate gives the log saving, as $\ln T\sim\ln X$, and the
sieve error $O(T^{6/100})$ is absorbed.

We have $\sum_{s\le U} f(s)^2\ll U$ by expanding the product
and summing multiples, since
$\prod_{p'>2}(1+((1-2/p')^{-2}-1)/p')$ converges over primes.
Consequently
$$
       \sum_s r(s)\gg T^2/(\ln X)^2,\qquad
       \sum_s r(s)^2\ll T^3/(\ln X)^4.
$$
Cauchy–Schwarz gives $\gg T$ distinct positive differences.
Let $\gamma_i$ be their gcd. It is $O(1)$ since the differences
are $O(T)$.

**Bounded sums.** Divide the differences by $\gamma_i$ and
let $m_0$ be their maximum, so $m_0\asymp T$. Together with
their negatives and zero they give a symmetric set of
$\gg m_0$ residues generating $\mathbb Z/m_0\mathbb Z$.
Every residue is a sum of $O(1)$ of these elements. Indeed
on a shortest path from zero using these steps, the translates
of the set by every third vertex are disjoint, since an
intersection would shortcut at least three steps by at most
two. Thus the path length is bounded. Lift each step using
the actual signed difference divided by $\gamma_i$, of size
at most $m_0$, then adjust by copies of $\pm m_0$. This
expresses every integer of magnitude $O(kT)$ as a sum of
$O(k)$ such signed normalized differences.

By (8), subtracting two prime representations gives the
corresponding signed step multiplied by
$$
                     L_i=B_i h\gamma_i/2
$$
in coordinate $i$ alone. Since $T L_i\asymp X$, we can
therefore attain **any multiple of $L_i$ of size $O(kX)$**
in that coordinate, at cost $O(kN^2)$ with multiplicity.
Reuse of a prime or a column is allowed at this stage.

## 5. Getting the residues right

Let $L=\operatorname{lcm}_{i\in J} L_i$. We have
$\ln(2L)\ll k\ln(2Q_0)\le(\ln X)^{1-\delta/3}$ for
large $X$, decreasing $\delta$ if needed to absorb constants.
We will use the [prime estimate (11)](cube.md#61-size-of-the-cube-and-the-prime-progressions)
with no deleted exceptional factor needed. At scale $Z$
and any modulus $q'=Z^{o(1)}$ with $\ln q'$ bounded by a
fixed power less than one of $\ln Z$, it gives at least
$\gg Z/((q')^{3/2}\ln Z)$ primes in a reduced class on a fixed
proportional interval. This weaker bound follows from the same
theorem of Thorner and Zaman with $1-\beta\gg(q')^{-1/2}$
in the exceptional case.

Choose $k$ distinct auxiliary primes $q_j\equiv1\bmod 2L$
avoiding all nonzero shift differences, at scale
$Z=\exp((\ln X)^{1-\delta/6})$. There are enough by the
preceding estimate since the differences have $O(k^2\ln X)$
prime factors in total. For each $i$ and any residue $z$
with $(1+2z,2L)=1$, choose $n$ in the allowed interval with
$P=n+i$ prime satisfying
$$
             P\equiv1+2z\pmod{2L},\qquad
             P\equiv i-j\pmod{q_j}\quad(j\ne i,\ j\in J).
$$
These prescriptions give a reduced class. The logarithm of
the modulus is $O(\ln(2L)+k\ln Z)\le(\ln X)^{1-\delta/7}$
eventually. The prime lower bound at scale $X$ exceeds the
number of excluded positions since $k=(\ln X)^{o(1)}$.
Then $a_{n+i}\equiv z\bmod L$, and $q_j\mid n+j$ forces
$a_{n+j}\equiv0\bmod L$ for $j\ne i$.

Every target $t_i$ is the sum of two such residues modulo $L$.
For each odd prime dividing $L$ at most two classes for the
first residue are forbidden, and the prime 2 poses no condition.
Use two columns per coordinate. The remaining error in each
coordinate is divisible by $L_i$ and has size $O(kX)$.
Applying Section 4 to each coordinate proves (4).

## 6. Returning to signs

First exclude the prescribed positions. Apply (3) on the
remaining indices with $s=k+1$ and $L=\lceil(\ln X)^5\rceil$
as the blocking allowance. Each of at most $k$ coordinates
has $O(sX)$ possible sums, so the number of bad indices is
$$
        O((2L+1)s^2 X^{1-1/(k+1)}).
$$
Together with the prescribed exclusions this is less than
$X^{1-1/(5k)}$ for large $X$. Use (4) avoiding all of them.
For $U=O(k^2N^2)$ as there, $2sU\le L$ eventually. Applying
the replacements within the original allowed index set gives
$O(k^3N^2)$ terms, proving (1) and (2), also with the optional
shift under (5).

This proof gives a separate vector at each scale. For a
single fixed affine pattern valid on an entire progression
with odd pairing at selected parameters, see
[the prime-product construction](prime-products.md).
