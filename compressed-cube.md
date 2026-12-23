# Merging vertices for consecutive totient shifts

Let $a_n=\varphi(n)/2$ for $n\ge3$ and $F_j(y)=\sum_n y_n a_{n+j}$.
Use natural logarithms, write $L_1(X)=\log X$ and
$L_{i+1}(X)=\log L_i(X)$. Fix $0<c<1/4$ and $0<\epsilon<1/2$. Put
$$
 d(X)=\left\lfloor\exp\left(c\,\frac{L_3(X)^2}{L_4(X)}\right)\right\rfloor,
 \qquad r(X)=\left\lfloor(1/2-\epsilon)
                  \frac{L_2(X)}{\log 2}\right\rfloor .
$$
Thus $d(X)$ eventually exceeds every fixed power of $\log\log X$.

**Unconditional interpolation.** Fix any $0<a<b$. For every sufficiently
large integer $K$ there are ternary coefficients supported on $[aK,bK]$
with
$$
 F_0(y)=1,\qquad F_j(y)=0 \quad (1\le j\le d(K)).
 \tag{1}
$$
More generally the shifts may be any subset of $[0,K]\cap\mathbb Z$
covered by an integer arithmetic progression of length $d(K)+1$ and
at most $r(K)$ extra points. We can prescribe the values of these
$F_j$ to be any integer vector of Euclidean norm at most $K^{7/4}/2$.

**Weighted equations.** For $0\le h<l\le K$ put
$W_{h,l}(y)=\sum_{j=h+1}^l 2^{l-j}F_j(y)$. The sum
$S=\sum_{n\ge1}\varphi(n)2^{-n}$ is irrational if and only if at
unbounded $K$ there is a ternary vector supported in
$[K+3,(2+\exp(-\sqrt{\log K}))K]$ with
$$
 F_0(y)\text{ odd},\qquad F_1(y)=\dots=F_{d(K)}(y)=0,\qquad
 W_{d(K),K}(y)=0 .
 \tag{2}
$$
In the forward implication, we can simultaneously require that
**each** partition with cuts $0=j_0<\dots<j_s=K$ covered as in the
interpolation statement has a witness of its own. For that witness
$F_0$ is odd and $W_{j_{i-1},j_i}=0$ for every block. The unbounded
depths can be taken along any fixed unbounded sequence with bounded
gaps.

We modify [the Boolean cube argument](cube.md). In that proof the
number of distinct slopes contributes directly to the logarithm of
the prime modulus. Here many vertices give the very same affine
index. The last equation of (2) remains essential to the implication
of irrationality. In particular the support in (1) is far too large
relative to its depth $d(K)$ for the binary criterion.

## 1. Encoding subsets by small positive weights

For each sufficiently large integer $d$ there are positive integers
$c_0,\ldots,c_d$ such that for binary vectors $v\in\{0,1\}^{d+1}$
the label
$$
 x(v)=\sum_{i=0}^d c_i v_i
$$
determines $\sum_i i c_i v_i$, with
$$
 \log\left(1+\sum_i c_i\right)
 \le \exp\big((\sqrt2+o(1))\sqrt{\log d\,\log\log d}\big) .
 \tag{3}
$$
In fact it determines the cardinality $\sum_i v_i$ too.

### 1.1. Cover by translates of divisors

Put $s=\sqrt{\log d\,\log\log d}$ and let $m$ be the largest even
integer at most $\sqrt{2\log d/\log\log d}$. Define
$$
 h=\left\lceil\frac{\log d}{m\log 2}\right\rceil,\qquad
 B=\lfloor h/\log h\rfloor .
$$
Then $h\log 2=(1/\sqrt2+o(1))s$. Take $L$ to be the product of
all primes below $2^{h+B+1}$, so that
$\log L\le\exp((1/\sqrt2+o(1))s)$ even by the factorial bound.

Consider ordered $m$-tuples of integers $b_i\in[-B,B]$ with
$\sum_i b_i=0$. There are at least $(2B+1)^m/(mB+1)$ tuples.
Indeed classify the first half by its sum, with at most $mB+1$
possibilities. By symmetry the number of complete tuples is the
sum of the squares of the class sizes, so use Cauchy–Schwarz.
For each tuple choose distinct primes
$$
 2^{h+b_i}\le p_i<2^{h+b_i+1}.
$$
By the [prime number theorem](https://dlmf.nist.gov/27.12) each step has
at least $c'2^{h+b_i}/h$ choices for an absolute $c'>0$, even after
avoiding all previous primes since $m=o(2^{h-B}/h)$. The ordered
primes recover the tuple. Each product $\prod_i p_i$ lies in
$[d,2^{2m}d)$, divides $L$ and comes from at most $m!$ orderings.
Thus the number of distinct products is at least
$$
 \frac{(2B+1)^m}{(mB+1)m!}
       (c'/h)^m\, 2^{hm}
 \ge d\exp(-(1/\sqrt2+o(1))s).
$$
Here $m\log m=(1/\sqrt2+o(1))s$ and
$m\log(h/B)+O(m+\log(mB+1))=o(s)$.

Some interval $[D,2D)$ with $D=2^k d$, $0\le k<2m$, contains
a set $\mathcal D$ of these products of size at least
$d\exp(-(1/\sqrt2+o(1))s)$, since $\log(2m)=o(s)$. Also
$D\le d\exp(o(s))$. For each $0\le i\le d$, a uniformly chosen
integer $t\in[0,2D]$ has
$$
 \Pr(i+t\in\mathcal D)=\frac{|\mathcal D|}{2D+1}
 \ge\exp(-(1/\sqrt2+o(1))s).
$$
Indeed $n-i\in[0,2D]$ for every $n\in\mathcal D$.
Take $\lceil 2(2D+1)\log(d+1)/|\mathcal D|\rceil$ independent
choices. The probability of missing some $i$ is at most $1/(d+1)$.
Thus we can partition the indices into $J\le\exp((1/\sqrt2+o(1))s)$ groups,
with a common offset $t$ in each group for which
$$
 n_i=i+t\in[D,2D),\qquad n_i\mid L .
$$

### 1.2. Recovering cardinalities and first moments

Set $R=\lceil 3\log(d+1)/\log 2\rceil$ and
$M=1+(d+1)L^R$. Give each pair of a group $g$ and an exponent
$1\le h\le R$ a separate position $\nu(g,h)$ among $0,\ldots,JR-1$.
For $i$ in group $g$ put
$$
 c_i=\sum_{h=1}^R M^{\nu(g,h)}(L/n_i)^h .
$$
There is no carrying in base $M$ in a subset sum. Thus $x(v)$
determines all sums $\sum_{i\in g} v_i (L/n_i)^h$ for $1\le h\le R$.
It also determines the sum for $h=0$. Indeed from the positive
powers we can compute
$$
 \sum_{i\in g}v_i\big[1-(1-D/n_i)^R\big].
$$
This lies within $(d+1)2^{-R}<1/2$ of the integer $\sum_{i\in g}v_i$.
Now the identity
$$
 i (L/n_i)^h = L (L/n_i)^{h-1} - t (L/n_i)^h
$$
recovers every weighted first moment and hence $\sum_i i c_i v_i$.
Finally $1+\sum c_i\le M^{JR}$, so the estimates on $J,L,R$ give
(3).

## 2. Using the labels in the cube

We use $Y$ for the scale. Suppose the distinct shifts
$j_0,\ldots,j_{k-1}\in[0,Y]$ are covered as stated with $d=d(Y)$
and $r=r(Y)$. For the shifts in the progression $u+hi$ take the
corresponding weights of Section 1, setting the absent bits to zero.
Relabel these weights by the shift indices. They determine the
weighted shift sum since $u+hi$ is affine in $i$. If the sum of
these weights is $C_0$, assign the extra shifts the weights
$(1+C_0)2^l$ for successive $l=0,1,\ldots$.
Division with remainder by $1+C_0$ recovers the extra bits and
the label of the progression part. Thus, writing the new weights as
$c_i$ for $0\le i<k$,
$$
 x(v)=\sum_{i<k}c_i v_i\quad\text{determines}\quad
 z(v)=\sum_{i<k}j_i c_i v_i.
 \tag{4}
$$
The size of the weights is crucial. Write $\lambda=\log Y$. As
$Y\to\infty$,
$$
 \sqrt{\log d\,\log\log d}=(\sqrt{2c}+o(1))L_3(Y).
$$
Since $2\sqrt c<1$, (3) gives $\log(1+C_0)=o(L_2(Y))$.
Consequently
$$
 k\le d+1+r=\lambda^{o(1)},\qquad
 C=\sum_{i<k}c_i\le(1+C_0)2^r\le\lambda^{1/2-\epsilon+o(1)}.
 \tag{5}
$$

### 2.1. The distinct affine indices

Retain the notation of [the subset sum lemma](cube.md#1-a-subset-sum-result-for-arbitrary-shifts),
using $k$ coordinates here. In particular the two parity bands and
their union $\mathcal M$ lie in $[aY,bY]$. We allow $a,b$ to stay in
a fixed compact subinterval of $(0,\infty)$ with
$b-a\ge\exp(-\sqrt\lambda)$. Put $v_m=(a_{m+j_i})_{i<k}$.
Our claim is that for **any** signs $\epsilon_m=\pm1$ the subset
sums of $-\epsilon_m v_m$ contain all integer points within
distance $Y^{7/4}$ of their half sum.

Let $\mathcal X$ denote the set of distinct labels in (4). For
$x\in\mathcal X$ write $z_x$ for the corresponding shift sum.
Take $P$ to be the product of the primes through $\max(C,k+1)$.
Choose a prime $p$ between $\exp(2\sqrt\lambda)$ and
$2\exp(2\sqrt\lambda)$ that divides none of the nonzero differences
of shifts. At most $O(k^2\lambda)$ primes are excluded. Set
$$
 e_x=p+Px,\qquad D=\prod_{x\in\mathcal X}e_x,\qquad m_x=D/e_x.
$$
These $e_x$ are pairwise coprime, since their differences are
$P(x-x')$ and all primes dividing nonzero label differences divide
$P$. All prime factors of $D$ exceed $k+1$. By the Chinese remainder
theorem choose $0\le B<D$ with $y_x=B-Pz_x$ divisible by $e_x$
for every $x$. Use
$$
 M_x(n)=m_x n+y_x/e_x .
$$
For a vertex $v$ with label $x$ and a coordinate $i$ we have
$$
 e_x(M_x(n)+j_i)=Dn+B+p j_i+
                  P\sum_{h<k}c_h v_h(j_i-j_h).
$$
The right side is unchanged on flipping bit $i$. Thus the alternating
sum over all vertices cancels as in equation (4) of
[the cube proof](cube.md#2-isolating-a-coordinate-by-the-cube).
The integer multiplicity of a label in this sum has magnitude at
most $2^k$. Label zero comes only from the zero vertex, with
multiplicity one.

### 2.2. Uniform size and prime estimates

By (5),
$$
 \log P=o(\sqrt\lambda),\qquad
 PC/p=\exp((-2+o(1))\sqrt\lambda),\qquad
 \log D\ll(C+1)\sqrt\lambda\le \lambda^{1-\epsilon+o(1)} .
$$
In particular, with $T=\exp(\lambda^{1-\epsilon/2})$, both $D$
and $2^k$ are at most $T$, and $T^{O(k^2)}=Y^{o(1)}$.
The indices fit the two parity bands exactly as in
[Section 2.2 of the cube proof](cube.md#22-the-two-parity-bands-and-the-surviving-term).
Indeed $m_x/m_0=p/e_x=1+O(PC/p)$,
$|y_x/e_x|\le D+PCY/p$, and all indices have the same parity.
Both index errors are $o((b-a)Y)$ when $m_0 n\asymp Y$.

For clarity, the noncoprimality construction in
[Section 2.1 there](cube.md#21-making-just-one-multiplication-noncoprime)
uses only **one** residue choice per prime dividing $m_0=D/p$.
Each such prime divides the label factor $e_x$ of just one nonzero
label. All vertices at that label have identical $M_x$. Thus at
most $k+1$ residues are forbidden, exactly as before. The exceptional
factor $p$ is still confined to a single vertex. For each target $i$
we obtain $M_0(n)+j_i=g p\ell$, where
$g=\gcd(m_0,B/p+j_i)$ and $\ell$ ranges through a reduced progression
of modulus $2p(m_0/g)\operatorname{rad}(m_0)\le T^{O(1)}$ in an
interval of length at least $Y/T^{O(1)}$. Here
$\operatorname{rad}$ denotes the product of distinct prime factors.

We now apply [Sections 6.1–6.2 of the cube proof](cube.md#61-size-of-the-cube-and-the-prime-progressions).
We spell out the relevant uniformity checks, since that argument
originally used fewer coordinates.

* The prime estimate (11) there applies for all moduli at most
  $T^{O(k^2)}$ and interval lengths at least $Y/T^{O(k^2)}$ at the
  indicated scales. Its proof only uses
  $\log(T^{O(k^2)})=o(\log Y)$. For the first progression we obtain
  at least $Y/T^{O(1)}$ primes $\ell$, each at least $Y/T^{O(1)}$.
* In the alternating identity replace $a_{e_x(M_x+j_h)}$ by
  $\varphi(e_x)a_{M_x+j_h}$ except at the unique exceptional position.
  The surviving term is $-(p-1)\varphi(g)\xi_i a_\ell$ for frequency
  vector $\xi$. The number of vertices and the coefficients are at most
  $T^{O(1)}$, and each $M_x$ is injective in $n$. Thus (3) of the cube
  proof holds with cost $T^{O(1)}$ both over the reals and modulo one.
  In particular the real Gram eigenvalues are between $Y^3/T^{O(1)}$
  and $Y^3 T^{O(1)}$.
* For energy $\sum_{m\in\mathcal M}\|\xi\cdot v_m\|_{\mathbb R/\mathbb Z}^2
  \le k\lambda^2$, the close-pair count in that proof gives rational
  approximations to the coordinates with errors $Y^{-3/2}T^{O(1)}$
  and individual denominators at most $T^{O(1)}$. Their common
  denominator $Q$ is at most $T^{O(k)}$. The isolated-prime argument
  uses an auxiliary prime of size $\asymp\lambda^2$ coprime to $2Q$
  and excludes $O(k^2\lambda)=o(\lambda^2)$ primes from the choices
  for the other shifts. Its final modulus is at most $T^{O(k^2)}$.
  Hence every rational coordinate is integral and the frequencies in
  $[-1/2,1/2]^k$ of this energy have norm at most $Y^{-3/2+o(1)}$.
* The tilted probabilities at radius $Y^{7/4}$ differ from $1/2$ by
  $Y^{-1/4+o(1)}$ or less. The total cubic remainder on the small-energy
  set is $Y^{-1/2+o(1)}$, and the outside error $\exp(-c' k\lambda^2)$
  for absolute $c'>0$ is negligible compared with the volume
  $(2Y^{-2})^k$ used there. This proves the claimed subset sum result.

## 3. Exact interpolation and weighted cuts

Take $Y=K$. For unconditional interpolation choose signs on $\mathcal M$
so that
$$
 \left|\sum_m\epsilon_m v_m\right|\ll k^{3/2}K .
$$
Indeed start with real coefficients zero, move in the kernel of the
vector sum until all but at most $k$ coefficients have reached $\pm1$,
and round those remaining. Each vector has norm $O(\sqrt k K)$.
The half sum is therefore $o(K^{7/4})$ from the origin. Any target of
norm $\le K^{7/4}/2$ is reached by a subset. Set $y_m=-\epsilon_m$ on
that subset and zero elsewhere. This proves (1) and the full
interpolation statement.

For weighted cuts apply [the endpoint adjustment](cube.md#5-one-adjustment-for-each-cut)
with $Y=K$ and interval $[2K,(2+\exp(-\sqrt{\log K}))K]$, taking the
cuts as the shifts. The bands still leave the free digits
$[K+3,2K+3]$ untouched. At the unbounded depths supplied by the
binary grid argument under irrationality, the endpoint targets differ
from the half sum by
$$
 O(k^{3/2}K+\sqrt k\, K^{3/2}+\sqrt k\,K)=o(K^{7/4}),
$$
by the sign rounding, signed binary digit second moment and grid error
respectively. The grid property is independent of the chosen partition.
Thus the subset sum gives the required ternary correction for every
such partition. The cuts $0,1,\dots,d(K),K$ are among them. Conversely
(2) implies $W_{0,K}=0$ with odd $F_0$, so the
[rational obstruction](cube.md#5-one-adjustment-for-each-cut) proves the
reverse implication.
