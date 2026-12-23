# Cancelling consecutive shifts using quadratic residues

Write $a_n=\varphi(n)/2$ for $n\ge3$ and
$F_j(y)=\sum_n y_n a_{n+j}$. Use natural logarithms, with
$L=\log Y$, $l=\log L$ and $v=\log l$. Fix constants
$$
 0\le\beta<1,\qquad c>0,\qquad \eta\ge0,\qquad
 \beta+2c/\log 2+2\eta<1 .
 \tag{1}
$$
Allow integer shifts in $[0,Y]$ covered by an arithmetic progression
of length $d(Y)+1$ together with at most $r(Y)$ other points, where
$$
 d(Y)=\left\lfloor\exp(c l/v)\right\rfloor,\qquad
 r(Y)=\left\lfloor\eta l/v\right\rfloor .
$$
A fixed number of additional points can always be included by
increasing $\eta$ slightly.

**Interpolation.** Suppose $a,b$ lie in a fixed compact subinterval
of $(0,\infty)$ and $b-a\ge\exp(-C_0 L^\beta)$ for a fixed $C_0>0$.
For all sufficiently large $Y$ and all allowed shift sets $J$, every
integer vector of Euclidean norm at most $Y^{7/4}/2$ is attained by
$(F_j(y))_{j\in J}$ with ternary $y$ supported on $[aY,bY]$.
In particular on any fixed such interval, by taking $\beta=0$,
one can prescribe
$$
 F_0=1,\qquad F_j=0\quad(1\le j\le d(Y))
 \qquad\text{for any fixed }c<(\log 2)/2.
$$

**Weighted cuts.** Write $S=\sum_{n\ge1}\varphi(n)/2^n$,
$W_{h,t}=\sum_{j=h+1}^t2^{t-j}F_j$ and take $0<\beta<1$ in (1).
Then $S$ is irrational if and only if at unbounded $K$ there are
ternary vectors supported on
$[K+3,(2+\exp(-(\log K)^\beta))K]$ with
$$
 F_0=1,\qquad F_j=0\quad(1\le j\le d(K)),\qquad
 W_{d(K),K}=0 .
 \tag{2}
$$
In the forward direction every partition of $[0,K]$ whose cuts are
allowed at $Y=K$ can have its own witness annihilating all its
$W$ blocks with any prescribed odd $|F_0|\le K^{7/4}$. These depths
can be chosen along any given unbounded sequence with bounded gaps.

The improvement over [merging cube vertices](compressed-cube.md)
for the progression length comes from avoiding the Boolean cube.
We seek signed points $(x,z_x)$ with all sums over parallel lines
$z-jx=\text{constant}$ vanishing for every $j\in J$. Quadratic residues
make the number of lines small. The point set must also be compatible
with the coprimality constraints of the totient calculation. A sieve
lets us impose those constraints before choosing the signs.

## 1. A graph with few projected values

Let $d=d(Y)$, $r=r(Y)$, $k=|J|\ge1$. Write the progression points
as $j=u+h i$, $0\le i\le d$, with $h>0$. We may assume
$0\le u\le Y$, $1\le h\le Y$ by starting at the first used point,
and using $h=1$ if there are fewer than two. If none are used, set
$u=0$. Denote the extra shifts by $j'_1,\ldots,j'_t$, $t\le r$.

Choose a constant $\alpha>2c/\log 2$ with
$\beta+\alpha+2\eta<1$. Let $R=\lceil\alpha l/v\rceil$, and
let $m$ be the product of the first $R$ odd primes. Thus
$$
 \log m=(1+o(1))R\log R=(\alpha+o(1))l
$$
by the [prime number theorem](https://dlmf.nist.gov/27.12).
For $0\le w<m$ write $f(w)$ for the representative of $w^2\bmod m$
in $[0,m)$. For each $i\in[0,d]\cap\mathbb Z$,
$$
 |\{f(w)-iw:0\le w<m\}|\le (d+1)m\,2^{-R+o(R)} .
 \tag{3}
$$
Indeed modulo each $p\mid m$, completing the square gives at most
$(p+1)/2$ residues. By the Chinese remainder theorem there are
at most $m2^{-R}\prod_{p\mid m}(1+1/p)$ residues modulo $m$, where
the product is $\exp(o(R))$ even by ordering the primes. Each residue
appears at most $d+1$ times as a distinct integer in $[-dm,m)$.

Let $H=\lceil l^2 v\rceil$ and $N=mH^t$. Then
$$
 N\le L^{\alpha+2\eta+o(1)} .
 \tag{4}
$$
For the integer labels $0\le x<N$, uniquely given by $w$ and digits
$0\le b_s<H$, put
$$
 x=w+m\sum_{s=1}^t H^{s-1}b_s,\qquad
 z_x=u w+h f(w)+m\sum_{s=1}^t H^{s-1} b_s j'_s .
$$
In particular $0\le z_x\le 3NY$. For $j=u+h i$, fixing the extra
digits leaves a translate of $h(f(w)-iw)$ in $z_x-jx$. Hence there
are at most $(d+1)N2^{-R+o(R)}$ possible projected values. For
$j=j'_s$, the digit $b_s$ disappears, leaving at most $N/H$
projected values.

We claim that for **any** $E\subset[0,N)\cap\mathbb Z$ with
$|E|\gg N/l$ there exist $\lambda_x\in\{-1,0,1\}$ supported on $E$,
not all zero, satisfying
$$
 \sum_{x:z_x-jx=w'}\lambda_x=0
 \qquad(j\in J,\ w'\in\mathbb Z).
 \tag{5}
$$
For every subset of $E$ record the count on each of these lines.
For the progression points the logarithm of the number of records
is at most
$$
 (d+1)^2 N2^{-R+o(R)}\log(N+1)=o(N/l)
$$
since $\alpha\log 2>2c$. For one extra point, if the nonempty
fibres have sizes $a_1,\ldots,a_b$, the logarithm is at most
$\sum\log(1+a_i)\le(N/H)\log(1+H)$ by concavity, padding to
$N/H$ terms and using $\sum a_i\le N$. All extra points cost
$$
 t(N/H)\log(1+H)=o(N/l).
$$
There are $2^{|E|}$ subsets. Two different subsets therefore agree
on every count, and subtracting their indicators proves (5).

## 2. Coprime multipliers from a translated interval

Take
$$
 A_0=\left\lceil\exp((C_0+2)L^\beta+l^3)\right\rceil.
$$
There is an integer $A\in[A_0,2A_0)$ such that $\gg N/l$ labels $x$
have $e_x=A+2x$ free of every prime $\le L^5$ and every prime
dividing a nonzero difference of shifts. These surviving $e_x$ are
odd and pairwise coprime because $2N<L^5$.

Here are details of the averaging. For each fixed $x$ choose $A$
uniformly in that interval. The proportion avoiding all primes
$\le L^5$ is $\gg 1/l$. Indeed use the lower Bonferroni sum
truncated at the largest odd integer $s\le l$. The total error from
rounding counts of multiples is at most
$A_0^{-1}\sum_{j\le s}L^{5j}=o(1/l)$. The corresponding main term
differs from $\prod_{p\le L^5}(1-1/p)\gg 1/l$ by at most
$(\sum_{p\le L^5}1/p)^{s+1}/(s+1)!=o(1/l)$, using the
[prime product estimate (5)](carry-density.md#2-an-exponential-sum-over-primes)
and $\sum_{p\le L^5}1/p=O(v)$. There are $O(k^2 L)$ prime
divisors of nonzero differences in total. Those above $L^5$ exclude
a further proportion $O(k^2 L(L^{-5}+A_0^{-1}))=o(1/l)$ since
$k=L^{o(1)}$. Averaging the number of survivors proves the claim.

Use these survivors as $E$ in (5), and discard the zero coefficients.
Let $x_*$ be any remaining label, reversing all signs to make
$\lambda_{x_*}=1$. Write $D=\prod_x e_x$ over the remaining labels.
For a sufficiently small fixed $\delta>0$ we have
$$
 \log D\le L^{1-\delta},\qquad
 T=\exp(L^{1-\delta}),\qquad T^{O(k^2)}=Y^{o(1)} .
 \tag{6}
$$
Indeed $\log D\ll N(L^\beta+l^3)$ and (4) gives a fixed power
of $L$ to spare. We can and do choose $1-\delta>\beta$.

## 3. Isolating one shifted totient

We give the details for the composite multipliers. Write
$m_x=D/e_x$. By the Chinese remainder theorem choose $0\le B<D$
with $e_x\mid B-2z_x$ for all remaining labels. Put
$$
 M_x(n)=m_x n+(B-2z_x)/e_x,\qquad A_{x,j}=M_x(n)+j .
$$
Since $e_x A_{x,j}=Dn+B+Aj-2(z_x-jx)$, (5) yields the identity
$$
 \sum_x\lambda_x\sum_{j\in J}\xi_j a_{e_x A_{x,j}}=0
 \tag{7}
$$
for all real $\xi$ and all $n$ giving positive arguments at least three.

Fix $i\in J$, abbreviate the distinguished label by $*$, and take
any prime $p\mid e_*$. Define
$$
 g=\gcd(m_*,(B-2z_*)/e_*+i),\qquad
 A_{*,i}=g(qn+c'),\qquad q=m_*/g .
$$
Then $(q,c')=1$ and $p\nmid m_*$. Impose
$qn+c'\equiv p\pmod{p^2}$ and $qn+c'\equiv1\pmod2$.
Thus $p\mid A_{*,i}$, but $p$ divides none of the other arguments
at the distinguished label. For every other prime $p'\mid D$ let
$x$ be the unique label with $p'\mid e_x$, possibly $x=*$. Require
$$
 p'\nmid A_{x,j}\quad(j\in J),\qquad p'\nmid qn+c' .
$$
These forbid at most $k+1<p'$ classes modulo $p'$ as
$p'\nmid m_x$ and $(q,c')=1$. Select one allowed residue for each
such prime. It follows that
$$
 \ell=(qn+c')/p
$$
runs over a reduced progression of modulus
$2pq\prod_{p'\mid D,\ p'\ne p}p'\le T^{O(1)}$, the product being
over primes. In particular $g,p,\ell$ are pairwise coprime.

Use the two parity bands of [the cube lemma](cube.md#1-a-subset-sum-result-for-arbitrary-shifts),
with $\Delta=(b-a)/5$, $c_1=a+\Delta$, $c_0=a+3\Delta$ and
$$
 \mathcal M=\bigcup_{\sigma=0,1}
 \{m\in[c_\sigma Y,(c_\sigma+\Delta)Y]:m\equiv\sigma\pmod2\}.
$$
Choose $\sigma\equiv1-i\pmod2$, and take $m_*n$ in the middle
third of the corresponding band. All $M_x(n)$ have the same
parity, which is $\sigma$ since $A_{*,i}$ is odd. Also
$$
 |m_x/m_*-1|\ll N/A_0=o(\Delta),\qquad
 |(B-2z_x)/e_x|\ll D+NY/A_0=o(\Delta Y).
$$
Thus all $M_x(n)\in\mathcal M$. The interval for $\ell$ has
length $\Delta Y/(3gp)$ at scale $Y/(gp)$. By
[the prime estimate (11)](cube.md#61-size-of-the-cube-and-the-prime-progressions)
there are $\ge Y/T^{O(1)}$ available primes $\ell$, each at least
$Y/T^{O(1)}$. Here and below that estimate applies to moduli at
most $T^{O(k^2)}$ and lengths at least $Y/T^{O(k^2)}$ at the
indicated scales, by (6).

For all terms except $(*,i)$ multiplicativity gives
$a_{e_x A_{x,j}}=\varphi(e_x)a_{A_{x,j}}$. The exceptional term
differs from that formula by
$\varphi(e_*)a_{A_{*,i}}/(p-1)$ since $p$ is the only prime
common to the two factors, with any multiplicity in $e_*$. Hence
for $v_m=(a_{m+j})_{j\in J}$ identity (7) becomes
$$
 \sum_x\lambda_x\varphi(e_x)\,\xi\cdot v_{M_x(n)}
 =-\varphi(e_*)\varphi(g)\,\xi_i a_\ell
 \tag{8}
$$
by $A_{*,i}=gp\ell$.

## 4. Subset sums and consequences

For completeness the estimates required to apply the previous Fourier
proof are recorded here. Put $B_i=\varphi(e_*)\varphi(g)\le T^{O(1)}$.
Equation (8), the triangle inequality, Cauchy–Schwarz, and injectivity
of $n\mapsto M_x(n)$ for each $x$ give
$$
 \sum_\ell |B_i\xi_i a_\ell|_*^2
 \le T^{O(1)}\sum_{m\in\mathcal M}|\xi\cdot v_m|_*^2
$$
both for absolute values and for distance to the nearest integer.
All coefficients of (8) are integers of magnitude at most $T$.
This is the isolation estimate of
[the cube proof](cube.md#2-isolating-a-coordinate-by-the-cube).
In particular the Gram eigenvalues are in
$[Y^3/T^{O(1)},Y^3 T^{O(1)}]$.

The rest of [Sections 3, 4 and 6.2 there](cube.md#62-rational-approximation-and-the-final-adjustment)
applies unchanged. To check uniformity, take the energy cutoff
$kL^2$. Below this cutoff the close-pair argument gives individual
denominators $\le T^{O(1)}$, a common denominator $Q\le T^{O(k)}$
and errors $\le Y^{-3/2}T^{O(1)}$. The isolated-prime argument
there uses an auxiliary prime of order $L^2$ coprime to $2Q$,
possible since $\log Q=o(L)$, and avoids $O(k^2 L)=o(L^2)$
forbidden prime divisors. Its final modulus is $\le T^{O(k^2)}$,
so any nonintegral rational coordinate costs $Y^{1-o(1)}/(4Q^2)$
in energy or more. Consequently in the fundamental domain all
frequencies below the cutoff have norm $Y^{-3/2+o(1)}$ or less.
At radius $Y^{7/4}$ the Bernoulli probabilities differ from $1/2$
by $Y^{-1/4+o(1)}$ or less, and the cubic error on this small-energy
set is $Y^{-1/2+o(1)}$. Outside, the bound $\exp(-c' kL^2)$
for a fixed $c'>0$ is negligible compared with $(2Y^{-2})^k$.

We have proved that for **any** signs $\epsilon_m$ the subset sums
of $-\epsilon_m v_m$ contain all integer points within distance
$Y^{7/4}$ of their half sum. Independent uniform signs give some
half sum of norm $O(\sqrt k\,Y^{3/2})=o(Y^{7/4})$ by the second
moment. This proves interpolation.

For the prescribed pairing in (2) apply
[the unit-pairing construction](width-unit.md#1-a-single-finite-construction)
with $Y=K+1$. Use
$\delta_K=\exp(-(\log K)^\beta)$ and
$L'=\lfloor K\delta_K/10\rfloor$ in place of its extra digit length.
The translated shifts $0,1+j_0,\ldots,1+j_b$ add only one extra
point. The subintervals of length comparable with $L'$ used in
that proof meet our width condition with $C_0=2$, with a unit margin
for pairs. The digit length still satisfies $L'=o(K)$ and
$L'\gg\log K$. Thus the same finite construction and bounded-gap
argument apply. In particular for irrational $S$ the required depths
are common to all partitions and targets. For the reverse direction
the equations in (2) imply $W_{0,K}=0$ with odd $F_0$ and polynomial
support, contradicting the
[rational obstruction](cube.md#5-one-adjustment-for-each-cut)
if $S$ is rational. Interpolation alone leaves the final weighted
equation in (2) open.
