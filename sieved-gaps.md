# An arbitrarily large gain from a fixed starting bit

We refine [the prescribed levels](prescribed-gain.md) by
sieving the gaps between the offsets of the prime candidates.
The part of each gap still to be factored will contribute
only a bounded number of factors of two to its totient.
This lets us start from a fixed bit. It also reduces the
logarithm of the multiplier sizes when the bit grows.

## 1. Result

As before let $a_n=\varphi(n)/2$, $P_n=\sum_{i=3}^n2^{n-i}a_i$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$, $D_n=s_n-s_{n-1}$.
There are absolute $k,m_0$ and $\epsilon>0$ such that for
each $\eta>0$ we can choose $c>0$ as follows. For every
sufficiently large $X$ let $L=\ln X$ and take **any integers**
$$
   L^{1/5}\le H\le c\sqrt L,\qquad m_0\le m\le H,\qquad
   1\le G\le H,\qquad h=\min(H,\lfloor e^{\epsilon m}\rfloor).
$$
Choose either parity and any $x_0,x_1\in[-1/8,1/8]$.
There are at least $X\exp(-O_k(H^2+\sqrt L))\ge X^{1-\eta}$
distinct centers $n\in[X,8kX]$ of this parity with
$a_{n+1}\gg n$ and
$$
 \begin{gathered}
 v_2(P_{n-1})\ge m+G,\qquad
 v_2(a_n)=v_2(a_{n+1})=v_2(P_n)=v_2(P_n-P_{n-1})=m-1,\\
 v_2(a_n+a_{n+1})=v_2(P_{n+1}-P_n)=m+G-1,\\
       |D_n/a_{n+1}-x_0|<e^{-2h},\qquad
       |D_{n+1}/a_{n+1}-x_1|<e^{-2H}.
 \end{gathered}                                                \tag{1}
$$
The common multipliers $n=up,\ n+1=wp'$ at the two large
prime hits now satisfy
$$
                     \ln(uw)\ll_k H .                          \tag{2}
$$
The [common depths with odd pairing](both-sides.md#1-result)
still apply to the two pairs of coefficients $+1,-1$.

Take $H=G=\lfloor c\sqrt L\rfloor$. Even for fixed $m=m_0$
we get the growing gain and relative error $<e^{-2H}$ at
the higher bit with $x_1=0$. To get this accuracy also at
the first bit with both targets zero, $m\asymp\ln H$ is
sufficient and the [lower bound](prescribed-gain.md#8-how-small-can-the-lower-bit-be-when-both-targets-are-zero)
shows this order is necessary within this family.
No vanishing error after division by the midpoint modulus
is proved.

## 2. A sieve for the gaps

Let $M_0$ be the common offset modulus as in
[the earlier sampling step](prescribed-gain.md#3-valuations-of-the-random-gap-factors).
Assume $\ln M_0\asymp_k H$, $v_2(M_0)=k+1$, all primes
through a large fixed $P$ divide $M_0$, and at each prime of
$M_0$ the prescribed classes fix the valuation of every gap
strictly below the exponent in $M_0$. We prove that we can
keep the collision and conductor conditions of that step
while replacing its (6) by
$$
       \sum_{\substack{p\mid g_e\\p\nmid M_0}}v_2(p-1)\le C_k
                         \quad\text{for all }e.                \tag{3}
$$
Here $C_k$ depends only on $k$. Use $T_0=M_0^A$ with a
sufficiently large **fixed** integer $A=A(k)$ and
$U=M_0T_0$. As before each $h_i$ ranges in its class
in $[2iU,(2i+1)U)$, giving $T_0$ choices. Thus the
independent variables are the $k$ integer parameters of
these progressions. For $e=(i,j)$ put
$$
 g_e=h_j-h_i,\quad d_e=(g_e,M_0),\quad
 M_e=M_0/d_e,\quad F_e=g_e/d_e .
$$
Each $d_e$ is fixed and $F_e$ is coprime to $M_0$. As a
function of the $j$th parameter $F_e$ has slope $M_e$.

### Size of the sifted set

Write $r=\binom{k}{2}$. For each prime $p\nmid M_0$ exclude
coincidences between any two vertices. The local excluded
proportion is
$$
       g(p)=1-\prod_{i=0}^{k-1}(1-i/p)=r/p+O_k(p^{-2}).
$$
Put $g(p)=0$ on $M_0$, extend multiplicatively to squarefree
arguments and let $V(z)=\prod_{p\le z}(1-g(p))$.
Uniformly $V(z)\gg_k(\ln z)^{-r}$ for $z\ge3$, and
$V(z')/V(z)\ll_k(\ln z/\ln z')^r$ for $3\le z'\le z$
by Mertens' estimates. The constants are uniform for
$P>2k^2$.

For a small fixed $\delta=\delta(k)>0$ set $z=T_0^\delta$
and sift through $z$. Then at least
$$
                        \tfrac12 T_0^k V(z)                    \tag{4}
$$
tuples survive. We will also use the following upper bound.
Impose a further linear congruence of modulus
$Q\le T_0^{1-\delta/2}$ in the parameters with at least
one coefficient invertible modulo $Q$. Assume the primes
of $Q$ outside $M_0$ exceed $z$, with the possible exception
of one prime $p>P$. The number of survivors subject to that
congruence is
$$
                         \ll_k T_0^k V(z)/Q.                   \tag{5}
$$

Here are details of both sieve estimates. Use the
[fundamental lemma, Tao's Notes 4, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/).
For squarefree $a$ supported on the sieving primes, the
event of a collision at every prime dividing $a$ occupies
$a^k g(a)$ tuples modulo $a$. Omit any prime of $Q$ from the
sieve for the upper bound. Given those residues, count the
other $k-1$ parameters first and solve for the remaining
parameter modulo $aQ$. For $aQ\le T_0$ the count is
$$
             \frac{T_0^k}{Q}g(a)
                  \big(1+O_k(aQ/T_0)\big).
$$
Thus even using $g(a)\le1$ the total error through level
$D$ is $O_k(T_0^{k-1}D^2)$. At $Q=1$ use $D=T_0^{1/4}$
and $\delta$ sufficiently small for the lower bound.
For (5) use $D=T_0^{\delta/8}$ and sift only to $T_0^\gamma$
with $\gamma=\gamma(k)>0$ sufficiently small. The product
increases by a bounded factor, also on omitting the possible
single prime. In both cases the errors are power savings
relative to the main terms.

### Counting the complementary divisor

Choose $A>8/\delta$. At every survivor all prime factors
of $F_e$ exceed $z$. Consequently there are at most
$2/\delta$ of them, counted with multiplicity. Fix an
integer $b_0>k+1$. If one such prime satisfies
$p\equiv1\bmod 2^{b_0}$, write $F_e=d p$. Then
$$
 d\le3k M_0T_0/z\le T_0^{1-3\delta/4},\qquad
                 F_e\equiv d\pmod{2^{b_0}d}.
$$
For fixed $d$ the congruence either has no solution or,
on dividing through by $2^{v_2(M_e)}$, has modulus
$Q=2^{b_0-v_2(M_e)}d$ and an invertible coefficient.
This is because $d$ is coprime to $M_0$ and the variable
part of $F_e$ is $M_e$ times a difference of two parameters.
Thus (5) applies for sufficiently large $T_0$. The sum of
$1/d$ over possible complementary divisors is bounded by
$$
              \prod_{z<p\le T_0}(1-1/p)^{-1}\ll_\delta1 .
$$
By (4)–(5) the proportion of survivors with such a prime
at any pair is $O_k(2^{-b_0})$. Choose $b_0=b_0(k)$
large enough to make this below $1/10$. This proves the
desired valuation bound (3) on the remaining tuples.

### Other restrictions

We verify compatibility with
[the collision estimates for forward offsets](tuple-density.md#4-arranging-the-hypotheses).

* For $P<p\le z$ outside $M_0$ each additional coincidence
  between vertices and forward offsets through shift
  $\min(J,D_1\ln p)$ costs a proportion $O_k(1/p)$ among
  survivors by (5) with $Q=p$. Here $D_1=D_1(k)$ is the
  constant in the forward collision definition. Some coefficient
  is nonzero modulo $p$ for $P$ large as in that proof.
  The expected contribution to the square-root sum is
  $O_{k,D_1}(\sum_{a>P}(\ln a)^2/a^{3/2})$, arbitrarily
  small. This includes coincidences of two forward offsets.
* Exact coincidences over the integers on the lists through
  $J=O(H^{5/2})$ have probability $O_k((J+1)^2/T_0)$ before
  sifting. Dividing by the survival proportion still gives
  $o(1)$. Otherwise the product of all absolute differences
  in those lists and the vertices has logarithm
  $O_k((J+1)^2\ln(U(J+1)))$. Thus all colliding primes
  above $z$ together have reciprocal square-root sum $o(1)$
  pointwise.
* Only primes above $z$ can divide two gaps outside $M_0$.
  The probability before sifting is $O_k(1/z+M_0/T_0)$
  by [the two-gap estimate](extra-bits.md#3-which-factors-survive-division-by-the-gap).
  The remaining conductor reserve outside $M_0$ can also
  hit a gap only above $z$. The cost before sifting is
  $O_k(|\mathcal R|(1/z+1/T_0))$ for such hits. Both
  estimates are $o(V(z))$ since $|\mathcal R|\ll_k\ln L$.

Taking $P$ sufficiently large at the outset leaves a tuple
satisfying (3), all required exclusions and the square-root
bound $1/4$ for the collisions outside $M_0$. This finishes
the sieve argument.

## 3. Reducing the cost of the optional primes

Use [the initial adjustments](prescribed-gain.md#2-prime-choices-before-sampling-the-gaps)
with the following changes. In the real approximations by
lists of primes $3\bmod4$, use the tolerance $e^{-3h}$.
Their log costs are $O_k(h)$ with $O_k(\ln h)$ factors
for $h$ above a sufficiently large fixed threshold. This
follows directly from the [geometric approximation](both-sides.md#2-approximating-a-real-product-with-a-bounded-cost-in-bits),
including when $h$ is bounded. For the loss to the conductor
reserve we still use the bound on the log cost through
$(\ln L)^2$ obtained there, uniform in the stopping point.
Keep $G$ in the binary congruences and $H$ in the sizes
of the large correcting primes.

Before adjoining the two correcting primes $q,q'$ for
$e=(i,j)$ calculate the **known** part
$$
  w_e^0=\sum_{p\mid M_{\rm old}}v_2(\varphi(p^{v_p(g_e)}))
                      - v_2(c_- f(A_e)).
$$
Here $M_{\rm old}$ contains the initial offset classes and
all the primes of the real pair adjustments, with their
required lifts. Thus the gap exponents in this formula are
already known. We have $|w_e^0|\ll_k\ln h$. Write
$b_e=v_2(U_e)$ at this point, also $O_k(\ln h)$.
When adjoining $q,q'$ of valuations
$v_2(q-1)=l,\ v_2(q'-1)=l'$, the expression increases by
$l'$, since both enter the gap but only $q$ enters $A_e$.
At the same time the new $v_2(U_e)$ is $b_e+l-l'$.

Take a common integer $W_*$ exceeding every
$w_e^0+\max(0,b_e)$ by at least one, with
$|W_*|\ll_k\ln h$. Use
$$
                 l'=W_*-w_e^0,\qquad l=l'-b_e
$$
in the [two prime congruences](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain).
Both are positive. This achieves the exact unit ratio
$-1+2^G\bmod2^{G+1}$ and leaves the same known contribution
$W_*$ at every pair.

Use the [optional prime pairs](prescribed-gain.md#primes-whose-extra-copies-are-optional)
with the **constant** $b$ chosen so that $Z=2^b-1\ge C_k$
from (3). The sieve constants in Section 2 depend only
on $k$. There is no dependence on the number of optional
primes. We now have $\ln M_0\asymp_k H$ as assumed in that
section, and all primes in $M_0$ have the required lifts.
Apply the sieve there. The valuation shifts before activation
are $W_*+2Z+v_e$ with $0\le v_e\le C_k$. Thus the binary
activation brings every shift to $W_*+2Z+\min_e v_e$.
The common value has size $O_k(\ln h)$.

## 4. Finishing the construction

Use the individual real adjustment with tolerance $e^{-3h}$,
and [the joint adjustment by private primes](prescribed-gain.md#5-a-simultaneous-adjustment-by-private-primes).
The intermediate $|v_2(f(d_i'))|$ are $O_k(\ln h)$ by
(3), the sizes of $l,l'$, the bounded optional contributions
and the numbers of greedy primes. The final adjustment thus
only needs $m\ge C'\ln h$ for an absolute $C'$. Take
$\epsilon<1/(2C')$, and $m_0$ large enough that even
$\lfloor e^{\epsilon m_0}\rfloor$ exceeds all fixed thresholds.
This permits the two-prime lift in every case. The individual
prime exceeding the offsets can still be taken of log size
$O_k(H)$ by the new $U=M_0^{A+1}$. All other multiplier
factors together have the same log size bound at each
vertex, giving (2).

The [final prime sample](prescribed-gain.md#6-the-prime-sample-and-real-tails)
is unchanged, with the improved core bound $\ln W_0=O_k(H)$,
the forward precision $T=3c\sqrt L$ and the same full
modulus cost $\ln W=O_k(H^2)$. In particular the second fixed
cutoff still handles the initial parts of the lists and the
total reciprocal loss stays within the previous budget.
The real ratio now satisfies
$$
       a_n/a_{n+1}=1-2x_0+x_1+O(e^{-3h}).
$$
The estimate for $D_{n+1}/a_{n+1}$ still has error $O(e^{-T})$.
The implied constants are uniform by the finite cover in
[the fixed data](both-sides.md#3-initial-data-and-uniformity).
Enlarging $m_0$ if needed absorbs them into the tolerances
in (1). This proves the result.
