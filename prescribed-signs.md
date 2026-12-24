# Prescribing a growing word of later signs with prime predecessors

The [one-prime sign construction](sign-prime-collisions.md)
controls a single sign. We can prescribe **all consecutive
signs** for a growing number of steps while keeping both prime
predecessors, equal totients, a common odd depth, and the
collision at the first cut. The method uses many primes
just above the length of the block. A separate prime still
occupies the two adjacent positions as before.

## 1. Result and a one-bit prediction

Use [the short-interval notation and construction](short-dyadic-collisions.md#1-the-comparison),
in particular
$$
 \begin{gathered}
 L=\ln X,\quad h=\lfloor\log_2 L\rfloor,\quad A=2^h,\quad
 D=\lceil\log_2(8X)\rceil,\quad d=D+1+h,\\
 N=\lfloor 2.5X\rfloor,\quad Y=\lfloor X^{.9999}\rfloor,\quad
 a_n=\varphi(n)/2,\quad P_2=0,\quad P_n=2P_{n-1}+a_n,\quad
 s_n=\sum_{l\ge1}2^{-l}a_{n+l}.
 \end{gathered}
$$
Put $J_*=\lfloor L^{.04}\rfloor$, $\eta=L^{-1/5}$. Prescribe
**any** real vector $(\sigma_0,\ldots,\sigma_{J_*-1})$ in
$[-1,1]^{J_*}$, for instance a word of signs. Write
$\Delta f_j=f_{n+j}-f_{n'+j}$. At every sufficiently large
scale, with the threshold independent of the vector, there
are $X^{.00008}$ disjoint ordered pairs in $[N,N+Y]$ at
each of $\gg X/L$ depths $K\in[X,1.03X]$, satisfying
$$
 \begin{aligned}
 &n-1,\ n'-1\text{ prime},\quad \varphi(n)=\varphi(n'),\quad
    a_{n-1-K}\text{ odd},\quad a_{n'-1-K}\text{ even},\\
 &m=v_2(n-n')=1+v_2(\Delta P_{-1})=h/2+O(1),\quad
     |\Delta s_0|\le XA^{-.10},\\
 &p\mid n+D+1,\qquad p\mid n'+D+2,\qquad
   \Delta P_D\equiv r\bmod 2^d,\\
 &\boxed{\displaystyle
    \Delta s_{D+j}=\frac N2\,g\eta\,\sigma_j+o(X\eta)
                     \quad(0\le j<J_*).}                     \tag{1}
 \end{aligned}
$$
The prime $p>L^3$, the positive integer $g=O(1)$, the first
level $m$, the early labels $P_{n-1},P_{n'-1}\bmod A$ and
the residue $r$ are common for the chosen vector. The error is
uniform. As before the first split on the same two signed
positions moves from $m$ to $m+1$ at consecutive depths and
both differences double exactly. The comparison length
$Y+\lceil10\log_2 X\rceil$ still gives an equivalence as in
the short-interval construction.

For a sign word, rationality of the series would force a
simple bit rule for **each** of these pairs. In the binary
expansion of
$$
                \Delta P_{D+j}\bmod 2^{d+j}
$$
the highest bit, at weight $2^{d+j-1}$, must equal
$(1+\sigma_j)/2$. Indeed every fixed integer eventually divides
each gap. Thus $\Delta s_{-1-h}$ is integral under rationality,
by $s_v\equiv 2^{v-1}S\bmod 1$. The recurrence for $P_v+s_v$
forces $\Delta P_{D+j}\equiv-\Delta s_{D+j}\bmod 2^{d+j}$.
The latter tail difference has magnitude below $2^{d+j-1}$
and sign $\sigma_j$. In particular the bit rule uses no
entries later than the cut it predicts. One failure at
unbounded scales would suffice.

The prime $p$ can be fixed even across many words. At each of
$\gg X/L$ common depths there are $2^{(1-o(1))J_*}$ different
sign words with the same $p,g,m$ and early labels, each with
its own list and possibly different $r$. To see this, first
count word-depth incidences using the uniform bounds. Then
pigeonhole the two indices of the selected groups and both
labels at cost $O(A^2)$, since the marker primes and group
multipliers below are chosen before the vector. Equivalently,
one can first fix these data on a large set of words before
counting the depths.

## 2. Allocating primes to individual positions

Use [Sections 2–4 of the short-interval proof](short-dyadic-collisions.md#2-prime-tuples-in-a-shrinking-interval)
through the choice of $W$ and the thinned pool for the products
$z$, before forming the final narrow set $\mathcal Z$. Denote
that original modulus by $W_0$. Reindex the $k$ selected
multipliers $B_i$ in increasing order, $1\le i\le k$.
They are fixed for all vectors at this scale. Their ratios
are $1+O(X^{-.0002})$ and all prime factors exceed $L^2$.

For clarity, $J$ in that argument is a large **fixed** constant
used in the conductor exclusions and $J_*$ here tends to
infinity. Let $b=\lceil 2\log_2 L\rceil$ and use offsets
$$
         \mathcal O=\{-1\}\cup[1,b]\cup[D+1,D+J_*+b]
$$
with integer intervals. For every $i$ and $1\le l\le J_*$
we want primes $q$ satisfying
$$
          u B_i z_0\equiv-D-l\bmod q,                         \tag{2}
$$
where $z_0$ is the common product residue to be fixed later.
Such a prime must not affect another tested position. For each
allocation $(i,l)$ omit all prime divisors of
$$
             (D+l)B_j-aB_i
          \qquad(1\le j\le k,\ a\in\mathcal O,\ (j,a)\ne(i,D+l)).
$$
None vanishes by the ratio bound and distinctness of the $B_i$.
This costs $O_k(LJ_*)$ primes for a given allocation.

Use primes in $[\mathcal P,2\mathcal P]$ with
$\mathcal P=L^{1.05}$. We need to preserve the conductor
condition (2) of the short-interval proof. First omit the
reserved primes $\mathcal R$ of that proof. Thin the remaining
pool by independent deletion with probability $1/2$ before
the allocation-specific exclusions. For every large exceptional
conductor $d'$ of Section 2 there with
$\ln d'>L^{2/3}$, consider the product of **distinct** pool
primes dividing $d'$. If its logarithm is at least $L^{2/3}/4$,
there are $\gg L^{2/3}/\ln L$ such primes. Except with
probability $\exp(-\Omega(L^{2/3}/\ln L))$ a quarter or more
of those primes are deleted. There are only polynomially
many conductors in $L$. Fix a thinning that succeeds for all
of them and keeps at least a third of the pool.

Any squarefree product of retained primes may now multiply $W_0$.
Indeed in the preceding large-product case the missing factors
exceed $L^J$ and divide none of $W_0 B_i z$. In the other
case the new contribution to the log gcd is at most
$L^{2/3}/4$. In the original proof either the pool of primes
for $z$ already omits a product above $L^J$ from $d'$, or its
full contribution is below $L^{2/3}/2$. The remaining
$\ln\gcd(d',W_0B_i)$ is $O(\sqrt L)$, so the required
conductor avoidance still holds. At the small exceptional
conductor the original reserved factors suffice.

After thinning there are $\gg L^{1.05}/\ln L$ choices.
Each individual exclusion costs only $O_k(L^{1.04})$.
Give each $(i,l)$ a disjoint set of
$\lceil L^{.86}\rceil$ eligible primes by greedy selection,
which uses $O_k(L^{.90})$ primes overall. Let $W$ be $W_0$
times all allocated primes. Thus $\ln W=O_k(L^{.90}\ln L)=o(L)$.
In forming $\mathcal Z$, require a common residue $z_0$
also modulo these new primes. This costs $X^{o(1)}$, so
$|\mathcal Z|\ge X^{.00126}$ still holds by the strict
inequality in that proof. All $z$ are units at these primes.

## 3. Setting the sizes of the corrections

For $1\le l\le J_*+b$ put
$$
 F_l=\prod_{\substack{q\le\sqrt L,\ q\notin\mathcal R\\
                         q\mid D+l}}(1-1/q).
$$
This includes $q=2$ when appropriate since $u$ is even.
We have $F_l\gg 1/\ln L$ by Mertens' bound. The actual
product through $\sqrt L$ is $F_l(1+o(1))$, uniformly and
common to all groups at fixed $u$, by the common residues
at the reserved primes. Indeed their reciprocal sum is $o(1)$
since there are $O_J(\ln L/\ln\ln L)$ of them, each above
$\ln L$.

Set $\sigma_{J_*}=0$. For $l\le J_*$ take
$$
        \alpha_{il}
        =\frac{\eta}{F_l}
             \big(3k+i(2\sigma_{l-1}-\sigma_l)\big).
$$
These numbers lie in $[0,O_k(\eta\ln L)]$. In each set of
allocated primes select an initial segment whose reciprocal
sum lies between $\alpha_{il}$ and $\alpha_{il}+1/\mathcal P$.
This is possible since the whole sum is $\gg L^{-.19}$.
Require (2) for the selected primes, and $u\equiv0$ at
unused primes. Keep the original conditions modulo $W_0$.
An assigned prime affects only its chosen offset within
$\mathcal O$, including the check that it preserves the
unit conditions at the prime predecessors. The unused primes
exceed all absolute offsets and affect none of them.
The Euler factor contributed by the allocation at $(i,l)$ is
$$
          1-\alpha_{il}+O_k(\eta^2(\ln L)^2+1/\mathcal P)
                         =1-\alpha_{il}+o(\eta).                \tag{3}
$$

Use [the prime tuple count](short-dyadic-collisions.md#5-prime-predecessors-with-the-marker-and-early-levels)
with $W$ replacing $W_0$. The parameter interval still has
length $x=X^{.9977+o(1)}$, the slopes are below $X^{.003}$,
and admissibility and the conductor conditions were checked
above. All the factors of the multipliers exceed $L^2$ and
are coprime to $W$. Thus the coprimality sieve there still
applies, giving $\gg x/L^k$ parameters for every choice of
one $z_i$ from each group, with at least three prime hits.

For primes between $\sqrt L$ and $L^2$ **outside the allocated
sets**, use the [moment estimate](short-dyadic-collisions.md#6-real-comparisons-before-selecting-pairs)
at all positive offsets in $\mathcal O$. The slopes are units
there. With moment order $r_0>4k+8$, the fraction of parameters
where any such reciprocal sum exceeds $L^{-1/4}$ is
$O_k(J_*L^{-r_0/4}+J_*L^{2r_0}/x)=o(L^{-k})$. Primes above $L^2$ cost $O(1/L)$.
These estimates retain $\gg x/L^k$ parameters and the initial
tail bound of the original proof since no allocated prime
affects the initial $b$ offsets.

For any retained parameter choose indices $i<i'$ and set
$n=B_i z_i u$, $n'=B_{i'}z_{i'}u$. Replacing the linear
numerators by $N$ costs $O(Y+L)=o(X\eta)$. Subtracting (3)
at the two indices gives, for $1\le l\le J_*$,
$$
   \Delta a_{D+l}
      = \frac N2(i'-i)\eta (2\sigma_{l-1}-\sigma_l)
                                         +o(X\eta).             \tag{4}
$$
The common small-prime factor cancels the denominator $F_l$
up to relative error $o(1)$. The uncontrolled larger factors
contribute $O_k(XL^{-1/4})=o(X\eta)$. For the next $b$
offsets there is no allocation, so $\Delta a_{D+l}=o(X\eta)$.
The rest of $\Delta s_{D+J_*}$ costs $O(X2^{-b})$. Summing
(4) with the geometric weights telescopes, giving (1) with
$g=i'-i$. The uniform $o(X\eta)$ errors remain of that order
since the weights sum to at most one.

Finally, [the two-color matching](short-dyadic-collisions.md#7-matching-and-common-data)
applies to these tuples unchanged. Of at least three hits,
two have the same color. Pigeonholing fixes their indices,
the early labels and the common late residue and leaves
$X^{.00010-o(1)}$ disjoint pairs before the depth selection.
Counting odd depths gives (1). We need just one list per
vector, so the iterative target deletion in that argument
is unnecessary.

The extra signs do not by themselves force a split. Different
words may have different earlier residues, and knowing $r$ at
the first cut does not specify the other residues without the
intervening half-totients.
