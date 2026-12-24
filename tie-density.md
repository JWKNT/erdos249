# Exact ties on one pair, with a choice of the next jump

The [single-pair scan](experiments/adjacent/single_pair.md) found
examples in which the old and incoming terms have exactly the same
valuation. We prove that there are $X^{1-o(1)}$ disjoint examples
at every large scale and prescribe the resulting level. This is an
existence and counting bound for a constructed family. It does not
estimate the proportion of ties in the whole scan.

The [strict-inequality construction](two-position-drops.md) assigns
large divisors to the incoming arguments. The other prime factors
can change the valuation by an unknown number of bits. We let
that valuation decide **which partner** to use. A packing argument
ensures that some anchor has prime partners at all the required
residues.

## 1. Result

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ and
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. Put
$$
 L=\ln X,\quad B=\lceil\ln L\rceil,\quad
 h=\lfloor L^{1/3}/B\rfloor,\qquad
 G=\lfloor\log_2(h/B^7)\rfloor .
$$
At every sufficiently large scale there is a common integer
$h/4<m<2h/3$ and there are $X^{1-o(1)}$ disjoint sets
$$
                         n,v_1,\ldots,v_G
                 \quad\text{in }[2.4X,2.7X].
$$
In each set, all the totients are equal, all predecessors are
prime and all prefixes two places earlier vanish modulo $2^h$.
For each $1\le r\le G$ take $v=v_r$ and write
$\Delta P_i=P_{n+i}-P_{v+i}$. Then
$$
 \begin{aligned}
   v_2(n-v)&=m,\\
   v_2(\varphi(n+1))&=m+2<v_2(\varphi(v+1)),\\
 (1+v_2(\Delta P_{-1}),\,1+v_2(\Delta P_0),\,1+v_2(\Delta P_1))
      &=(m,\,m+1,\,m+2+r).
 \end{aligned}                                                     \tag{1}
$$
The orientation is from the lower incoming valuation to the higher
one, regardless of the order of the centers.

At each of $\gg X/L$ common starting depths $K\in[X,1.03X]$,
$X^{1-o(1)}$ sets have $a_{n-1-K}$ odd and **all** $a_{v_r-1-K}$
even. For each pair these two positions with signs $+1,-1$
thus give the three exact midpoint levels in (1) at depths
$K,K+1,K+2$. The first step doubles both differences exactly.
We can require $|s_{n+1}-s_{v_r+1}|\le X/B$ for every partner.
More generally we can replace $B$ in this last bound by any
integer $F_0\ge1$ and $G$ by any positive integer satisfying
$$
                        F_0\,2^G\le h/B^6.
$$
The third normalized error is then at most
$X/(F_0 2^{m+2+r})$. This bound still grows with $X$.

## 2. Ordered valuation ranges and a packing bound

Take a list of integers
$$
 d_1<\cdots<d_J\quad\text{in }[h/3,h/2],\qquad
 d_{j+1}-d_j=B^3,\qquad J\asymp h/B^3.
$$
Use levels
$$
             I_j=[d_j-2,d_j+\lfloor B^3/2\rfloor-2].
$$
The possible levels in successive intervals are separated by
more than $G+2$.

Consider the full set of residues $n\bmod 2^{h+1}$ in a single
class modulo $2^{l_0+1}$ with $l_0=\lfloor h/5\rfloor$.
Call them leaves, reading bits from the lowest upwards. Write
$D=2^{h-l_0}$ for their number. At every index $j$ any subset
of leaves can be occupied. Each occupied cell $(j,\text{leaf})$
comes with a representative $n$ and a level $m\in I_j$,
where $v_2(\varphi(n+1))=m+2$. We ask for partners from
**strictly higher indices**. For a desired $r$ the partner's
required residue is
$$
           v\equiv n+\varphi(n+1)/4-2^{m+r}
                         \pmod{2^{m+r+1}}.                       \tag{2}
$$
This choice has $v_2(n-v)=m$. The required residue specifies a
subtree in the opposite child at bit $m$, since $m+r+1<h$.

**Packing bound.** At most $2^{G+1}D$ occupied cells, counting
all indices together, lack a higher occupied partner for one
or more of (2).

Indeed choose one failed request per such cell, and call its
required subtree empty, meaning empty of all higher indices.
Two empty subtrees coming from different indices cannot
intersect. If the first comes from $j$ and the second from
$j'>j$, the second one is deeper. Intersection would put the
entire second subtree inside the first. But its requesting leaf
shares with it every bit below its level in $I_{j'}$, so that
leaf also lies in the first subtree, a contradiction. Within
each index keep the maximal empty subtrees by inclusion,
counting duplicates only once. All retained subtrees are now
disjoint. Every requesting leaf lies in the ancestor at most
$G+1$ steps above a retained subtree of its own index, since
this holds for its original required subtree. Such an ancestor
has at most $2^{G+1}$ times as many leaves, and there is at
most one representative per leaf at this index. This proves
the bound.

## 3. Multipliers with a full range of bits

We construct odd multipliers $c$ of a single totient, divided
into the $J$ groups, with these properties.

* They are distinct, $c\le\exp(O(h^3))=X^{o(1)}$, and the ratio
  of the largest to the smallest tends to one.
* In each group they represent all classes modulo $2^h$ in
  one common class modulo $2^{l_0}$. Each class occurs at least
  $L^4$ times.
* At auxiliary primes $p_l$ for $2\le l\le h+1$ all multipliers
  have the same nonzero residue. At auxiliary prime $q_j$
  the residue for group $j$ is $z_j$, while the residue for
  every other group is $z'_j\ne\pm z_j$. Both are units.

Here are the prime choices and the proof. Use the
[uniform progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
with exponent $1/3$ at scales $X$ and $Z=\exp(200h^2)$,
using interval constants $.005$ and $4$ there.
Exclude one odd prime divisor from each exceptional modulus
at either scale from **all** our multiplier and auxiliary
factors. Fix $k$ sufficiently large for two prime hits with
[the parameters of the gain construction](gain-scale.md#3-choosing-the-core-progression).
Take
$$
             T=\lceil\exp(C h^2)\rceil
$$
with a sufficiently large constant $C$ depending on $k$.
Also exclude every odd prime divisor of the
[conductor list](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at scale $T$ for $H=1000k^2$. This costs $h^{O_k(1)}$ primes.

Choose all the $p_l,q_j$ distinct in $[e^{10h},2e^{10h}]$
outside the exclusions, with
$$
        p_l\equiv1\pmod{2^{h+1}},\qquad
        q_j\equiv1+2^{d_j}\pmod{2^{d_j+1}}.
$$
The same progression estimate at this scale applies because
powers of two are never exceptional. Write
$M=\prod_l p_l\prod_j q_j$, so $\ln M\le 25h^2$.

A basic choice between two factors is obtained as follows.
Take $k$ distinct primes $b_i\in[Z,2Z]$, each in a specified
unit class modulo $2^{h+1}M$. This modulus is below $Z^{1/3}$
and avoids the exceptional moduli by construction. The
progression estimate supplies more than enough choices even
after the exclusions and after avoiding every previously
used prime. Put $Q=\prod_i b_i$ and apply Maynard to
$$
           f_i(t)=(2QM/b_i)t+1,\qquad T\le t<2T .
$$
These forms are admissible by $t=0$. Their slopes are at
most $T^{.003}$ for our choice of $C$ and have gcd at most
two with every listed conductor. This verifies the conductor
condition since all listed conductors exceed every fixed power
of $\ln T$ eventually. Thus the progression estimate at $T$
and [Maynard's theorem](https://arxiv.org/pdf/1405.2593#page=2)
give $\gg_k T/(\ln T)^k$ parameters with two prime hits, as
in [the close tuple construction](short-dyadic-collisions.md#3-a-close-tuple-that-encodes-a-prime-for-every-pair).
We can discard parameters for which any hitting prime is
excluded or already used, losing only $h^{O_k(1)}$ parameters
over $O_k(h)$ choices.

For two hitting indices use either of the factors
$$
              C_i=Q(2QMt+b_i)=Q b_i f_i(t).
$$
They have identical totient $\varphi(Q)2QMt$, since $b_i\mid Q$
and the hitting primes exceed $Q$. Their ratio is
$1+O(1/T)$, and modulo $M$ their residues are $Q b_i$.
Moreover $v_2(C_i-C_{i'})=v_2(b_i-b_{i'})$.
Distinct basic choices use disjoint prime supports and each
has log size $O_k(h^2)$. In every product we use exactly one
factor per basic choice.

We need three types of choices.

1. For each group $j$, make one choice with all $b_i\equiv1$
   modulo $2^h M/q_j$ and $b_i\equiv i+1\bmod q_j$ for
   $1\le i\le k$. Label the two options active and inactive.
   Group $j$ uses only its own option active, with the other
   groups' options inactive. The ratio at $q_j$ of the two
   options is neither $1$ nor $-1$.
2. For each $l_0\le l<h$ we want a binary choice changing
   exactly bit $l$ as its *first* changed bit. Put
   $s=\lceil\log_2(k+1)\rceil$. Make $2^{2s+2}$ independent
   basic choices with
   $b_i\equiv1+i2^{l-s}\bmod2^{h+1}$ and
   $b_i\equiv1\bmod M$. In each choice the ratio of the two
   options, in a fixed orientation, is $1$ modulo $2^{l-s}$
   but not $1$ modulo $2^{l+1}$. At least $2^s$ of these
   ratios coincide modulo $2^{l+1}$ since there are at most
   $2^{s+1}$ residues. If their common residue $w$ has
   $v_2(w-1)=j$, switch $2^{l-j}$ of these choices together.
   The resulting ratio has valuation exactly $l$ after
   subtracting one, by repeated squaring since $j\ge2$.
   Keep the other options fixed. These switches represent
   all $D$ desired residues exactly once, since the lowest
   differing switch determines the first differing bit.
3. Make $\lceil4\log_2 L\rceil$ further independent choices
   with all $b_i\equiv1\bmod 2^h M$. These preserve all
   desired residues, giving the multiplicity.

The weaker congruences in this list can be lifted arbitrarily
to unit classes modulo $2^{h+1}M$. Unique factorization and
the disjoint supports verify distinctness. This proves all
three properties, with every prime factor of $c$ at least $Z$.

## 4. Occupying many cells

Write $c_*$ for the least multiplier. Take integers $u$ with
$2.49X\le c_* u\le2.51X$ in a single progression modulo $4M$,
given by
$$
 u\equiv2\bmod4,\qquad cu\equiv l\bmod p_l,\qquad
 u z_j\equiv-1\bmod q_j .
$$
The middle class is independent of $c$. There are
$Y\asymp X/(Mc_*)=X^{1-o(1)}$ choices. All centers $n=cu$
lie in $[2.4X,2.7X]$. At every $p_l$ the predecessor $n-1$
is a unit, and the same holds at each $q_j$ by the conditions
on $z_j,z'_j$. Thus the progression of $cu-1$ modulo $4Mc$
is reduced. Its modulus avoids the exceptional moduli at
scale $X$ and is $X^{o(1)}$. The progression estimate gives
$\gg Y/L$ choices of $u$ per multiplier with $cu-1$ prime.

Keep only those hits with $(c,u)=1$ and, for group $j$,
$$
      d_j\le v_2(\varphi(cu+1))\le d_j+\lfloor B^3/2\rfloor .
                                                                  \tag{3}
$$
The coprimality loss is $o(Y/L)$ since every prime of $c$
is at least $Z$ and is coprime to $4M$. For (3), among primes of
$4Mc$ only $q_j$ divides $cu+1$. Its contribution is exactly
$d_j$, even in higher powers. The
[uncontrolled-factor bound](two-position-drops.md#4-the-uncontrolled-factors-cost-few-bits)
gives $O(B^2)$ further bits except on $o(Y/L)$ choices.
Explicitly, the slope in the progression parameter is $F=4Mc$.
If $cu+1$ has $4a$ distinct prime factors outside $F$,
the smallest $a$ have product at most $(3X)^{1/4}$.
For $a=\lceil C_1B\rceil$ the exceptional proportion is at most
$2(\sum_{p\le 3X}1/p)^a/a!=o(1/L)$ for large fixed $C_1$.
Factors $p\nmid F$ with $2^t\mid p-1$ and $p\le\sqrt X$
cost $O(L2^{-t})$ in proportion. For larger such $p$ write
$cu+1=pw$, so $w\le3\sqrt X$ and $cu+1\equiv w\bmod2^t w$.
Here $g=(F,cu+1)=q_j$ divides $w$, and $(F,w)=g$.
The count at each $w$ is at most $4Yg/(2^t w)+1$.
Summing over multiples of $g$ and taking $t=\lceil C_2 B\rceil$
for large $C_2$ gives $o(Y/L)$ losses as required.

For each fixed $u$, multiplication by $u$ sends the multiplier
residues bijectively to the leaves of Section 2, since $u/2$
is odd. Declare a cell occupied if any retained hit occurs
there. To count these, fix a group and one multiplier residue
modulo $2^h$, with $R\ge L^4$ multipliers. Let $N_u$ count
its retained hits. We have
$$
  \sum_u N_u\gg YR/L,\qquad
  \sum_u N_u^2\ll YR^2 B^2/L^2 .
$$
Indeed the diagonal costs at most $YR$. For distinct $c,c'$
apply the [upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
on the $Y$ consecutive progression parameters. Outside primes
dividing $2Mcc'(c-c')$ there are two distinct roots for the
two predecessor forms. Omitting the divisor primes costs
$O(B^2)$ by Mertens through $L$ and the $O(L)$ possible
larger primes. This gives $O(Y B^2/L^2)$ per pair, including
the sieve rounding error. Cauchy–Schwarz now gives
$\gg Y/B^2$ choices of $u$ with a hit at this multiplier
residue. The relabeling by $u$ is a permutation for each
parameter, so it preserves the number of occupied cells.

Consequently the total count of occupied cells over $u$ is
$\gg YJD/B^2$. Select one retained representative per cell
and use $m=v_2(\varphi(n+1))-2\in I_j$. For each $u$ partition
these representatives by $s_{n+1}$ into $O(F_0)$ intervals of
width $X/F_0$, using $s_{n+1}\le(n+3)/2$. Apply the packing
bound inside each interval, declaring the other cells
unoccupied. This loses at most
$O(YF_0 2^{G+1}D)=o(YJD/B^2)$. Thus at least
$\gg Y/B^2$ parameters have a representative with all
the required higher partners. For each such $u$ keep one
anchor and a partner for every $r$. These partners are distinct
since the classes in (2) for different $r$ are disjoint.

## 5. Checking the three levels

All retained centers for a given $u$ have the same totient
$\varphi(c)\varphi(u)$. By $p_l\mid cu-l$ each
$a_{cu-l}$ vanishes modulo $2^h$ for $2\le l\le h+1$.
Therefore
$$
       P_{n-2}\equiv0\pmod{2^h},\qquad
       P_{n-1}\equiv n/2-1\pmod{2^{h+1}},
$$
and likewise at $v$. Equation (2) gives $v_2(n-v)=m$.
It follows that the first level is $m$ and $\Delta P_0=2\Delta P_{-1}$.
By the spacing of the $I_j$ the partner satisfies
$2^{m+3+G}\mid\varphi(v+1)$. Thus
$$
 \begin{aligned}
 2\Delta P_1
   &=8\Delta P_{-1}+\varphi(n+1)-\varphi(v+1)\\
   &\equiv 4(n-v)+\varphi(n+1)
      \equiv 2^{m+2+r}\pmod{2^{m+3+r}} .
 \end{aligned}
$$
This proves the last equality in (1) including the exact jump.

Fix $m$ by pigeonholing. Any center belongs to $X^{o(1)}$
of the selected sets, since $u$ divides it and we retained
only one set per $u$. Greedy disjoint selection therefore
leaves $X^{1-o(1)}$ sets. For each anchor take the $\gg X/L$
depths $K\in[X,1.03X]$ for which $n-1-K$ is prime and
$3\bmod4$. All the partner positions are then odd. By the
[translated-prime sieve](prime-fiber-levels.md#5-many-depths-simultaneously)
each partner costs at most $O(XB/L^2+\sqrt X L)$ of these
depths where its half-totient is odd, including higher prime
powers. Summing over $G$ partners costs $o(X/L)$.
Counting incidences gives the common depths claimed above.
The positions stay in the legal range through $K+2$, and
the weighted column of length $D'$ agrees with the corresponding
endpoint prefix modulo $2^{D'}$. The levels in (1) are much
smaller than these lengths, so these are indeed the three levels
on the same pair.
