# A limitation of local information for combining strict pairs

Here is a counterexample to a possible inference from
[the joint collision count](chen-joint.md#5-distinct-increments-in-the-same-narrow-tail-bin)
and the local arithmetic of its sites. It concerns **perturbations**
of the coefficient sequence. The perturbations are not multiplicative,
so the question for the totients themselves remains open.

Use the notation $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$ for $i\ge3$
and $P,A,W,T,m,r$ of
[the tiny-error problem](chen-tiny.md#1-statement).
Thus on a site $[i]$ we use the prefix $P_{i-1}$, the increment
$a_i$, the weight $2a_i+a_{i+1}$ and the real tail
$T_i=\sum_{h\ge0}2^{-h-1}a_{i+h}$. A strict drop on a nonempty
signed row with $W=0$ requires $A\ne0$ and $v_2(P)>v_2(A)$.

## 1. Two sequences on the same pools

Fix $D_0=c_0\sqrt L$ as in the joint count and
$J=\lfloor c\sqrt L\rfloor$ with $100J\ln 2\le D_0$, $c>0$ fixed.
At arbitrarily large scales we can take $J$ disjoint pools of genuine
Chen edges, each pool containing $2\lceil X^{.05}\rceil$ disjoint
edges. On these **same** pools there are two global sequences of
positive integers $a_i^-,a_i^+$, with the following properties.

* At every index $i\ge3$, $a_i^\pm\le a_i$ and
  $v_2(a_i^\pm)=v_2(a_i)$. Through any $x$ each sequence changes at most
  $O(x^{.05}(\ln(2x))^2)$ entries. Every change at scale $X$ is of size
  $X^{o(1)}$ and divisible by $\operatorname{lcm}(1,\ldots,J)$.
* At every selected site $i$ the two sequences agree with the actual
  half-totients throughout $[i-J,i+\lfloor L^{.9}\rfloor]$. They retain
  the low $4J$ bits of the actual entering prefix and satisfy
  $|T_i^\pm-T_i|\ll 2^{-4J}$, $|T_i^+-T_i^-|\ll X^{-10}$.
  They give the same visible strict levels on every individual edge,
  with $W=0$ and $|T^\pm(e)|\gg X/L^{1+\lambda}$ as in
  [the bounded-sum construction](chen-bounded-sums.md#1-statement).
  The entering level on an edge is the true one clipped at $4J+1$.
* On each pool and for each sequence, let $z$ be the sum of $k$ edges
  from each of its two samples, chosen uniformly without replacement
  within each sample, for the fixed $k$ of the joint count. The labels
  $$
      \left(A(z),\lfloor e^{D_0}T^\pm(z)/X\rfloor\right)
  $$
  have collision probability $\ll L^{.13}/(Xe^{D_0})$.
* In the minus sequence **no** nonempty ternary row on these sites
  with $|T^-(y)|<2^{-9J}$ gives a strict drop, even if allowed to
  use the whole union of pools and only required to have $W(y)=0$.
* In the plus sequence there are $J$ rows, one per pool, each a signed
  sum of at most $4k$ whole edges. Every nonempty signed subset $y$ of
  these rows has $W(y)=0$, a visible strict drop of at least $\log_2 X$
  levels and $0<\max(|T^+(y)|,|4T^+(y)|)\le X^{-9}$.
  For each designated site of this list there are $\gg X/L$ common
  legal depths where it is the sole odd current site in the list.

Both series $S^\pm=3/4+\sum_{i\ge3}2^{1-i}a_i^\pm$ are irrational.
Thus even for irrational sequences the stated local and joint
information alone cannot force the desired combination of properties.
The obstruction below encodes the higher prefix bits in a fine real
grid through a single additive congruence.

## 2. Preparing genuine edges

We first ensure that no coefficient within $100L$ of a site has
$v_2(a_i)\ge J$. Indeed, for $u=2^{1/4}$,
$$
 \sum_{n\le4X}u^{v_2(\varphi(n))}
 \le4X\prod_{p\le4X}\left(1+\sum_{h\ge1}
                    u^{v_2(\varphi(p^h))}/p^h\right)
 \ll X L^{O(1)}.
$$
The factor at two is bounded. For odd primes sum
$u^{v_2(p-1)}/(p-1)$ by
[the weighted prime estimate](prime-poisson.md#1-weighted-prime-sums),
whose error series converges since $u<\sqrt2$.
The loss of possible centers is $O(XL^{O(1)}u^{-J})$. Delete these
before matching in
[the two samples](chen-sums.md#3-two-supplies-with-coprime-odd-factors).
This is $o(X\mathfrak P/L^2)$ since $\mathfrak P\ge\exp(-O(B^2))$.
The lower bound by grouping centers is unchanged up to constants,
and all the upper estimates still hold on a subset.

Within an edge, sites are separated by $\gg XL^{-2\epsilon}$.
In fact at a center with auxiliary prime $\ell$ we have
$$
       W_i/i=1+(1-1/\ell)/4+O(s/R)
$$
by the factorization of $i,i+1$ in that construction, where
$s=\lfloor B/8\rfloor$, $R=X^{\epsilon_0/s}$ and
$L^\epsilon<\ell<2L^\epsilon$. The other odd prime divisors
are all at least $R$ and number $O(s)$, and $i+1$ is even.
Distinct $\ell$ on the two sides and $W_n=W_v$ prove the claim.

Across different edges in all the pools require every two sites to
be at distance at least $100L$. This is compatible with the sampling
proof in [Section 5 of the joint count](chen-joint.md#5-distinct-increments-in-the-same-narrow-tail-bin).
Select one pool at a time. By the incidence bound $O(X^{-.2})$
per site, the probability of any violation among the current draws
or with earlier pools is $O(JLX^{.1-.2})=o(1)$. The Markov argument
therefore still gives a pool with the required collision bound on
the true labels. The bound survives moving all $T_i$ by $O(2^{-4J})$.
Each resulting collision comes from identical increments and old
bin numbers differing by at most two. Summing the products of
the corresponding bin masses costs at most five times the original
sum of squares by Cauchy–Schwarz.

## 3. Prescribing real and binary data independently

Take scales increasing by a factor of at least ten, with all
constructions starting sufficiently far out. Write
$$
        F=\lceil3\log_2 X\rceil,\qquad h_0=\lfloor L^{.9}\rfloor,
        \qquad Q=\text{odd part of }\operatorname{lcm}(1,\ldots,J).
$$
In particular $Q\le J!=X^{o(1)}$. For each edge $[n]-[v]$ choose
$p_i\bmod 2^{4J+1}$ at its two sites, agreeing with $P_{i-1}$
through the low $4J$ bits and with bit $4J$ equal to one at $n$
and zero at $v$, counting from zero. This clips the entering level
exactly as claimed. Choose an integer $b_i$ with
$$
 \begin{aligned}
       2^{4J+2}&\le 2^{8J}T_i-b_i <2^{4J+3},\\
       b_i&\equiv a_i-p_i\pmod {2^{4J+1}},\qquad
                        2^{4J+2}\nmid b_i .
 \end{aligned}                                                    \tag{1}
$$
The interval has length $2^{4J+2}$, so one of the two choices
in the indicated class works.

We can simultaneously realize any prescribed $P_i^*\bmod2^F$
extending $p_i$, together with
$$
       P^\pm([i])\equiv P_i^*\pmod {2^F},\qquad
       T_i^\pm=2^{-8J}b_i+O(X^{-10}).                            \tag{2}
$$
For the past, at indices $i-1-2J-k$ with $0\le k<F-4J$
subtract $2^{2J}Q$ or zero from the true coefficients.
The reductions in $P_{i-1}$ run through
$2^{4J}Q$ times all integers in $[0,2^{F-4J})$. This gives the
required prefix since $Q$ is odd. Other sites' edits cannot
affect the selected bits by separation.

For the future use the same choices in both sequences. At indices
$i+h$, $h_0+3J\le h\le\lceil30L\rceil$, subtract $2^{h_0+2J}Q$
or zero. These give a dyadic grid of possible reductions in $T_i$
with maximum $\gg 2^{-J}Q$ and mesh
$2^{h_0+2J-\lceil30L\rceil-1}Q\ll X^{-15}$.
By (1) the desired reduction lies in range. Changes due to other
sites start at least $60L$ terms later if in the future, hence
contribute $O(X^{-10})$ even using the trivial linear growth bound.
All edited coefficients exceed the subpower deductions by
$\varphi(n)\gg n/\ln(2n)$, which follows from the Euler product
by bounding the $j$th smallest prime divisor below by $j+1$.
Divisibility and the unchanged valuations follow from Section 2.
The sparsity estimate follows by summing $O(JX^{.05}L)$ over scales.

For any fixed odd integer $q>0$, the distance of $q2^{-8J}b_i$
to an integer is at least $2^{-8J}$ by (1), for large $X$.
Thus $qT_i^\pm$ is nonintegral by (2), proving irrationality
by the prefix identity
$P^\pm([i])+T_i^\pm=2^{i-2}(S^\pm-3/4)$.

## 4. The two choices of higher bits

Extend $b_i$ linearly to rows, writing $b(y)$ for the result.
For the minus sequence impose
$$
                   P_i^*\equiv a_i-b_i\pmod {2^F}
$$
at every site. If $|T^-(y)|<2^{-9J}$ for a ternary row, then
$|b(y)|\le 2^{-J}+O(JX^{.05-10}2^{8J})<1$, hence $b(y)=0$.
Consequently $P^-(y)\equiv A(y)\pmod {2^F}$. Either $A(y)=0$
or $0<|A(y)|\ll JX^{1.05}<2^F$, giving identical valuations.
In neither case can there be a strict drop.

For the plus sequence, the collision bound gives
$\gg Xe^{D_0}/L^{.13}$ distinct true labels in a pool and hence
$\gg X/L^{.13}$ distinct increments on sums $z$ in a common
true tail bin of width $Xe^{-D_0}$. Choose one sum per increment.
Construct one row per pool in turn. Group these choices by

* the integer $b(z)$ and the residue $P^-(z)\bmod 2^{4J+1}$,
* the bin of $A(z)$ of width $X2^{-4J}$,
* bit $r(y')-1$ of $A(z)$ for each earlier row $y'$.

By (1) the number of possibilities for $b(z)$ is
$O_k(1+X2^{8J}e^{-D_0}+2^{4J})=O_k(X2^{-92J})$.
The other records cost $O_k(2^{9J})$ in total. One class thus
has $\gg 2^{83J}/L^{.13}$ distinct increments. With
$R=\lfloor\log_2 X\rfloor-5J$, any one residue modulo $2^R$
accounts for $O(2^J)$ of these by the increment bin.
Subtract two sums giving different such residues and cancel their
common edges. The resulting row $y$ has $b(y)=0$,
$P^-(y)\equiv0\bmod 2^{4J+1}$ and $r(y)\le R$ distinct from
all previous $r$ by the recorded bits.

Use the minus prescriptions also for the plus sequence except
at one site of each new row $y_j$, $1\le j\le J$.
Change that site's prescription to give
$P^+(y_j)\equiv 2^{F-j}\bmod 2^F$, possible by the common low
bits and unit coefficient. This leaves all individual edge levels
unchanged. In every nonempty signed subset the entering and middle
levels are the minima of the separate levels, since both lists
have no repetitions. Formula (2) gives the endpoint bounds because
$O_k(J X^{-10})\le X^{-9}$ eventually. An exact zero would imply
rationality by the prefix identity and distinct powers of two.
The odd pairing follows from
[the translated-prime bound](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace)
exactly as in [the tiny-error proof](chen-tiny.md#3-matching-and-avoiding-used-bits),
since the list uses $O_k(J)$ sites and all parities are unchanged.
