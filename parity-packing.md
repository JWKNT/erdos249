# Keeping odd pairing for every sum of a selected family

Write $L=\ln X$, $B=\ln L$ and $a_i=\varphi(i)/2$. For a two-site
edge $e=\{i,j\}$ of distinct centers in $[2.4X,2.7X]$ put
$$
 b_e(K)=a_{i-1-K}+a_{j-1-K}\pmod 2,\qquad X\le K\le 1.03X .
$$
The signs of the edge make no difference modulo two.
Normalize Hamming distance by the number of these integer depths.

## 1. A bound for a neighborhood of a binary subspace

Fix $0<\eta<1$. Let $V$ be **any** subspace of the space of
binary words on the depths with dimension at most $L^{2-\eta}$.
For some absolute $c>0$, the set of edges at distance $\le c/L^2$
from $V$ has matching number at most
$$
                        \exp(O_\eta(L^{1-\eta/2}B))=X^{o(1)} .
$$
This bound is uniform over $V$ and the set of centers.

The [translated-prime estimates](halfway.md#2-two-positions-within-42k-of-the-target)
give the following facts for uniform $K$.

* The probability of an odd half-totient at a given center is
  $\asymp 1/L$.
* For two distinct centers the probability both are odd is
  $O(B^2/L^2)$. In addition to prime powers of exponent at least
  two and twice these, use the prime pair upper bound for each
  choice of prime or twice prime at both centers. The two affine
  forms always have distinct rational roots.

Thus the words of two disjoint edges have distance $\gg1/L$
and their simultaneous ones have probability $O(B^2/L^2)$.
Take a matching of $n>L^3$ edges in the specified neighborhood.
Let $p(K)$ be the proportion of its words equal to one there.
By summing the intersections, including the diagonal,
$$
                  \mathbb E_K p(K)^2\ll B^2/L^2.
$$
Discard depths with $p(K)>L^{-1+\eta/2}$. Their contribution to
$\mathbb E_K p(K)$ is $O(B^2 L^{-1-\eta/2})=o(1/L)$.
Discard also edges with more than $\epsilon/L$ of all depths
occupied by ones on the discarded depths, for a sufficiently
small fixed $\epsilon>0$. This loses $o(n)$ edges. On the
remaining depths all remaining word distances are still
$\gg1/L$.

Sample $\lceil C L^2\rceil$ remaining depths independently and
uniformly, allowing repeats. With probability $1-o(1)$ the
restricted words are pairwise different, by a union bound
over at most $O(X^2)$ pairs for large enough absolute $C$.
For each word fix a nearby word in $V$. The probability that a
sample detects a disagreement between these two is $O(Cc)$,
since the retained proportion of depths is $1-o(1)$.
Choose $c$ sufficiently small. By expectation and Markov's
inequality some sample both distinguishes the words and lets at
least $n/2$ words agree with their respective representatives
on the entire sample.

Project $V$ to those sampled coordinates. At most $L^{2-\eta}$
of them suffice to distinguish all vectors in the projected
subspace, by choosing independent columns in a generator matrix.
They therefore distinguish the $n/2$ or more surviving words.
In each of these coordinates at most a fraction $2L^{-1+\eta/2}$
of the survivors are one. Entropy subadditivity for a uniformly
chosen surviving word gives
$$
  \ln(n/2)\le L^{2-\eta}\, h(2L^{-1+\eta/2})
               \ll_\eta L^{1-\eta/2}B ,
$$
where $h(x)=-x\ln x-(1-x)\ln(1-x)$. This proves the claim.

## 2. Selecting edges

Suppose a probability distribution on edges gives any one site
incidence probability at most $X^{-\delta}$ for some fixed
$\delta>0$. Draw up to $\lfloor L^{2-\eta}\rfloor$ edges
independently. With probability at least $1-X^{-\delta+o(1)}$
they are disjoint and **every nonempty signed subset** has odd
pairing at $\gg X/L^2$ depths. The same holds for independent
draws from different distributions with this common bound.

In fact at each draw avoid earlier sites and the neighborhood
of the span of the earlier words. The endpoints of a maximal
matching of the forbidden edges cover all of them, so Section 1
bounds the conditional cost by $X^{-\delta+o(1)}$. Take a union
bound over the draws. In any subset the last word has distance
$>c/L^2$ from the sum of the others. This is the assertion.
The depths can depend on the signed subset. Only the parity
of the total is asserted.
