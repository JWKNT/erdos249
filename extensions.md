# Prime configurations through almost every root

We use the following consequence of
[Green and Tao, Corollary 1.7](https://arxiv.org/pdf/math/0606088#page=10).
The point is to extend a prime selected in advance, even if
a small exceptional set of configurations must be avoided.

Take variables $(x_0,\ldots,x_m)$ in a product of fixed open
intervals of positive length scaled by $K$. The root form is
$P_0=2x_0+1$. The other forms $P_1,\ldots,P_n$ are rational
affine functions with fixed linear parts, bounded common
denominator $D$, and constant terms of size $O(K)$ in
$D^{-1}\mathbb Z$. Suppose all forms take real values
$\asymp K$ on the box. Assume the linear parts are pairwise
nonproportional, and both this system and the system of two
copies sharing only $x_0,P_0$ have complexity at most two.

Assume local feasibility at each prime $\ell$ for every
$x_0$ with $\ell\nmid 2x_0+1$. Specifically, with that coordinate
pinned, choose the other residues modulo $\ell^{1+v_\ell(D)}$
so that each numerator $DP_i$ is divisible by
$\ell^{v_\ell(D)}$ but not $\ell^{1+v_\ell(D)}$.

**Extension lemma.** For all but $o(K/\ln K)$ roots $x_0$ with
$P_0$ prime, the remaining integer coordinates can be chosen
to make every form an integer prime, even if we exclude
$o(K^{m+1}/(\ln K)^{n+1})$ full tuples with prime values.

## Proof

Fix a large cutoff $R$ including all primes dividing $D$ and
all primes where pairwise linear independence in the doubled
system could be lost on reduction. The doubled system indeed has
pairwise independence over the rationals. A non-root form has
some nonzero coefficient on private coordinates of its copy.

Fix each allowed residue of $x_0$ modulo
$B=D\prod_{\ell\le R}\ell$ in turn, and choose **one** vector of
compatible residues for the remaining variables modulo $B$
by the Chinese remainder theorem. Substitute these residues plus
$B$ times independent integer variables. Now all forms are integral,
all small primes are avoided, and the box is still a product.
The same choices work on the two copies. Scaling the coordinates
does not change complexity.

Let $T$ be the number of roots giving a prime in this class.
For each such root let $U$ count prime extensions before exclusions
in the chosen residues. Then $\sum U$ counts the original prime
system and $\sum U^2$ counts the doubled system. The three counts
$T,\sum U,\sum U^2$ are each asymptotic to their box volumes
divided by $(\ln K)^{1},(\ln K)^{n+1},(\ln K)^{2n+1}$ respectively,
times the corresponding products of local factors. This is the
cited theorem applied with $R$ fixed, using also the prime number
theorem in a fixed progression. All primes have log weight
$\ln K+O(1)$. Proper prime powers have negligible contribution,
since fixing one such value costs a dimension and there are only
$O(\sqrt K\ln K)$ possible values per form.

In the second moment ratio the volumes and log weights cancel.
So do the factors at $\ell\le R$, which for a system of $s$
forms are $(1-1/\ell)^{-s}$. Each larger prime contributes
$1+O_n(\ell^{-2})$ in each product. Indeed each form vanishes
on a proportion $1/\ell$, and each pair vanishes together on
$1/\ell^2$. These estimates are independent of the pinned residues
and the cutoff. We obtain
$$
              \frac{T\sum U^2}{(\sum U)^2}
                    =1+O_n(1/R)+o_R(1).
$$
Thus at most an $O_n(1/R)+o_R(1)$ fraction of these roots have
fewer than half the mean number of extensions. That mean is
$\gg_R K^m/(\ln K)^n$. The permitted exclusions can therefore
remove all extensions at only $o_R(K/\ln K)$ further roots.
Sum over the finitely many residue classes and then let $R$ tend
to infinity. This proves the lemma.

For applications to [the color restriction](colors.md), every
specified triangle has two independent linear parts. Its exceptional
triples rule out at most $O(K^{m+1}/H)$ tuples, a permissible
loss. One can also discard configurations where an endpoint
belongs to a given set of $o(K/\ln K)$ primes. To justify this
last assertion for a non-root form, count pairs of configurations
sharing that form. As long as this glued system also has complexity
at most two, the same upper bound gives
$$
      \sum_p U_p^2\ll K^{2m+1}/(\ln K)^{2n+1},
$$
where $U_p$ counts configurations taking that prime value there.
One may first split into the finitely many residue classes
clearing the denominators. In each class an integral change of
coordinates puts the primitive part of the shared linear form
in the first coordinate, with the resulting domains inside a
box of side $O(K)$. Apply the theorem on the intersection of
the two convex domains. The product of local factors is bounded
above by pairwise independence at large primes. Cauchy–Schwarz
now gives the required loss.

For clarity, gluing two copies at **any** one form preserves
complexity at most two here. For each target partition the
other linear parts into three classes, none spanning the target.
For a nonshared target put all additional forms of the other
copy into the class containing the shared form. The spans of the
two copies intersect only on the shared line. For the shared
target join corresponding classes from each copy. A combination
giving the target would have to cancel the private coordinates
within each copy separately, so neither side can contribute a
nonzero multiple of the target. This also justifies checking
complexity on one copy in the lemma.
