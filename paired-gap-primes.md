# Small prime factors near the prescribed strict gaps

We can impose an additional restriction on **every pair** in the groups of the [one-start construction](paired-one.md#3-paying-for-the-larger-gap-divisor). It leaves many primes available to distinguish nearby slots of the two windows by congruences.

Take $L=\ln X$, $m=\lfloor\log_2 X\rfloor+1$ and
$$
       \mathcal P=\{p\text{ prime}:(\ln m)^4<p\le m^2\}.
$$
For each prescribed $Q\le L^{1.10}$ the same grouping into $\lfloor L^{.01}\rfloor$ members is possible, retaining at least $X L^{-6.4+o(1)}$ centers. Within each group every positive difference $G$ is divisible by $Q$ and satisfies, simultaneously for all integer $|e|\le m$,
$$
       \#\{p\in\mathcal P:p\mid G+e\}\ll\ln m,
       \qquad
       \sum_{\substack{p>(\ln m)^4\\p\mid G+e}}\frac1p
                                      \ll (\ln m)^{-3}.          \tag{1}
$$
The strict return, visible levels and choice of a common odd position against the other members are unchanged. In particular one may take $Q=3Q_X\,2^{\lceil1.08\log_2 m\rceil}$ as in the linked construction.

For any fixed $C$ and $0<\alpha<\beta\le1$, the primes in $(m^\alpha,m^\beta]$ avoiding every $G+e$ with $|e|\le C$ thus have reciprocal sum $\ln(\beta/\alpha)+o(1)$ by Mertens' theorem. The same exclusions on $((\ln m)^4,m^\beta]$ leave a divergent reciprocal sum. The bound in (1) is per shift when all $|e|\le m$ are used.

## 1. Lines of equal weighted sums

Use $Y=L^{7.7}$ and the [product family](chen-collision.md#1-the-product-family) of size $N=L^{5.5+o(1)}$. Write the two representations as
$$
 n=cp,\qquad n+1=d\ell q,\qquad
 n'=c'p',\qquad n'+1=d'\ell' q'.
$$
Here $c,c'$ are odd products from the family, $d,d'$ twice such products, $(c,d)=(c',d')=1$. Every prime factor of these multipliers is $O((\ln Y)^{7/2})< (\ln m)^4$ for large $m$. An active $\ell$ is prime in $[X^{.09},X^{1/2-\delta}]$ for the fixed small $\delta>0$ of the [center supply](two-unit-return.md#2-many-prime-and-almost-prime-blocks). Otherwise $\ell=1$, and likewise for $\ell'$.

Before grouping we discard endpoints of certain matches of distinct centers with equal $W(n)=\varphi(n)+\varphi(n+1)/2$. Put
$$
   H=2d\ell+c\varphi(\ell),\qquad H'=2d'\ell'+c'\varphi(\ell'),
       \qquad g_0=(H,H').
$$
First discard all matches with both slots active and the same multipliers. By [the line count (6)](chen-collision.md#3-four-distinct-forms-and-the-step-of-the-progression) at $k=0$ and [the divisor sum (9)](chen-collision.md#7-two-active-slots-with-the-same-multipliers), this costs at most
$$
      \frac{X N^2 L^{1+o(1)}}{Y^3L^4}=X L^{-15.1+o(1)}.
$$
For all other contributing choices $g_0\le Y^{4+o(1)}$ by the [fixed determinant](chen-collision.md#4-a-fixed-determinant).

Fix the six parameters $c,d,c',d',\ell,\ell'$. Equality of $W$ is equivalent to equality of $T=2p+\varphi(\ell)(q-1)$ since $2W=F(T-2)$ for the common totient $F=\varphi(c)=\varphi(d)$. If the common progression of $T$ exists, its step is $HH'/g_0$. Accordingly the gap $n-n'$ is affine in its integral parameter, with slope
$$
    S/g_0,\qquad S=cd\ell H'-c'd'\ell'H .
$$
We may work with either orientation since the allowed shifts are symmetric. Ignore primality on this progression. The interval $0<T\le XY^{-1+o(1)}$ covering the required solutions has parameter length at most
$$
              O\left(1+\frac{X g_0}{Y^{3-o(1)}\ell\ell'}\right).
                                                               \tag{2}
$$
There are at most $X^{1-2\delta+o(1)}$ choices of parameters, so the total length of intervals with fewer than $X^\delta$ integers is negligible. Discard them. The sum of all interval lengths is at most $X L^{O(1)}$ by (2), the bound on $g_0$ and harmonic summation.

## 2. Removing large sets of slope divisors

Set $s=\lceil\ln m\rceil$. By Mertens' theorem
$$
     \sum_{\substack{D\text{ a product of }s\\
                      \text{distinct primes of }\mathcal P}}\frac1D
       \le\frac{(C\ln\ln m)^s}{s!}=m^{-\omega(1)}.              \tag{3}
$$
Every such product is at most $m^{2s}=X^{o(1)}$.

If both slots are inactive, $S\ne0$. Indeed equality of $cd/(c+2d)$ and $c'd'/(c'+2d')$ implies equality of numerators and denominators, since both fractions are reduced. Thus the unordered pairs $\{c,2d\}$ and $\{c',2d'\}$ agree. Parity fixes their order, and identical parameters give only the diagonal. Here $|S|\le L^{O(1)}$, so fewer than $s$ primes of $\mathcal P$ divide it.

Otherwise exchange the representations if necessary to have $\ell$ active. For fixed multipliers and $\ell'$,
$$
       S=\big(cd H'-c'd'\ell'(c+2d)\big)\ell+c'd'c\ell'.
$$
The constant term is a unit at every prime of $\mathcal P$. Thus $D\mid S$ specifies at most one residue of $\ell$ modulo $D$, even when some coefficients of $\ell$ vanish modulo its prime factors. On summing over all integers $X^{.09}\le \ell\le X^{1/2-\delta}$ the reciprocal sum in one such residue is $O(L/D)$ by dyadic counting, since $D=X^{o(1)}$. By (3) the reciprocal sum for $\ell$ giving at least $s$ prime divisors of $S$ in $\mathcal P$ is $m^{-\omega(1)}$. This also counts $S=0$. By (2) and the polynomial bound in $L$ for $g_0$, these choices contribute at most $Xm^{-\omega(1)}$ matches, even summing trivially over multipliers and harmonically over $\ell'$. Discard their endpoints.

## 3. Removing the remaining bad gaps

On a surviving line ignore the fewer than $s$ primes of $\mathcal P$ dividing $S$. At each other prime, $n-n'+e$ has exactly one root in the progression parameter. For each fixed $e$ the proportion of its $V\ge X^\delta$ parameters giving at least $s$ further prime divisors in $\mathcal P$ is bounded by
$$
       \sum_D\left(\frac1D+\frac1V\right)
          \le m^{-\omega(1)}+m^{2s}X^{-\delta}=m^{-\omega(1)}.
$$
Here the sum uses only products in (3) avoiding $S$. Sum over $|e|\le m$ and all surviving lines. The total cost is again $Xm^{-\omega(1)}$. After deleting both endpoints of these matches, every remaining match has fewer than $2s$ prime divisors in the specified band for each shift. In particular $G+e$ cannot vanish. Primes above $m^2$ cost $O(1/m)$ in reciprocal sum since $0<|G+e|\ll X$. This proves (1).

All these losses are negligible compared with the center supply. Make the [original deletions](two-unit-return.md#4-removing-every-bad-match) as well and proceed with the [same keys and visibility argument](paired-one.md#3-paying-for-the-larger-gap-divisor). The remainder cost is unchanged and (1) holds throughout every final group.

## 4. Bringing the cutoff closer to the prescribed primes

Put $B=\ln m$, $W=\ln B$. The same groups can be chosen to satisfy
$$
  \#\{p:BW^4<p\le m^2,\ p\mid G+e\}=O(B),\qquad
  \sum_{\substack{p>BW^4\\p\mid G+e}}\frac1p=O(W^{-4})
                    \qquad (|e|\le m).                           \tag{4}
$$
To check this, run the argument with $BW^4$ as the lower cutoff. On each line temporarily omit primes dividing $cc'dd'$. There are $O(B)$ such primes even counting multiplicities, since $cc'dd'\le L^{O(1)}$. This omission depends only on the fixed multipliers. On the remaining primes the constant term $c'd'c\ell'$ in Section 2 is still a unit. The product bound, factorial moment and rounding bounds in Sections 2 and 3 are unchanged. In the inactive case $|S|\le L^{O(1)}$ gives $O(B/\ln B)<s$ prime divisors in the enlarged interval. Restoring the omitted primes costs $O(B)$ in the count. Primes above $m^2$ contribute $O(1/m)$ to the reciprocal sum as before.

For example, (4) is compatible with imposing
$$
      Q=3Q_X\,2^{\lceil1.08\log_2 m\rceil}
                  \prod_{p\le .005 B}p .
$$
The prime number theorem gives $Q=L^{1.085+o(1)}$ in this case. Thus the gap can contain every prime through $.005 B$, while for $H=O(\sqrt W)$ the union of the prime factors above $BW^4$ of all $G+e$ with $|e|\le H$ costs $o(1)$ in reciprocal sum.
