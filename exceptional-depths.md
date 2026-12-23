# Arbitrary logarithmic savings in the exceptional set

In both conclusions of [Three positions at almost every depth](typical-four.md)
one may replace $o(X)$ exceptional depths by
$$
                     O_A\big(X/(\ln X)^A\big)
$$
for **every** fixed $A>0$. The leading constant in the Ford
exponent and the precision in the four-position conclusion
are unchanged. The three-position conclusion also holds down to
dyadic $K\le M\le 2^K$, by reducing from the least dyadic
modulus above $3X$ at multiplicity at most four.

We use the notation and proof there. The improvements are to
bound the load of the third entry of a triple, and to apply an
elementary sieve of increasing dimension to the exceptional
events involving many simultaneous marks. All lists and
deletions used below are fixed before sampling the depth.

## 1. Simultaneous marks

Let $L=\ln X$, $B=\ln L$. For $1\le j\le\lceil B\rceil$ and
distinct integers $v_i=O(X)$, consider the simultaneous events
that $v_i-K$ are primes or twice primes, with the underlying
primes at least $X/10$. For uniform $K$ in $[X,1.05X]$ in
any prescribed class modulo four, their joint probability is
$$
                    \le (C B^4/L)^j.                          \tag{1}
$$
Only bounded absolute constants in $O(X)$ are used.

For a proof put $z=X^{1/B^3}$. Omit all primes dividing
$2\prod_{i<i'}(v_i-v_{i'})$ and all primes $\le 2j$.
At every remaining prime $p\le z$ we must avoid $j$ classes.
Denote the remaining primes by $\mathcal P$. The primes omitted
have product with logarithm $O(B^2L)$, so their factors
$(1-1/p)^{-1}$ have product $O(B)$ by Mertens up to $L^2$
and the trivial bound above that cutoff. Thus
$$
 \prod_{p\in\mathcal P}(1-j/p)
       \le \left(\prod_{p\in\mathcal P}(1-1/p)\right)^j
       \le (C B^4/L)^j .
$$
For an elementary upper sieve, truncate inclusion-exclusion at
the next even integer above $100 B^2$. The discrepancy between
the truncated main term and the product is bounded by
$\sum_{r>100 B^2}(2B^2)^r/r!=O(\exp(-100B^2))$, since
$\sum_{p\in\mathcal P}j/p\le2B^2$ for large $X$. The sum of
rounding errors in probabilities is
$O(X^{-1}(1+jz)^{100B^2+2})=X^{-1+o(1)}$ by the Chinese
remainder theorem. This proves (1), increasing $C$.

We use the following consequence. For a fixed list of $N$
distinct shifts let $Z'$ be the count of these events. With
$j=\lceil B\rceil$, for real $T\ge2j$,
$$
       \Pr(Z'\ge T)\le (2C N B^4/(LT))^j                     \tag{2}
$$
by applying (1) to the $j$th falling factorial.
Whenever the base is $O(B^{-\epsilon})$ for fixed $\epsilon>0$,
this probability is $O_D(L^{-D})$ for every fixed $D$.

## 2. Marks surviving the deletions

Take $Q=L^{2A+100}$ in Sections 1–3 of the linked proof,
increasing the fixed powers in Siegel–Walfisz as needed.
All estimates there hold unchanged with this $Q$ since
$\ln Q\asymp_A B$. In the Fourier estimate the exceptional
fraction for error larger than $WX/L$ is
$$
 O\big(L^{11}/(WQ)+L^2 Q^{-17}\big)\ll_A L^{-A}
$$
by Bessel. The singular-series tail is larger than $1/L$
on a fraction $O(LQ^{-1+o(1)})$. Thus the **original**
family $\mathcal F$ has $\gg P/L$ marks outside an exceptional
fraction $O_A(L^{-A})$.

We may delete any fixed $O(P/B^{10})$ members before using
this conclusion. Indeed apply (2) to the deleted set with
$T=P/(LB)$, so the base is $O(B^{-5})$. This covers all
totient collisions from Section 2 there, which cost
$O(XB^2/L^{1.7})$ members. It also covers the $O(X/L)$
members lost to odd entries at the single depth $K_0$ in the
four-position argument, because $P L/X$ exceeds every fixed
power of $B$. It will cover the deficient first entries below.

## 3. Triple assignment and repetitions

In Section 4 of the linked proof use $t=\lceil L\rceil$,
$u=\lceil t B^{10}\rceil$. Keep both constraints on the
maximal list of triples $(f,e,g)$, and also require each
$g$ to occur in the third role at most $u$ times.

Then at most $3P/B^{10}$ first entries are deficient. Indeed
at most $Pt/u\le P/B^{10}$ centers and at most as many third
entries reach capacity. If the assertion fails, on the
deficient indices unsaturated in both other roles, join each
index to the centers already used with it as first entry.
Every induced subgraph has average degree at most $2t$.
An independent subset of size $\gg P/(tB^{10})\gg X/L^3$
contradicts the same progression bound as there. In such
a subset a progression $L_f+L_g=2L_e$ on distinct indices
could be appended since $f$ is deficient, $e$ is unsaturated
as center, $g$ is unsaturated in the third role, and $e$
has not been used with that first entry.

By Section 2 above, outside $O_A(X/L^A)$ depths the number
of triples with marked first entry is $\gg Pt/L\gg P$.
We show that few of these also have $a_{g-K-1}$ odd.
The contribution from powers of exponent at least two or
their doubles is deterministically $O(u\sqrt X L)=o(P)$ by
the new load cap. The remaining losses demand two simultaneous
prime marks at $f$ and $g$.

For clarity view each assigned triple as an edge from $f$ to
$g$, retaining parallel edges. No loops occur, and the maximum
total degree is $\le t+u$. Let $Y$ count edges with both ends
marked. For any fixed integer $r>A+2$, ordered lists of $r$
edges with pairwise disjoint endpoints have contribution to
$\mathbb E Y^r$ at most
$$
                        (Pt)^r(C B^4/L)^{2r}
$$
by (1). All other lists number $O_r((Pt)^{r-1}(t+u))$ by
specifying the two slots with a shared endpoint, and using the
degree bound for one of them. Parallel and repeated edges are
included. Hence
$$
                  \Pr(Y>P/B)\ll_A L^{-A}
$$
by Markov, since $t\asymp L$ and $P\ge X/L$. The center entry
is automatically even as in the linked proof. Consequently
$\gg P$ triples survive.

Finally, at a given center the assigned first entries are
distinct and number at most $u$. By (2), more than $B^{18}$
of these are marked with probability $O_D(L^{-D})$ for every
fixed $D$, since the base is $O(B^{-4})$. Even counting $u$
triples at every such center, the expected loss summed over
all centers is $O_D(Pu L^{-D})$. By Markov the loss exceeds
$P/B$ at only $O_A(X/L^A)$ depths. There remain $\gg P/B^{18}$
distinct represented centers. This preserves Ford's leading
constant since $\ln B=o((\ln B)^2)$.

## 4. Separated positions

Use the same construction at the separated scales of the
four-position conclusion. For the last step the block of $H$
separated labels must have at least half its positions even.
Here $H=L^{1-o(1)}$ and $H\ll L$. For a given position the
probability of oddness coming from a higher prime power or
its double is $O(X^{-1/2}L)$, so even the union over the block
is negligible. Otherwise oddness requires a prime or twice a
prime. Apply (2) with $N=H$, $T=H/2$ to bound the exceptional
fraction by $O_A(L^{-A})$. This completes both upgrades.
