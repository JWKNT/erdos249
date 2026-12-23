# A limitation of the prime-tuple method for an exact unit

Consider fixed positive-slope integral affine forms
$P_i(t)=a_it+b_i$, $1\le i\le k$, pairwise nonproportional.
When $P_i,P_j$ are prime at the same large parameter, allow each
column to be built multiplicatively from their values, with fixed
nonnegative exponents and a fixed positive integer multiplier.
The choices may depend on the pair and one may take a fixed
finite menu of choices. Call the pair **usable** if this yields
a totient difference of absolute value 2 as a polynomial identity
on the prime values. A nonidentity from the menu works only at
boundedly many parameters.

**Proposition.** The graph of usable pairs has no clique of size
four. It has an independent set of size at least $\lceil k/6\rceil$.
In particular even a guarantee of nine prime hits out of 50 could
leave no usable pair among the hits. This limitation applies to
the direct use of a prime-hit count without information on which
forms succeed. It does not rule out a proof by another method.
Three is sharp for the clique bound by the triple in
[the bounded-gap note](README.md#2-the-unit-case-under-a-three-form-hypothesis).

## 1. Necessary identities

A prime cannot divide both arguments since its predecessor would
divide their totient difference. Both arguments must grow. Thus
they are $A P_i(t)^j$ and $B P_{i'}(t)^{j'}$, one prime form
in each, with positive fixed exponents. The totient formula gives
a polynomial identity of equal degrees $j=j'$, and one of
$\varphi(A),\varphi(B)$ is 1 since otherwise both totients
are divisible by 4.

In fact $j=1$. Write $P=P_i(t)$, $R=P_{i'}(t)$,
$C=\varphi(A)$ and $D=\varphi(B)$. With $x=P-1/j$,
$$
 P^{j-1}(P-1)
 = x^j-\frac{j-1}{2j}x^{j-2}+\text{terms of lower degree}
 \qquad (j\ge2).
$$
Write $R-1/j=\lambda x+\mu$ with $\lambda>0$.
Comparison in degrees $j,j-1$ gives $C=D\lambda^j$ and $\mu=0$.
For $j\ge3$ the next coefficient implies $\lambda^2=1$,
impossible for distinct forms with $\mu=0$.
For $j=2$ the constant difference has magnitude $|C-D|/4$.
This cannot be 2 since one multiplier totient is 1 and 9
is not a totient.

Now put $x_i=(b_i-1)/2$ and $z_i=x_i/a_i$. When $a_i\le a_j$,
the necessary conditions are
$$
 r=a_j/a_i\ \text{is a totient},\qquad
 x_j=r x_i\pm1,\qquad |z_j-z_i|=1/a_j .                      \tag{1}
$$
Indeed matching slopes forces the larger-slope multiplier totient
to be 1. Distinct slopes therefore have ratio at least 2.

## 2. Cliques and independent sets

Order a putative four-clique by nondecreasing slope.
At most two slopes can coincide since their $x$ values must have
pairwise distance 1. If two equal slopes have a smaller neighbor,
both $x$ values must equal the same number plus or minus 1, so
they cannot have distance 1. If the first two slopes coincide,
a higher vertex must have ratio 2 to both, and its $x$ value is
uniquely determined by the first two. This allows at most one
higher vertex. Finally, for strictly increasing slopes indexed
by $i<j<l$, substituting the two consecutive relations (1) into
the direct one gives
$$
                      \pm a_l/a_j\pm1=\pm1 .
$$
Thus $a_l=2a_j$. Applying this with $j=2$ and both $l=3,4$
is a contradiction.

For the independent set take $t$ uniformly in
$[0,\operatorname{lcm}(a_1,\ldots,a_k)]$ and $U$ independently
uniform in $[0,1]$. With $I=[0,1/3)$ on the circle, retain $i$
if $x=U+t z_i$ belongs to $I$ but $x\pm t/a_i$ both lie outside
$I$. By (1) the larger-slope vertex of an edge, if retained,
excludes the other one. For each $i$, $x$ and $t/a_i$ are
independent uniform circle variables. Given $x\in I$, the two
forbidden increment intervals have length $1/3$ each and overlap
in length $2\min(x,1/3-x)$. Thus the retention probability is
$$
 \int_0^{1/3}\left(\frac13+2\min(x,1/3-x)\right)\,dx=\frac16.
$$
The result follows by averaging.
