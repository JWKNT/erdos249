# Averaging CRT prime assignments for translated units

**Precision update.** The [near-frequency count](precision.md) extends the three-block row below
to $0<c<0.6711763498\ldots$ with the same counts.

Put $\theta=0.4736$, $L=\ln X$ and $m=\lfloor c\sqrt{\log_2 X}\rfloor$.
The following results use the notation and the prime translations of
[the four-block proof](translated.md)
and [the three-block proof](triples.md).
They allow larger constants by averaging the small auxiliary primes
that enforce the divisibilities. In particular the full CRT modulus
can exceed the length of the interval of centers.

**Theorem.** In either row fix $c>0$ strictly below the indicated bound.
For all sufficiently large $X$ the following lower bounds hold.

| Blocks $B$ | Upper bound on $c$ | Distinct endpoint quadruples | Depths per quadruple |
|---:|---:|---:|---:|
| 3 | $\sqrt{2\theta(2-\theta)/(4-\theta)}=0.640308\ldots$ | $X^2\,2^{-3m^2/2-O_c(m\log m)}$ | $\gg X/L^{k+2}$ |
| 4 | $\sqrt{2\theta(3-2\theta)/(7-3\theta)}=0.590348\ldots$ | $X^3\,2^{-2m^2-O_c(m\log m)}$ | $\gg X/L^4$ |

Here $k$ is the fixed tuple size from the three-block proof.
At every counted depth $K$ the four columns $e_i-K$ are primes
in $[K+3,2K+2]$. With the same signs as in the respective proofs,
they give
$$
 F_0(y)=1,\qquad W_K(y)\equiv 2^{m-1}\pmod {2^m}.
$$
The depth ranges are unchanged. The modulus is still much smaller than
the one in the full irrationality test.

## 1. The shapes and the CRT

Write $s=B-2$. We will use shapes indexed by $\mathbf a$ in an integer
box of side lengths comparable to $X$, as follows.

* For $B=3$, use $\mathbf a=a$ and offsets $(0,a,a+d,2a+d-2)$.
  Here $d$ is fixed at scale $X$ and absolutely bounded. Sections 1–2
  of the three-block proof give $\gg X$ good shapes with the required
  prime translations.
* For $B=4$, use $\mathbf a=(a,b)$ and offsets $(0,2a,2b,2a+2b+2)$.
  Section 1 of the four-block proof with the finite list of intervals
  from its Section 3 gives $\gg X^2$ good shapes.

The good shapes work for every first endpoint $e=E+O_c(\log m)$ with
$E\in[1.45X,1.55X]$, provided the four labels have the specified
residues. Indeed the interval checks in the linked proofs have fixed
positive margins. We will produce
$$
 X\,2^{-Bm^2/2-O_c(m\log m)}                                  \tag{1}
$$
such first endpoints for all but $o(X^s)$ shapes in the whole box.

Fix $\alpha>1/\theta$, sufficiently close to $1/\theta$, and write
$$
 \lambda=1/\alpha,\quad w=\alpha c^2/2,\quad
 v=\min(w,1-2w),\quad U=w+s v .
$$
The choice can be made with
$$
 0<w<1/2,\qquad \max(0,Bw-1)<(1-\lambda)U.                    \tag{2}
$$
For $w>1/3$ the second inequality means
$w<(2-\lambda)/(4-\lambda)$ for three blocks or
$w<(3-2\lambda)/(7-3\lambda)$ for four blocks. For $w\le1/3$
it holds directly since $\lambda<1/2$.

Put $C=\lceil C_0\log_2 m\rceil$ for a sufficiently large fixed
$C_0$, $B_0=2^{m-C+1}$ and $D_0=2B_0$. Seek centers
$E=B_0u$ with $u$ odd. At each offset $d_i$ request
$$
 2^{m+1-\max(0,-t)}\mid\varphi(E+d_i+t)
 \quad(-m+1\le t\le C,\ d_i+t\ne0).
$$
Combine overlapping requests by taking their maximum. The first
block is at offset zero. For $B=3$ merge the two middle intervals
into block 1 and call the rightmost block 2. For $B=4$ number the
remaining three blocks in order from 1 to 3. In each block the
relative requests are independent of $\mathbf a$. Each block costs
$m^2/2+O_c(m\log m)$ bits, since the merged block adds at most
$d$ positions to a single block.

For each request of $b$ bits take a distinct prime from the
[Harman pools](../../harman.md#2-replacing-the-auxiliary-pools)
$$
 q=2^{\lceil8\log_2m\rceil+b+1},\quad
 P\equiv1+q/2\pmod q,\quad
 q^\alpha/(\ln(q^\alpha))^2<P\le q^\alpha.
$$
Each successive choice has $\gg_\alpha q^{\alpha-1}/\ln q$ options
even after removing all earlier choices. Let $Q_i$ denote the
product assigned to block $i$ and put
$$
 P_*=\prod_{i=1}^{B-1}Q_i,\qquad Q=D_0Q_0P_* .
$$
Uniformly $Q_i=X^{w+o(1)}$, and $Q=X^{Bw+o(1)}$.
Impose $E\equiv B_0\bmod D_0$ and $E+d_i+t\equiv0\bmod P$
for each request. The latter congruence ensures the divisibility
by the prime-power formula. For each assignment these conditions
specify
$$
 E\equiv T+\mathbf r\cdot\mathbf a\pmod Q,                    \tag{3}
$$
where $\mathbf r\equiv0\bmod D_0Q_0$ and $\mathbf r\equiv\mathbf c_i
\bmod Q_i$ for $i\ge1$, with the slope lists
$$
 B=3:\quad -1,-2,\qquad
 B=4:\quad (-2,0),(0,-2),(-2,-2).
$$
Only the distinguished block requires a unit class for $u$.
This holds since $0<|t|<P$ there.

## 2. Freezing part of the prime assignments

Keep all primes assigned to block 0 free. In each of blocks
$i=1,\ldots,s$ keep a subset of requests free with
$\sum\alpha\log q=v\log X+o(\log X)$ in that block.
This is possible by taking a prefix since each summand is $O(m)$
and the full sum is $w\log X+o(\log X)$. When $v=w$ take the whole
block. Freeze all other requests, including the entire last block.

For any admissible frozen assignment let $\mathcal M$ be its set of
completions, and $M=|\mathcal M|$. Every completion uses distinct primes
over all requests. The pool lower bounds give
$$
 M\ge X^{(1-\lambda)U-o(1)}.                                \tag{4}
$$
For any fixed assignment, the product of the free primes is
$X^{U+o(1)}$. The point of freezing is that, in a given coordinate
of $\mathbf r/Q$, the denominators divide $Q_i Q_{B-1}$ with
$i$ the corresponding coordinate number. For **any two completions**
the least common multiple of these denominators is at most
$$
 X^{2w+v+o(1)}\le X^{1+o(1)}.                                \tag{5}
$$
Indeed $Q_{B-1}$ and the frozen part of $Q_i$ are shared. The same
bound holds for any integral multiples of the frequencies.

## 3. Averaging the incidence of the residue class

Take a smooth nonnegative function $\psi\le1$ supported in
$(1.45,1.55)$ of positive integral. Write
$\mathrm e(t)=\exp(2\pi i t)$, and let $\widehat\psi$ be the Fourier
transform with negative sign and this normalization. For each
completion $\omega$ define
$$
 G_\omega(\mathbf a)=
 \frac QX\sum_{E\ {\rm satisfying}\ (3)}\psi(E/X)
 =\sum_{j\in\mathbb Z}\widehat\psi(jX/Q)
       \mathrm e(jT/Q)\,\mathrm e(j\mathbf r\cdot\mathbf a/Q).
                                                               \tag{6}
$$
The equality follows by Fourier expansion of the periodized smooth
function. We claim for some $\delta>0$, uniformly in the frozen choices,
$$
 \sum_{\mathbf a\text{ in the box}}
 \left|\frac1M\sum_{\omega\in\mathcal M}G_\omega(\mathbf a)
                    -\widehat\psi(0)\right|^2
 \ll X^{s-\delta}.                                             \tag{7}
$$

Take $H=\lceil X^{\max(0,Bw-1)+\epsilon}\rceil$ with fixed
$\epsilon>0$ so small that $H/M\ll X^{-2\delta}$ for some
$\delta>0$ by (2)–(4), and $H X^{w+o(1)}=o(X^{(B-1)w})$.
The latter follows from $w<1/2$ and $B\ge3$. Truncating (6) at
$|j|\le H$ costs $O(X^{-100})$ by rapid decay. For each pair
$(\omega,j)$ with $0<|j|\le H$ put
$$
 g=\gcd(|j|,P_*),\qquad u'=j/g,\qquad l=\gcd(|u'|,Q_0).
$$
Work in dyadic ranges $g\asymp G$, $l\asymp J$.

**Number of terms.** For a fixed completion, $g,l$ divide $P_*,Q_0$
respectively and $gl\mid j$. The products have $O_c(m)$ distinct
prime factors. Hence this range contains at most
$X^{o(1)}H/(GJ)$ terms per completion.

**Multiplicity of a frequency.** Each vector
$\boldsymbol\xi=j\mathbf r/Q\bmod1$ occurs at most
$X^{o(1)}GJ$ times within the range. To prove this write the vector
with least common denominator $n$ as $\mathbf z/n$. Because the
moduli are odd and squarefree away from $D_0$ and each $\mathbf c_i$
has a coordinate equal to $-1$ or $-2$, one has
$$
 n=P_*/g,\qquad n_i=Q_i/\gcd(|j|,Q_i),\qquad n=\prod_{i\ge1} n_i.
$$
There are $X^{o(1)}$ possible partitions of the primes of $n$ into
the $n_i$. For a fixed partition, reduction at each $n_i$ gives
$$
 D_0Q_0\mathbf z\equiv u'\mathbf c_i\pmod {n_i}.
$$
Two realizations with the same partition thus satisfy
$n\mid u'_1 Q_{0,2}-u'_2 Q_{0,1}$. But the absolute value on the
right is $O(H X^{w+o(1)}/G)$, strictly less than
$n=X^{(B-1)w+o(1)}/G$ for large $X$. Consequently $u'/Q_0$ is
determined as a rational number. Choosing $l$ recovers $u'$ and
$Q_0$ from this reduced fraction. Choosing $g$ recovers $j$ and
$P_*=ng$. These two choices cost $O(GJ)$, and assigning the primes
of the now fixed products to individual requests costs at most
$(O_c(m))^{O_c(m)}=X^{o(1)}$. This proves the multiplicity claim.

**Orthogonality bound.** For distinct frequency vectors in this
family and arbitrary complex coefficients $b_{\boldsymbol\xi}$,
$$
 \sum_{\mathbf a\text{ in the box}}
 \left|\sum_{\boldsymbol\xi} b_{\boldsymbol\xi}
              \mathrm e(\boldsymbol\xi\cdot\mathbf a)\right|^2
 \le X^{s+o(1)}\sum_{\boldsymbol\xi}|b_{\boldsymbol\xi}|^2.      \tag{8}
$$
In each coordinate distinct values are separated on the circle
by at least $X^{-1-o(1)}$ by (5). For any fixed value, the sum over
distinct coordinate values of
$\min(O(X),1/\|\xi-\xi'\|)$, using the first bound at equality,
is $X^{1+o(1)}$ by spacing and the harmonic sum. Expanding the
square and bounding the geometric sums, every absolute row sum is
bounded by the product of these coordinate estimates, enlarging
to a Cartesian product. This proves (8) by
$2|b_{\boldsymbol\xi}b_{\boldsymbol\xi'}|\le
|b_{\boldsymbol\xi}|^2+|b_{\boldsymbol\xi'}|^2$.

Collect equal frequencies in the dyadic range. Since the Fourier
coefficients in (6) are bounded, the sum of squared collected
coefficients before dividing by $M$ is at most the number of terms
times the largest multiplicity, or $X^{o(1)}MH$. Apply (8),
sum over the $O((\log X)^2)$ dyadic ranges by Cauchy–Schwarz,
and divide by $M^2$. The result is at most
$X^{s+o(1)}H/M$, proving (7).

## 4. Removing exceptional centers and counting witnesses

In block 0, $u$ belongs to a single unit class modulo $Q_0$.
Apply [the uniform valuation estimate, equation (9)](../../crt-density.md#3-uniform-control-of-the-other-prime-factors)
at $Y=X/B_0$ with its parameter $K=m$. The modulus is odd and
squarefree with largest prime factor $2^{O_c(m)}=Q_0^{o(1)}$,
$\log Q_0\asymp m^2$, and $\log Y/\log Q_0\to1/w>2$.
Thus on fixing $C_0$ large enough, only $o(X/(B_0Q_0))$ centers
in the anchor progression have $v_2(\varphi(u))>C$.
The cutoff may be chosen uniformly using a fixed compact interval
around $1/w$ within $(82/55,\infty)$, since the modulus estimates
hold for every fixed $C_0$.

For fixed $E$ satisfying the anchor conditions, the number of
compatible shapes in the entire box is $O(X^s/P_*)$.
Indeed with three blocks the other congruences prescribe $a$
modulo $Q_1Q_2<X$. With four blocks first choose $a$ modulo $Q_1$,
then $b$ modulo $Q_2Q_3<X$. Here $2w<1$ is sufficient.
Hence for each completion the exceptional centers cost
$o(X^{s+1}/Q)$ pairs of shapes and centers. In the normalized sum
$G_\omega$ this is $o(X^s)$ after summing over shapes.

For each frozen assignment, retain only nonexceptional centers in
(6) and average over completions. By (7) and the preceding loss,
this average differs from $\widehat\psi(0)$ by $o(1)$ in mean
absolute value over the box, uniformly. The same holds on further
averaging over the frozen assignments with weights proportional to
their numbers of completions. Consequently, writing $\mathcal N$
for the total number of full prime assignments, for all but $o(X^s)$
shapes the total normalized weight of nonexceptional centers is
$\gg\mathcal N$. Removing the normalization gives at least
$\gg\mathcal N X/\max Q$ pairs of assignments and centers per
such shape.

The successive pool counts, the bounds $P\le q^\alpha$, and
$\sum\log_2 q=Bm^2/2+O_c(m\log m)$ give
$$
 \frac{\mathcal N X}{\max Q}
 \ge \frac{X}{D_0}\prod_{\rm requests}\frac{c_\alpha}{q\log q}
 \ge X\,2^{-Bm^2/2-O_c(m\log m)}.
$$
For a given shape and $E$, each assigned prime divides its
prescribed positive integer of size $O(X)$. The multiplicity
$(O(\log X))^{O_c(m)}$ fits in the error.

Now $v_2(\varphi(E))=m-C+v_2(\varphi(u))\in[m-C,m]$ by oddness
of $u$. Set $j_0=m-v_2(\varphi(E))$ and $e=E+j_0$.
The first label $A_m(e)$ has the single surviving term
$2^{j_0}\varphi(E)/2\equiv2^{m-1}\pmod {2^m}$. Indeed for each
label $A_m(e+d_i)$ the term indexed by $0\le j<m$ corresponds
to $t=j_0-j$, and $j\ge\max(0,-t)$, so every requested term
vanishes. The omitted shift zero occurs only in the first label.
Thus all other labels are zero. Each $e$ arises from at most
$C+1$ centers, completing (1). Intersecting with the good shapes
of Section 1 proves the theorem.
