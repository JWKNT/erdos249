# Three positions at almost every depth and four at separated scales

Use the [four-position notation](four-growth.md). In each sum all
positions are distinct. The first is a prime $3\bmod4$, with positive
sign. At every other position the current entry $a_n=\varphi(n)/2$
is even. Write $D_3^+(K,M)$ for the number of residues with signs
$+,+,-$, and $D_4(K,M)$ for signs $+,+,-,-$. Put
$$
 L=\ln X,\qquad B=\ln L,\qquad J(X)=(\ln B)^2,\qquad
 C_*=0.8178146464008\ldots .
$$

**Three positions, unconditionally.** For all but $o(X)$ integers
$K\in[X,1.05X]$, simultaneously for dyadic $4K\le M\le 2^K$,
$$
        D_3^+(K,M)\ge
         \frac{K}{\ln K}\exp\big((C_*+o(1))J(K)\big).         \tag{1}
$$
In particular this holds at a set of depths of natural density one.
The bound exceeds $K/\ln K$ by more than every fixed power of
$\ln\ln K$. It is still $o(K)$.

**Four positions, conditionally.** If $S=\sum_{n\ge1}2^{-n}\varphi(n)$
is irrational, fix $0\le\gamma<C_*$ and use
$$
  h(X)=\left\lfloor\frac{\log_2 X}2 e^{-\gamma J(X)}\right\rfloor,
  \qquad m(X)=\lfloor\log_2 X\rfloor+h(X).
$$
At unbounded integer scales $X$, for **all but $o(X)$** integers
$K\in[X,1.05X]$, simultaneously for dyadic $2^{m(K)}\le M\le2^K$,
$$
        D_4(K,M)\ge
             K\exp\big((C_*-\gamma+o(1))J(K)\big).           \tag{2}
$$
This strengthens the [earlier frequency bound](four-growth.md).
In particular at quadratic precision take $\gamma=0$. Rationality
would imply $D_4(K,M)=O_S(K)$ for every such modulus.

The point is to choose endpoints with distinct normalized totients
that also supply many primes upon translation. We arrange the
three-term identities **before** choosing the depth. Limiting the
number of identities assigned to each center keeps the primes from
all contributing to the same few outputs.

## 1. Small multipliers with distinct totients

Put $Q=L^{100}$ and $Y=\exp(L^{1/10})$. There is a set $\mathcal D$
of integers $m\le Y$ with no prime factor $\le Q$, with distinct
$\varphi(m)$ and
$$
                V=\sum_{m\in\mathcal D}\frac1m
                    \ge \exp\big((C_*+o(1))J(X)\big).       \tag{3}
$$
In fact take one preimage $u$ for each distinct totient $v$ between
$Y^{1/2}$ and $Y^{2/3}$. As in
[the localized count](eight-split.md#3-the-number-of-available-corrections)
we have $u\ll Bv$ and $u\le Y$ eventually. For a sufficiently large fixed
$A$, in each full interval $(T,AT]$ in this range the number of
distinct values is
$$
          \ge \frac T{\ln T}\exp\big((C_*+o(1))J(X)\big).
$$
The upper and lower constants in
[Ford's Theorem 1](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=2)
give the lower bound on each such interval, since the ratio
of its main expressions at $AT$ and $T$ tends to $A$.
Also $\ln\ln\ln T=\ln B+O(1)$ uniformly.
Summing over $\asymp\ln Y$ disjoint intervals proves the bound
in (3) for the sum of $1/u$, absorbing the factor $O(B)$.

Write each $u=dm$ with $d$ supported on primes $\le Q$ and $m$
free of them. For each value of $\varphi(m)$ keep the **smallest**
such $m$. For a given $d$ the original $\varphi(m)$ are distinct,
since $\varphi(u)=\varphi(d)\varphi(m)$. The sum of $1/u$ is
therefore at most
$$
          V\prod_{\ell\le Q,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}
             \ll VB
$$
by Mertens' estimate. This gives (3).

## 2. A family for each residue class of depths

Fix $c\in\{0,1,2,3\}$ and take $b=4,1,2,1$ respectively.
Use the family
$$
 \mathcal F=\{f=bmp\in I=[2.4X,2.7X]:
                 m\in\mathcal D,\ p\text{ prime},\ f\equiv c\bmod4\}.
$$
The factorization is unique since $p>X^{.9}$. For $b=1$ there is
one required odd prime class modulo four and for $b=2,4$ both
are allowed. Write $\rho=1/2$ in the first case, $\rho=1$ in
the others, and $W=\rho V/b$. The prime number theorem for these
classes gives
$$
              P=|\mathcal F|\sim W|I|/L .
$$
After removing $o(P)$ endpoints all $a_f$ are distinct.

Indeed $2a_f=\varphi(b)\varphi(m)(p-1)$. Unequal endpoints with
the same value must have $A=\varphi(m)\ne D=\varphi(m')$.
Put $g=(A,D)$. Then
$$
                 p=1+(D/g)t,\qquad p'=1+(A/g)t,\qquad
                 0<t\ll Xg/(AD).
$$
For fixed $A,D$ the [two-form upper sieve](four-count.md#3-uniform-difference-bound)
bounds this count by $O(Xg B^2/(AD L^2))$. The enlarged parameter
interval has length $\gg X/Y^2$, and the odd primes dividing
$AD(A-D)$ cost at most $O(B^2)$ in the sieve product.
As $A,D$ run without repetitions,
$$
 \sum_{A,D}\frac{(A,D)}{AD}
 \le\sum_{j\le Y}\frac1j
        \left(\sum_{r\le Y/j}\frac1r\right)^2
 \ll (\ln Y)^3 .
$$
The total is $O(XB^2/L^{1.7})=o(P)$. Denote the remaining
family by $\mathcal E$.

## 3. Prime translates at almost every depth

Mark $f$ at depth $K\equiv c\bmod4$ if $f-K-1$ is prime.
It is automatically $3\bmod4$. We claim that at all but $o(X)$
such depths in $[X,1.05X]$ there are $\gg P/L$ marks.
It suffices to prove this for $\mathcal F$. Any $o(P)$ deletions
fixed in advance lose $o(P/L)$ marks on average over these depths,
since each deleted point has mark probability $O(1/L)$.

Here are details of the mean square estimate. Use $e(t)=e^{2\pi it}$,
$J_0=[1.3X,1.8X]$ and
$$
 F(\alpha)=\sum_{f=bmp\in\mathcal F}(\ln p)e(f\alpha),\qquad
 T(\alpha)=\sum_{p'\in J_0\ {\rm prime}}(\ln p')e(p'\alpha).
$$
The Fourier coefficient of $F\overline T$ at $s=K+1$ counts the
marks with both logarithmic weights. Put $U_H(t)=\int_H e(ut)\,du$.
On the disjoint arcs $\alpha=a/q+t$ with $(a,q)=1$, $q\le Q$,
$|t|\le Q/X$, we have
$$
 \begin{aligned}
   T(\alpha)&=\frac{\mu(q)}{\varphi(q)}U_{J_0}(t)
                                    +O(XQ^{-10}),\\
   F(\alpha)&=W\,\xi_c(q)\frac{\mu(q)}{\varphi(q)} U_I(t)
                                    +O(WXQ^{-10})
                           \qquad(q\ \text{squarefree}),
 \end{aligned}
$$
where $\xi_c(q)=1$ for odd $q$, and $(-1)^{c-1}$ for even $q$.
Only the trivial bound $|F|\ll WX$ is needed for the other $q$.

For the second expansion fix $m$. Use
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
on the prime variable $p$ modulo $[4,q]$, the least common multiple,
and partial summation, as in the
[prime difference estimate](bootstrap.md#32-major-and-minor-arcs).
The prime scale is $\asymp X/(bm)>X^{.9}$, the number of classes
is $\le4Q$ and the variation cost is $O(Q)$, so arbitrary fixed
logarithmic savings are available after summing with scale
$X/(bm)$. On the odd part of $q$, multiplication by $bm$ permutes
the units since $m$ has no prime factor $\le Q$. On the factor two
the sign is $(-1)^c$ in place of $-1$. The fixed class constraint
modulo four contributes $\rho$, independently of the odd part.
The change of variable to $bmp$ gives the factor $1/(bm)$.
This proves the expansion after summation. The first expansion
is the usual prime estimate without the multiplier.

On the complement of these arcs
[Vaughan's estimate as used here](shifts.md#32-mean-square-errors)
gives $\sup|T|\ll XQ^{-1/2}L^4$. Since
$\int_0^1|F|^2\ll PL^2\ll WXL$, the squared $L^2$ error in
replacing $F\overline T$ by the product of the displayed main
terms on the arcs and zero elsewhere is
$$
             \ll W X^3 Q^{-1}L^9+W^2 X^3 Q^{-17}.
$$
For the second term use the total arc length $O(Q^3/X)$.
By Bessel's inequality, outside $o(X)$ integers $s$ the error in
the coefficient is $O(WX/L)$.

Extending the integrals of $U_I\overline{U_{J_0}}$ to the real
line costs $O(WXQ^{-1}\ln^2(2Q))$, by decay and
$\sum_{q\le Q}1/\varphi(q)\ll\ln^2(2Q)$. The overlap length
$|I\cap(J_0+s)|$ is $|I|$ in the indicated range. As in the
[singular series estimate](shifts.md#33-recovering-the-counts),
the coefficient is therefore
$$
     W|I|\sum_{q\le Q}
            \frac{\mu(q)^2\xi_c(q)c_q(s)}{\varphi(q)^2}
                   + O(WX/L),
 \qquad c_q(s)=\sum_{a\bmod q}^{*} e(as/q).
$$
The star denotes units. The absolute tail of the series past $Q$
has sum $O(XQ^{-1+o(1)})$ over $1\le s\le 2X$ by
$|c_q(s)|\le(q,s)$ for squarefree $q$ and summation over divisors.
For $s=K+1$ the factor at two of the completed series is two
because $\xi_c(2)(-1)^s=1$. The odd part is bounded below by
$\prod_{\ell>2,\ \ell\ {\rm prime}}(1-(\ell-1)^{-2})>0$.
Thus the coefficient is $\gg WX$ outside $o(X)$ exceptions.
Removing the logarithmic weights proves the claim.

## 4. Assigning triples and limiting repetitions

Fix a single dyadic $M_0$ with $3X<M_0\le 2^X$ and let
$A_i=\sum_{j=0}^{\log_2 M_0-1}2^j a_{i-j}\bmod M_0$ for the
endpoints used below. These give the same residues at all depths
$K$ in the depth interval, on positions $i-K$. For $f\in\mathcal E$
write $L_f=A_{f-1}$ and $R_f=A_f$. Then
$$
                    R_f-2L_f=a_f\bmod M_0.
$$
We allow any further $o(P)$ deletions fixed before sampling $K$.
Suppose $D=\{L_f:f\in\mathcal E\}$ satisfies
$$
                |D-D|\le X\exp(\sigma L^{1/9})               \tag{4}
$$
for a sufficiently small absolute $\sigma>0$.

Let $t=\lceil L\rceil$, $u=\lceil t B\rceil$. Choose a maximal
list of triples $(f,e,g)$ of distinct members of $\mathcal E$
with $L_f+L_g=2L_e$, subject to the following conditions.

* Each $f$ is first at most $t$ times, with distinct centers $e$.
* Each $e$ is center at most $u$ times.

The third entry $g$ may be reused. All but $o(P)$ first entries
receive $t$ triples. Indeed at most $Pt/u\le P/B$ centers reach
capacity. If more than $2P/B$ first entries were deficient, take
those that are also unsaturated as centers. Among these vertices
join each to its already used centers in the set. Every induced
subgraph has average degree at most $2t$, so an independent
subset of size $\gg P/(Bt)$ exists. No three distinct indices
in it can satisfy the label progression, by maximality.

On this subset each label occurs at most twice. The distinct
labels thus give a set $D'$ of size $\gg X/L^3$ without a
nontrivial three-term progression, contrary to (4) by
[the doubled-label argument](six-count.md#1-removing-a-doubled-label-in-a-group-of-arbitrary-dyadic-order).
Indeed it embeds $D'$ into an interval of length
$O((|D'-D'|/|D'|)^4 |D'|)$ with the image progression-free.
The [Bloom–Sisask bound](https://arxiv.org/pdf/2309.02353#page=1)
contradicts the resulting density when $\sigma$ is small.

For all but $o(X)$ of the depths in our class, the number of
triples with marked first entry is $\gg tP/L\gg P$ by Section 3,
since the deficient entries are a fixed exceptional set. We need
$a_{e-K}$ and $a_{g-1-K}$ even. The first holds automatically
because $4\mid e-K$ and $e-K>4$. The second can fail only at
an odd prime power since $g-1-K\equiv3\bmod4$. The
[prime-pair bound](seven.md#1-prime-endpoints-with-even-current-entries)
gives probability $O(B^2/L^2)$ that both $f-1-K$ and $g-1-K$
are prime when $K$ is uniform in our class. They have nonzero
difference. Higher powers cost $O(X^{-1/2}L)$. The expected number
of lost triples is $O(Pt B^2/L^2)=o(P)$. Thus $\gg P$ survive
at all but $o(X)$ depths.

Write $Z_e$ for the number surviving at each center and $d_e$
for its number of assigned triples. Their first entries are distinct,
so the same prime-pair estimate gives
$$
 \mathbb E\sum_e Z_e^2
     \ll \sum_e\left(\frac{d_e}L+\frac{B^2d_e^2}{L^2}\right)
     \ll PB^3
$$
by $d_e\le u$ and $\sum d_e\le Pt$. Outside $o(X)$ exceptions
this sum of squares is at most $PB^4$. By Cauchy–Schwarz at
least $\gg P/B^4$ distinct centers now give
$$
              L_f+L_g-R_e=-a_e \pmod{M_0}.                  \tag{5}
$$
Their residues are distinct since $0<a_e<2X$ and we removed
collisions in Section 2. The positions $f-1-K,g-1-K,e-K$
are distinct because $f\ne g$ and all three endpoints are in the
same class modulo four before the shifts by one. Only the first
position has odd current entry.

## 5. Applying the construction

For (1) use $M_0$ the smallest power of two strictly above $3X$.
Then (4) holds trivially, so (5) and (3) prove the bound for
each of the four depth classes. Distinctness persists for all
$M\ge4K$ in the dyadic range since $M$ is a multiple of $M_0$.
A geometric covering of the positive integers by these intervals
gives the density-one assertion.

For (2) take $M_0=2^{m(X)}$. By
[the separated interval argument](four-growth.md#1-a-separated-interval)
at unbounded $X$ there is a block of $H=\lfloor h(X)/2\rfloor$
consecutive endpoints beginning at $\lfloor2.2X\rfloor$ with
pairwise circular label distances $>10X$ modulo $M_0$.
For all but $o(X)$ depths at least half the block has even
current entries, since the chance of an odd entry at any fixed
endpoint is $O(1/L)$.

Consider the set of **all** even current labels in the window
at each depth in the interval. If its difference set exceeds
the threshold in (4) at every such depth, adjoin a fixed positive
prime $3\bmod4$ and one fixed negative even position to the even
differences at each depth, deleting the fixed even position from
the difference pool first and dropping zero. This costs at most
$2K+1$ differences, so (2) follows.

Otherwise fix one depth $K_0$ where the difference set is at most
the threshold. For each $c$ delete from $\mathcal E$ the endpoints
$f$ with $a_{f-1-K_0}$ odd. This costs $O(X/L)=o(P)$ points by (3)
and the elementary classification of odd current entries. Now
$D$ is a subset of the even labels at $K_0$, so (4) holds.
We may subtract any one of the separated even labels at the
sampled depth in (5). The endpoint ranges are disjoint, and
separation gives $\gg HP/B^4$ distinct residues as required.
In both cases $m(K)\ge m(X)$ for large $X$, and lifting preserves
distinctness.
