# Corrections with exactly one odd current entry

Put $a_n=\varphi(n)/2$ and
$W_K(n)=\sum_{i=1}^K2^{K-i}a_{n+i}$ on $K+3\le n\le2K+2$.
Take any fixed $\epsilon>0$. For all sufficiently large $K$,
every integer $z$ in the indicated range can be realized as
$\sum y_nW_K(n)\bmod M$ using distinct positions, signs
$y_n=\pm1$ and **exactly one** odd $a_n$ on the support.

| Number of positions | Power of two $M$ | Range of $z$ |
|---:|---:|---:|
| 12 | $\le K^2$ | $|z|\le(2.49-\epsilon)K$ |
| 9 | $\le K\exp(c(\ln K)^{1/9})$ | $|z|\le(4.5-\epsilon)K$ |

Here $c>0$ is an absolute constant. In the second row one may
instead require **all** current entries even. Both rows allow
any fixed bounded number of forbidden positions. In particular
**nine** signed positions with odd pairing cover every residue
at every large $K$ for all powers of two $M\le(9-\epsilon)K$
by applying the second row with $\epsilon/2$.

The ratio $M/K$ in the second row can go to infinity, but the
range of targets divided by $K$ stays bounded. Thus this result
alone does not hit the midpoint at unbounded ratios.

## 1. Doubling at two resolutions

For an endpoint $e$ let $n=e-K$ and write
$$
       R_e=W_K(n),\quad L_e=W_K(n-1),\qquad
                     R_e-2L_e\equiv a_e\pmod {2^K}.
$$
We need a replacement for $2L_e$ on two distinct physical
columns with **even** current entries. For each $e$ with $n-1$
allowed and $a_{n-1}$ even, consider all such replacements
with error at most $T$ modulo $M$. Call the endpoint good if
a replacement is possible after forbidding any ten further
positions. We shall only use the following two settings.

* For $M$ the largest power of two at most $K^2$, take $T=\eta K$
  for any fixed $\eta>0$.
* For $M$ the largest power of two at most
  $K\exp(c(\ln K)^{1/9})$, take $T=0$.

In both cases, for an absolute $\sigma>0$ and all sufficiently
large $K$, the number of bad endpoints is at most
$$
                    K\exp(-\sigma(\ln K)^{1/9}).              \tag{1}
$$
Here and below the starting pool may omit the stated forbidden
positions. For each bad endpoint choose ten or fewer blockers
witnessing failure. Draw edges to other bad endpoints whose left
positions belong to that list. The underlying undirected graph
has an independent set of at least a $1/21$ fraction of the
vertices since each induced subgraph has average degree at most
20. A blocker at the endpoint's own left position is harmless.

For these independent endpoints represent $L_e$ in $[0,M)$.
In the first setting bin the representatives by
$\lfloor L_e/(\eta K/2)\rfloor$, and in the second take the
representatives themselves. No bin can occur three times,
and the occupied bins admit no nonconstant three-term
progression. Either configuration would give a replacement
for the middle endpoint on the other two, avoiding its
blockers. With bin width $\eta K/2$ the rounding error in
twice the center minus the two outer labels is at most $\eta K$.

The number of possible bins is $O_\eta(K)$ or
$\le K\exp(c(\ln K)^{1/9})$, respectively.
[Bloom and Sisask, Theorem 1](https://arxiv.org/pdf/2309.02353#page=1)
bound a progression-free set in $[1,N]$ by
$N\exp(-c_0(\ln N)^{1/9})$ up to a constant. Take $c<c_0/4$,
then $\sigma$ sufficiently small. This proves (1).
At any good endpoint we can therefore realize $a_e$ to the
prescribed accuracy using $R_e$ and two negative columns.
Only $R_e$ can have an odd current entry.

## 2. Placing the odd entry

For any nonempty open subinterval $J$ of
$$
               A=(1/2,3/4)\quad\text{or}\quad B=(1,3/2)
$$
there are $\gg_J K/\ln K$ endpoints $e$ with $a_e/K\in J$
and $a_{e-K}$ odd, $a_{e-K-1}$ even. We can require $e$ to
lie a fixed proportional distance from either boundary.

Indeed put $n=dp$ with $p$ prime congruent to three modulo
four, $d=1$ or $2$, and $e=K+n$. Choose $d$ so that $e$ is
even for $A$ and odd for $B$. Restrict $p$ to a proportional
interval so that $e/(4K)$ or $e/(2K)$ respectively lies in a
compact interior subinterval of $J$. Then $a_n$ is odd,
and $a_{n-1}$ is odd for only $o(K/\ln K)$ candidates by the
[two-residue sieve](seven.md#1-prime-endpoints-with-even-current-entries)
applied to $p,dp-1$, with higher powers omitted.

It remains to keep the odd-prime factors of $e$ from moving its
normalized value out of $J$. Fix a large cutoff $Y$ and put
$P=4\prod_{3\le\ell\le Y}\ell$, with $\ell$ prime.
Take one reduced class of $p$ modulo $P$ with $p\equiv3\bmod4$
and $K+dp\ne0\bmod\ell$ for all these odd primes. At most two
classes per odd prime are excluded. The
[prime number theorem in progressions](https://kskedlaya.org/ant/chapter-11.html)
gives $\gg_J K/(\varphi(P)\ln K)$ candidates, uniformly in
the finitely many class choices. For $Y<\ell\le\sqrt K$,
requiring $\ell\mid e$ costs at most
$O(K/(\ell\varphi(P)\ln K))$ candidates by
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
in the combined class, which is either reduced or gives no
such large prime. The larger prime factors of $e$ contribute
$O(K^{-1/2})$ in reciprocal sum. Hence the mean of
$\sum_{\ell\mid e,\,\ell>Y}1/\ell$ is $O_J(1/Y)+o(1)$.
Choose $Y$ large enough for at least half the candidates
to have the product of $1-1/\ell$ over odd prime divisors
sufficiently close to one, using $\prod(1-x_i)\ge1-\sum x_i$.
This proves the assertion. The loss in (1) and any bounded
exclusions preserve the order of magnitude.

If we want $a_n$ even instead, take $e=2p$ for $A$ or $e=p$
for $B$, with $p$ prime. Then $a_e=(p-1)/2$, and the same
sieve gives both current entries even for all but $o(K/\ln K)$
candidates. In either version one can also insist that among
the chosen endpoints each integer $a_e$ occurs at most
$\exp(O(V^2\ln V))$ times, where $V=\ln\ln K$. Indeed the
[totient multiplicity bound](shifts.md#2-completing-a-ternary-adjustment)
discards only $O(K/(\ln K)^4)$ integers.

## 3. Twelve terms at quadratic precision

By reversing signs take $z\ge0$. The open intervals of
radius $0.99$ around values in $A\cup B$ cover $[0,2.49)$.
By compactness we can choose from a finite list of subintervals
$J$ in Section 2 so that
$$
                 |z/K-v|<0.99-2\eta\quad(v\in J)
$$
for some common $\eta>0$ depending only on $\epsilon$.
Take a good endpoint with odd current entry as in Section 2
and replace $2L_e$ to accuracy $\eta K$, avoiding $R_e$.
This gives a three-column sum congruent to $a_e+u$ with
$|u|\le\eta K$. The remaining integer $z-a_e-u$ has magnitude
$\le0.99K$. Use [nine even positions](even-nine.md) for it,
avoiding these three. This proves the first row.

## 4. Nine terms with the same three initial positions

In the second row we can prescribe a **list** of at most
$Q^{1/200}$ nonnegative targets up to $(4.5-\epsilon)K$, where
$Q=\exp(CV^2\ln V)$ for a sufficiently large fixed $C$.
Three of the nine positions with their signs can be held fixed
on the whole list. One of the three is the unique odd entry,
with positive sign, if odd pairing is desired. All other
positions in all solutions can be made disjoint. In particular
the same three work for the midpoints of **all** powers of two
$M'\le (9-\epsilon)K$ by taking targets $M'/2$ for $M'\ge2$
and using the result with $\epsilon/2$.

Use the exact setting in Section 1. We may decrease $\epsilon$
to be below $0.1$. Choose a fixed subinterval strictly inside
$(1.5-\epsilon/2,1.5-\epsilon/4)\subset B$ for the first
endpoint $e$ of Section 2. For any target $z$ in the list
the residual $(z-a_e)/K$ lies in a fixed compact subinterval
of $(-3,3)$. We fill this using two primes with signs.
For $f=b_1p_1$ and $g=b_2p_2$ we have
$2a_f=p_1-1$ when $b_1=1,2$ and $2a_g=q(p_2-1)$ with
$q=\varphi(b_2)$ for $b_2=1,2,3,6$. Types $3,6$ have the
respective open ranges $J_3=(2/3,1)$ and $J_6=(1/3,1/2)$
for $a_g/K$ in the limit. The ranges
$$
          B-B,\quad B-A,\quad A+J_6,\quad A+J_3,\quad
                           A+B,\quad B+B
$$
and their negatives cover $(-3,3)$. Thus we may choose the
types and signs from a fixed finite menu, with uniform positive
margins by compactness. For signs $s_1,s_2$ the prime equation is
$$
       p_1+s_1s_2 q p_2=s_1(2(z-a_e)+s_1+q s_2).
$$
The right side has parity $1+q\bmod2$. The overlap has length
$\gg_\epsilon K$ for the prime intervals, which can be trimmed
by a fixed small proportion inside the allowed window.

Apply [the second prime pair estimate](even-nine.md#1-prime-pairs-with-four-even-current-entries)
with $R=Q$. For each target and choice of types and signs,
the possible exceptional right sides discard
$O(KQ^{-1/40}\exp(O(V^2\ln V)))$ first endpoints by the
multiplicity bound. Omit zero in the ordinary difference
case as well. The union over the list still costs $o(K/\ln K)$,
on choosing $C$ large. Fix a surviving good first endpoint and
replace $2L_e$ on two even entries avoiding $R_e$. This gives
the common three positions.

For each target there are $\gg KQ^{-1/1000}$ complementary
prime pairs supplying four even current entries. The bad
endpoints in (1) cost $o(KQ^{-1/1000})$ pairs since each
prime fixes the other. Coincidence $f=g$ for different types
is impossible for large primes, and for the same type there
is at most one such pair after the zero difference was excluded.
To avoid all positions already used, one additional detail is
needed. In Section 1 allow $10+6\lceil Q^{1/200}\rceil$ blockers
instead of ten. The factor 21 in the independent set argument
then becomes $O(Q^{1/200})$ and (1) holds after decreasing
$\sigma$, since $\ln Q=o((\ln K)^{1/9})$. Use this stronger
version throughout. Excluding the earlier supports and the
prescribed positions from both right columns costs only
$O(Q^{1/200})$ pairs. Keep the two right columns and replace
the two doubles on fresh even entries in turn. This proves the
list assertion. For a single negative target reverse signs.
Reduction to smaller powers of two completes both rows.
