# Independent translations and the odd half-totient positions

We compare two sites with unit signs. A failure to make their
tail difference approach an odd integer while their prefixes have
the same parity would put an arithmetic restriction on the binary
expansion of the totient sum. Section 2 shows why the locations of
the odd half-totients alone cannot rule out that restriction.

Use the notation of [the local test](chen-local-test.md#1-simultaneous-successes).
Write $S=\sum_{i\ge1}2^{-i}\varphi(i)$, $a_i=\varphi(i)/2$ for
$i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$ and
$T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$. Put
$$
    e_m=a_m\bmod 2\in\{0,1\},\qquad
    \theta=S-3/4=\sum_{m\ge3} 2^{1-m}a_m.
$$
In particular $P_{i-1}+T_i=2^{i-2}\theta$. In this note a *marker*
is an $m$ with $e_m=1$. Above four these are exactly $p^a,2p^a$
for $p$ prime, $p\equiv3\pmod4$, $a\ge1$, by multiplicativity
and the prime-power formula.

We allow **independent** translations of the two sites of any
one pair of [the interval theorem](chen-interval.md#1-statement) in
$[b_X,b_X+H_X]$, with $b_X=\lceil 2.5X\rceil$ and
$H_X=\lfloor X\exp(-c_*\ln X/\ln\ln X)\rfloor$ as there.
Both shifts are integers in $[H_X,9H_X]$. The translated sites
$i>l$ have coefficients $+1,-1$. Ask for
$$
  P_{i-1}-P_{l-1}\equiv0\pmod2,\qquad
  \operatorname{dist}(T_i-T_l,2\mathbb Z+1)\longrightarrow0      \tag{1}
$$
along unbounded integer scales. The translated sites have odd
current pairing at $\gg X/\ln X$ legal depths by
[the translated-prime bound](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace).
Their $W$ values need not agree.

## 1. A restriction for the genuine series

If (1) holds, $S$ is irrational. If (1) fails, $\theta$ has an expansion
$$
          q\theta=C+\sum_{m\ge3} r_m 2^{1-m},                 \tag{2}
$$
with fixed odd positive $q$, dyadic $C$ and bounded signed integers
$r_m$ vanishing at **every nonmarker**. In fact the first alternative
or the restriction (2) follows even with a gap bound at each
accuracy. More precisely, either for each integer $D\ge1$ we
can attain tolerance $2^{-D}$ with $i-l\le2^{D+1}$ at unbounded
scales, or (2) holds.

For rational $S$ of odd denominator part $q_0$ we have
$q_0(P_{i-1}+T_i)\in 2\mathbb Z$ at all sufficiently late sites.
The parity condition then gives $q_0(T_i-T_l)\in2\mathbb Z$,
so the distance in (1) is at least $1/q_0$. For the second
implication, every site in
$[b_X+2H_X,b_X+9H_X]$ can be obtained from either original site.
These intervals cover every sufficiently late fixed-length string,
since $b_X$ advances by at most three and $H_X$ is eventually
nondecreasing with increments at most one. The latter follows by
differentiating before taking the floor.

Write $c_t=\lfloor2^t\theta\rfloor\bmod2$ and
$s_t=(c_{t+1},\ldots,c_{t+D})$, using terminating expansions
at dyadic points. Suppose at some fixed tolerance
$2^{-D}$, $D\ge1$, the tests with the indicated gap bound never
succeed at large scales. On every sufficiently late string of
$2^{D+1}+1$ consecutive times we then have
$$
     s_t=s_u,\quad e_{t+1}=e_{u+1}=0\quad\Longrightarrow\quad c_t=c_u .
$$
Indeed the sites $t+2,u+2$ have even prefixes since
$P_{t+1}\equiv e_{t+1}\bmod 2$ and similarly at $u$.
The fractional parts of $2^t\theta,2^u\theta$ agree within
$2^{-D}$ and opposite digits $c_t,c_u$ would give success.
Thus on this string there exists a function from the $2^D$ states
to themselves sending $s_t$ to $s_{t-1}$ whenever $e_{t+1}=0$.

Put $F=2^D$ and $q=\prod_{d=1}^F(2^d-1)$. On any longer marker-free
stretch of times, meaning $e_{t+1}=0$, the same states locally
follow a backward function. In particular on **any** $2F+1$
consecutive times in such a stretch the first $F+1$ states lie
on a cycle of length $d\le F$, by $F$ backward iterations from
the last state. Consecutive windows overlap in $F$ of these cycle
states. This forces the same continuation because a cycle in a functional
graph has distinct vertices. Thus its length equals the number of
distinct states in those $F$ positions and their cyclic order
is determined, including when all $F$ are distinct. Consequently,
on a marker-free stretch $[t,t+M]$, $M\ge2F$, the states from
$t$ to $t+M-F$ follow a single periodic list of period at most $F$.
Thus $\{2^t\theta\}$ agrees through $M-F$ binary places with a
purely periodic expansion of denominator dividing $q$.

Choose a constant $M\ge2F$ with $q2^{F-M}<1/8$. Write
$Z_t=\lfloor q2^t\theta+1/2\rfloor$ and $d_t=Z_t-2Z_{t-1}$.
The integers $d_t$ have absolute value at most one by the
rounding bound $|Z_t-q2^t\theta|\le1/2$. If
$e_{t+1}=\cdots=e_{t+M+1}=0$ then the same periodic list extends
one further step to $s_{t-1}$, since the function on the **first**
window is also applied to $s_t$ itself. Thus the rounding errors
at $t-1,t$ are both $<1/8$, so $d_t=0$. Telescoping gives
$q\theta=C+\sum_{t\ge t_0}d_t2^{-t}$ for a dyadic $C$
and sufficiently large $t_0$. Allocate each nonzero term to the
first marker $m$ in $[t+1,t+M+1]$ by adding $2^{m-1-t}d_t$
to $r_m$. This proves (2), with $|r_m|<2^{M+1}$.

In particular unless (1) holds there is a bounded integer correction
on just the markers making the series for $q a_m-r_m$ dyadic.
The correction's support up to $x$ has size $O(x/\ln x)$, and the coefficients
$q a_m-r_m$ are positive eventually. The assertion does not exclude
(2) for actual totients, or assert that every expansion (2) prevents
success.

## 2. A genuine obstruction for the translation argument

The following comparison changes the totients while retaining
the dynamics, the marker positions and even a simultaneous supply
of rounded pairs. Its conclusion concerns only this modified series.

Prescribe any finite set $\mathcal P$ of primes. There is a sequence
of positive integers $\widetilde a_i\ll_{\mathcal P} i$ such that

* $\widetilde a_i\ge a_i$, with equality on a set of density one
  and at every prime power. We have $v_2(\widetilde a_i)=v_2(a_i)$
  at every index. For $f(1)=f(2)=1$,
  $f(i)=2\widetilde a_i$ otherwise, one has
  $f(tn)=\varphi(t)f(n)$ whenever $(t,n)=1$ and $t$ is supported
  on $\mathcal P$.
* The corresponding $\widetilde S$ is irrational. At **all**
  sufficiently late sites, regardless of prefix parity,
  $$
    \operatorname{dist}(\widetilde T_i-\widetilde T_l,
                          2\mathbb Z+1)\ge1/7.                 \tag{3}
  $$
* In every interval of [the interval theorem](chen-interval.md#1-statement),
  at every sufficiently large scale, there are $X^{1-o(1)}$
  disjoint pairs satisfying its conclusions for **both** sequences
  on the very same pairs. Their entering levels and rounded integers
  may differ. The sites' $a_n,a_{n+1},a_v,a_{v+1}$ and the
  current parities at all depths are unchanged.

### The binary phase

Let $E=\sum_{m\ge3}2^{1-m}e_m$. Its ones have density zero
and occur infinitely often, by the primes $3\bmod4$, so $E$ is
irrational. We shall make
$\widetilde S-3/4=\sum_{m\ge3}2^{1-m}\widetilde a_m=E+C$
for some dyadic
$C$. Then at all large $i$,
$$
 \widetilde P_{i-1}+\widetilde T_i\equiv
       e_{i-1}+\sum_{j\ge0}2^{-1-j}e_{i+j}\pmod 2 .
$$
The prefix parity cancels the marker at $i-1$.
Even the obligatory zeros at multiples of four give a positive
separation $1/15$. To see (3) it suffices to check that three
successive markers are impossible eventually. Then each successive
three-digit block is at most $110$ in binary, and every
fractional sum above lies in $[0,(3/4)/(1-1/8)]=[0,6/7]$.
The difference of two such sums has distance at least $1/7$
from every odd integer.

Indeed three markers must start at $m\equiv1\pmod4$ and require
$m=x^2$, $m+1=2y^2$ since $(m+1)/2\equiv1\pmod4$.
The equation $x^2+1=2y^2$ excludes $3\mid x$ by reduction
modulo three, so $3\mid m+2$ and hence $m+2=3^a$ for odd $a$.
Here is a short verification that $x^2+2=3^a$ forces $a\in\{1,3\}$.
The ring $\mathbb Z[\sqrt{-2}]$ is norm Euclidean by rounding both
coordinates. The conjugate factors of $x^2+2$ are coprime since a
common prime would divide $2\sqrt{-2}$. Put $z=\sqrt{-2}$. Since
$3=(1+z)(1-z)$, the $z$ coefficient of $(1+z)^a$ must be $\pm1$.
Write $a=4r+b$, $b=1$ or $3$. We have
$(1+z)^3=-5+z$ and $(1+z)^4=1+4(-2-z)$. The desired coefficient
is $1\bmod4$, excluding $-1$. For $r>0$ its difference from one has valuation
$2+v_2(r)$ because the linear term in the binomial expansion is
$4r(\pm3)$ and all terms with $j\ge2$ have valuation at least
$2j+v_2(r)-v_2(j)$ by $j\binom rj=r\binom{r-1}{j-1}$.
Thus $r=0$, which proves the assertion.

### Realizing the phase

Let $D_*$ be the product of the first two odd primes outside $\mathcal P$.
Take a fixed residue class modulo
$C_*=D_*\prod_{p\in\mathcal P}p$ divisible by $D_*$ and
coprime to every prime of $\mathcal P$. We use increasing roots
$r$ in this class. A change of size $b_r\ge0$ at $r$ is copied
as $\varphi(t)b_r$ at every $tr$ with $t$ supported on
$\mathcal P$, including $t=1$. Different roots have disjoint copies
by unique factorization, and these rules give exactly the stated
multiplicativity. No prime power is changed.

For large $r$ define
$$
 U(r)=\frac{\ln r}{\sqrt{\ln\ln r}},\qquad
 d(r)=\max(\lceil U(r)\rceil,1+v_2(a_r)),\qquad
 w(r)=\sum_t\varphi(t)2^{1-tr}\in[2^{1-r},2^{2-r}],
$$
summing over the same $t$. Start at any sufficiently large root.
Use the next root
$$
 r'=r+\begin{cases}
 C_*\lceil U(r)/C_*\rceil & d(r)=\lceil U(r)\rceil,\\
 C_* & d(r)>\lceil U(r)\rceil.
 \end{cases}
$$
Choose the dyadic constant $C$ so that the positive target
$E+C-\theta$ is below the first mesh $2^{d(r)}w(r)$. At each
root take $b_r$ to be the largest nonnegative multiple of $2^{d(r)}$
whose contribution $b_rw(r)$ does not exceed the residual target.
After this step the residual is smaller than the mesh, which tends
to zero since $2^{d(r)}\le r$ for large $r$. This realizes the
desired equality exactly. Every nonzero change has two-adic order
above that of the original coefficient, including on the copies
since $a_{tr}=\varphi(t)a_r$. Moreover
$$
                b_{r'}\le 2^{1+r'-r+d(r)} .
$$
This is $\exp(O(U(r)))$ in the first case and $O_{\mathcal P,D_*}(r)$
in the second. Thus the modified sequence has linear growth.

For details of sparsity, the elementary exponential moment
[used for the rounding obstruction](chen-local-model.md#2-preparing-genuine-edges)
gives $\sum_{n\le x}2^{v_2(\varphi(n))/4}\ll x(\ln x)^{O(1)}$.
Consequently the second case occurs on a set of density zero and
the first case has diverging spacing after each such root.
Thus there are $o(x)$ roots up to $x$. The copies also have
density zero by $\sum_t1/t<\infty$.

More quantitatively put $L=\ln X$, $B=\ln L$ and $U=L/\sqrt B$.
Apart from $O(X\exp(-cU))$ positions in $[X,4X]$ for an absolute
$c>0$, every change is of size $\exp(O(U))$ or smaller and is
divisible by $2^{\lfloor U/2\rfloor}$. Indeed discard copies with
$t>\exp(U)$, which cost $O_{\mathcal P}(Xe^{-U/2})$ since
$\sum_t1/\sqrt t<\infty$. All remaining roots and their immediate
predecessors have $U(r)=(1+o(1))U$. Roots following the second
case, even counting all remaining copies, cost $O(X\exp(-cU))$
by the moment just given and the $O_{\mathcal P}(L^{|\mathcal P|})$
choices for $t$.

### Keeping genuine pairs in every prescribed interval

Use $Q=B^2/\ln B$, $R,h$ and all fixed parameters of the
[interval theorem](chen-interval.md#1-statement). In its proof the supply
at a prescribed interval has size
$$
 \gg M=H_X\mathfrak P/L^2,\qquad
 \mathfrak P\ge\exp(-O(B^2)).
$$
In particular $L^2 X\exp(-cU)=o(M)$ since
$L/B=o(U)$. Delete all centers within $100L$ of the exceptional
changes just counted. At every remaining center $n$ we have
$$
   \widetilde P_{n-1}\equiv P_{n-1}\pmod{2^R},\qquad
   |\widetilde T_n-T_n|\le X^{o(1)} .
$$
Indeed $R=o(U)$, and the part of either tail past $100L$ is
negligible by linear growth. Also the exact values of $a_n,a_{n+1}$
are unchanged, since neither index is divisible by $D_*$.
All their odd prime divisors grow by the factor ranges of the
construction.

We may further require that $[n-\lceil4B\rceil,n+\lceil4B\rceil]$
contain no marker. For $n,n+1$ this is automatic by the number of
odd prime factors. Positions giving a higher prime power or its
double cost $O(B\sqrt X\ln X)=o(M)$ in total. For offset
$j\ne0,1$ in this range and fixed multipliers $c,d_*$, sieve on
the same progression as in
[Section 4 of the interval argument](chen-interval.md#4-the-shortened-collision-count).
It has length $\asymp H_X/(cd_*)\gg X^{.98}$. A prime or twice a
prime at $n+j$ would require avoiding the three classes
$n=0,-1,-j$ through a sufficiently small fixed power of $X$,
omitting primes dividing $6cd_*j(j-1)$. Indeed $n/c,(n+1)/d_*$
have no prime divisor below $X^{.09}$. The
[elementary upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
with three forbidden roots therefore gives
$$
   \ll B^{O(1)} H_X/(cd_*L^3)
$$
such centers, since the multipliers have bounded prime reciprocal
sum and the factors of $j(j-1)$ cost $B^{O(1)}$. This is negligible
relative to the supply $H_X/(cd_*L^2)$ even after the offset union,
so it costs $o(M)$ after summing the same reciprocal weights.

Apply the true prefix and real matching argument in
[Section 5 there](chen-interval.md#5-matching-and-visibility)
to the surviving sample. In the second exceptional estimate
replace $4B$ by $3B$, still sufficient since
$(\alpha+\beta)\ln2<2\ln2<3$. This gives $\gg M$ disjoint genuine
matches, with the stronger lower and upper margins
$$
       Xe^{-(u+w)Q-3B}<4|T_n-T_v|\le Xe^{-wQ} .
$$
The upper bound uses the actual bin of the key. Since the additive
change is $X^{o(1)}$ and the margins have size $X^{1-o(1)}$,
$\widetilde T_n-\widetilde T_v$ meets the required size bounds
in [the statement of the rounding theorem](chen-rounding.md#1-one-pair).
For its rounded condition, the individual prefixes are divisible
by $2^h$ since their valuations are $(2+o(1))B$ and $\alpha<2$.
The dyadic constant in the model phase drops out modulo $2^h$
at large sites. Its expansion in markers gives
$$
  \operatorname{dist}(\widetilde T_n,2^h\mathbb Z)
                         \le 2^{-\lceil4B\rceil-1}
$$
because markers through $n-h-1$ contribute multiples of $2^h$
and there are none from $n-h$ through $n+\lceil4B\rceil$.
The same holds at $v$, giving the desired accuracy since
$\beta<2$. The rounded integer is nonzero by the size bound.

Finally the matching prefix, exact individual valuations, drop and
return all persist by the prefix congruences and unchanged local
increments. Apply the [visibility argument](two-unit-return.md#5-pairing-and-visibility)
to each sequence in turn. It uses only the identity for prefix
plus tail, the size of the gaps, linear growth, disjointness and
the real lower bound. With intervals of length a sufficiently
large constant times $X\exp(-2c_*L/B)$, the loss is $O(Q)$ per
interval or $X^{o(1)}$ overall. Current parity is unchanged at
all positions. This proves the simultaneous assertion.

Thus the phase restriction of Section 1 is a real obstruction
even to independent translations, if one reasons only from these
local properties. Full multiplicativity remains outside the model.
