# An exact gain at a tie after a prescribed drop

A common factor can make the two terms involved in a tie
proportional to **the very same totient**. The ratio determines
the gain exactly, even before choosing that totient. We use a
prime progression to prescribe its valuation too. This gives
a drop and then a tie on one pair, with all intermediate steps
and a long continuation determined.

Compared with [a tie at the first later entry](tie-density.md),
the tie here comes later and the two predecessors need not be
prime. We prescribe the level at the drop in advance on the
square-root logarithmic scale. The two incoming totients are
equal and the relative real errors tend to zero throughout.

## 1. Result

Use $a_j=\varphi(j)/2$ for $j\ge3$, $P_2=0$, $P_j=2P_{j-1}+a_j$,
$s_j=\sum_{i\ge1}2^{-i}a_{j+i}$ and the notation
$$
 \Delta f_j=f_{n+j}-f_{v+j},\qquad M_j=1+v_2(\Delta P_j).
$$
Fix $\eta>0$ and put
$$
 L=\ln X,\qquad B=\lceil\ln L\rceil,\qquad
 h=\lfloor c_\eta\sqrt L\rfloor
$$
with $c_\eta>0$ sufficiently small. For some absolute $c_0>0$
prescribe any integers
$$
                h\le m\le 3h/2,\qquad 1\le G\le c_0\log_2 B .
$$
In particular any fixed positive gain is possible.

At every sufficiently large scale there are common integers
$\alpha<\beta$ of size $L^{.45+o(1)}$, with
$r=\beta-\alpha=O(B^{1/4})$, and a common integer
$M_{-1}=2h+O(B^2)$ with the following property. For each of
$\gg X/L$ depths $K\in[X,1.03X]$ there are $X^{1-\eta}$
or more disjoint pairs $n=\alpha u,v=\beta u$ in $[2.4X,2.7X]$
such that
$$
 \begin{gathered}
 \varphi(n)=\varphi(v),\qquad a_{n-1-K}\text{ odd},\qquad
 a_{v-1-K}\text{ even},\\
 M_\alpha=m,\qquad
 M_\beta=M_{\beta-1}+1+G=m+r+G,\\
 M_j=M_{j-1}+1\qquad
       (0\le j\le 2h,\quad j\notin\{\alpha,\beta\}).
 \end{gathered}                                                     \tag{1}
$$
In particular $M_\alpha<M_{\alpha-1}$, and at $\beta$ the
two summands $2\Delta P_{\beta-1}$ and $\Delta a_\beta$ have
identical valuation. Both the label and the real difference
double exactly at step zero. We also have
$$
           |\Delta s_j|\ll XB/L^{.4}\qquad(-1\le j\le 2h).          \tag{2}
$$
These are exact midpoint levels for the same two signed
positions $n-1-K,v-1-K$ at depths $K+1+j$. As in
[the construction with strict drops](two-position-drops.md),
the upper bounds for $|\Delta s_j|/2^{M_j}$ still grow with $X$.

## 2. Choosing a ratio with a prescribed gain

Choose a sufficiently large fixed $k$ for two prime hits in
[Maynard's theorem at level $1/500$](gain-scale.md#3-choosing-the-core-progression).
Take $c_0=1/(4(k+1))$. Write
$$
 h_i=1+i2^{G+1}\quad(1\le i\le k),\quad Q=\prod_{i=1}^k h_i,
 \quad U=2Q,\quad J=\operatorname{lcm}(1,\ldots,k),
 \qquad r=U2^{G+1}J.
$$
Thus $r>G$ and $r\ll_k 2^{(k+1)G}\ll_k B^{1/4}$.
We can find two primes, for indices $i<j$, among
$$
       p_l=1+(Q/h_l)t,\qquad
       t=2^r(1+2^G+2^{G+1}w),\qquad
       x\le w<2x,\quad x=\lfloor L^{.45}\rfloor .                 \tag{3}
$$
Indeed the forms are admissible since at every odd prime one
can make $t$ vanish, and at two they are odd. Their positive
intercepts are smaller than their slopes, and all slopes
are $\exp(O_k(B^{1/4}))=x^{o(1)}$. For uniformity use the
[progression estimate (2)–(3)](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at scale $x$ with its constants $H=1000k^2$, $J_0=10H$.
For a listed conductor above $\exp((\ln x)^{2/3})$ the slope
bound suffices. The possible smaller conductor is primitive
real with 2-part at most eight and exceeds every fixed power
of $\ln x$ eventually. Its gcd with each slope is at most
$8Q=(\ln x)^{O_k(1)}$. Thus the required quotient exceeds
$(\ln x)^{J_0}$. As in the linked application, the normalized
prime density exceeds $1/2$ and the summed errors satisfy
Maynard's prime hypothesis.

Put $C=J/(j-i)$ and take
$$
        \alpha=CU h_i p_i,\qquad \beta=CU h_j p_j.
$$
Their difference is $CU(h_j-h_i)=r$. Each has size
$L^{.45+o(1)}$, as do the distinct primes $p_i,p_j$.
Apart from these primes the two multipliers have identical
prime support, the primes dividing $CU$. Each $h_l$ divides
$U$, so
$$
       \varphi(\alpha)=\varphi(\beta)=\varphi(CU)Qt.                \tag{4}
$$
Impose
$$
                p_i\mid u+1,\qquad u\equiv1\pmod{p_j}.
$$
The common prime factors of $u$ with the two multipliers
coincide, proving $\varphi(n)=\varphi(v)$. If $u+1$ is
coprime to $CU$, the later terms are
$$
 \varphi(n+\alpha)=\varphi(\alpha)\varphi(u+1)\frac{p_i}{p_i-1},
 \qquad
 \varphi(v+\beta)=\varphi(\alpha)\varphi(u+1).                       \tag{5}
$$
From (3) we have
$$
 v_2(p_i-1)=r,\qquad
 v_2\left(p_i-\frac{p_i-1}{2^r}\right)=G.                          \tag{6}
$$
Indeed $Q/h_i\equiv1\bmod 2^{G+1}$,
so $(p_i-1)/2^r\equiv1+2^G\bmod 2^{G+1}$, whereas
$p_i\equiv1\bmod 2^{G+1}$. This proves (6).
Consequently if $v_2(\varphi(n+\alpha))=m$ then the two terms
in (5) have valuations $m,m+r$ and
$$
    v_2\big(2^r\varphi(n+\alpha)-\varphi(v+\beta)\big)=m+r+G.       \tag{7}
$$

## 3. A prime cofactor for the exact drop

We give the progression details since the valuation of the
uncontrolled part of a general integer would obscure $m$.

Write $p_-=p_i$ and $p_+=p_j$ for the two primes in (3).
Put $z=L^{.4}$. Use the conductor list in
[the progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
now at scale $X$, with $H=100$ and $J_0=1000$. For each
$e\in\{\alpha,\beta\}$ and each
$$
   j\in[-4h,-1]\cup[1,2h],\qquad j\ne e,
$$
choose a distinct prime $q_{ej}$ between $\exp(30h)$ and
$2\exp(30h)$, avoiding every prime factor of every listed conductor. Require
$v_2(q_{ej}-1)=6h$, except at $(\alpha,-1)$ where the requirement
is $2h$. For a required exponent $d$ use the class $1+2^d$
modulo $2^{d+1}$. The
[prime progression bound for powers of two](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
with exponent $1/3$ gives exponentially many choices in $h$,
and the exclusions cost only $L^{O(1)}$.

We impose $eu+j\equiv0\bmod q_{ej}$. These conditions never
force $u+1$ to vanish there, since $j\ne e$. No other chosen
prime is forced to divide $\alpha u-1$, since a proportional
form would require $j=-e/\alpha$ and $1<\beta/\alpha<2$.
Indeed the nonzero cross products have size $O(h\beta)$, below
every chosen prime. Other coincidences between the two sets
of shifts are harmless.

Use the modulus
$$
 W=2^{2h} p_+\prod_{2<\ell\le z}\ell\prod_{e,j'}q_{ej'},
$$
with $\ell$ prime and $p_+$ the second hit from (3).
Its logarithm is at most $400h^2+O(z+h+\ln L)$, so choose
$c_\eta$ small enough that $W\le X^{\min(.001,\eta/4)}$.
Any listed conductor dividing $W$ divides its part outside
the $q_{ej'}$, of logarithm $O(h+z)$. Thus only the possible
small primitive real conductor $d_*$ can divide it. If it does,
it has an odd prime factor $\ell_*$ through $z$, since otherwise
$d_*\le 8p_+$ contradicts its growth beyond every power of $L$.

Write
$$
                  u+1=p_- F P           \tag{8}
$$
where $P$ will be prime. Put $T=\lceil C_1 B\rceil$ for a
sufficiently large fixed $C_1$. Take $F\equiv p_-^{-1}\bmod 2^T$.
Take $F$ congruent to one at $p_-,p_+$, all odd prime factors
of $\alpha+1$, and all odd primes through $z$, except possibly
$\ell_*$, where a different unit class is allowed.
Require $u\equiv0$ at all odd primes through $z$ and
$u\equiv1$ at $p_+$. These conditions and the assigned primes
specify reduced classes of $P$ at every odd prime of $W$
provided $F$ is coprime to $W$. If $d_*\mid W$, choose a unit
residue for $F$ at $\ell_*$ making the character of $P$ at
$d_*$ equal to $-1$, anticipating $P\equiv1\bmod8$.
Indeed $P\equiv(p_- F)^{-1}$ at that prime and the local
component is quadratic and nonprincipal. This changes no other
component of the character.

We may take $F\le\exp(O(z))$ with $O(B)$ distinct prime divisors.
For clarity, let $V$ be $2^T$ times the product of the distinct
odd primes where $F$ was prescribed. In the class modulo $V$
take the $V$ representatives in $(V^2,2V^2]$. For primes
$\ell\le V$ not dividing $V$ the proportion of hits is at most
$2/\ell$, and there are at most two prime factors above $V$
per representative. Mertens' estimate gives the assertion
by averaging. In particular $F$ is smaller than all the assigned
primes, and $\log_2 F=o(h)$.

Set
$$
       d=m-v_2(\varphi(\alpha))-v_2(\varphi(F)),\qquad
                  P\equiv1+2^d\pmod{2^{2h}} .
$$
We have $T\le d<2h$ since $\ln\alpha=O(B)$ and $\ln F=o(h)$.
Then $2^T\mid u$, $u+1$ is coprime to $CU$ and
$v_2(\varphi(n+\alpha))=m$ by (5), (8) and $v_2(p_--1)=r$.
The cofactor $F$ used to control the character has thus
introduced no uncertainty in the valuation.

Take $Y=X/(\alpha p_- F)=X^{1-o(1)}$ and
$2.48Y\le P\le2.52Y$. This keeps both centers in the required
interval. The number of primes in the chosen class is
$$
                       \gg Y/(\varphi(W)L).                         \tag{9}
$$
Indeed use [the primitive twist estimate (4)](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with the exceptional zero treated as in
[the exceptional sign calculation](avoidance-transfer.md#2-the-progression-and-the-exceptional-sign).
The proof of that estimate applies at these fixed proportional
endpoints in the variable $P/Y$. The smooth cutoff has the
same derivative bounds, and $Y\ge X^{.99}$ gives the same
strip sum. All primitive conductors dividing $W$ are below
$X^{.01}$. Outside the list the sum of absolute prime errors
is $O(YL^{-J_0/2})$. The same bound includes the possible
small listed conductor after separating its sole zero in
the listed box. Its term adds the positive integral of
$t^{\beta_*-1}/\ln t$ over the interval, since the class
has character $-1$. Orthogonality now proves (9), as the
principal integral is $\asymp Y/L$.

## 4. Other prime factors and the resulting levels

Before restricting to the primes $P$, there are
$x\asymp Y/W\ge X^{.99}$ integers in the progression. For each
$A=eu+j'$ needed above, including $j'=e$, the slope in the
progression parameter is $e p_- F W$. Outside a set of
$o(x/L)$ parameters, all these integers have only $O(B)$
distinct prime factors outside their respective slopes. Include
also the positive offsets up to $3h$. Indeed if there are
at least $4d_0$ factors, $d_0=\lceil C_2B\rceil$, the smallest
$d_0$ have product at most $(3X)^{1/4}$. Each such product
requires one residue class. As in
[the residual estimate](two-position-drops.md#4-the-uncontrolled-factors-cost-few-bits)
the exceptional proportion per argument is at most
$$
        2\left(\sum_{p\le3X}1/p\right)^{d_0}/d_0!\le L^{-5}
$$
for large enough $C_2$. This suffices even after summing over
all $O(h)$ arguments.

Only for $A=\alpha u-1$ do we need to bound the valuations
of the other factors. Its gcd with its slope is exactly
$g=q_{\alpha,-1}$. Indeed the small primes divide $u$,
the factors of $F$ cannot divide $\alpha+1$, and $p_+$ is
excluded since $A\equiv-r-1\not\equiv0\bmod p_+$. The prime
$p_-$ divides $\alpha$, the other assigned primes were excluded
above, and $g$ occurs only once in the slope.

Consider a prime $p$ outside this slope with $2^T\mid p-1$.
For $p\le\sqrt X$ the proportion of parameters lost to all
such primes is at most $2\sum_{1\le s\le\sqrt X}(1+2^Ts)^{-1}
\ll L2^{-T}$. For $p>\sqrt X$ write $A=gps$, with
$s\le 3\sqrt X$. Since $2^T\mid u$ and $g\equiv1\bmod 2^T$,
we have $s\equiv-1\bmod 2^T$. The progression for $A/g$ has
slope coprime to $s$ because the original gcd was $g$. Thus
for each such $s$ there are at most $x/s+1$ parameters.
The first possible $s$ is $2^T-1$, so the total is
$O(xL2^{-T}+\sqrt X)=o(x/L)$ for our choice of $C_1$.
Together with the distinct-factor bound this proves
$v_2(\varphi(n-1))=2h+O(B^2)$ on the remaining parameters.
The losses are negligible compared with (9).

All the other assigned arguments have half-totients divisible
by $2^{6h-1}$. In $\Delta P_{-1}$ the terms before offset
$-4h$ also vanish modulo $2^{4h}$ by their weights. Thus
$M_{-1}=2h+O(B^2)$, and the recurrence
$\Delta P_j=2\Delta P_{j-1}+\Delta a_j$ gives (1) up to
the drop. At $\alpha$ the entering valuation is $m-1$,
so this gives the prescribed level. By the time $\beta$ is
reached, the two terms of (7) account for $2\Delta P_\beta$
modulo $2^{m+r+G+1}$. Indeed all earlier levels before the
drop already exceed $m+r+G$ and all other entering terms
vanish to the required precision. Equation (7) gives the exact
gain. For the continuation every required level is below
$6h-1$, so each later step increases it by one.

Every prime through $z$ divides $u$. For $1\le j'\le 3h$
the primes through $z$ dividing $\alpha u+j'$ and
$\beta u+j'$ are therefore identical. The slope factors above
$z$ contribute only $O(B)$ distinct primes per argument.
Indeed $F$ has this property by construction, the two multipliers
have size $L^{O(1)}$, and at most one assigned prime per side
can hit a given argument since the cross products are smaller
than the primes. Apply the distinct-factor estimate above also
to the extra $h$ offsets. Thus the corresponding Euler products
differ by $O(B/z)$. As $|v-n|\ll Xr/\alpha=o(XB/z)$, summing
with the real weights and truncating at offset $3h$ proves (2)
for $j\ge0$, and exact doubling gives it at $-1$.

Pigeonhole the common $M_{-1}$ at a cost $O(B^2)$. Every
center occurs in at most two pairs, so greedy matching loses
only a constant factor. There are still $X^{1-\eta/4-o(1)}$
or more disjoint pairs by (9) and the choice of $W$. Each has
$\gg X/L$ depths with the required parity by
[the translated prime sieve](pair-split.md#4-obtaining-the-odd-pairing).
Counting incidences gives the stated number of common depths
and pairs. The positions are legal throughout the run and
the finite weighted columns agree with the prefixes at all
the indicated levels since $M_j=O(h)=o(K)$.
