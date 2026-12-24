# A strict test using only individually visible two-position returns

We give a working proof that one can combine whole **two-position
returns**, each visible and strict, to get a strict drop with
vanishing normalized error for the full prefixes. The remaining
question is whether the combined return is visible. We give a
test equivalent to irrationality in which **every summand**
is itself a two-position return of small absolute error relative
to the scale.

Write $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$, and put
$$
 \kappa=10^{-4},\qquad U=\exp(\kappa Q),\qquad
 R_0=\lfloor2B-B^{4/5}\rfloor,\qquad
 M=2^{\lceil\log_2(XL^{1.1})\rceil},\qquad D=\lfloor .9X\rfloor .
$$
For $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$ for $n\ge3$,
use linear sums of the following columns on signed rows.
$$
 W_i=2a_i+a_{i+1},\quad A_i=a_i,\quad P([i])=P_{i-1},\quad
 T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}.
$$
For $W(y)=0$ the three prefixes are $P,2P+A,4P$ and the
three errors are $T,2T-A,4T$. Write $m(y)=1+v_2(P(y))$.

## 1. Result

At every sufficiently large integer $X$ there is a nonempty
signed sum $y=\sum_e\pm e$ on at most $\lceil L^{1.05}\rceil$
disjoint edges $e=[n]-[v]$, $2.4X\le v<n\le2.7X$, satisfying
$$
 \begin{gathered}
 W(e)=0,\quad R_0<m(e)\le D,\quad
           1+v_2(A(e))<R_0-B/3,\qquad
      X/(LU)<|T(e)|\le X/U,\\
             M\mid P(y),\qquad 0<|A(y)|< M .
 \end{gathered}                                                     \tag{1}
$$
In fact $|A(y)|\le 4XL^{1.05}$, so the strict drop is at
least $.05\log_2 L-O(1)$ levels. Both normalized endpoint
errors have magnitude
$$
                |T(y)|/2^{m(y)}\ll L^{-.05}/U=o(1).
$$
Every nonempty signed subset of the chosen edges has odd
current pairing at $\gg X/L^2$ legal depths $K\in[X,1.03X]$,
which may depend on the subset. At the three successive depths
each site $i$ uses the same position $i-1-K$.

For $S=\sum_{n\ge1}2^{-n}\varphi(n)$, **irrationality is equivalent**
to the additional condition $m(y)\le D$ at unbounded scales.
If $S$ is irrational, this holds at unbounded scales for every
choice in (1) simultaneously. Use the
[visibility argument for comparing returns](comparing-returns.md#3-visibility-and-the-interior-dichotomy).
Indeed for $b=\lceil2.4X\rceil$ the integer
$j=|\sum y_i2^{i-b}|$ lies in $[1,2^{.4X}]$ by binary uniqueness
and distinct sites. The identity
$$
            P(y)+T(y)=2^{b-2}(S-3/4)\sum_i y_i2^{i-b}
$$
makes the same determinant proof apply since
$|T(y)|=O(XL^{1.05})$. Conversely for rational $S$ with odd
denominator part $q$, (1) implies $qT(y)\in M\mathbb Z$ and
$|qT(y)|<M$ eventually. Then $T(y)=0$ and $2^D\mid P(y)$.

The comparison with [two edges](chen-edges.md) is that there
we obtain visibility and a growing upper bound, whereas here
the combined error tends to zero. Relative to the
[six-site test](six-strict.md), the extra restriction here is
that the individual edges must already match $W$ and exhibit
the strict pattern. The [fixed-support refinement](chen-bounded-sums.md) gives a
bounded number of edges with a weaker error estimate.

## 2. Why the middle increment survives

We first give the argument assuming an estimate for edge
increments. Sections 3–7 prove this estimate. For each large
$X$ there is a probability distribution on edges satisfying
the first line of (1), with incidence probability $O(X^{-.2})$
at every site. Write
$$
   f(\alpha)=\mathbb E_e \exp(2\pi i\alpha A(e)).
$$
We claim that on the unit circle, with Lebesgue measure,
$$
 \left|\{\alpha:\Re f(\alpha)>1-L^{-.01}\}\right|
                         \ll L^{.15}/X .                         \tag{2}
$$

Take $J=\lceil L^{1.05}\rceil$ independent draws and, given
them, choose an independent uniform subset of these $J$ slots.
For the resulting sum of increments let $p_a$ be the conditional
probability of integer value $a$. By orthogonality and independence,
$$
 \mathbb E\sum_a p_a^2
  =\int_0^1\left(\frac{1+\Re f(\alpha)}2\right)^J d\alpha
  \ll L^{.15}/X+\exp(-L^{1.04}/2)\ll L^{.15}/X .
$$
By Markov's inequality and the
[parity selection lemma](parity-packing.md#2-selecting-edges)
some disjoint sample has all the claimed odd pairings and
$\sum p_a^2\ll L^{.15}/X$. Its subset sums therefore give
$\gg X/L^{.15}$ distinct increments. Its prefix
sums modulo $M$ have at most
$$
                    M/2^{R_0}=X L^{1.1-2\ln2+o(1)}
                                =o(X/L^{.15})
$$
possible values. Two subsets have the same low prefix with
different increments. Subtract and cancel the common edges.
The result is (1), with unit signs throughout.

## 3. Two supplies with coprime odd factors

We use the [short-gap construction](chen-short.md#1-a-larger-pool-of-primes)
with unweighted predecessors, making the changes detailed here.
Let
$$
  s=\lfloor B/8\rfloor,\quad N=\lfloor s^2/(20\ln s)\rfloor,
  \qquad \epsilon=10^{-4}.
$$
Choose **two disjoint** sets of $N$ primes each from
$[s^2/8,s^2/2]$, possible by the prime number theorem.
For either set write $G_o$ for its product, $G=2^sG_o$.
The two values of $G$ have gcd exactly $2^s$.

Allocate the $N$ primes to $s$ ordered boxes, giving products
$u_i$ of size $\le e^{6s}$. At least $(1-o(1))s^N$ assignments
work. Indeed the probability that a box gets more than $2N/s$
primes is $\le e^{-N/(3s)}$, and
$(2N/s)\ln(s^2)\le6s$. Use the slot primes
$1+2u_i v\in[R,R^2]$ of that construction with $R=X^{\epsilon_0/s}$
and all prime factors of $v$ above $L^{100}$. As there,
$c$ and $d_1$ are products from two independent allocations
with the coprimality deletions imposed. Put
$$
        d=2\ell d_1,\qquad
        L^\epsilon<\ell<2L^\epsilon,\quad
        \ell\equiv3\pmod4\quad(\ell\text{ prime}).
$$
Exclude the exceptional prime of the Chen estimate from $\ell$.
The point of this extra factor is to give a lower bound for
the slope of an increment along a matching line.

Write $\mathfrak P=\sum 1/(cd)$ over these choices. The reciprocal
mass for a single $\ell$ is at most $L^{-\epsilon+o(1)}\mathfrak P$,
since all other choices can be made independently of $\ell$
and the reciprocal sum over $\ell$ is $\asymp 1/B$.
By the [slot count](chen-short.md#1-a-larger-pool-of-primes),
$\mathfrak P\ge\exp(-O(B^2))$ and
$$
 \ln(G\mathfrak P/L^2)
      \ge 2N\ln s-\ln G_o-O(s\ln B+B)
      \ge N\ln 2-o(Q)=(\ln2/1280+o(1))Q .                    \tag{3}
$$
The factor $(s!)^2$ for permutations is included in the error.
The same proof works for this $s$ since the slot estimates use
$s=O(B)$ and the unweighted predecessor estimate needs no
relation between $s$ and $R_0$.

Use primes $z_h\in[X^{\epsilon_h},X^{2\epsilon_h}]$, $1\le h\le3$,
with the usual fixed hierarchy
$0<\epsilon_0\ll\epsilon_1\ll\epsilon_2\ll\epsilon_3$
and the exclusions in
[the large multiplier argument](chen-short.md#2-large-primes-in-the-chen-multipliers).
The sample has $\gg M_0=X\mathfrak P/L^2$ centers with
$$
 n=cp,\quad n+1=dz_1z_2z_3w,\quad
       2^{R_0}\mid P_{n-1},\qquad a_n=(G/2)C(p-1),
              \quad C=\varphi(c)/G.
$$
Here $p$ is prime and $w$ is either prime or the product of two
distinct primes above $X^{.09}$ with the smaller $\le X^{1/2-\delta}$
for a fixed $\delta>0$. Keep the type of larger supply and trim
to $\asymp M_0$ centers. The representations are unique by
the separate prime ranges. In applying the cited proof, the
extra prime in $d$ costs $O(1/\ell)$ in the excluded reciprocal
mass for each $z_h$. It is below the large conductor cutoff and
outside the predecessor marking range. The extra slope factor
$L^{O(1)}$ fits in the same fixed exponent margins.
The small-prime restrictions still give
$(c,d)=(C,c)=(C,\varphi(d)/G)=1$ and $(d,\varphi(d)/G)=2$.
In fact the only new residual is $\ell-1$, with prime factors
below $L^{100}$ and exactly one factor two. The other odd primes
in $d$ exceed it. We detail its effect on the lines below.

## 4. Matching lines with a nonnegligible slope

Take pairs with $W_n=W_v$. Use the
[common step calculation](chen-variable.md#2-a-uniform-collision-bound).
If $w$ is prime put $j=2,t=z_3,q=w$. Otherwise put
$j=3,w=tq,t<q$. In this section $q$ denotes a prime. Set
$$
 \begin{aligned}
 Z_*&=\prod_{h\le j}z_h,\quad u=dZ_*,\quad
 b=(\varphi(d)/G)\prod_{h\le j}(z_h-1),\\
 U_0&=Cu,\quad V_0=cb,\quad H=(2U_0+V_0)t-V_0 .
 \end{aligned}
$$
Use primes on the symbols for the other representation. Now
$(U_0,V_0)=2$, $v_2(U_0)=1$, $v_2(V_0)=3j+1$,
$4\Vert H$. Thus the odd coprimality and exact valuation of
$H$ in the linked proof are unchanged. On fixing both tuples
through $t,t'$, the common $2W/G$ runs on a progression of
step $HH'/g$ with $g=(H,H')$. The increment
$D_e=2A(e)/G=C(p-1)-C'(p'-1)$ has integer step $E_*/g$ where
$$
   E_*= U_0 V'_0 t(t'-1)-U'_0 V_0 t'(t-1).
$$
Pad the parameter interval to length comparable to
$$
           V=\frac{Xg}{GHH'}\asymp
                \frac{XGg}{cd c'd'Z_*Z_*'tt'} .                \tag{4}
$$
Discard lines of length below $X^{\delta/2}$
at total cost $X^{1-\Omega(1)}$ as in
[the line count](chen-short.md#3-the-length-and-determinant-estimates).
All four prime forms are distinct in root on contributing lines.
The proof of distinctness uses $(u,b)=2$, still true. The fixed
determinant $D_0$ of that calculation has the same properties,
since $(C,c)=1$, $(U_0,V_0)=2$ and the size hierarchy are unchanged.
The cases $D_0=0$ or $t=t'$ together cost $X^{1-\Omega(1)}$.
On the remainder $g\mid D_0$. Write $T_{\min}=X^{\epsilon_3}$
if $j=2$ and $T_{\min}=X^{\delta/10}$ otherwise. This is a
lower bound for $t,t'$ in both cases, since $\delta<.01$.
It is convenient to use a smaller lower bound than the actual
$X^{.09}$ in the semiprime case. We choose the
exponents sufficiently separated that
$$
 |D_0|,\ U_0,V_0,U'_0,V'_0\le T_{\min}^{.001},\qquad
                         T_{\min}\le X^{\delta/10}.
$$
We always also choose $\epsilon_3$ sufficiently small compared
to $\delta$, so $HH'\le X^{1-3\delta/2}$ and $V\ge X^\delta$.
All uses of (4) as an upper bound permit shorter intervals,
by extending the parameter range when bounding lengths. For
the real window estimates one can instead subdivide the actual
interval into parts of the indicated upper length, retaining the
original center ranges.

Let $E_0=M_0^2G/X$. We recall the following bounds from
[the localized line proof](chen-edges.md#3-a-shifted-and-localized-line-bound).
The total number of edges with $2^k\mid D_e$ and
$|T(e)|\le X/Z$, for $k=0$ or $k=\lfloor B\rfloor$ and
$Z=U$ or $LU$, is at most
$$
                     E_0\,2^{-k} Z^{-1} L^{o(1)}.              \tag{5}
$$
Here the localization interval is the full interval. The inputs
to that proof continue to hold in the present construction.

* The reciprocal sum of $g/(tt')$ at fixed earlier tuples is
  at most $B^{O(1)}$ by [the divisor calculation](chen-variable.md#4-summing-the-progression-weights).
  With the factor $(2^k,E_*/g)$ it costs an additional $O(k+1)$,
  since $v_2(U'_0V_0)=2+3j$ is still bounded.
* At most $O(B)$ additional prime divisors from $\ell-1$ occur
  in the determinant test for regular lines. The other new
  prime in $u$ is $\ell$. Omit these primes from that test on
  both sides. Thus the proof excluding lines with more than
  $B^{10}$ exceptional primes is unchanged. Their weight in
  the reciprocal sum is $\le\exp(-B^3)$, sufficient even if we
  drop the real window entirely. For regular lines the
  [real window bound](chen-edges.md#2-a-real-window-on-a-prime-line)
  at $\Lambda=\ln(Z/4)$ costs $O(VL^{-4+o(1)}/Z)$ without
  the congruence, since the shifted tail difference is $4T(e)$. One
  uses the subprogression length in its presence. These bounds
  sum using (4) and the multiplier masses. The same upper
  bound with $\mathfrak P^2$ replaced by the corresponding
  product of masses holds on restricting either multiplier
  set, up to the already negligible absolute exceptions.

Since $G\mid 2W_n$, grouping by $W_n$ and bins of $T_n$ of
width $X/U$ gives $\gg E_0/U$ edges by Cauchy–Schwarz and (3).
In (5) take $(k,Z)=(0,LU),(\lfloor B\rfloor,U)$ to delete
$o(E_0/U)$ edges. The remaining edges have the stated tail
bounds and $1+v_2(A(e))=s+v_2(D_e)<R_0-B/3$. Delete also
the exceptions just described and pairs with $\ell=\ell'$,
which cost $o(E_0/U)$ by the restricted bound summed over the
$O(L^\epsilon)$ primes and the maximum mass bound in Section 3.

For $\ell\ne\ell'$ we have the essential estimate
$$
                |E_*|\gg L^{-2\epsilon} HH'.                    \tag{6}
$$
Indeed $V_0/U_0=(1-1/\ell)/2+O(s/R)$ by multiplicativity,
and similarly on the other side. The displayed main terms
differ by $\gg L^{-2\epsilon}$, while $1/t,1/t'$ are negligible.
This also gives $U_0V'_0\ne U'_0V_0$.

One site belongs to at most $X^{1/2-\delta+O(\epsilon_3)}$
edges by [fixing the data determining a center at fixed $W$](chen-edges.md#4-matching-two-edges).
The [visibility determinant](chen-tree.md#3-removing-invisible-combinations-in-advance)
bounds the span of the largest sites of edges with $m(e)>D$
by $O(1+\ln(LU))$. They can therefore all be discarded. Use
the uniform distribution on the surviving edges of each sample,
with equal probability of either orientation. Each of these
two distributions has the required incidence bound.

## 5. An extra linear phase on one line

In this section use lines from Section 4 before the visibility
deletion. Let $\beta$ be a real number, $z$ the integer line
parameter so $D_e=D_*+zE_*/g$, and $\theta=\beta E_*/g$.
We claim that the additional restriction
$$
                     \|\beta D_e\|_{\mathbb R/\mathbb Z}
                                       \le L^{-\epsilon}          \tag{7}
$$
on a regular line with $|T(e)|\le X/U$ costs a factor
$O(L^{-\epsilon+o(1)})$ in its upper bound $VL^{-4}/U$,
unless
$$
       \|h\theta\|\le L^\epsilon/V
            \quad\text{for some integer }1\le h\le L^\epsilon. \tag{8}
$$
Rounding in the following argument is harmless if the actual
interval is shorter than $V$. Bounds of fixed power size for
the length are needed only on intervals on which we apply the
sieve.

Take a fixed $\gamma>0$ sufficiently small compared to $\delta$.
By Dirichlet approximation write
$$
 \theta=a/d+\zeta,\quad (a,d)=1,\quad d\le V/X^\gamma,
                     \quad |\zeta|\le 2X^\gamma/(dV).
$$
First let $d\le\exp(B^6)$. Partition the interval into pieces
of length $\asymp V/X^{2\gamma}$ and split each into residue
classes modulo $d$. On a piece the drift $\zeta z$ varies
by $O(X^{-\gamma})$. Thus if $d>L^\epsilon$, the fraction
of classes which can work is $O(L^{-\epsilon}+1/d)$.
If $d\le L^\epsilon$ and (8) fails, $d|\zeta|V>L^\epsilon$.
For each residue the total length of the pieces meeting its
phase condition is
$$
  \ll L^{-\epsilon}(V+1/|\zeta|)+O((1+V|\zeta|)V/X^{2\gamma}).
$$
This is $O(VL^{-\epsilon})$ since $V|\zeta|>1$.
Apply the regular line window bound to the retained subintervals
in each class. One can discard pieces shorter than
$V/X^{3\gamma}$ at the two ends by size alone. All other
subprogressions have polynomial length. The additional prime
divisors of $d$ cost at most $O(B^6)$ exceptions in the
regularity test, still $O(B^{10})$, and the distinct roots
are preserved.

For larger $d$ the extra phase can be inserted directly in the
[finite record majorant](chen-edges.md#21-comparison-including-the-small-prime-tests).
Use there $D_{\rm rec}=B^2$ in place of $3c\sqrt L$ and
cutoff $\exp(5D_{\rm rec})$. The $O(\exp(O(B^4)))$ tests for
the first record have moduli $\le\exp(O(B^4))$, by the same
band degree count. The proof of the window bound applies
because $\ln(4U)<D_{\rm rec}$, and we may enlarge the constant
in the regularity threshold. In the remaining four-form upper
sieve omit primes dividing $d$ and take its fixed upper
exponent small enough that all product moduli are $\le X^{\gamma/4}$
and its absolute number of terms is $\le X^{\gamma/4}$.
Omitting those primes costs $L^{o(1)}$ by Mertens. The
majorant is nonnegative and its independent mean is
$\le L^{-4+o(1)}/U$.

For clarity, split into pieces of length $\asymp V/X^{2\gamma}$
only when $d\le X^{3\gamma}$, and use the same frozen-factor
record within each piece. For $d>X^{3\gamma}$ the drift on the
whole line is $O(X^{-2\gamma})$, so use just the original
$\exp(O(B^2))$ freezing intervals. In either case the phase
in (7) on one piece is contained in a fixed arc of length
$O(L^{-\epsilon})$ for the rational rotation $az/d$.
On each progression of modulus $m_*$ in the expanded majorant,
the rotation has period $d/(d,m_*)\ge d/\exp(O(B^4))$,
since the second sieve avoids primes dividing $d$. Its
fraction in the arc is the arc length plus an error
$$
       O(\exp(O(B^4))/d)
$$
per complete period. In using this estimate with signed terms
we need the error summed over the expansion. If
$d>X^{3\gamma}$ the absolute number of terms per piece is
$\le X^{\gamma/3}$ and the incomplete periods cost
$O(d X^{\gamma/3})=o(V X^{-\gamma/2})$ per piece. If
$\exp(B^6)<d\le X^{3\gamma}$, the incomplete periods cost
$O(X^{3\gamma+\gamma/3})$ per piece, again negligible after
summation over the pieces. In both cases the errors for the
complete periods are summed with the **reciprocal moduli**.
Their absolute sum before applying the error is
$\le\exp(O(B^4))$, since the upper sieve outside the record
has absolute reciprocal mass at most
$\prod_{p\le X}(1+4/p)\ll L^4$. Hence these errors are
$o(L^{-10}/U)$ relative to length. The main term is the
same arc length times the signed independent mean. This
proves (7)–(8).

## 6. How often a line can have a resonant step

Fix $\beta$ and choose a reduced approximation
$$
         |\beta-b_*/q_*|\le 2/(q_* X^{1-\delta/2}),
                    \qquad 1\le q_*\le X^{1-\delta/2}.
$$
We show that the lines satisfying (8) account for $o(E_0/U)$
surviving edges unless
$$
             q_*\le L^{.01},\qquad
             |\beta-b_*/q_*|\ll L^{3\epsilon}G/X .             \tag{9}
$$
By (4), (8) implies for some $1\le h\le L^\epsilon$ that
$$
             \|h\beta E_*\|\ll L^\epsilon G HH'/X .            \tag{10}
$$

### Large denominators

Fix all data before $t,t'$ and a dyadic box with $t\asymp T$,
$t'\asymp T'$. Set $a=U_0V'_0$, $b=U'_0V_0$, $d=a-b\ne0$.
Every fixed value of $E_*=dtt'-at+bt'$ is attained by
$X^{o(1)}$ pairs at most, by
$$
                (dt+b)(dt'-a)=d E_*-ab .
$$
Neither factor vanishes since $a,b<T_{\min}$ and
$t,t'\ge T_{\min}$. Apply the ordinary divisor bound.
We have $|E_*|,HH'\ll Y=T_{\min}^{.002}TT'$ and
$Y\le X^{1-3\delta/2}$ on reducing the exponent hierarchy
if necessary.

Take $q_*\ge T_{\min}^{.1}$. For integers $|z|\ll Y$, (10)
with $E_*=z$ requires
$$
  \|h b_* z/q_*\|
      \ll L^\epsilon Y(G/X+1/(q_*X^{1-\delta/2}))=:\rho .
$$
Splitting into periods, there are
$O((1+Yh/q_*)(1+q_*\rho))$ such integers. After division by
$TT'$ this is $O(T_{\min}^{-.07})$. Indeed the four terms
are bounded by $1/(TT')$, $hT_{\min}^{.002}/q_*$,
$X^{o(1)}T_{\min}^{.002}X^{-\delta/2}$ and
$X^{o(1)}T_{\min}^{.002}Y/X^{1-\delta/2}$.
Here $T_{\min}^{.1}\le X^{\delta/4}$ in both cases. The saving absorbs $g\le T_{\min}^{.001}$,
the divisor loss, all $h$ and the dyadic boxes in the sum of (4).

### Small denominators

For $q_*<T_{\min}^{.1}$, multiplying (10) by $q_*$ shows
$q_*\mid hE_*$, since the total error
$$
          O\big(L^\epsilon HH'(q_*G/X+X^{-1+\delta/2})\big)
$$
tends to zero. It also shows that the second inequality in (9)
holds, by (6). We need a saving when $q_*>L^{.01}$.

We first exclude tuples with $\gcd(a,b)>L^{.002}$. Their
contribution to the reciprocal sum with weight $g$ is
$O(\mathfrak P^2 L^{-c_0})$ for some $c_0>0$. Here and below
the full reciprocal weights outside $t,t'$ are
$1/(cdZ_*c'd'Z_*')$, with $d$ denoting the original multiplier.
We give details since loss of control over this gcd would
permit large common divisors in the steps.

Use the measure on the two multiplier tuples proportional to
$1/(cd)$ on each side and the product weights $1/z_h$ on
the auxiliary primes. Their total auxiliary weight is bounded
even on dropping all exclusions, and we do so for upper
bounds. The $t,t'$ sum with $g$ costs at most $B^{O(1)}$
uniformly, by Section 4. Since $(U_0,V_0)=(U'_0,V'_0)=2$,
the odd part of $(a,b)$ divides
$(U_0,U'_0)(V_0,V'_0)$. The two-part is bounded absolutely.
Remove $\ell,\ell'$ and $\ell-1,\ell'-1$ at a total
multiplicative cost at most $16L^{4\epsilon}$ in this gcd.

Except for factors $z_h-1$, the remaining odd factors are
slot primes, their rough residuals or auxiliary primes.
The probability of a common prime above $L^{100}$ between
the two remaining lists is $O(L^{-90})$. Indeed a given such
prime $p$ hits a slot or residual with probability
$O(B e^{6s}/R+BL/p)$ per slot by the
[reciprocal slot bounds](chen-short.md#1-a-larger-pool-of-primes).
These bounds are uniform in the allocations, and imposing
the coprimality deletions costs a bounded factor. At an auxiliary
slot, the same hit on $z_h$ or $z_h-1$ costs
$O(L/p+X^{-\epsilon_1})$ by summing over integers. Condition on
one list, which has $O(L)$ prime divisors, and sum on the other.

For the remaining overlap it suffices to bound each
$(z_h-1,z'_i-1)$ for at most nine pairs. The chance it exceeds
$L^\epsilon$ is $O(L^{-\epsilon/2})$. For a divisor
$m\le X^{\epsilon_1/3}$, Brun–Titchmarsh on dyadic intervals
bounds the two reciprocal prime sums with
$z_h,z_i'\equiv1\bmod m$ by $O(1/\varphi(m)^2)$ together.
Summing for $m>L^\epsilon$ gives the bound. For larger gcd,
fix $z_h$ and sum over the $X^{o(1)}$ possible divisors of
$z_h-1$, each costing $O(LX^{-\epsilon_1/3}+X^{-\epsilon_1})$
on the other side. The product of all allowed factors is
$O(L^{13\epsilon})<L^{.002}$. This proves the exclusion.

Now fix a retained pair of earlier tuples and $h$, and write
$Q_*=q_* /(q_*,h)$. For each odd $m\mid D_0$, imposing
$m\mid H,H'$ fixes both variables modulo $m$ if possible.
Modulo $Q_*$ the condition $Q_*\mid E_*$ has density at most
$(Q_*,a,b)/Q_*$ among pairs of unit residues, up to a factor
$Q_*/\varphi(Q_*)$. Indeed after dividing out the common
factor at each prime power, one of the two equations below
has unit right side, fixing at most one value of the other
variable.
$$
           (dt+b)t'=at,\qquad (dt'-a)t=-bt'.
$$
Use the first when $a$ is a unit and the second when $b$ is
a unit. After fixing the two classes modulo $m$, the conditional
cost is at most
$$
       L^{o(1)}\frac{(Q_*,a,b)(m,Q_*)}{Q_*}.
$$
At each prime power a fixed class through the shared exponent
can lose at most that prime power of density on the determined
variable. The Chinese remainder theorem multiplies these
bounds. All moduli are at most $mQ_*\le T_{\min}^{.101}$.
Brun–Titchmarsh in each permitted class therefore gives
the same bound for the reciprocal prime sums up to a constant,
times $1/\varphi(m)^2$.

Take $m=g/4$ and sum with weight $4m$. We use
$$
   \sum_{m\mid |D_0|}\frac{m(m,Q_*)}{\varphi(m)^2}
                   \le B^{O(1)}\tau(Q_*) .
$$
Indeed insert $(m,Q_*)=\sum_{l\mid(m,Q_*)}\varphi(l)$,
use $\varphi(lr)\ge\varphi(l)\varphi(r)$ and
$\sum_{r\mid |D_0|}r/\varphi(r)^2\le B^{O(1)}$.
Since $\tau(Q_*)\ll Q_*^{1/4}$ and $Q_*>L^{.01-\epsilon}$,
the cost even after summing over $h$ is
$$
           \ll L^{.002+\epsilon+o(1)}
                      (L^{.01-\epsilon})^{-3/4}=o(1)
$$
with a fixed logarithmic saving. This absorbs the $L^{o(1)}$
in the regular window estimate. Summing (4) with that estimate
gives the claim about (9).

## 7. Intersecting the two frequency sets

Use the equal mixture of the two edge distributions. If
$\Re f(\alpha)>1-L^{-.01}$, then for each of the two samples
a proportion $1-O(L^{2\epsilon-.01})$ of its edges satisfy
$\|\alpha A(e)\|\le L^{-\epsilon}$, by the cosine bound.
Apply Sections 5 and 6 with $\beta=\alpha G/2$.
The nonexceptional lines of Section 5 have total cost
$o(E_0/U)$, so (9) holds for each sample. Consequently
$\alpha$ is within $O(L^{3\epsilon}/X)$ of a rational of
denominator dividing $q_*G/2$, with $q_*\le L^{.01}$.

The two rationals must agree modulo one since their denominators
are $X^{o(1)}$. For fixed choices of the two $q_*$, their common
denominator divides $2^{s-1}$ times the product of those choices,
since the odd parts of the two $G$ are coprime. Summing the
number of possible points over both choices gives at most
$2^s L^{.04}$ points. Their total arc length is
$$
         \ll L^{(\ln 2)/8+.04+3\epsilon}/X\ll L^{.15}/X.
$$
This proves (2) and hence the result.

## 8. Finite cancellations

At $X=2^{20}$ write $(n,v)$ for $[n]-[v]$.
Here are two examples of the mechanism. Each pair separately
matches $W$ and has a visible strict drop.

* The two pairs $(2700177,2604531)$ and $(2760898,2537026)$
  both have levels $10,4,12$ and both are odd at $K=1048699$.
  Subtracting the second from the first gives $A=33504$,
  levels $24,6,26$, $0<|T|<1.4$ and normalized error below
  $2^{-23}$. This difference is odd at $K=1048585$.
* The sum
  $$
  \begin{aligned}
             &(2742441,2695461)+(2656450,2626120)\\
             &\quad -(2791455,2782005)-(2736558,2613162)
  \end{aligned}
  $$
  gives $A=23776$ and levels $33,6,35$. Here
  $0<|T|<.00252$ and the normalized endpoint errors are
  below $2^{-41}$. All four pairs individually have odd pairing
  at $K=1071622$. The sum has odd pairing at $K=1048576$.

The [integer verifier](experiments/adjacent/returns/edge_sums.py)
uses 80 terms and a bound on the discarded tail. For each
example it also verifies a depth isolating each of the sites
as the only odd one. The [candidate search](experiments/adjacent/returns/edge_search.cpp)
compares the low 19 bits of single prefixes, then the low 32
bits of sums of two prefixes. For the latter search it keeps
edges with $m\ge7$ and estimated $|T|<25000$. Floating point
is used only for selection. The results can differ by a global
sign or the ordering of pairs. These examples make no claim
about the asymptotic constants or optimality.

    c++ -O3 -std=c++17 experiments/adjacent/returns/edge_search.cpp -o /tmp/edge_search
    /tmp/edge_search
    python3 -B experiments/adjacent/returns/edge_sums.py
