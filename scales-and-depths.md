# A bound below the square root at logarithmically almost every depth

Use $a_i=\varphi(i)/2$ for $i\ge3$ and
$$
   P_i=\sum_{j=3}^i 2^{i-j}a_j,\qquad
   s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad A_m(i)=P_i\bmod 2^m .
$$
We combine [targeting several scales](targeted-scales.md) with
[matching pairs at many levels](disjoint-midpoints.md) and
[shifting the depth](translated-depths.md). The new point is
uniformity when the ratio between the target scales grows. We
also keep a fixed bound on the shift and quantify the exceptions.

## 1. Result

There are absolute constants $c>0$ and $C,C_0>1$. Write
$L=\ln Z$ and $B=\ln L$. Take any sufficiently large real $u\le B$.
In **each** interval $[Z,Z e^u]$ the exceptional starting
depths $K$ have bounded total harmonic weight,
$$
                      \sum_{K\ \mathrm{exceptional}} 1/K\ll 1.     \tag{1}
$$
For every other integer $K$ in the interval, there is a common
integer $K'\in[K,K+C_0]$ with the following properties.

* There are at least $c L/(u\ln u)$ different integers
  $c L/u < m\le \lceil\log_2 K'\rceil$.
* For each such $m$ there are at least $K'/(\ln K')^C$ pairs
  $i,j\in[2K'+3,3K'+2]$ with
  $$
  \begin{gathered}
        P_i-P_j\equiv 2^{m-1}\pmod{2^m},\qquad
        |s_i-s_j|\le\sqrt{K'}\exp(-c L/u),\\
        i-K'\text{ prime }3\bmod4,\qquad a_{j-K'}\text{ even}.
  \end{gathered}                                                  \tag{2}
  $$
  All endpoints can be distinct **across all levels**.

Thus the two coefficients are $+1,-1$, their current pairing is odd,
and the last $m$ terms of the depth-$K'$ columns give the midpoint.
The normalized error is $\le\sqrt{K'}\exp(-(1+\ln2)cL/u)$.
This still grows for our small $c$. An upper bound tending to zero
on just one pair per scale along an unbounded sequence would
prove irrationality by [the tail congruence](pair-split.md#2-when-the-equality-persists).

For instance put $u=B$. Up to $T$ the exceptions to the resulting
bound, using $\ln K/\ln\ln K$ in place of $L/u$ and decreasing
$c$, have harmonic weight $O(\ln T/\ln\ln T)$. Indeed partition
from a large fixed start by taking successive right endpoints
$Z e^{\ln\ln Z}$. Above $\exp(\sqrt{\ln T})$ the logarithmic
length of each block is at least $(\ln\ln T)/2$. Below this
cutoff even the total harmonic weight is $O(\sqrt{\ln T})$.
One can instead let $u$ grow arbitrarily slowly from block to
block while keeping the exceptional logarithmic density zero.
For fixed sufficiently large $u$ the power saving is fixed and
the upper logarithmic density of exceptions is $O(1/u)$.

## 2. A tuple with controlled prime factors

Fix a sufficiently large absolute integer $k$ as in Section 3.
We first show that given **any** $k-1$ integer targets
$$
       Z/2\le Y_{k-1}<\cdots<Y_1\le 2Z e^u,\qquad
                         Y_j/Y_{j+1}\ge100,
$$
at one target $Y$ all but $O(Y/u^2)$ starting depths in
$[Y,1.05Y]$ work. Put $R=\binom{k}2$ and $p_0=2(R+k)+10$.
Use $P=u^{10}$ as a prime cutoff. All constants below may
depend on $k$. All estimates tending to zero in $u$ are used
only to get a fixed inequality beyond an absolute threshold.
We take $u$ above this threshold, allowing it to be fixed as
$Z$ grows.

Let $r_0=0$, $r_j=Y_1/Y_j$ for $j\ge1$, $S=\lceil e^u\rceil$.
Choose $h_0=0$ and
$$
     S r_j\le h_j<S(r_j+0.001),\qquad
     h_j\equiv p^j\pmod{p^k}\quad(p\le k\text{ prime},\ j\ge1).
$$
We impose two extra conditions.

1. No prime $k<p\le P$ divides any gap between offsets.
2. No prime $p>P$ divides two different gaps.

For the first condition select offsets in order. Sieve the
$\asymp_k S$ candidates in the fixed progression by excluding
at most $k-1$ classes at each prime $k<p\le P$. The product
of the survival proportions is $\gg_k(\ln P)^{-k}$ by Mertens'
theorem. Lower Bonferroni through an odd order $j\asymp\ln u$
suffices, since the sum $\mu$ of excluded proportions is
$O_k(1+\ln\ln P)$ and the next symmetric sum is at most
$\mu^{j+1}/(j+1)!=o((\ln P)^{-k})$. Counting the residue
classes by CRT costs $(1+kP)^{O(\ln u)}=o(S/(\ln P)^k)$
in rounding errors. For the second condition exclude the
previous residues at each prime $p>P$ dividing a previous
gap. There are $O_k(u)$ such primes by the product bound,
so this costs $O_k(u(S/P+1))$. A collision of two new gaps
at a prime also forces an old gap divisible by it. This
proves existence.

As in [the tuple construction](experiments/adjacent/tuple.md#1-the-tuple)
let $d_i$ be the lcm of the gaps incident to $i$, multiplying
$d_0$ additionally by the primorial through $k$, and let
$F=\operatorname{lcm}_i d_i$. Then
$$
   (d_i,d_j)=h_j-h_i \quad(i<j),\qquad
   \ln F=O_k(u),\qquad p\mid F\ \Longrightarrow\ p\le k\text{ or }p>P.
$$
Indeed for $p\le k$ each gap has valuation the smaller of
the endpoint valuations, taking infinity at zero. For $p>k$
at most one gap is divisible by $p$. Choose $1\le b\le F$
with $b+h_i\equiv0\bmod d_i$ for all $i$. The forms
$$
         f_i(t)=(Ft+b+h_i)/d_i
$$
are primitive and admissible by the same gcd argument.
Outside the primes dividing $F$ they have $k$ distinct roots
in total, since all gaps divide $F$.

For each $r=(i,j)$ with $i<j$, put $Y_r=Y_j$, $g=h_j-h_i$,
$n_r(t)=(Ft+b+h_i)/g$. Put $x=(5/2)S Y_1/F$.
Then $x=Z\exp(O_k(u))$. On $x\le t\le1.01x$,
$$
             n_r(t)-1,n_r(t),n_r(t)+1\in[2.4Y_r,2.7Y_r]       \tag{3}
$$
since $0.989r_j\le g/S\le1.001r_j$ and the intercept is
$\exp(O_k(u))$. At a two-prime hit of this pair the consecutive
integers $n_r(t),n_r(t)+1$ are $(d_i/g) f_i(t),(d_j/g) f_j(t)$.
Both primes exceed the multipliers. This is where multiplicativity
will give two affine half-totients.

## 3. Sampling prime hits

Put $W_0=2\prod_{p\le p_0}p$ and $W=2\prod_{p\le u}p$.
Fix one admissible class $t_0\bmod W_0$ avoiding all roots.
At each prime $p_0<p\le u$ allow every nonroot. There exists
a set $\mathcal T$ of integers in the interval above with equal
numbers in all these classes modulo $W$ and none elsewhere.
Each member has at least two prime hits, and every $f_i(t)$
is free of prime factors $\le x^\epsilon$ for an absolute
$\epsilon>0$. We have
$$
        M=|\mathcal T|\gg \frac{x}{L^k(\ln u)^k}
                          \ge Z/L^{C_1}                       \tag{4}
$$
for a sufficiently large absolute $C_1$, increasing it below
as necessary.

Here we use [Maynard, *Dense clusters of primes in subsets*,
Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2), keeping
the restriction in [its proof, (6.2)–(6.3)](https://arxiv.org/pdf/1405.2593#page=8).
For each allowed class $a\bmod W$ write $t=Wv+a$ with
$0\le a<W$. Take $v$ in $[z,1.005z]$ with $z=\lceil x/W\rceil$.
All new slopes and intercepts are positive and $\le L^{O_k(1)}$.
The forms remain admissible. Use all primes, the paper's
$B=1,\theta=1/5,\alpha=1$ and $\delta=1/2$. For clarity,
Hypothesis 1 follows by direct counting for the interval and
by Bombieri–Vinogradov for each form $Av+b'$. At modulus $q$
the prime progression has modulus $Aq$, and the complete
count for the form is divided by $\varphi(Aq)/\varphi(A)$.
The moduli $Aq$ are distinct as $q$ varies and are below
$z^{1/4}$ for large $z$. At both interval endpoints use
[Bombieri–Vinogradov with arbitrary fixed logarithmic saving](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13),
absorbing the polylogarithmic slope. The full count at modulus
$A$ has the same arbitrary saving by Siegel–Walfisz, and
$\sum_{q\le z^{1/5}}\varphi(A)/\varphi(Aq)=O(\ln z)$.
Thus the normalized prime average is $1+o(1)$. Choose $k$
fixed large enough for at least two hits. The positive summands
in Maynard's (6.2) also require every form to have no prime
factor below $z^\rho$ for some fixed $\rho>0$. Take
$\epsilon<\rho/2$. The count is $\gg x/(WL^k)$ in every
class. Trim equally and use the product of $1-k/p$ at the
free primes to get (4).

We also need an upper bound. For any $d\le x^{1/8}$ and any
residue $a$,
$$
        \Pr_{t\in\mathcal T}(t\equiv a\bmod d)
                 \ll \frac{(\ln u)^k}{d}
                            \left(\frac d{\varphi(d)}\right)^k. \tag{5}
$$
Apply [the upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
to the progression, excluding the $k$ roots at each
$k<p\le x^\eta$ with $p\nmid dF$ for sufficiently small fixed
$\eta<\epsilon$. The same calculation works for $k$ classes by
taking $\eta$ small in terms of $k$. The interval count is
$\ll (x/d)L^{-k}(d/\varphi(d))^k+O(x^{6/100})$. Indeed the
factors $(1-k/p)^{-1}$ for $p>k$ differ from $(1-1/p)^{-k}$
by a bounded product, and $F/\varphi(F)\ll_k 1$ by Section 2.
Division by (4) gives (5).

## 4. A large supply of matches

Assign each $t\in\mathcal T$ to any one successful pair $r$.
Work separately on each assigned set with $Y=Y_r$ and
$D=\lceil\log_2Y\rceil$. On any subset of the assigned set, if
there are $N$ different labels $A_D$ across the three slots in
(3), the size of the subset is at most
$$
             \exp(O_k(u)) (2N)^{2-c_1/u}                       \tag{6}
$$
for an absolute $c_1>0$. In fact the two affine half-totients
have slope ratio with numerator and denominator bounded by
$\exp(O_k(u))$ from the two multipliers. In the
[affine entropy argument](affine-entropy.md#3-applying-the-bounds)
the output is a nonzero integer multiple of $a_{n_r(t)}$
modulo $2^D$. The latter integer is injective and $O(Y)$, so
output multiplicity is $\exp(O_k(u))$. Binary expansion gives
an addition circuit of length $O_k(u)$ for the two output
coefficients. Equations (3) and (4) of that argument give (6).

Choose a sufficiently small $\lambda>0$ in terms of $c_1$.
Set
$$
     b_*=\lfloor\lambda L/u\rfloor,\qquad
     E=\sqrt{Y}\exp(-\lambda L/u),\qquad
     d_*=\lfloor\lambda L/(u\ln u)\rfloor .
$$
In each slot separately group by $A_{b_*}$ and $\lfloor s_i/E\rfloor$.
Within each group use the low-to-high binary tree on $A_D$.
At every node match across the children as fully as possible
with no restriction on the gap. Restore the full set at each
level. Every match has the required midpoint and error $<E$.
At any node all unmatched endpoints lie in just one child if
there are any. Therefore endpoints matched on fewer than $d_*$
levels occupy at most
$$
         \sum_{j\le d_*}\binom Dj 2^j
                  \le \exp(O(\lambda L/u))
$$
labels in that group, recording the matched levels and their
child bits, as in [the matching argument](disjoint-midpoints.md#2-counting-unmatched-labels).
Here $\ln(D/d_*)\le 2\ln u$ for large enough $u$ after fixing
$\lambda$. Across the three slots the total count of these
labels is $\le\sqrt Y\exp(O(\lambda L/u))$. By (6) the number
of centers matched too seldom in **all** slots is
$\ll Y\exp(-c_2 L/u)$ for some $c_2>0$, since $u\le\ln L$.
Even after summing over $r$ this is $o(M/L)$. For each other
$t$ select one slot $s\in\{-1,0,1\}$ and $d_*$ partners there
at distinct levels. Within each fixed $r,s$ the edges at a
level belong to a matching, possibly selected in both orientations.

## 5. Keeping the primes in a short list of shifts

Suppose each target has at least $2Y_r/u^2$ starting depths
failing the assertion in Section 1, with $c$ sufficiently small
and $C$ sufficiently large. Set $C_0=W_0+1$. For each pair $r$
take a list $\mathcal B_r$ of $\lceil Y_r/u^2\rceil$ of these
depths, omitting those within $C_0$ of the right endpoint.
For $K\in\mathcal B_r$ choose $1\le h_r(K)\le W_0$ so that
$$
     v_r(K)=K+h_r(K),\qquad n_r(t_0)-v_r(K)\equiv-1\bmod W_0 .
$$
This congruence holds throughout $\mathcal T$. Each $v$ has
multiplicity at most $W_0$. Write $D_y=\prod_{p\le y}p$ and
$$
   b_r(t,y)=\Pr_{K\in\mathcal B_r}
                 ((n_r(t)-v_r(K),D_y)=1).
$$
We claim that for some $\alpha=(\ln u)^{-C_2}$, a proportion
$\ge\alpha$ of $t\in\mathcal T$ satisfy
$$
                         b_r(t,P)\ge\alpha\quad\text{for all }r. \tag{7}
$$

First average $\prod_r b_r(t,u)$ over $t$ by taking independent
choices from the lists. For any fixed choices, each prime
$p_0<p\le u$ rules out at most $R$ new residues among the $p-k$
allowed ones, since $p\nmid F$. By exact balance the average
is at least $\prod_{p_0<p\le u}(1-R/(p-k))\gg_k(\ln u)^{-O_k(1)}$.
Hence at least a proportion $\beta=(\ln u)^{-C_3}$ of classes
modulo $W$ satisfy $b_r(t,u)\ge\beta$ for all $r$, taking
$C_3$ large.

Fix any such class and any one $r$. Keep the members of
$\mathcal B_r$ surviving its test through $u$. Put $Y=Y_r$.
Their number $T$ is at least $\beta Y/u^2$. First take $t$
uniform on our class extended to modulus $2D_P$, **without**
imposing the prime hits. The fraction $Z_r$ of these $T$
members surviving the tests at $u<p\le P$ has mean
$$
                \mu=\prod_{u<p\le P}(1-1/p)\asymp 1
$$
since $P=u^{10}$ and $p\nmid F$ in this band. For two different
values $v,v'$ the joint probability is at most
$$
           \mu^2\, U(v-v'),\qquad
           U(d)=\prod_{p>u,\ p\mid d}(1+1/(p-1)).
$$
This uses $1-2/p\le(1-1/p)^2$ at primes not dividing the
difference. Equal values contribute $O_k(1/T)$ to the second
moment. With $l=\lfloor u\rfloor$, expansion over squarefree
divisors gives
$$
       \sum_{1\le d\le 3Y} U(d)^l
         \le 3Y\prod_{p>u}\left(1+
                    \frac{(1+1/(p-1))^l-1}{p}\right)\ll Y ,
$$
since each increment is $O(u/p^2)$. Each nonzero absolute
difference occurs at most $2W_0T$ times. By Hölder the average
of $U$ over the unequal pairs, with divisor $T^2$, is
$\le (O_k(Y/T))^{1/l}\le1+O_k(\ln u/u)$.
Thus $\operatorname{Var} Z_r\ll_k\ln u/u$, and the fraction
of extensions with $Z_r<\mu/2$ has the same bound.

Return to the actual sample. By (5) at $d=2D_P\le x^{1/8}$
and Mertens' theorem every extension has probability at most
$(\ln u)^{O_k(1)}/(2D_P)$ up to a constant. The chance of the
given class modulo $W$ is at least $1/W$. The conditional
probability of $Z_r<\mu/2$ is therefore
$O_k((\ln u)^{O_k(1)}/u)=o(1)$, uniformly in the class.
Summing over the fixed number of pairs and reducing $\alpha$
proves (7).

## 6. Replacing the local conditions by primes

For fixed $r$ put $Y=Y_r$, $N=\lceil4Y\rceil$,
$\vartheta(n)=(\ln n)\mathbf1_{n\text{ prime}}$ and
$V_P(n)=D_P\mathbf1_{(n,D_P)=1}/\varphi(D_P)$. Uniformly for
$\mathcal E\subseteq\mathcal T$ we have
$$
 \left|\sum_{t\in\mathcal E}\sum_{K\in\mathcal B_r}
    (\vartheta-V_P)(n_r(t)-v_r(K))\right|
                          \ll MY u^{-4}.                       \tag{8}
$$
We give the details since $D_P$ may be larger than any fixed
power of $L$. Write $c_q(n)$ for the Ramanujan sum over reduced
residues modulo $q$ and use the approximation
$$
              V(n)=\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}c_q(n),
                     \qquad Q=L^{C_4},
$$
where $\mu(q)$ here denotes the Möbius function. Take $C_4$
sufficiently large in terms of $C_1,k$. The
[finite Fourier estimate](translated-depths.md#4-prime-sums-against-arbitrary-subsets-of-this-sample)
with the logarithmic exponents enlarged gives
$$
 \sup_\xi\left|\sum_{n\le N}(\vartheta(n)-V(n))e(n\xi)\right|
                       \ll Y L^{-C_1-10},\qquad e(v)=e^{2\pi i v}.
$$
Indeed on arcs of width $2Q/N$ use Siegel–Walfisz with
arbitrary fixed saving. Off them the bound there is
$O((Y/\sqrt Q+Y^{4/5})(\ln Y)^4+Q^4)$. By Parseval the cost
in (8) is $O_k(Y L^{-C_1-10}\sqrt{MY})$ since $n_r$ is
injective and $v_r$ has bounded multiplicity. This is sufficient
by (4), taking $C_1$ large enough that $Y/M\le L^{C_1}$.

The expansion for $V_P$ is the same sum on $q\mid D_P$.
Use Cauchy–Schwarz over the reduced fractions in the symmetric
difference of the two index sets, denoted by $\mathcal Q$.
The sum of squares on the list of $v_r(K)$ is $O_k(Y^2)$
by the [separated-fraction estimate in the same proof](translated-depths.md#removing-the-unneeded-denominators),
since all denominators are $Y^{o(1)}$. On the other side we
need
$$
 \sum_{q\in\mathcal Q}\frac{\mu(q)^2}{\varphi(q)^2}
     \sum_{a\bmod q}^*
         \left|\sum_{t\in\mathcal E} e(a n_r(t)/q)\right|^2
                        \ll M^2 u^{-8}.                         \tag{9}
$$
On expanding, bound the Ramanujan sums absolutely and restore
all $t,t'\in\mathcal T$. For squarefree $q$ the factor at $p\mid q$
is $1/(p-1)$ if $p\mid n_r(t)-n_r(t')$ and $1/(p-1)^2$ otherwise.
Use the first bound for $p\mid F$. For other primes this
divisibility requires $t\equiv t'\bmod p$. Expanding the product
of the upper bounds
$$
               \frac1{(p-1)^2}+\frac{\mathbf1_{p\mid t-t'}}{p-1}
$$
and applying (5) to each divisor conditional on $t'$ bounds
the whole expectation for each $q$ by
$$
 O_k((\ln u)^k)\prod_{p\mid q} b_p,\qquad
 b_p=\begin{cases}
    1/(p-1), & p\mid F,\\
    1/(p-1)^2+(1-1/p)^{-k}/(p(p-1)),&p\nmid F.
 \end{cases}
$$
This includes equal parameters. We have $\prod_p(1+b_p)\ll_k1$.
For $q\nmid D_P$ at least one prime exceeds $P$ and
$\sum_{p>P}b_p\ll_k(1+u)/P$ by $\ln F=O_k(u)$.
For $q\mid D_P$ with $q>Q$ use
$$
       Q^{-1/2}\prod_{p\le P}(1+\sqrt p\, b_p)\ll_k Q^{-1/2},
$$
since every prime in this product above $k$ is outside $F$.
After the logarithmic loss these two bounds give (9), hence (8).

## 7. Choosing one depth for all the levels

Of the parameters from (7), all but $o(M/L)$ in the full
sample were assigned partners in Section 4. Fix a common
$r,s$ on a subset $\mathcal E$ of size $\gg_k\alpha M$.
Use this $r$ in (8) and write $Y=Y_r$. By (7) the contribution
of $V_P$ is at least a constant times $\alpha^2 M Y/u^2$,
which dominates the error in (8). Hence there are
$$
                  \gg_k \alpha^2 M Y/(u^2 L)
$$
incidences of $t\in\mathcal E,K\in\mathcal B_r$ with
$n_r(t)-v_r(K)$ prime. Put $K'=v_r(K)+s$. This lies in
$[K,K+C_0]\cap[Y,1.05Y]$, and for endpoint $i=n_r(t)+s$
we have $i-K'=n_r(t)-v_r(K)\equiv3\bmod4$.

The cost of incidences losing more than half their partners to
odd entries is $O_k(MY B^2/L^2)$. Indeed for each selected pair
the [two-residue bound](halfway.md#2-two-positions-within-42k-of-the-target)
gives $O(Y B^2/L^2)$ possible depths with both entries odd.
Multiply by the bounded multiplicity of $K'$ and sum over all
$d_*$ partners, then divide by $d_*/2$. This loss is negligible
since $u\le B$. Some $K$ on the list therefore has
$H\gg_k\alpha^2 M/L$ distinct qualifying first endpoints at
one $K'$.

The qualifying endpoints give at least $H d_*/2$ incidences
over $D$ levels and at most $H$ at each level. Thus at least
$d_*/4$ levels have at least $H d_*/(4D)$ incidences each.
These are distinct edges in a matching at each level, since
only the odd-to-even orientation survives. Choose
$\lfloor H d_*/(16D^2)\rfloor$ edges at each such level in
turn, avoiding all earlier endpoints. Each earlier edge
excludes at most two choices. By (4), taking $C$ sufficiently
large gives the count in (2). The precision and error claimed
there follow from $K'\ge Y$ and the choices in Section 4 on
decreasing $c$. This contradicts the choice of the lists and
proves the assertion of Section 2.

Finally use intervals $[Y,1.05Y]$ with
$Y=\lfloor Z(1.04)^j\rfloor$ for $0\le j\le\lceil u/\ln(1.04)\rceil$.
These cover $[Z,Ze^u]$. Call such an interval bad if it contains
more than $2Y/u^2$ exceptions. The bad intervals cannot include
$k-1$ starts separated by successive factors of at least 100.
There are only $O_k(1)$ bad intervals by greedy selection, since
each factor-100 neighborhood contains a bounded number of grid
points. They contribute $O_k(1)$ to (1). The others together
cost $O_k(u/u^2)$. This proves (1).
