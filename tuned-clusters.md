# Tuning the real tails of a short equal-totient cluster

We can make the real tails at the equal totients approach **the
same prescribed value after scaling**, while keeping the ordered
first splits of [the short-gap construction](local-equal-clusters.md).
The absolute difference is $O(X\exp(-c\sqrt{\ln X}))$ even for a
bounded gap. The proof tunes a single forward term per candidate.
All the other candidate tails that see that term get its correct
geometric weight.

## 1. Statement

Use $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$ for
$n\ge3$, and $s_n=\sum_{l\ge1}2^{-l}a_{n+l}$. Write
$$
 L=\ln X,\quad T=c\sqrt L,\quad
 A_0=\sum_{l\ge1}2^{-l}\varphi(l)/l .
$$
Fix $r\ge2$ and $0<\epsilon<1$. For suitable fixed constants
$c,\delta>0$ and $G_0$, take any real $G_0\le G\le T$ and
any $\tau\in[A_0-4\delta,A_0-3\delta]$. For all sufficiently
large $X$ there are disjoint groups $n_1<\cdots<n_r$ in
$[2.4X,2.7X]$ with
$$
 \begin{aligned}
 \varphi(n_1)&=\cdots=\varphi(n_r),&
          |2s_{n_i}/n_i-\tau|&\le e^{-2T},\\
 n_j-n_i&\asymp G\quad(i<j),&
 \operatorname{lcm}(1,\ldots,\lfloor(\ln G)/2\rfloor)&\mid n_j-n_i .
 \end{aligned}                                                     \tag{1}
$$
All groups have the same gaps and the same list of levels
$$
   (2-\epsilon)G<m_1<\cdots<m_r<2G,\qquad
                 1+v_2(P_{n_i-1})=m_i .                          \tag{2}
$$
The number of groups is at least
$$
                X\exp(-O(GT+L^{.64})).                          \tag{3}
$$
For $G=o(\sqrt L)$ this is $X^{1-o(1)}$. In the whole range it
is at least $X^{1-\eta}$ for any fixed $\eta>0$ on taking $c$
sufficiently small depending also on $\eta$.

For any prescribed rank, at $\gg X/L$ common depths
$K\in[X,1.03X]$ the same lower bound (3) holds with exactly that
rank odd at the current positions $n_i-1-K$. For a pair containing
that rank put signs $+1,-1$ on the earlier and later positions.
The pairing is odd. For indices $i<j$ the first differing bits
are $m_i,m_i+1$ at depths $K,K+1$. Both differences double
exactly since the incoming half-totients agree. In particular
$$
   |s_{n_i}-s_{n_j}|\ll Xe^{-2T},\qquad
   \frac{|s_{n_i-1}-s_{n_j-1}|}{2^{m_i}}
            =\frac{|s_{n_i}-s_{n_j}|}{2^{m_i+1}}.              \tag{4}
$$
The normalized upper bound still grows. Section 6 describes
the remaining loss in an irrationality test.

Three choices of $G$ illustrate the range.

* With $G$ a sufficiently large constant we get a finite list of
  gaps. At least one occurs on unbounded scales.
* For $G=\ln\ln X$ we keep the gap and level scales of the local
  result, with a smaller real error. That result separately gives
  [stronger location and depth control](every-depth-clusters.md).
* For $G=T$ the level and the logarithm of the relative saving
  both have order $\sqrt{\ln X}$.

## 2. The candidates and their intended first levels

Take $k$ from [the avoidance lemma](avoidance-transfer.md).
Fix integers $h_i=iD+i^2$, $1\le i\le k$, with $D$ sufficiently
large. Put $d_i=h_i-h_{i-1}$ for $i\ge2$. Since $d_k/d_2$ can be
made arbitrarily close to one, choose $c_0>0$ with
$$
         2-\epsilon<c_0 d_2<c_0 d_k<2-\epsilon/2 .
$$
Let $Q=2\operatorname{lcm}(h_1,\ldots,h_k)$ and round $c_0 G$
up to a multiple $U$ of
$Q\operatorname{lcm}(1,\ldots,\lfloor(\ln G)/2\rfloor)$.
By the prime number theorem $U=c_0G+O(G^{.6})$ for $G\ge G_0$.
The candidates are
$$
       N_i=U(Qt+h_i),\qquad f_i=b_it+1,\quad b_i=Q/h_i .
$$
For $f_i$ prime and $N_i\asymp X$,
$$
             \varphi(N_i)=\varphi(U)h_i(f_i-1)=\varphi(U)Qt.  \tag{5}
$$
Indeed every prime of $h_i$ divides $U$. The groups for distinct
$t$ are disjoint since $h_k<Q$.

Write $R=\lfloor(2-\epsilon/3)G\rfloor$. We will impose
$$
       2^R\mid a_{N_i-l}\qquad(1\le l\le R)
                                                                    \tag{6}
$$
unless $N_i-l$ is itself a candidate. We will also require all
$f_i$ to be rough as in the lemma, with $v_2(\varphi(f_i))\le B$.
In that case
$$
        v_2(a_{N_i})=v_2(\varphi(U)h_i)-1+v_2(\varphi(f_i))
                                                        =O(\ln G).
$$
For $i\ge2$ only the preceding candidate survives in
$P_{N_i-1}\bmod2^R$ since $Ud_i<R$ with room for this valuation
and $2Ud_2>R$. Thus
$$
          1+v_2(P_{N_i-1})=Ud_i+v_2(a_{N_{i-1}}).              \tag{7}
$$
These levels increase strictly since the consecutive spacings
differ by $2U$. They satisfy the bounds in (2) for $G_0$ large.
We will omit index 1 after requiring at least $r+1$ prime hits.

## 3. Two sets of forward terms

We prove a stronger assertion that will shorten the comparison
in Section 6. Put
$$
 V=\operatorname{lcm}(1,\ldots,\lfloor(\ln G)/2\rfloor),\qquad
 Z=T\ln L,\qquad Z_1=L^{.56},\qquad Y=e^{8T},\quad J=\lceil6T\rceil .
$$
Choose any multiple $A$ of $U$ between $L$ and $2L$.
This is possible since $U=O(T)$, and $V$ divides $U$.
At each of the $2k$ sites
$$
                        E_{i,a}=N_i+a,\qquad a\in\{0,A\},
$$
choose a target $\tau_{i,a}\in[A_0-4\delta,A_0-3\delta]$.
We will arrange
$$
           |2s_{E_{i,a}}/E_{i,a}-\tau_{i,a}|\le e^{-2T}         \tag{8}
$$
simultaneously. For (1) take $\tau_{i,0}=\tau$ for every $i$.
Within each set of sites the forward intervals can overlap.
The two sets are separated by $\asymp L$ since $G\le T$.

Work first with the normalized Euler products at $E_{i,a}+l$
for $1\le l\le J$. Replacing $(E_{i,a}+l)/E_{i,a}$ by one
in the weighted sum costs $O(1/X)$, and the geometric remainder
is $O(2^{-J})$. Omitting prime divisors above $Y$ costs
$O(L/Y)$ uniformly since each argument has $O(L)$ prime factors.

We build a progression $t=t_0+Wv$. Use the list $\mathcal D$ from
[the avoidance lemma](avoidance-transfer.md#1-setting-and-conclusion).
If there is a $d_*\le\exp(L^{.64})$ in that lemma, include it in
$W$ and write $p_*$ for its largest odd prime divisor. Otherwise
no $p_*$ is needed. In the first case $p_*\to\infty$ along the
scales concerned, since a primitive real conductor has squarefree
odd part, 2-part dividing eight, and $d_*$ exceeds every fixed
power of $L$ eventually.

At $p_*$ we can prescribe the local quadratic signs of **all**
$b_i t+1$ independently, while excluding $o(p_*)$ further classes.
Indeed the roots modulo $p_*$ are distinct for large $X$. Expanding
the $k$ sign indicators gives $p_*/2^k+O_k(\sqrt{p_*})$ solutions
after removing the roots, by the
[Weil character sum bound, Theorem 5](https://page.mi.fu-berlin.de/szabo/PDF/SubgraphsPNG.pdf#page=35)
on each nonempty product of the distinct linear factors.
We use this once the residues at the other components of $d_*$
are known, to achieve $\chi_*(b_i t+1)=-1$ for all $i$.

Include all primes through $Z_1$ in $W$. At primes through
$z=\lfloor(\ln G)/2\rfloor$ start with $t=0$ (including the
required lift at 2). These primes divide both $U$ and $A$,
so $E_{i,a}+l\equiv l$ there regardless of $t$. At
$z<p\le Z_1$ avoid the $k$ form roots and the first $J_1$
forward positions at every site, where $J_1$ is fixed with
$2^{-J_1}<\delta/10$. Take $G_0$ large enough that
$z>k+2kJ_1$ and $z>Q$. If $p\mid U$ the early positions are
automatically nonzero since $U\mid A$.
If $p_*\le Z_1$, make the sign choice at that prime last,
with the same forward exclusions when $p_*>z$. If $p_*>Z_1$
postpone its residue to Section 4.

Let $F_{i,a,l}$ be the product of $1-1/p$ over the prime divisors
through $Z_1$ just determined at $E_{i,a}+l$. We have
$$
 F_{i,a,1}=1,\qquad
 B_{i,a}=\sum_{l=1}^J2^{-l}F_{i,a,l},
 \qquad |B_{i,a}-A_0|\le 2^{-J_1}.
$$
Indeed the first $J_1$ products are exactly $\varphi(l)/l$.

## 4. Tuning one term per site

A prime $p>Z_1$ can divide any desired $E_{i,a}+1$ by one
choice of $t$ since $UQ=O(T)$. We require that this does not
hit a form root or any other **distinct** forward argument.
For each tuning site omit the primes dividing nonzero differences
between that argument and any candidate or any forward argument.
There are $O_k(T)$ omitted primes in total above $Z_1$ since
each difference is $O_k(L)$ and there are $2k$ tuning sites.
Omit $p_*$ too if present. Equality with a candidate is impossible
by the gap sizes and the separation of the two sets. Equality
with another forward argument occurs precisely at an earlier
site in the same set whose list reaches the tuned position.

For each $a$ solve backwards from $i=k$ to 1 for the desired
decreases $x_{i,a}$ of the weighted first terms:
$$
 x_{i,a}= B_{i,a}-\tau_{i,a}-
    \sum_{j>i,\ U(h_j-h_i)+1\le J}2^{-U(h_j-h_i)} x_{j,a}.    \tag{9}
$$
This accounts for every overlap. The sum of its geometric
coefficients is less than $1/10$ for $G_0$ large. It follows
inductively that $2\delta\le x_{i,a}\le5\delta$.
We need a product near $1-2x_{i,a}$ since the untouched
first factor is one and its weight is $1/2$.

Split the primes above $Z_1$ cyclically into $2k$ lists before
the omissions. For each site and its own list choose distinct
remaining primes with
$$
  0\le -\ln(1-2x_{i,a})-\sum_{p\ \mathrm{chosen}}\ln(p/(p-1))
       \le e^{-3T}.                                             \tag{10}
$$
Here are the cost and precision details. Through $L^{.61}$ each
list has available logarithmic mass
$\ln(.61/.56)/(2k)+o(1)$ by Mertens and monotonicity, since
the omissions cost $O_k(T/Z_1)=o(1)$. Choose $\delta$ so small
that this exceeds $-\ln(1-10\delta)$. Use successive primes until
the tolerance is met or the next step would overshoot.

If the remaining amount $y$ exceeds $e^{-3T}$ at overshoot,
put $w=1/y$. Then $w>p_{\rm next}-1$. Use an available prime in
$$
                    [w+w^{.95},\ w+2w^{.95}].
$$
There are $\gg_k w^{.95}/\ln w$ primes in the list there before
omissions by [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
at modulus four, with prime powers removed. This dominates
$T$ because $.56\cdot .95>1/2$. By $\ln(p/(p-1))=1/p+O(1/p^2)$,
the remainder is positive and $\asymp y^{1.05}$. Repeat until
the tolerance is met. The selected primes strictly increase
and $\ln w$ increases by at least a factor $1.02$ between steps.
The log product in this part is $O(T)$ since $w<e^{3T}$ before
a step. The initial part costs $O(L^{.61})$ by the prime number
theorem. All tuning primes are below $Y$.

Include these primes in $W$ and impose the indicated roots.
At any other prime of $d_*$ included above $Z_1$ avoid every
form root and all $2kJ$ forward arguments, possible since
$T=o(Z_1)$. If $p_*>Z_1$ do this there last with the required
quadratic signs. The tuning lists already omitted $p_*$.
All prescribed residues so far keep the forms units.

## 5. Completing the progression

So far the modulus $W_1$ is the least common multiple of
the primorial through $Z_1$, the tuning primes and the included
exceptional conductor if any. We have
$\ln W_1\le L^{.64}+O_k(L^{.61})$ and $v_2(W_1)\le3$.

For (6) use a fresh prime at each required distinct argument,
with
$$
         q\equiv1\bmod 2^{R+1},\qquad e^{30T}<q<2e^{30T}.
$$
These exist in abundance by the same
[prime-power modulus estimate](https://arxiv.org/pdf/2507.08296v2#page=4)
since $R\le2T$. Removing higher prime powers leaves exponentially
many primes in $T$. Omit all primes dividing any member of
$\mathcal D$ or $W_1$, at most $L^{O_k(1)}$ primes by
[the conductor count](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
Force $q\mid N_i-l$ by the unique class of $t$ modulo $q$.
This keeps all $f_j$ units since a simultaneous root would
require $q\mid U(h_i-h_j)-l$, a nonzero integer of size $O_k(T)$.
Each new prime gives $2^{R+1}\mid\varphi(N_i-l)$. Their effect
on the real comparison was already covered in the error from
primes above $Y$.

Take $W$ to be $W_1$ times these primes. Then
$$
 \ln W\le L^{.64}+O_k(L^{.61}+GT),\qquad W\le X^{.0005}
$$
on decreasing $c$. If $d\in\mathcal D$ and
$d/(d,b_i W)\le L^{J_0}$ in the notation of the avoidance lemma,
then $d\le b_i W_1 L^{J_0}<\exp(L^{2/3})$. Hence it must be
$d_*$. If $d_*$ was too large to be included, we actually had
$\ln W_1=O_k(L^{.61})$, contradicting $\ln d_*>L^{.64}$.
Thus only the included conductor with the favorable sign can
be an exception.

Let $0\le t_0<W$ solve the congruences. Take $t=t_0+Wv$ and
$x=\lceil 2.45 X/(UQW)\rceil$. Then $x\le v<1.05x$ gives
$2.4X\le N_i\le2.7X$, with $x$ in the range of the lemma.
At every remaining prime $Z<p\le Y$ outside $W$ exclude
the roots of all $2kJ$ forward arguments in addition to the
form roots, merging coincidences. The number of extra classes
is $O_k(T)$, so [the avoidance lemma](avoidance-transfer.md)
gives at least (3) parameters with all the required roughness,
prime and valuation conditions. Indeed $\ln(1/\mu)=O_k(T\ln L)$
and $x\asymp X/(UQW)$.

For these parameters the Euler products through $Y$ at the
forward arguments are exactly those specified in Sections 3–4.
The first term adjustments have errors $O(e^{-3T})$ by (10),
so (9) gives the target weighted sums with error $O_k(e^{-3T})$.
Adding $O(1/X+2^{-J}+L/Y)$ proves (8).

Select $r$ prime hits among indices $2,\ldots,k$. Pigeonhole
on their indices and the predecessor valuations in (7), at
bounded cost by the lemma. Relabel in order to get (1)–(3).
The difference estimate in (4) follows since $n_j-n_i=O_k(T)$.
For each group the [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths where the prescribed current position
is prime $3\bmod4$ and all others have even half-totient.
All positions lie in the legal range at both depths. Counting
incidences and keeping depths above a small multiple of the
mean proves the depth assertion, absorbing a factor $O(L)$
in (3).

## 6. A shorter comparison at the first split

Now take all $\tau_{i,A}$ equal. Write $M_0=\lfloor(2-\epsilon)G\rfloor$
and take
$$
 A=U\left\lfloor\frac{\log_2 X-M_0-2T}{U}\right\rfloor .
$$
This lies between $L$ and $2L$ eventually. Take $D$ in Section 2
large and then $G_0$ large so that $U\le T/10$.
For any selected pair $n_i<n_j$ let $m=m_i$, $e=n_i-1$,
$f=n_j-1$, $d=f-e$. Define
$$
     V_A=\sum_{l=1}^{A+1}2^{-l}(a_{e+l}-a_{f+l}).
$$
The first term vanishes. The exact remainder is
$$
     (s_e-s_f)-V_A=2^{-A-1}(s_{n_i+A}-s_{n_j+A}).
$$
By (8), after division by $2^m$ its absolute value is at most
$$
            O_k(X e^{-2T}2^{-A-m})\ll_k e^{-2T}2^{2.1T}
                  < e^{-T/2}                                   \tag{11}
$$
for large $X$. This is the purpose of the second set of sites.

Suppose $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational with odd
denominator part $q$. If $q\mid 2^d-1$, then $s_{e-m}-s_{f-m}$
is integral eventually since $s_v\equiv 2^{v-1}S\bmod1$.
Using $P_v+s_v=2^m(P_{v-m}+s_{v-m})$ and the first split (2)
gives $(s_e-s_f)/2^m\equiv1/2\bmod1$. Consequently
$$
                     \|V_A/2^m-1/2\|<e^{-T/2}.                 \tag{12}
$$
Here the norm is distance to the nearest integer. Once the pair
and level are known, the sum uses at most
$\log_2 X-(2-\epsilon)G-2T+2$ terms per endpoint.
The original [immediate test](local-equal-clusters.md#7-a-sufficient-test-at-the-initial-split)
had a fixed tolerance and saved only the level up to an additive
constant. Establishing the tail estimate (8) itself used much
more information than the terms in this comparison.

When $G\to\infty$, (1) makes every fixed positive integer
divide $d$ eventually. Thus **a violation of (12) on unbounded
scales with $G\to\infty$ would prove irrationality**. One may
also take a separate fixed $G$ for each proposed period and
test at arbitrarily large $X$. A single bounded gap need not
handle a general denominator.

This leaves a question about the actual weighted sums inside the
block. Their concentration in (12) would have to hold for every
one of the pairs produced above. We have no proof that any of
them escapes on arbitrarily large scales.

A [finite test](experiments/adjacent/tuned_clusters.md) checks
the shortening step on 4,566 pairs with measured tails. Two admit
a comparison with 14 terms saved per endpoint.

## 7. Changing the required answer while keeping the small primes fixed

Here is another consequence of independent targets in (8).
Take $G=\ln\ln X$ and the same $A,M_0$ as in Section 6.
For $y\in[1/4,1/2]$, take a common interior target $\tau$ in
(1) and for the second set of sites use
$$
   \tau_{i,A}=\tau+\frac{i}{k}y\frac{2^{A+M_0}}{X}
                       \qquad (1\le i\le k).
$$
These lie in the allowed interval for large $X$ if $\tau$ is
its midpoint. The initial choices through $Z_1=(\ln X)^{.56}$
in Section 3 are independent of $y$. In particular the two lists
of arguments in $V_A$ can have **identical divisibility data at
every prime through $Z_1$ across all the choices of $y$**, when
the same pair of candidate indices is used.

For two selected prime indices $i<j$ in the **original** numbering
let $n=N_i$, $n'=N_j$. Under rationality one must have
$$
 \left|\frac{4X}{n+A}\left\{\frac{V_A}{2^{M_0}}\right\}
                         -\frac{j-i}{k}y\right|<e^{-T/2},       \tag{13}
$$
where braces denote fractional part and $V_A$ uses $e=n-1,f=n'-1$.
Indeed $m>M_0$ makes $(s_e-s_f)/2^{M_0}$ an integer for large $X$
under rationality. Subtract the omitted tails and insert (8).
This gives
$$
 \frac{V_A}{2^{M_0}}\equiv
 \frac{n+A}{4X}\frac{j-i}{k}y
          +O_k\left(e^{-2T}2^{2.1T}+G2^{-A-M_0}\right)\pmod1.
$$
The main term stays in a fixed subinterval of $(0,1)$ depending
only on $k$. The error is $o(e^{-T/2})$, proving (13).

For example use a grid of step $e^{-.4T}$ in $[1/4,1/2]$.
For each grid value select the same two ranks, including the
prescribed odd one. Pigeonholing gives $\gg_k e^{.4T}$ grid
values with the same two original candidate indices and the same
levels by (7) and (1) of the avoidance lemma. The groups for each
value retain the lower bound (3). One can also keep one common
depth across the grid at a loss $O(L)$ in its size, by counting
incidences of grid values with the $\gg X/L$ good depths per value.
The intervals required by (13) are disjoint on this grid.

Thus rationality would require the actual earlier weighted sums
to distinguish these choices even after fixing the small prime
divisibility data. Those data do not determine the sums, so the
separation alone is consistent with rationality. A failure of (13)
on unbounded scales would suffice, just as for (12).
