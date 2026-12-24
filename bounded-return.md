# A strict drop and exact recovery with two bounded coefficients

The [equal-weight construction](power-returns.md) forces a two-step
return with nonzero increments. Here we force a **strict interior
drop with all three levels visible**, by allowing two bounded
integer coefficients. Their ratio can be as close to one as we
like. The bound depends on that tolerance and can be very large.
The proof uses no conjecture on simultaneous primes.

The idea comes from [proportional totients at consecutive integers](consecutive-growth.md#1-a-supply-of-consecutive-integers).
Three prime hits give two blocks whose four totients are all
linear in the **same** parameter, with zero constant terms.
We can then cancel their weighted sums with fixed coefficients.
Separate prime divisors at the two preceding integers control
the drop. We adjust the tails after the blocks at the same time.

## 1. Result

For $i\ge3$ put $a_i=\varphi(i)/2$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
For two centers and positive coprime integers $A,B$ write
$$
 D_j(f)=A f_{n+j}-B f_{v+j},\quad M_j=1+v_2(D_j(P)),
                    \quad e_j=D_j(s)/2^{M_j}.
$$
Fix $0<\epsilon,\eta<.01$. There exist a finite set of coefficient
pairs and constants $C,c>0$ with the following properties.
At every sufficiently large scale $X$ put
$$
             L=\ln X,\qquad T=c\sqrt L .
$$
We can choose one pair $A,B$ from the set, with $|A/B-1|<\epsilon$,
and one common level triple. At each of $\gg X/\ln X$ common
depths $K\in[X/C,CX]$ there are at least $X^{1-\eta}$ disjoint
pairs with
$$
 \begin{gathered}
 n,v\asymp X,\qquad 0<n-v<\epsilon v,\qquad
              A a_{n-1-K}-B a_{v-1-K}\text{ odd},\\
 2D_0(a)+D_1(a)=0,\qquad |D_0(a)|\asymp X,\\
 D_1(P)=4D_{-1}(P),\qquad D_1(s)=4D_{-1}(s),\\
 T\le M_{-1}\le CT,\qquad M_0=O(1),\qquad M_1=M_{-1}+2,\\
 0<D_{-1}(s)\asymp Xe^{-T},\quad |D_0(s)|\asymp X,\qquad
                  e_1=e_{-1}.
 \end{gathered}                                                   \tag{1}
$$
The two positions $n-1-K,v-1-K$ with weights $+A,-B$ stay legal
at all three depths $K,K+1,K+2$. The splits are actual
midpoints there. Either sign of $D_{-1}(s)$ is available,
with the positive version written above.

Thus on an unbounded sequence one fixed pair of coprime weights
works. The middle error exceeds the endpoint errors in magnitude
by a factor $\exp(\Theta(\sqrt L))$. The endpoint errors still
grow as $X\exp(-\Theta(\sqrt L))$, so (1) does not prove
irrationality.

## 2. A tuple with close gaps and different ratios

Choose a sufficiently large fixed $k$ for three prime hits in
[the relative sieve](avoidance-transfer.md#1-setting-and-conclusion)
with $r=2$. Put $f(d)=\varphi(d)/d$ and
$\rho=\prod_{p\le k}(1-1/p)$. Choose a small constant
$0<\xi<\epsilon/100$. There are fixed positive integers
$b_1<\cdots<b_k$ with the following properties. For each edge
$e=(i,j)$, $i<j$, write
$$
  g_e=b_j-b_i,\qquad u_e=b_i/g_e,\qquad
                 R_e(h)=b_i+h g_e\quad(h\in\mathbb Z).
$$

1. $u_e$ is an integer greater than two. For $i<j<l$ the
   gaps $g_{ij},g_{il}$ have ratio between $1-\xi$ and $1+\xi$.
2. $1-\xi<f(u_e)\le1$ and
   $(1-\xi)\rho<f(u_e+1)\le\rho$. For fixed $i$ the ratios
   $f(u_{ij}+1)/f(u_{ij})$ are distinct as $j$ varies.
3. $R_e(h)$ is a vertex $b_s$ only for $h=0,1$.
   Each of $R_e(-1),R_e(2)$ is absent from every other edge's
   entire progression. More generally we can require this
   for any fixed finite list of $h\ne0,1$ specified before
   construction.

To prove this, choose a large fixed $P>k$ and give each edge
its own distinct prime $p_e>P$, larger than $2+|h|$ for the
specified shifts. Choose preliminary offsets $h_i$ with
the following residues.

* For $p\le k$ take $h_i=p^i\bmod p^{k+1}$.
* For $k<p\le P$ take distinct nonzero residues.
* At $p_e$ the endpoints have residues $0,p_e\bmod p_e^2$.
  Give all other indices distinct nonzero residues modulo $p_e$
  so that $h_a+h(h_b-h_a)$ is nonzero modulo $p_e$ for
  every other edge $(a,b)$ and every specified $h$.

The last step is possible by choosing the primes large enough.
After the endpoints are fixed each forbidden equality is a
proper hyperplane on the remaining residues. We include $-1,2$
in the list. Choose the offsets in separate intervals of
length $\gg_{k,\xi} H$ within $[1,H]$ for a sufficiently large
$H$, so that the consecutive gaps decrease geometrically with
ratio at most $\xi/4$. This gives the gap condition.

As in [the gap selection argument](extra-bits.md#3-which-factors-survive-division-by-the-gap),
choose independently and uniformly among the representatives
in these intervals. Outside the specified primes the probability
that a prime $p$ divides two distinct gaps is at most
$O_{k,\xi}((1/p+M/H)^2)$ for the fixed CRT modulus $M$.
Also its probability of dividing some gap is $O_{k,\xi}(1/p+M/H)$.
Summing through $H$ gives probability $O_{k,\xi}(1/P)+o(1)$
of a double hit and expected reciprocal sum $O_{k,\xi}(1/P)+o(1)$
of the primes above $P$ hitting any gap, including the finitely
many designated primes. Hence choose the offsets with no
unwanted double hits and reciprocal sum below $\xi/4$.

Translate by $D$ to $b_i=D+h_i$. Take $D=0\bmod p^{k+1}$ at
$p\le k$ and $D=0\bmod p$ at $k<p\le P$. At each larger prime
power dividing a gap prescribe $D=-h_i$ modulo that power,
using either endpoint of its unique edge. At $k$ further
distinct primes larger than $H$ prescribe divisibility of
one $b_i$ apiece, with total reciprocal cost below $\xi/4$.
All conditions are compatible. We can take $D$ arbitrarily
large with total reciprocal sum of other primes dividing any
$b_i$ below $\xi/4$. Indeed in $N$ consecutive representatives
of the final fixed progression starting at its first positive
member the expected sum from unassigned primes above $P$ is
$$
      \ll_k\sum_{p>P}1/p^2+O_k(N^{-1}\ln\ln N),
$$
for large $N$ with the progression fixed. This proves the claimed
Euler factor bounds since $v_p(b_i)=i$ and $v_p(g_{ij})=i$ at
$p\le k$. The private prime of $b_j$ divides $u_{ij}+1$ and
neither multiplier of an edge $(i,l)$ with $l\ne j$. Products
of $(p-1)/p$ with signed integer exponents have unique exponents,
by taking the largest prime with a nonzero exponent in a
relation. This proves distinctness. Finally reduction modulo
$p_e$ or the prime of the other edge proves property 3.

## 3. The weighted cancellation

Take $F$ a fixed common multiple of the $b_i$ times a sufficiently
large fixed power of two and the product of primes through $k$.
Set
$$
 p_i(t)=1+(F/b_i)t,\qquad
       n_e=(Ft+b_i)/g_e=u_e p_i(t),\qquad n_e+1=(u_e+1)p_j(t).
$$
The roots of $n_e+h$ correspond to $R_e(h)$ in the coordinate
$-Ft$. At simultaneous prime hits on an edge, for large $t$,
$$
  a_{n_e}=\frac{Ft}{2g_e}f(u_e),\qquad
  a_{n_e+1}=\frac{Ft}{2g_e}f(u_e+1).
$$
Write $C_e=2f(u_e)+f(u_e+1)$, $w_e=C_e/g_e$. Three hits
$i<j<l$ give edges $e=(i,j)$ and $e'=(i,l)$. Set
$$
         n=n_e,\qquad v=n_{e'},\qquad
         A/B=w_{e'}/w_e
$$
in lowest terms. The gap and Euler bounds give the required
closeness of both ratios. In fact $n/v=g_{e'}/g_e$ since
the numerators coincide. These data give
$$
       2D_0(a)+D_1(a)=0,\qquad D_0(a)=d_{e,e'}t
$$
for a nonzero rational $d_{e,e'}$, by property 2. We take
$t$ odd, so $v_2(D_0(a))$ is bounded over the finite list
of possibilities. The two return identities follow by
$P_i=2P_{i-1}+a_i$ and $s_i=2s_{i-1}-a_i$.

Here is the exact obstacle to unit weights in this tuple.
For two edges with common first vertex,
$$
       b_i w_e=2\varphi(u_e)+\varphi(u_e+1)-f(u_e+1).
$$
The fractional part determines $f(u_e+1)$ since it lies
strictly between zero and one. Thus $A=B$ would require equal
prime supports of $u_e+1,u_{e'}+1$ and equal integer weighted
sums. The private prime of $b_j$ prevents that equality here.
This explains why increasing the accuracy of the ratio alone
does not make these coefficients units.
The [shared-prime search](experiments/adjacent/returns/shared.md)
exhibits individual pairs meeting the equality condition, including
two finite returns with strict drops. The tuple proof needs
control over which prime candidates succeed to use such pairs.

## 4. Prescribing the tails after the return

Number the $s=\binom k2$ edges by distinct integers $r_e$ from
$1$ through $s$, in decreasing order of the gaps, breaking
ties arbitrarily. Thus $r_e>r_{e'}$ for the comparison in
Section 3. For a small fixed $\lambda>0$ to be chosen, the targets
are
$$
       \tau_e=C_e(\lambda+r_e e^{-T}),\qquad
              2s_{n_e+1}/(n_e+1)=\tau_e+O(e^{-2T}).             \tag{2}
$$
We may negate the $r_e$ in these real targets for the negative
version of (1). The ranks for the divisibility conditions below
stay positive. Substitution in Section 3 gives
$$
       D_1(s)=\frac{Ft}{2} A w_e (r_e-r_{e'})e^{-T}
                                       +O(Xe^{-2T}+1)
$$
for $t\asymp X$. This gives the real conclusions of (1) since
$D_1(s)=4D_{-1}(s)$ and $D_0(s)=2D_{-1}(s)-D_0(a)$.

Here are the details ensuring we can reach all targets at once.
Use [the tuning argument](tuned-clusters.md#3-two-sets-of-forward-terms)
with
$$
       Z=T\ln L,\qquad Z_1=L^{.56},\qquad
                  Y=e^{8T},\qquad J=\lceil6T\rceil .
$$
We work with the first $J$ terms
$\sum_{l=1}^J2^{-l}f(n_e+1+l)$, using primes through $Y$.
The errors in (2) from these replacements are
$O(1/X+2^{-J}+L/Y)=o(e^{-2T})$.
We put $t=t_0+Wz$ and use the conductor list $\mathcal D$
and possible exceptional conductor $d_*$ from
[the relative sieve](avoidance-transfer.md#1-setting-and-conclusion).
Include all primes through $Z_1$ in $W$. If $d_*$ exists and
$d_*\le\exp(L^{.64})$, also include $d_*$ in $W$.
The largest odd prime $p_*$ of this included conductor tends to
infinity if present. At that prime we can prescribe the quadratic
signs of all the $p_i(t)$ and avoid $o(p_*)$ other classes,
as [in the same tuning argument](tuned-clusters.md#3-two-sets-of-forward-terms).
The forms have fixed distinct roots at sufficiently large primes.
Expanding the sign indicators and using the Weil bound leaves
$p_*/2^k+O_k(\sqrt{p_*})$ solutions before the extra exclusions.
Choose that residue after the others on the conductor to give
$\chi_*(p_i(t))=-1$ for every $i$.

### Fixed choices and room for correction

At every prime keep all $p_i(t)$ units when choosing a residue.
First fix the classes at all primes through a large fixed constant
$P$, including all primes of $F$. Use $t=0$ modulo the odd primes
and $t=1\bmod 8$. The factor at two is harmless since $F/b_i$
is even. Increase $F$ by a fixed power of two at the outset so
that $v_2(F/g_e)>v_2(u_e-1)$ on every edge. Choose $P$ larger
than the number of vertex, predecessor and first forward forms
together. Beyond $P$ their roots are nonconstant in the parameter,
and we always avoid the predecessors $n_e-1$ except for the
specific divisors in Section 5.

At present the weighted first terms $2^{-1}f(n_e+2)$ computed
through $P$ are bounded below by a fixed positive number.
Choose $\lambda$ so small that they are all above $2\lambda C_e$.
Let $\delta>0$ be sufficiently small in terms of the fixed data.
We arrange with finitely many further primes that

* the weighted first terms are between
  $(1+3\delta)\lambda C_e$ and $(1+4\delta)\lambda C_e$,
* the aggregate of the remaining terms on each edge is below
  $\delta\lambda C_e$.

For the first assertion use primes at the root of $n_e+2$ until
the product enters the indicated interval. By property 3 this root
is distinct over the rationals from all other first terms, every
vertex and every predecessor. We may skip finitely many primes
and start with arbitrarily small steps, since $\sum_p1/p$ diverges.
For the second assertion first truncate at a fixed index with
geometric remainder below half the budget. Make each of the
finitely many terms small by the same operation. Their roots
are distinct from vertices, predecessors and all first terms.
Coincidences among these later terms can only help. Unused primes
above $P$ through $Z_1$ avoid the first terms, vertices and
predecessors. Use the sign choice at $p_*$ last if $p_*\le Z_1$,
with the same exclusions. All fixed choices use only bounded primes,
eventually smaller than $p_*$.

### Fine adjustment

Let $B_e$ be the current truncated sum using primes through $Z_1$,
and $H_e$ its weighted first term. For large $X$,
$$
        2\delta\lambda C_e<B_e-\tau_e<6\delta\lambda C_e .
$$
Decrease just the first term by this amount to accuracy $O(e^{-3T})$.
For each edge use a separate list of primes above $Z_1$, omitting
$p_*$ if present and any prime that would give another hit on a
vertex, a predecessor or **any** other forward term through $J$.
All relevant root differences are nonzero integers of size
$O_{F,k}(J+1)$ by property 3, in the coordinate $-Ft$.
In fact they are smaller than $Z_1$ eventually.

Apply [the product approximation in Section 4](tuned-clusters.md#4-tuning-one-term-per-site)
to the logarithmic target
$$
             -\ln\big(1-(B_e-\tau_e)/H_e\big)=O(\delta).
$$
For clarity, splitting the primes cyclically into $s$ lists gives
each list mass $\ln(.61/.56)/s+o(1)$ through $L^{.61}$.
Choose $\delta$ small enough for this to suffice. Take successive
steps $\ln(p/(p-1))$ until the next would overshoot. With residual
$y>e^{-3T}$ and $w=1/y$ take a prime in the list between
$w+w^{.95}$ and $w+2w^{.95}$, as justified by the short interval
prime estimate there. The new residual is $\asymp y^{1.05}$.
Iterate to the tolerance. This costs $O_k(L^{.61}+T)$ in log
modulus, and all selected primes are below $Y$.

Include these primes in $W$ and impose the required roots. At any
remaining prime of the included conductor above $Z_1$ avoid all
the $O_k(J)$ forward arguments and the vertices and predecessors.
If $p_*>Z_1$ do this there last with the required signs. The
modulus $W_1$ at this stage satisfies
$$
      \ln W_1\le L^{.64}+O_{F,k}(L^{.61}),\qquad v_2(W_1)=3.
$$
We take the least common multiple throughout. If the conductor
was absent or too large to include, $\ln W_1=O_{F,k}(L^{.61})$.
It remains to exclude unassigned prime divisors through $Y$ on
the forward arguments. We do that after fixing the preceding
block.

## 5. Setting the levels before the two steps

Set
$$
       m_e=\lceil(r_e+1)T\rceil,\qquad R=\lceil(s+4)T\rceil .
$$
For each distinct expression $n_e-h$, $1\le h\le R$, take a
fresh prime $q\in(\exp(20R),2\exp(20R)]$. Require
$$
     v_2(q-1)=m_e\quad(h=1),\qquad
     v_2(q-1)=R+1\quad(h>1).
$$
For exponent $d$ use the class $1+2^d\bmod 2^{d+1}$ and
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4),
as in [the large prime argument](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem).
The modulus is less than the tenth root of the prime scale.
There are exponentially many choices in $R$ even after removing
higher prime powers. Omit divisors of $W_1$ and of every
conductor on the list $\mathcal D$, costing only $L^{O_k(1)}$
primes. Impose $q\mid n_e-h$. By property 3 the predecessors
with $h=1$ have distinct roots disjoint from every other backward
shift, and all backward shifts avoid the vertices. The nonzero
root differences in the coordinate $-Ft$ are $O_{F,k}(R)$.
Thus the prescriptions are consistent even when some shifts
with $h>1$ coincide. These primes exceed $Y$.

Multiply $W_1$ by all these primes to obtain $W$, with
$\ln W\le L^{.64}+O_{F,k}(L^{.61}+T^2)$. Choose $c$ sufficiently
small that $W\le X^{\min(.0005,\eta/4)}$. Set $0\le t_0<W$
by the Chinese remainder theorem and use $t=t_0+Wz$ with
$x=\lceil X/W\rceil$ and $x\le z<1.05x$.

All conditions of [the relative sieve](avoidance-transfer.md#1-setting-and-conclusion)
hold with fixed multipliers $F/b_i$. Indeed $W$ contains every
prime through $Z=T\ln L$, and for the constant $J_0$ of that lemma,
$d\in\mathcal D$ and $d/(d,WF/b_i)\le L^{J_0}$ would force
$d\le W_1 F L^{J_0}<\exp(L^{2/3})$ by the exclusions at the
fresh primes. It must then be the exceptional conductor. If it
had been too large to include, $W_1 F L^{J_0}<\exp(L^{.64})$
would rule it out as well. The included conductor has the
required signs.

At every prime through $Y$ outside $W$ exclude all vertex roots
and all forward roots from Section 4. After removing repetitions
let $j_p$ count the extra classes, so $j_p=O_k(T)$. By the lemma
there are at least a constant times
$$
   \mathcal N=\mu (W/\varphi(W))^k x/L^k,\qquad
   \mu=\prod_{\substack{p\le Y\\p\nmid W}}
                    \left(1-\frac{j_p}{p-k}\right)=X^{-o(1)}    \tag{3}
$$
parameters with at least three prime hits and all the exclusions.
The product estimate follows from $\ln(1/\mu)=O_k(T\ln L)$.
Every one has (2).

## 6. Controlling the other factors in the predecessors

We show on all but $o(\mathcal N)$ of these parameters that
$$
       v_2(\varphi(n_e-1))=m_e+O_k((\ln L)^2)
                                      \qquad\text{for every }e.   \tag{4}
$$
A direct exceptional-set estimate over all integers could lose
the small factor $\mu$. We keep the exclusions in the upper
bound, including when switching from a large prime to its cofactor.

For any progression of $z$ of step $d\le X^{.6}$ the number of
parameters in (3) on it is at most
$$
    \ll_k \frac{x\mu}{d}\,C(d),\qquad
    C(d)=\prod_{\substack{p\mid d,\ p\le Y\\p\nmid W}}
                     (1-(k+j_p)/p)^{-1}.                        \tag{5}
$$
Indeed discard tests at primes dividing $d$, and apply the
[upper inclusion-exclusion polynomials in prime bands](avoidance-transfer.md#3-relative-polynomial-estimates)
to the remaining tests in the integer model. Their independent
mean is at most $(1+o(1))\mu C(d)$, by dropping the factor
$\prod_{p\le Y,p\nmid W}(1-k/p)\le1$ from the full product.
Each monomial has modulus at most $X^{.001}$ coprime to $d$,
and the rounding error is $O(X^{.004})$ as in
[the progression calculation](avoidance-transfer.md#4-passing-the-event-through-the-weights).
This is negligible even for the largest $d$. For later use
$$
               \sum_{w\le X} C(w)/w\ll_k L.                    \tag{6}
$$
This follows by expanding the product over $p\mid w$,
since $C(p)=1+O_k(T/p)$ at the tested primes $p>Z_1$,
and $T\sum_{p>Z_1}p^{-2}=o(1)$.

Fix one predecessor $N=n_e-1=az+b_0$ where $a=FW/g_e$.
Here $a$ has the prime support of $W$ and $v_2(a)=O_F(1)$.
Write $g=(a,b_0)=(N,a)$. Among the prime factors of $a$,
only the prescribed prime for this predecessor and primes
through the fixed cutoff $P$ can divide $N$. The first contributes
exactly $m_e$ to $v_2(\varphi(N))$ even if repeated. The others
contribute $O_{F,P}(1)$ since $v_2(N)=v_2(u_e-1)$.

Put $B_0=\ln L$. Outside $o(\mathcal N)$ exceptions there are
$O_k(B_0)$ distinct prime divisors of $N$ outside $a$.
Indeed if there are $4h$ or more for $h=\lceil C_1 B_0\rceil$,
the smallest $h$ have product at most $N^{1/4}\le X^{.3}$.
Each such product specifies one progression. By (5) and (6)
or directly by Mertens' estimate, their count is at most
$$
           \ll_k x\mu\frac1{h!}
                      \left(\sum_{p\le X} C(p)/p\right)^h
                    =o(\mathcal N)
$$
for large enough $C_1$, since the sum is $B_0+O_k(1)$.

We can also exclude any $p\mid N$, $p\nmid a$ with
$p\equiv1\bmod 2^b$ where in this calculation we use
$b=\lceil C_2 B_0\rceil$ as a bit threshold. For $p\le\sqrt X$, (5) gives total cost
$O_k(x\mu L2^{-b})$ by summing over all integers $1+2^b j$
with $j\ge1$ through $\sqrt X$.
For $p>\sqrt X$ write $N=pw$, so $w\ll_F\sqrt X$ and
$(a,w)=g$ since $p\nmid a$. The necessary condition
$N\equiv w\bmod 2^b w$ gives at most one progression of step
$d=2^b w/(a,2^b w)$ with
$$
               2^{b-O_F(1)}w/g\le d\le X^{.6}.
$$
Since $g\mid a$ and $2\mid W$, we have $C(d)=C(w/g)$.
Sum (5) over the multiples $w$ of $g$ using (6), for the
same bound $O_{F,k}(x\mu L2^{-b})$. This is $o(\mathcal N)$
for sufficiently large $C_2$. Summing over the fixed set of
edges proves (4).

## 7. Reading the drop and taking common depths

The primes on $n_e-h$ for $2\le h\le R$ give
$P_{n_e-1}\equiv a_{n_e-1}\bmod 2^R$ by the recurrence.
Thus $1+v_2(P_{n_e-1})=m_e+O((\ln L)^2)$ by (4).
For $e,e'$ from Section 3 the two ranks differ. The valuation
gap is at least $T-O((\ln L)^2)$ and the finitely many
coefficients change each valuation by only $O(1)$. Hence
$M_{-1}=\min(m_e,m_{e'})+O((\ln L)^2)$.
The middle level is exactly $1+v_2(d_{e,e'})$ since $t$ is
odd and $D_0(P)=2D_{-1}(P)+D_0(a)$. The last level is
$M_{-1}+2$ by exact cancellation.

Retain one triple of hits and one starting level by pigeonholing
at cost $O_{F,k}(T)$, leaving $\ge X^{1-\eta/2}$ parameters.
Both center maps are injective, so a greedy selection at constant
cost gives disjoint pairs. For each pair use depths
$.38v\le K\le.40v$. The positions $n-1-K,v-1-K$ are in the
legal interval $[K'+3,2K'+2]$ for $K'=K,K+1,K+2$, by the
ratio bound. Choose a position with odd coefficient to be prime
$3\bmod4$ and require the other half-totient even. The
[translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ such depths per pair. Counting incidences
over $O_{F,k}(X)$ depths gives $\gg X/\ln X$ common depths
with at least $X^{1-\eta}$ pairs. At depth $K+1+j$ the two
weighted columns reduce to $D_j(P)$ modulo $2^{K+1+j}$.
This proves all the claims in (1).
