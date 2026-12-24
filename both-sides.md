# Shrinking both errors at adjacent midpoints

Let
$$
 a_n=\varphi(n)/2,\quad P_n=\sum_{i=3}^n2^{n-i}a_i,\qquad
 s_n=\sum_{l\ge1}2^{-l}a_{n+l},\quad D_n=s_n-s_{n-1}.
$$
The [higher midpoint construction](higher-side.md) makes one
error small relative to $n$. To do this for both, the identity
$$
                2D_n-D_{n+1}=a_{n+1}-a_n
$$
requires a close match between consecutive totients. We can
arrange that match before selecting any prime hits.

## 1. Result

There are absolute $k,C$ such that for every $\eta>0$ we can
choose $c=c(\eta)>0$ with the following property. Set
$$
 L=\ln X,\qquad B=\ln L,\qquad G=\lfloor c\sqrt L\rfloor.
$$
For every sufficiently large $X$ choose either parity and
**any** $x_0,x_1\in[-1/8,1/8]$, possibly depending on $X$.
There is a common $G\le m\le CG$ and there are at least
$X^{1-\eta}$ distinct $n\in[X,8kX]$ of the required parity
with $a_{n+1}\gg n$ and
$$
 \begin{gathered}
 v_2(P_{n-1})\ge m+G,\qquad
 v_2(a_n)=v_2(a_{n+1})=v_2(P_n)=v_2(P_n-P_{n-1})=m-1,\\
 v_2(a_n+a_{n+1})=v_2(P_{n+1}-P_n)=m+G-1,\\
 \left|D_{n+i}/a_{n+1}-x_i\right|<e^{-2G}\qquad(i=0,1).
 \end{gathered}                                                   \tag{1}
$$
For example, take $x_i=\sigma_i e^{-G}$ with independent
$\sigma_i=\pm1$. Then $D_{n+i}=(\sigma_i+o(1))a_{n+1}e^{-G}$.
Taking both targets zero gives a smaller upper bound.

There are $\gg X/\ln X$ choices of a **single depth** $K$,
each with at least $X^{1-\eta}$ disjoint triples of positions
realizing (1). At each triple $q-1,q,q+1$, the pairs
$(q,q-1)$ and $(q+1,q)$ with coefficients $+1,-1$ have odd
pairing and exact midpoints at bits $m,m+G$ respectively.

Indeed it suffices to prove the center count with $\eta/2$,
choosing $c$ accordingly. For each of the $N$ centers take
$0.38n\le K\le0.40n$ with $q=n-K$ prime $11\bmod20$. There
are $\gg X/\ln X$ such depths per center. The half-totients
on the triple are even, odd, even. The positions are legal,
and the weighted column at $u$ agrees with $P_{u+K}$ modulo
$2^K$ as in [the fixed gain result](extra-bits.md#1-statement).
There are $O_k(X)$ possible depths in all. Counting incidences,
depths with fewer than $X^{1-\eta}$ centers contribute
$O_k(X^{2-\eta})=o(NX/\ln X)$, and the others each contribute
at most $N$. At a fixed depth distinct centers have distinct
$q$ in the same class modulo 20, so the triples are disjoint.

## 2. Approximating a real product with a bounded cost in bits

Split the primes above a large fixed $P$ cyclically into
$r+k$ lists, $r=\binom{k}{2}$. In one such list allow deletion
of $O_k(\sqrt w)$ primes in each $(w,2w]$, uniformly for
$w\ge P$. Write $\lambda(p)=-\ln(1-1/p)$. For any
$0\le y_0\le 1/10$ one can choose a finite set $E$ of the
remaining primes such that
$$
 \begin{aligned}
 0\le y_0-\sum_{p\in E}\lambda(p)&\le e^{-3G},&
 \sum_{p\in E}\ln p&\ll_k G,\\
 \sum_{p\in E}p^{-1/2}&\ll_{k,P}1,&
 \sum_{\substack{p\in E\\p\le B^2}}\ln p&=o(B).
 \end{aligned}                                                    \tag{2}
$$
In particular $\sum_{p\in E}1/p\le y_0$.

First take successive available primes as long as their
logarithmic steps fit, stopping at the first overshoot or on
reaching the tolerance. This part stays below a fixed bound
depending on $P,k$, since the list has divergent reciprocal
sum and the deleted sum is $O_k(P^{-1/2})$ by dyadic summation.
If the remaining amount $y$ exceeds $e^{-3G}$, put $z=1/y$.
At the first overshoot $z>p_{\rm next}-1$. Choose an available
prime in
$$
                [z+z^{4/5},\,z+2z^{4/5}].
$$
There are $\gg_k z^{4/5}/\ln z$ primes of the list there before
deletions, by
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
at modulus four and cyclic assignment. Prime powers with exponent
at least two cost $O(\sqrt z\ln^2 z)$ in the weighted count.
The deletions cost $O_k(\sqrt z)$. For $P$ sufficiently large,
$$
       \tfrac12 y^{6/5}\le y-\lambda(p)\le 3y^{6/5}\le y^{11/10},
$$
by $\lambda(p)=1/p+O(1/p^2)$. Repeat with this new remainder.
The primes strictly increase, and $\ln z$ increases by at least
a factor $11/10$ each time. Its last value before a choice is
at most $3G$. The geometric bound on the sum of logarithms
gives (2), including the bound $O_k(\ln B)+O_{k,P}(1)$ for
the part through $B^2$. The fixed initial cost is absorbed
in $O_k(G)$ for sufficiently large $X$.

## 3. Initial data and uniformity

Write $f(w)=\varphi(w)/w$. The two real targets for our
construction are
$$
 R=1-2x_0+x_1,\qquad S_0=1+2x_1 .
$$
Choose $k$ as in [the transfer](maynard-transfer.md) and fix
$0<\tau<10^{-8}/(1+k)^3$. Cover the compact target square by
finitely many neighborhoods of reference points for which
$|R/R^*-1|,|S_0/S^*-1|<\tau$, using stars for the reference
ratios. Make the following choices once per reference point
and parity. This allows fixed constants and thresholds to be
uniform in the actual targets.

Use the [fixed construction](extra-bits.md) with gain one,
the given parity, targets $R^*,S^*$ and tolerance $\tau$.
Use the [initial forward adjustment](tuple-density.md#4-arranging-the-hypotheses)
and omit the backward conditions for now. For a pair $e=(i,j)$,
$i<j$, let $g_e=h_j-h_i$ and use the reserved products
$A_e,B_e$ of the fixed construction. Write
$$
 \rho=\prod_{p\le k}(1-1/p),\qquad
 U_e=\frac{f(A_e)}{f(B_e)}
 \begin{cases}
 1/\rho&\text{for odd centers},\\
 \rho&\text{for even centers}.
 \end{cases}
$$
Use superscript $0$ for initial data. We have
$$
 |U_e^0/R^*-1|<\tau,\qquad |f(d_i^0)/\beta-1|<\tau
$$
with a fixed common $\beta>0$. Put $b_e^0=f(d_j^0/g_e^0)$.
For $n_e=(t+h_i)/g_e$ let $F^{(P)}_{e,l}$ be the product in
$f(n_e+1+l)$ through primes $P$. The first product is within
one percent of $2.5 S^* b_e^0$, and the terms from $l=2$ on
have total weight $\sum_{l\ge2}2^{-l}F^{(P)}_{e,l}<0.05 S^* b_e^0$,
by controlling a fixed list and allowing its full geometric tail.

Take $P$ larger than all primes used, as large as necessary for
(2) and the sampling below. When enlarging it avoid the vertices
and first forward offsets at unassigned primes. As in
[the preservation of fixed data](growing-extra-bits.md#2-keep-the-real-conditions-at-fixed-primes)
retain the old prime parts of $d_i$ through $P$ and the old
classes of $h_i,t$ at each such prime $p$ modulo
$p^{1+\max_i v_p(d_i^0)}$. These classes preserve the gap
valuations and all the tests through $P$ in the forward products.

### Avoiding an exceptional conductor

Use $H=1000k^2$ and $J_0=10H$ for $H,J$ in
[the progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
If $d_*$ exists, reserve a set $\mathcal R$ of its odd prime
factors above $B$ with product exceeding $L^{2J_0}$, stopping on
first crossing. Otherwise use the empty set. As in
[the core progression](gain-scale.md#3-choosing-the-core-progression),
this is possible, $|\mathcal R|\ll_k B/\ln B$ and
$\sum_{p\in\mathcal R}1/p=o(1)$.

In (2) forbid all members of $\mathcal R$ above $B^2$.
These give $O_k(\sqrt w)$ deletions on each $(w,2w]$ since
a deletion requires $2w>B^2$. Remove any members used by (2)
through $B^2$ from the reserve as we go. The loss in the
logarithm of the product over all $r+k$ applications is $o(B)$.
Thus the remaining product still exceeds $L^{J_0}$ if there is
an exceptional conductor. All other new prime choices and the
random gaps below avoid the remaining reserve.

## 4. Tuning the ratios and preserving the gain

**Pair factors.** For each pair use its own list in (2) with
$y_0=|\ln(U_e^0/R)|\le4\tau$. Adjoin the selected primes to
$A_e$ if the ratio is too high, or to $B_e$ if too low.
The logarithmic error is now at most $e^{-3G}$. To restore the
exact binary condition write this intermediate $U_e=2^b u$
with $u$ a 2-adic unit. Here $|b|=O_k(G)$ by the log cost in
(2). Choose positive $l,l'=O_k(G)$ with $b+l-l'=0$ and adjoin
two fresh primes $q,q'$ to $A_e,B_e$ respectively with
$$
 f(q)\equiv 2^l u^{-1}(-1+2^G)\pmod{2^{l+G+1}},\qquad
 f(q')\equiv 2^{l'}\pmod{2^{l'+G+1}} .
$$
Each asks for one odd class, since $f(q)=1-1/q$. Use the
prime-power progression estimate cited in Section 2 in
$(2^{D_0G},2^{D_0G+1}]$, with $D_0=D_0(k)$ so large that
the moduli are below the tenth root of the interval length
and the primes exceed $e^{4G}$. This leaves exponentially many
choices after excluding the reserve and all primes used so far.
Thus simultaneously
$$
     U_e=R+O(e^{-3G}),\qquad U_e\equiv -1+2^G\pmod {2^{G+1}}.
                                                                    \tag{3}
$$

**Gaps.** At all new pair primes impose the
[reserved classes on the offsets](extra-bits.md#3-which-factors-survive-division-by-the-gap)
modulo their squares. Together with the classes through $P$
this gives $M_0$ with $\ln M_0\asymp_k G$. Set $U=M_0^3$.
Independently sample $h_i$ in its class in $[2iU,(2i+1)U)$.
Use $T=3G,\ J=\lceil10T\rceil,\ Y=e^{10T}$ for the
[collision calculation](tuple-density.md#4-arranging-the-hypotheses).
We can require all the following.

* No unassigned prime divides two gaps, and no remaining
  reserved conductor prime divides any gap.
* Among primes outside $M_0$ the sum of $p^{-1/2}$ over
  collisions in that calculation is below $1/4$, including
  **all** gap primes outside $M_0$ even above $Y$.

Indeed the collision estimate there sums up to $O_k(U(J+1))$
after excluding exact coincidences. Its expectation can be
made arbitrarily small by increasing $P$ at the outset. The
other failure probabilities are $O_k(1/P+1/M_0)$ and
$O_k(\sum_{p\in\mathcal R}(1/p+M_0^{-2}))=o(1)$, respectively.
In particular the unassigned gap primes have reciprocal sum
below $1/(4\sqrt P)<\tau$.

**Individual factors.** Keep all multiplier parts through $P$.
Above $P$ take the incident gap factors and the extra copy of
each new pair prime on the prescribed side. Add a distinct
private prime above $\max(3kU,e^{4G})$ to each multiplier,
within twice this bound, so it exceeds its offset. Denote the
results by $\widetilde d_i$. The loss in $f$ comes only from
new primes. By (2), the pair corrections cost $\le4r\tau$ in
reciprocal sum, the other gap primes cost $<\tau$ and the
large primes cost $o(1)$. Thus
$$
      |\ln(f(\widetilde d_i)/\beta)|<10(1+k)^2\tau .
$$
Set $\beta'=\beta\exp(-20(1+k)^2\tau)$. Use the list of
index $i$ in (2) with
$y_0=\ln(f(\widetilde d_i)/\beta')\in[0,30(1+k)^2\tau]$.
Forbid all gap primes. The pair lists are disjoint from
these lists, and the other gap primes above $P$ remove at most
$\sqrt{2w}/4$ choices in $(w,2w]$. Also omit the finitely
many private primes already used. Multiply by the selected
primes to get $d_i'$ with
$$
           f(d_i')=\beta'(1+O(e^{-3G})),\qquad
           h_i<d_i'\le\exp(O_k(G)).
$$

**Balancing.** Apply [the balancing congruence](extra-bits.md#4-equalizing-the-factors-at-the-individual-indices)
with these $d_i'$. The $2$-adic valuations of $\varphi(d_i')$
and $h_i/d_i'-1$ are $O_k(G)$, since the latter numerator is
nonzero. As in [the growing gain calculation](growing-extra-bits.md#4-balancing-and-extending-the-classes)
take $V=O_k(G)$ sufficiently large and final adjusting primes
$r_i>e^{4G}$ in their specified classes modulo $2^{O_k(G)}$,
larger than all offsets and intermediate multipliers. The same
progression estimate supplies these with $\ln r_i=O_k(G)$.
For $d_i=d_i'r_i$ impose $d_i\mid t+h_i$, with $t$ divisible
by a sufficiently large power $2^{O_k(G)}$. These conditions
are compatible with the retained classes, since
$\gcd(d_i,d_j)=g_e$ and the retained $t$ is zero at two.
For $p_i=(t+h_i)/d_i$ we now have
$$
 C_i=\varphi(d_i)(p_i-1)\equiv2^V\pmod {2^{V+G+1}},\qquad
 f(d_i)=\beta'(1+O(e^{-3G})).
$$
All new primes of the multipliers above $P$ together have
reciprocal sum at most $(4r+1+30k(1+k)^2)\tau+o(1)<0.001$.

For every pair of large prime hits, $n=n_e=(t+h_i)/g_e$
has the required parity. By [multiplicativity](extra-bits.md#5-the-extra-bits-for-every-possible-prime-pair),
including the [even variant](extra-bits.md#8-parity-and-the-location-of-the-first-bit),
$$
 \frac{a_n}{a_{n+1}}=U_e\frac{C_i}{C_j}
       =U_e\frac{f(d_i)}{f(d_j)}
          \frac{t+h_i-d_i}{t+h_j-d_j}.
$$
Consequently for $t\ge X$ this ratio is $R+O(e^{-3G})$
in the reals and $-1+2^G\bmod 2^{G+1}$ in the 2-adics.
Taking $V$ sufficiently large as above gives
$$
 v_2(a_n)=v_2(a_{n+1})=m_e-1,\qquad
 v_2(a_n+a_{n+1})=m_e+G-1,\qquad G\le m_e\le CG .
                                                                    \tag{4}
$$
Indeed $m_e=V+v_2(f(A_e))-v_2(\varphi(g_e))$ with the
additional $v_2(\rho)$ for even centers. Each shift is
$O_k(G)$. Also $b_e=f(d_j/g_e)$ satisfies
$0.999 b_e^0\le b_e\le b_e^0$ by the reciprocal budget.

## 5. Selecting the prime hits

We check the hypotheses of the [joint density result](tuple-density.md#1-model-and-result)
and [prime transfer](maynard-transfer.md#1-transfer-statement).
One detail is that the initial consecutive choices in (2)
can have large total $\sum p^{-1/2}$. We handle them by
a second **fixed** cutoff.

Take $P_1\ge P$ larger than the uniform bound for the initial
part of every use of (2). Increase it further as needed for
the density result with $b_*=\min_e b_e^0/2$. Above $P_1$,
each list in (2) contributes $O(P_1^{-1/2})$ to $\sum p^{-1/2}$
by geometric growth of the logarithms, so we can make their
total below $1/4$. For large $X$ we have $P_1<B$. Lift the
multiplier classes to keep every form a unit as in
[the fixed construction](extra-bits.md#6-preserving-prime-candidates-and-adjusting-the-forward-sums).
At all remaining unassigned primes through $P_1$ avoid every
vertex and first forward offset. There are at most $k+r$
forbidden residues there and these primes exceed $P>k+r$.

The new fixed cutoff does not alter any multiplier. It
can reduce the first forward products through $P$ by a
relative amount at most $0.001$ from multiplier primes,
and the later products can only decrease. With $z_e=S_0 b_e$,
Section 3 gives
$$
 1.15 z_e<\tfrac12 F^{(P_1)}_{e,1}<1.4 z_e,\qquad
             \sum_{l=2}^J 2^{-l}F^{(P_1)}_{e,l}<0.1 z_e .
$$
The resulting modulus $W_0$ still has $\ln W_0=O_k(G)$ and
avoids the remaining conductor reserve. The bound absorbs all
fixed costs for sufficiently large $X$.

Now follow [the large prime construction](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem)
with $M=G+\max_e m_e$. For every pair and $1\le l\le M$ use
a distinct prime $1\bmod 2^{M+1}$ of size $\exp(\Theta_k(G))$
to divide $n_e-l$, avoiding every prime factor of every
conductor on the list $\mathcal D$. The backward offsets avoid
all vertices by the reserved pair primes. Thus the forms
remain units at the added primes. The total contribution
of these primes and the large adjusting primes to
$\sum p^{-1/2}$ is $o(1)$. Together with the bounds $1/4$
each for collisions outside $M_0$ and the lists above $P_1$,
this proves the bad-prime bound (1) of the density result
with cutoff $P_1$.

We have $2^M\mid P_{n_e-1}$ by the recurrence. Thus (4) gives
all the prefix valuations in (1). The full modulus satisfies
$\ln W=O_k(G^2)$. Choose $c$ sufficiently small that
$W\le X^{\min(0.001,\eta/4)}$. For every slope $a=W/d_i$
and $d\in\mathcal D$ we still have $d/(d,a)>L^{J_0}$.
Otherwise $d\le W_0 L^{J_0}<\exp(L^{2/3})$ by exclusion at
the added primes. This would force $d=d_*$, contradicting
the remaining reserve of product greater than $L^{J_0}$.

Write $t=t_0+Wv$ with $1\le t_0\le W$ and use
$x=\lceil3kUX/W\rceil,\ x\le v<2x$. We have $U\le g_e\le3kU$
and $X\le n_e\le8kX$. The progression and character estimates
and the slope, intercept and record bounds in
[the parameter check](higher-side.md#2-preparing-every-possible-prime-pair)
apply unchanged. Indeed all offsets and multipliers have
logarithm $O_k(G)$, all slope supports equal the prime support
of $W$, and every gap divides $W$. The ratio $T/\sqrt{\ln x}$
is bounded below by a positive constant and can be made
sufficiently small by choice of $c$.

Use $\Delta=e^{-3G}$ and a smooth $0\le\psi\le1$ of positive
integral supported inside $(-1,1)^r$. With $Z_e$ the first
$J$ terms of the forward sum using primes through $Y$, the
observable $\psi((Z-z)/\Delta)$ has mean $\gg\Delta^r$ and
the required character bounds by the joint density result.
The transfer gives $\gg\Delta^r x/(\ln x)^k$ values with
two prime hits and $|Z_e-z_e|<\Delta$ for **all** pairs.
At a successful pair $n=n_e$, restoring the omitted terms as
in [the tail estimate](higher-side.md#3-selecting-hits-and-restoring-the-infinite-tails)
gives
$$
 \frac{2s_{n+1}}{n+1}=S_0 b_e+O(\Delta),\qquad
 f(n+1)=b_e(1-1/p_j)=b_e+o(\Delta).
$$
Since $b_e\ge b_*>0$, this proves $a_{n+1}\gg n$ and
$$
 \frac{2D_{n+1}}{a_{n+1}}
    =\frac{2s_{n+1}}{(n+1)f(n+1)}-1=2x_1+O(\Delta).
$$
Combining the real ratio in Section 4 with the opening
identity gives $D_n/a_{n+1}=x_0+O(\Delta)$. The implied
constants are uniform by the finite cover, so the two errors
are below $e^{-2G}$ for large $X$. One pair accounts for at
least a $1/r$ fraction of the successes. Its centers are
distinct and share $m=m_e$. Since $x\ge X/W$ and
$\Delta^r=X^{-o(1)}$, there are at least $X^{1-\eta/2}$,
as required for the common-depth assertion.

## 6. How far this goes

The [lower bound for small multipliers](growing-extra-bits.md#7-why-the-two-errors-need-to-separate)
still applies. For $u=d_i/g_e,\ w=d_j/g_e$ the two coprime
multipliers give
$$
 3\max(|D_n|,|D_{n+1}|)\ge |a_n-a_{n+1}|
                       \ge n/(2uw)-O(u+w).
$$
Our proof with both targets zero gives $O(ne^{-3G})$ on the
left, forcing $uw\gg e^{3G}$. The permitted cost
$uw\le\exp(O_k(G))$ accommodates this. It also forces at
least one error to be $\ge n\exp(-O_k(G))$.

The irrationality test would follow if **one** of
$|D_n|/2^m,\ |D_{n+1}|/2^{m+G}$ tended to zero along a
sequence of these midpoints. Under rationality the odd part
$q_0$ of the denominator gives the eventual lower bound
$1/(2q_0)$ for both by
[the prefix identity](higher-side.md#1-the-simultaneous-bounds).
For the explicit signed targets $\pm e^{-G}$ both normalized
errors grow like $n\exp(-\Theta_\eta(\sqrt{\ln n}))$.
The zero targets leave the smaller normalized error unresolved.
