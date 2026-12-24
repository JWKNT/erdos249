# Equal totients before and after a nonconstant weighted return

The [two-term return](power-returns.md) gives two positions
where a weighted block cancels although the terms differ.
Here we put **equal totients on the same two positions**,
both before and after the return. At those equalities the
prefix and tail differences double exactly, at visible levels.
The distance from the return can be $O(X/\ln X)$. We do not
force it to be a fixed number of steps.

The issue is that a pair from the weighted sum argument
already has a gap. Multiplying a pair of equal totients to
produce that gap could put it at the wrong location. We fit
a tuple of prime candidates to the relative distances within
a whole group having the same weighted sum, before selecting
which two centers to use. A finite Ramsey argument lets us use
the very same two centers for both time directions.

## 1. Statement

Take $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. Use
$\Delta f_j=f_{n+j}-f_{v+j}$ and $M_j=1+v_2(\Delta P_j)$
for $n>v$. Write $L=\ln X$ and $B=\ln L$.

Fix $0<\epsilon<1$. There are constants $c>0$ and $C>1$ such that for every large
$X$, at each of $\gg X/L$ depths $K\in[X,1.03X]$, we have
at least $X^{.71}$ disjoint pairs $n,v\in[2.4X,2.7X]$ with
$$
 \begin{gathered}
   X^c\le n-v\le X^{1-c},\quad
   a_{n-1-K}\text{ odd},\quad a_{v-1-K}\text{ even},\\
   2\Delta a_0+\Delta a_1=0,\qquad \Delta a_0\ne0,\\
   \Delta P_1=4\Delta P_{-1},\qquad
   \Delta s_1=4\Delta s_{-1},\qquad
   \max_{-1\le j\le1}|\Delta s_j|\le X^{.9}.
 \end{gathered}                                                  \tag{1}
$$
Some slot of this return has $c\log_2 X\le M_j\le .51\log_2 X$.
In addition at least $X^c$ offsets $i$ **on each side**,
$$
               X/L\le |i|\le CX/L ,
$$
satisfy
$$
 \begin{gathered}
      \varphi(n+i)=\varphi(v+i),\qquad
      \Delta P_i=2\Delta P_{i-1},\qquad
      \Delta s_i=2\Delta s_{i-1},\\
      (2-\epsilon)B\le M_{i-1}\le X^{1-c},\qquad M_i=M_{i-1}+1,\\
                X/L^C<|\Delta s_i|\le CX/L .                    \tag{2}
 \end{gathered}
$$
These offsets may vary with the pair. At depth $K+1+j$ all
claimed splits are actual midpoints, using the **same two
positions** $n-1-K,v-1-K$ with signs $+1,-1$ and odd pairing.
This does not prescribe a strict drop in (1), or require both
endpoints of (1) to split below the depth.

## 2. Finding a well-spaced tuple

Use [Sections 2–4 of the power saving argument](power-returns.md#2-coprime-products-in-a-single-totient-class)
with $h=2$, $A=3.51$, $\delta=.499$, $\rho=.2$ and $b=.001$.
Indeed $1/A>15/(32\sqrt{\mathrm e})$, and
$\sigma=\delta(1-2/A)>.214$. We have at least
$X^{1-2\delta/A-o(1)}$ centers before matching. Use the
uniform grouping with $r_{-1}=r_0=.1$. Any two distinct
members of a group satisfy the return and real bounds in
(1), and have a visible slot in its indicated range.

Put $H=\lfloor .001L\rfloor$ and $V=\operatorname{lcm}(1,\ldots,H+1)$.
Group also by residue modulo $V^2$ and by intervals of length
$X^{1-.002}$. This costs at most $X^{.004+o(1)}$ by the
prime number theorem. The number of groups is now at most
$$
                X^{1-\delta+.202+.004+o(1)} ,
$$
so leaving fewer than $X^{.005}$ elements unmatched in each
costs $o(1)$ of the sample. The inequality used here is
$.202+.004+.005<\sigma$.

Take $k_0$ sufficiently large for the two-prime conclusion in
Section 3, and $k$ a two-color Ramsey number for cliques of
size $k_0$. Within any one group of at least $X^{.005}$
remaining centers choose $k$ centers
$$
   n_1<\cdots<n_k,\quad D=n_k-n_1,\qquad
   X^{.002}\le n_j-n_i,\quad n_j-n_i\ge\lambda D\quad(i<j),        \tag{3}
$$
for a fixed $\lambda>0$. First space the centers by
$\lceil X^{.002}\rceil$ greedily, retaining $\gg X^{.003}$
centers. Choose a fixed integer $R$ so large that
$\ln(2k)/\ln R<.002$. Starting with the integer interval
$[0,R^m)$ for the least $m$ with $R^m>3X$, subdivide repeatedly
into $R$ equal children. Some parent must have at least $2k$
occupied children. Otherwise there are at most
$(2k)^m=O_k(X^{.002})$ occupied unit cells. Taking alternate
occupied children gives (3) with $\lambda=1/R$.

## 3. Fitting the prime forms

Put
$$
 h_i=1+\lfloor H(n_i-n_1)/D\rfloor,\quad Q=\prod_{i=1}^k h_i,
 \qquad f_i(t)=(Q/h_i)t+1 .
$$
The $h_i$ are distinct for large $X$. For every edge $i<j$
write
$$
 g=n_j-n_i,\quad d=h_j-h_i,\quad U=g/d,\qquad
          y_i=U(Qt+h_i),\quad y_j=U(Qt+h_j).
$$
Here $y_i,y_j$ depend on the edge. As $V^2\mid g$ and $d\mid V$,
$U$ is an integer divisible by $V$. Also
$$
             U=\frac D H(1+O(1/(\lambda H))),\qquad y_j-y_i=g .
$$
Choose a sufficiently large fixed $C_0$ depending on $\lambda$.
For each sign separately take
$$
 Y=n_1\pm C_0X/L,\qquad x=HY/(DQ),\qquad x\le t<x+x/L .
$$
We have $X^{.001}\le x\le 4X$ eventually by (3),
$D\le X^{1-.002}$ and $H\le Q\le (H+1)^k$. Uniformly on the
interval both $y_i,y_j$ are $Y+O_\lambda(X/L)$, with a bound
independent of $C_0$ once $Y\le3X$. Indeed $Uh_i=O_\lambda(D)$.
Thus $y_i-n_i=y_j-n_j$ has the desired sign and absolute value
between $X/L$ and $2C_0X/L$ on **every** edge.

For any $k_0$ of the forms $f_i$, at least $\gg x/L^{k_0+1}$
integer parameters give two primes in this subtuple. Here and
below constants may depend on the fixed choices. We detail the
uniformity since $Q$ varies. The tuple is admissible at every
prime by $t=0$. Use [Maynard, Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
with coefficient exponent one, level $1/5$, normalized density
$1/2$, all primes and the integers of our interval as the set
of parameters. One can take the ambient integer scale
$\lfloor x\rfloor$. The parameter count in each progression
has error $O(1)$ and the interval has length $\asymp x/\ln x$.
For a slope $a=Q/h_i\le L^{O_k(1)}$, a reduced class for the
form at modulus $q$ corresponds to one reduced prime class
modulo $aq$. At either endpoint use
[Bombieri–Vinogradov, Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
with arbitrary logarithmic saving. These moduli are distinct
for fixed $a$ and below $(ax)^{1/4}$. The full count at $a$
has the same saving, and
$\sum_{q\le x^{1/5}}\varphi(a)/\varphi(aq)\ll L$.
As in [the progression calculation](scales-and-depths.md#3-sampling-prime-hits),
this verifies Hypothesis 1 with room for the extra factor $L$
from the interval length. The normalized prime average is
$1+o(1)$. The choice of $k_0$ is independent of $k$.

Discard parameters for which any prime hit divides any $U$.
There are $O_k(L)$ such parameters since every form is injective
and there are $O_k(L)$ prime divisors to avoid. If both $f_i,f_j$
are prime, each exceeds $H+1$ and therefore
$$
          \varphi(y_i)=\varphi(U)h_i(f_i(t)-1)
                      =\varphi(U)Qt=\varphi(y_j).                \tag{4}
$$
We used $h_i,h_j\mid V\mid U$. This is the multiplication
in [Ford's Lemma 3](https://arxiv.org/pdf/2002.12155#page=4)
with the scaling factor chosen separately for each pair of hits.

## 4. Real separation at prime hits

For a fixed edge and a fixed sign put $a=y_i$, $b=y_j=a+g$,
$E(t)=s_b-s_a$, $N=x/L$ and $r=k_0$. We will show that among
parameters giving at least two prime hits in a specified subtuple
of size $r$ with all $r$ forms rough as specified below, all but $o(N/L^r)$ satisfy
$$
                  X/L^{C_1}<|E(t)|\le C_1 X/L                   \tag{5}
$$
for some fixed $C_1$. This assertion does not require the two
hits to be on this particular edge. In fact for the upper bound
we will use the subset of prime hits where **all** $r$ forms
are free of prime divisors through $x^\alpha$, for fixed
$\alpha>0$. By retaining the positive summands in
[Maynard's proof, (6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=8)
this subset still has $\gg N/L^r$ members as in the linked
progression calculation. All subsequent discards are within
this subset.

### 4.1. The lower bound

We prove this even without requiring any prime hits. Take a
large constant $A_0>10(r+1)$ and set
$$
        J=\lceil 20 A_0 B\rceil,\quad Z=L^{10A_0}.
$$
For $w=a,b$ and $1\le l\le J$ put
$F_{w,l}=\prod_{p\le Z,\ p\mid w+l}(1-1/p)$. As
$g/X\le X^{-.002}$, expansion of the tails gives
$$
       2E(t)/a=\sum_{l=1}^J 2^{-l}(F_{b,l}-F_{a,l})
                   +O(L/Z+J/X+X^{-.002}+2^{-J}).
$$
Indeed each integer has $O(L)$ prime factors. We show the
probability over $t$ of the displayed sum lying within
$L^{-7A_0}$ of zero is $o(L^{-r})$.

Replace the residues of $t$ at these primes by independent
uniform residues. This changes the probability of any event
on the recorded divisibilities by $o(L^{-r})$. Here are details.
At each prime record one of at most $2J$ relevant residues,
or no hit, ignoring constant tests. The mean number of hits
in the independent model is $O(J\ln\ln Z)=o(B^2)$. Truncate
at $\lceil B^2\rceil$ hits. In either model the upper tail
is bounded by the factorial moment of this order, which in
the independent model is at most $(o(B^2))^{\lceil B^2\rceil}/
\lceil B^2\rceil!=o(L^{-r})$. For each retained pattern expand
the remaining no-hit conditions by Bonferroni through the next
even and preceding odd orders near $B^2$. Summing the model
errors over patterns costs at most the same factorial moment
bound times $\exp(O(J\ln\ln Z))$, still $o(L^{-r})$.
In all expansions including the first factorial moment there
are at most $(1+2JZ)^{O(B^2)}=\exp(O(B^3))$ terms, each
transferred by the Chinese remainder theorem with error $O(1/N)$.
This proves the replacement.

Among primes $L^{A_0}<p\le L^{2A_0}$ omit the divisors of $UQ$
and of the nonzero differences between the $2J$ shifted
arguments. Those differences are constant and nonzero since
$g\ge X^{.002}$. The lost reciprocal sum is $O(J^2L^{1-A_0})$.
At the remaining primes all $2J$ roots are distinct. The
probability of no hit on $b+l$ for
$1\le l\le\lfloor A_0B\rfloor$ is at most
$\exp(-(\ln 2+o(1))A_0B)=o(L^{-r})$ by Mertens' theorem.
For each record with such a hit, erase one such prime from
the record, replacing it by a no-hit. Given the erased record
and $l$, inserting a hit at a prime $p$ changes the sum by
$-2^{-l}F_{b,l}/p$, with $F_{b,l}\gg1/\ln Z$ taken before
insertion. Distinct choices of prime yield values separated
by at least $2^{-A_0 B}L^{-4A_0}\gg L^{-6A_0}$ after allowing
the factor $1/\ln Z$. At most one choice can succeed.
Its probability relative to the erased record is
$1/(p-2J)\ll L^{-A_0}$. Summing over records and $l$ gives
$o(L^{-r})$. This proves the lower bound in (5), increasing
$C_1$ if needed.

### 4.2. The upper bound

At primes through $H$, the two arguments for each fixed shift
have the same divisibility by $V\mid g$. At larger primes dividing
$UQ$ neither argument is divisible for $l\le J<H$, since $Q$
has only prime factors $\le H+1$ and $V\mid U$. For $p>H$
outside $UQ$, each argument specifies one class of $t\bmod p$.

For $H<p\le Z$ each such class contains at most
$$
              \ll_k \frac{N(\ln B)^r}{pL^r}+O_k(N^{.1})
$$
parameters where all $r$ forms are rough as above. To see this,
use [the upper sieve on a progression](scales-and-depths.md#3-sampling-prime-hits)
for the interval of length $N$, with a sufficiently small fixed
power of $N$ as prime cutoff below $x^\alpha$. At primes above
$r$ omit $p$ and the divisors of the slopes and their pairwise
differences. Elsewhere the $r$ forbidden roots are distinct.
The product $D_0$ of the omitted primes apart from $p$ is
$\le L^{O_k(1)}$, so $D_0/\varphi(D_0)\ll_k\ln B$. For example
bound the factors through $B^2$ by Mertens and use
$O_k(B)$ remaining primes. This gives the displayed count
with the rounding term from that sieve.

The difference of products with factors in $[0,1]$ is bounded
by the sum of the individual changes. Hence, up to the
truncation error in Section 4.1, $2|E(t)|/a$ is bounded by
$$
     \sum_{l\le J}2^{-l}\sum_{H<p\le Z}
     \frac{\mathbf1_{p\mid a+l}+\mathbf1_{p\mid b+l}}p .
$$
Summing over rough parameters costs
$\ll_k N(\ln B)^r/(L^{r+1}B)+O_k(N^{.1}\ln Z)$
since $\sum_{p>H}p^{-2}\ll1/(H\ln H)$. This is $o(N/L^{r+1})$.
Markov's inequality proves the upper bound in (5).

## 5. Growing levels before the equal totients

For each edge and either $w=a,b$, at all but $o(N/L^r)$ rough
parameters we have
$$
       2^{\lfloor(2-\epsilon)B\rfloor}\mid P_{w-1}.                       \tag{6}
$$
Here is a direct sieve proof. For each $1\le l\le\lfloor(2-\epsilon)B\rfloor$
weight the distinct prime factors of $w-l$ in
$$
             L^3<p\le Z_0=N^{1/(4m)},\qquad
       m=\text{least even integer above }C_2 B ,
$$
with $C_2$ a sufficiently large constant in terms of $k$.
Omit the primes dividing $UQ$, differences of the $r$ prime
slopes, or the determinants of $w-l$ with any of the $r$ forms.
The determinants are nonzero. Indeed with $w=U(Qt+h_i)$ a
common root would give $U(h_i-h_j)=l$, impossible since
$U\ge X^{.002}/H>l$. The omitted reciprocal sum is
$O_k(L^{-2})$ by the product bound. Thus the remaining
reciprocal sum is $B-O_k(\ln B)$ and there are $r+1$ distinct
roots at each such prime.

Take $w_p=\min(v_2(p-1),A_1)$ for a sufficiently large
fixed integer $A_1$. For the remaining primes,
$$
   \sum_p\frac{w_p}p
   =\left(\sum_{d=1}^{A_1}\frac1{\varphi(2^d)}+o(1)\right)B
   \ge(2-\epsilon/8)B .
$$
This follows by partial summation of the prime number theorem
in fixed progressions. Take $\mu>0$ sufficiently small in
terms of $\epsilon,A_1$. By the quadratic Taylor bound,
$\sum_p(1-\exp(-\mu w_p))/p\ge (2-\epsilon/4)\mu B$.

Let $Z_l(t)=\sum_{p\mid w-l}w_p$ over the remaining primes.
Bound the indicator of roughness by avoiding the $r$ form
roots at these primes and weight by $\exp(-\mu Z_l(t))$.
The resulting sum over the interval is at most
$$
 N\prod_p\left(1-\frac{r+1-\exp(-\mu w_p)}p\right)
       +O_k(N\exp(-(r+3)B)).
$$
Indeed independently forbid the extra root at each prime with
probability $1-\exp(-\mu w_p)$ and use upper Bonferroni through
order $m$. The independent-model error is bounded by
$((r+1)(B+O(1)))^{m+1}/(m+1)!$, small enough by choice of $C_2$.
The total rounding error is $O_k((2(r+1)Z_0)^m)=O_k(N^{1/3})$.

On $Z_l(t)\le(2-\epsilon/2)B$ the weight is at least
$\exp(-\mu(2-\epsilon/2)B)$. Thus the exceptions per shift
number at most $N\exp(-rB-\mu\epsilon B/4+O_k(\ln B))$ up
to negligible rounding. The total over all $l$ and both sides
is $o(N/L^r)$. The other parameters have
$2^{\lfloor(2-\epsilon)B\rfloor}\mid\varphi(w-l)/2$ at every
such $l$ since the factors $p-1$ all enter the totient product.
The prefix recurrence proves (6).
This is the argument of the [common divisor estimate](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed).

## 6. Selecting the pair and making the levels visible

Call an edge successful for one sign if at least $X^{.0008}$
parameters in its interval give both primes, (4), (5) and
(6) for its two arguments. Every $k_0$-subset has such an
edge by Sections 3–5, since $N/L^r\ge X^{.001-o(1)}$. There
is an edge successful for **both** signs. Otherwise color each
edge by a sign for which it fails. A monochromatic $k_0$-clique
contradicts the previous assertion.

Use $n=n_j,v=n_i$ from that edge. For each sign the successful
parameters give distinct offsets $u=y_i-v=y_j-n$. Their spacing
is at least $UQ\ge X^{.002}/H$. Each has equal totients and
the claimed real bounds, with $M_{u-1}\ge1+\lfloor(2-\epsilon)B\rfloor$.
We now discard very high levels, without assuming anything
about the rationality of the series.

Partition the offsets into intervals of length
$T=\lfloor X^{1-.0003}\rfloor$. At most one offset per
interval can have $M_u>2T$. Otherwise for two such offsets
$u<u'$ put $d'=u'-u\le T$. The integer
$$
  \Delta P_{u'}-2^{d'}\Delta P_u
    =\sum_{l=1}^{d'}2^{d'-l}\Delta a_{u+l}
    =2^{d'}\Delta s_u-\Delta s_{u'}
$$
is divisible by $2^{2T}$ and has magnitude $O(X2^T)<2^{2T}$.
Thus it vanishes. But $|\Delta s_u|>X/L^{C_1}$ and
$d'\ge X^{.002}/H$ contradict $|\Delta s_{u'}|=O(X)$.
This removes $O(X^{.0003})$ offsets. The others satisfy (2)
for instance with $c=.0001$ and sufficiently large $C$.

Remove the selected pair and repeat while a group has at least
$X^{.005}$ members. By Section 2 this gives at least
$X^{1-2\delta/A-o(1)}$ disjoint pairs. Finally the
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths per pair and hence $\gg X/L$ depths with
at least $X^{.71}$ pairs each. The offsets are $o(X)$ so the
same positions remain legal throughout. All claimed midpoint
levels lie below the corresponding depths.

## 7. The remaining precision

If $S=\sum_{l\ge1}\varphi(l)2^{-l}$ is rational with odd
denominator part $q$, then for each offset in (2) we have
$$
 q\Delta s_i\equiv-q\Delta P_i\pmod{2^{M_i}},
 \qquad |\Delta s_i|/2^{M_i}\ge 1/(2q).
$$
This follows by clearing the denominator in
$P_w+s_w=2^{w-1}(S-3/4)$. In particular rationality forces
$M_i\le\log_2 X-\log_2\ln X+O_q(1)$ on **all** the selected
offsets. A single sequence there exceeding
$\log_2(X/\ln X)$ by an unbounded amount would suffice.
The unconditional lower bound in (2) is much smaller.


## 8. A finite check with a strict drop

Take $n=51246$, $v=47202$, $K=18039$. The positions $33206,29162$
have odd current pairing. Their block has half-totient differences
$-90,180$ and levels $20,2,22$ with both endpoint errors below
$0.000293$. The same positions have equal totients at offsets
$$
      -1431,-831,390,879,947,989,1040,1326,1482,1752,2045,2916 .
$$
All twelve equalities give visible doubling. The [checker](experiments/adjacent/returns/check.py)
verifies these facts, including legality throughout the larger
depth interval. This example illustrates the identities and also
has a strict drop, which the proof leaves open.
