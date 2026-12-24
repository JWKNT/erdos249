# Forcing an exact gain of G bits between two adjacent positions

The [two-sided scan](experiments/adjacent/prime_sides.md)
found that 142 of the 219 centers with error below one after
division by the modulus needed extra bits from a tie in valuations.
Here we force an arbitrarily large gain of this kind, with the two
real differences in independently prescribed relative windows.
The centers are products of a fixed multiplier and a varying prime.
The multiplier need not be a power of two.

## 1. Statement

Write
$$
 a_n=\varphi(n)/2,\qquad P_n=\sum_{j=3}^n 2^{n-j}a_j,\qquad
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad D_n=s_n-s_{n-1}.
$$
Fix any positive integers $G,H$, any $|x|,|y|\le1/8$ and any
$\epsilon>0$.

**Theorem.** There is a fixed $m\ge H$ and there are infinitely
many $n$ of either prescribed parity with
$$
 \begin{gathered}
 v_2(P_n)=v_2(a_n)=v_2(a_{n+1})=m-1,\qquad
 v_2(P_{n-1})\ge m+G,\\
 v_2(P_{n+1}-P_n)=m+G-1,\qquad v_2(P_n-P_{n-1})=m-1,\\
 |D_n/a_{n+1}-x|<\epsilon,\qquad |D_{n+1}/a_{n+1}-y|<\epsilon .
 \end{gathered}                                                \tag{1}
$$
We give the odd case first and the even case in Section 8.
The gain is exactly $G$ over the bit predicted by taking the
minimum of the two valuations in $P_n+a_{n+1}$. It already
occurs in the sum of the consecutive half-totients $a_n+a_{n+1}$.
We can require $a_{n+1}\gg n$ with a constant depending on the
parameters.

At $\gg n/\ln n$ common depths $K\in[0.38n,0.40n]$ the two
adjacent differences give unit coefficients $+1,-1$ with odd
current pairing. Indeed take $q=n-K$ prime $11\bmod20$, by the
prime number theorem in this fixed progression. Then $a_q$ is
odd, $a_{q-1},a_{q+1}$ even and $q-1,q,q+1$ are all legal in
$[K+3,2K+2]$. At position $u$ the weighted column
$\sum_{j=1}^K2^{K-j}a_{u+j}$ agrees with $P_{u+K}$ modulo $2^K$.
Thus the two pairs $(q,q-1)$ and $(q+1,q)$ give exact midpoints
at $m,m+G$, respectively.

For example set $x,y$ independently equal to $\pm 2^{-G-4}$
and $\epsilon=2^{-G-6}$. The right normalized error is at most
$(5/3)2^{-G}$ times the left one. By taking $G,H\to\infty$
along a diagonal we get both real differences $o(n)$ with
either sign and an unbounded precision gain. To prove irrationality we would need
$|D_{n+1}|/2^{m+G}\to0$ along some such sequence. For fixed
parameters in this example that ratio grows linearly in $n$.

## 2. The real and modular targets

Write $f(v)=\varphi(v)/v$ and $V_i=2s_i/i$. Since
$$
  2D_n-D_{n+1}=a_{n+1}-a_n,\qquad
  2D_{n+1}/a_{n+1}=V_{n+1}/f(n+1)-1,
$$
the desired two positive target ratios are
$$
 \frac{a_n}{a_{n+1}}\ \longrightarrow\ R=1-2x+y,\qquad
 \frac{V_{n+1}}{f(n+1)}\ \longrightarrow\ S_0=1+2y.             \tag{2}
$$
The arrows indicate approximation to arbitrary fixed accuracy.
Use a tolerance $0<\tau<\min(1/100,\epsilon/100)$ throughout.

Use a sufficiently large fixed number $k$ of linear forms for
two prime hits in [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3).
We modify the [consecutive-integer tuple](experiments/adjacent/tuple.md#1-the-tuple).
Put $\rho=\prod_{p\le k}(1-1/p)$ over primes. All congruences
on rational numbers below are in $\mathbb Z_2$ after cancelling
powers of two. For **each** pair $1\le i<j\le k$ choose two
nonempty squarefree products $A_{ij},B_{ij}$ of fresh primes
so that, writing $A,B$ for this pair,
$$
 U=\frac{f(A)}{\rho f(B)},\qquad
       |U/R-1|<\tau,\qquad U\equiv -1+2^G\bmod 2^{G+1}.        \tag{3}
$$
All primes are distinct across the products and exceed a large
fixed $P_0$ depending only on $k$.

First approximate $\rho R$ in the reals by $f(A')/f(B')$ to
relative error $<\tau/2$. Use sufficiently large primes on
the numerator or denominator side, stopping on crossing the
target. The individual log steps are arbitrarily small and
their sum diverges. Write $f(A')/(\rho f(B'))=2^b u$ with $u$
a 2-adic unit. Choose positive $l,l'$ with $b+l-l'=0$.
Adjoin one large prime $r$ to $A'$ and one $r'$ to $B'$, with
$$
 f(r)\equiv 2^l u^{-1}(-1+2^G)\bmod 2^{l+G+1},
 \qquad f(r')\equiv 2^{l'}\bmod 2^{l'+G+1}.
$$
Each prescription $f(r)\equiv z$ with $z$ even asks for the
odd class $r\equiv(1-z)^{-1}$ at the same modulus. Dirichlet's
theorem allows both primes to be as large as required to retain
the real approximation. This proves (3).

## 3. Which factors survive division by the gap?

Choose positive offsets $h_1<\cdots<h_k$ as follows.

* Impose $h_i\equiv p^i\bmod p^{k+1}$ at each prime $p\le k$.
  At $k<p\le P_0$ impose distinct residues.
* At each reserved prime $r\mid A_{ij}B_{ij}$ give $h_i,h_j$
  residues $0,r$ modulo $r^2$. Give the other offsets distinct
  residues in $(r/4,r/3)$ modulo $r$.
* No other prime $p>P_0$ divides two different pair differences.

For existence, fix the first two groups of classes by the Chinese
remainder theorem, with common modulus $M_0$. Independently
choose each offset uniformly among $T$ successive representatives
in its class, with disjoint ordered ranges inside $[1,3kM_0 T]$.
For an unassigned prime the chance of two specified differences
vanishing is at most $(1/p+1/T)^2$, also when they share an
index, by conditioning on that index. Summing up to $3kM_0 T$
costs $O_k(1/P_0+M_0/T)$ by squaring with a factor two.
Choose $P_0$ large first and then $T$ sufficiently large.

For each $i$ start $d_i$ at the least common multiple of the gaps
incident to $i$. Multiply $d_k$ by $\prod_{p\le k}p$. At each
pair $i<j$ multiply $d_i$ by $A_{ij}$ and $d_j$ by $B_{ij}$.
We may later multiply each $d_i$ by additional primes dividing
no gap and used for no other index. Then for $g=h_j-h_i$ we have
$$
 \gcd(d_i,d_j)=g,\qquad v_p(d_i)=i\quad(p\le k),\qquad
 \begin{aligned}
 \varphi(d_i/g)\varphi(g)&=\varphi(d_i)f(A_{ij}),\\
 \varphi(d_j/g)\varphi(g)&=\varphi(d_j)\rho f(B_{ij}).
 \end{aligned}                                                  \tag{4}
$$
Indeed $\varphi(d/g)\varphi(g)/\varphi(d)$ is the product of
$1-1/p$ over primes dividing **both** $g$ and $d/g$. At small
primes the gap has exponent $i$, so only the later index retains
these factors after division. Every larger prime of the gap is
unique to the pair. It survives division precisely on the side
where we added another copy. This is how we get a separate
choice of (3) for every possible prime pair.

We record two consequences for the affine arguments to be used
later. For each pair the list
$$
                 h_i+l g,\qquad l\in\mathbb Z
$$
contains no other offset $h_s$, by reduction at a reserved
prime of the pair. Also the first forward offset $2h_j-h_i$
belongs to no other pair's list. Indeed modulo a reserved
prime of that other pair, its two vertices have residue zero
and all others lie in $(r/4,r/3)$. Twice one residue minus
another can be zero modulo $r$ only if both are zero.

## 4. Equalizing the factors at the individual indices

Write $F_0$ for the least common multiple of the multipliers
at this point. Let $\mathcal S$ contain all primes dividing
$F_0$ and all primes through $10k^2$. Put
$c_*=\prod_{p\in\mathcal S}(1-1/p)$. Choose a common $\beta>0$
so small that for all indices and gaps
$$
 \beta<f(d_i)/2,\qquad
             4S_0\beta < c_* f(g).
$$
Use additional primes at each index, disjoint from $\mathcal S$
and from one another, until $|f(d_i)/\beta-1|<\tau/2$ by the
same real approximation as in Section 2. Require these primes
and any further individual primes to exceed all absolute
differences between the $h_s$ and the first forward offsets.
Thus a prime on an individual index can never divide a first
forward argument when it divides that index's argument.
Take each $d_i>h_i$, by one extra arbitrarily large prime if
necessary, leaving strict room in the approximation.

Denote these intermediate multipliers by $d_i'$. For an integer
$t$ highly divisible by two put
$$
 z_i=h_i/d_i',\qquad e_i=v_2(z_i-1),\qquad c_i=v_2(\varphi(d_i')).
$$
The $z_i$ are odd 2-adic units with $e_i$ finite. Choose a common
integer $V$ sufficiently large that $l_i=V-c_i-e_i\ge e_i+G+2$
and $V+v_2(f(A_{ij}))-v_2(\varphi(g))\ge H$ for every pair.
Adjoin to $d_i'$ one last large prime
$$
 r_i\equiv1+2^{l_i}w_i\bmod 2^{l_i+G+1},\qquad
 w_i\equiv\left(\frac{\varphi(d_i')}{2^{c_i}}
                     \frac{z_i-1}{2^{e_i}}\right)^{-1}\bmod 2^{G+1}.
$$
Again this is possible by Dirichlet, retaining
$|f(d_i)/\beta-1|<\tau$ for the final $d_i=d_i'r_i$.

Impose $t\equiv-h_i\bmod d_i$ for every $i$ and
$t\equiv0\bmod 2^D$ for sufficiently large fixed $D$.
These are compatible by (4) and $v_2(h_i)=i$.
Write $p_i=(t+h_i)/d_i$, which is odd. We have
$$
 C_i=\varphi(d_i)(p_i-1)
    =\varphi(d_i')f(r_i)\big(z_i+t/d_i'-r_i\big)
    \equiv 2^V\bmod 2^{V+G+1}.                                 \tag{5}
$$
Indeed the last factor divided by $2^{e_i}$ agrees with
$(z_i-1)/2^{e_i}$ modulo $2^{G+1}$ and
$f(r_i)/2^{l_i}\equiv w_i$ at the same precision.

## 5. The extra bits for every possible prime pair

For each pair let $n=(t+h_i)/g$, so $n+1=(t+h_j)/g$.
If both $p_i,p_j$ are large primes, then $n=(d_i/g)p_i$ is
odd and $n+1=(d_j/g)p_j$ is even. They have totients
$$
 \varphi(n)=C_i f(A_{ij})/\varphi(g),\qquad
 \varphi(n+1)=C_j\rho f(B_{ij})/\varphi(g)                       \tag{6}
$$
by multiplicativity and (4). By (3) and (5) their ratio is
$-1+2^G\bmod 2^{G+1}$. Each has valuation
$$
                m_{ij}=V+v_2(f(A_{ij}))-v_2(\varphi(g)).
$$
Their sum has valuation $m_{ij}+G$. In the reals (6) gives
$$
 \frac{a_n}{a_{n+1}}
  = U \frac{f(d_i)}{f(d_j)}
      \frac{t+h_i-d_i}{t+h_j-d_j}
  = R+O(\tau)+o_{t\to\infty}(1),
$$
with error below $6\tau$ for large $t$ by (3) and Section 4.

To pass from this calculation to the full prefixes put
$M=G+\max_{i<j}m_{ij}$. For each pair and each $1\le l\le M$
force an additional distinct prime $r\equiv1\bmod 2^{M+1}$
to divide $n-l$, by imposing $t\equiv-h_i+l g\bmod r$.
This uses fresh primes larger than all relevant nonzero offset
differences. None of the backward offsets is a vertex, by
Section 3. In particular the $p_s$ remain units at these primes.
Make the primes large enough that the sum of their reciprocals
is below $1/10$. They force $2^M\mid a_{n-l}$, hence
$2^M\mid P_{n-1}$. Now
$$
 P_n-P_{n-1}=P_{n-1}+a_n,\qquad
 P_{n+1}-P_n=2P_{n-1}+a_n+a_{n+1}.
$$
This proves every valuation in (1) with $m=m_{ij}$.

## 6. Preserving prime candidates and adjusting the forward sums

At every odd prime dividing some $d_s$, extend the current class
by one more power of that prime, ensuring that all $p_i$ are
units. Indeed write $a=\max_i v_p(d_i)$. If $v_p(d_i)<a$,
choose a vertex $j$ attaining the maximum. Then
$v_p(h_j-h_i)=v_p(d_i)$ by (4), so $p_i$ is already a unit.
Each maximizing index excludes one lift. There is only one
such index for $p\le k$, and otherwise $p>k$. The same
unit condition at two is already in force. Assign any remaining
primes in $\mathcal S$ to avoid the vertices.

For a pair let $b_{ij}=f(d_j/g)$. By (4),
$$
        b_{ij}=\frac{f(d_j)\rho f(B_{ij})}{f(g)},\qquad
        f(n+1)=b_{ij}(1-1/p_j)
$$
at a large prime hit. Put $b_*=\min b_{ij}>0$.
At shift $n+2=(t+2h_j-h_i)/g$ the current product of the
assigned Euler factors is at least $0.9 c_*$. Indeed the
additional individual primes of Section 4 cannot hit this
shift, and the backward primes of Section 5 cost at most
$1/10$ in reciprocal sum. The choices of $\beta$ and $\tau$
give $2S_0 b_{ij}<0.9c_*$.

Choose a fixed $J$ with $2^{-J}<\tau b_*$. For all pairs
consider the shifts $n+1+l$, $1\le l\le J$. Their numerator
offsets are $h_j+l g$. None is a vertex, and each first
offset occurs just once by Section 3. Other offsets may
repeat. We want the products through our assigned primes
at the first offsets to be within $\tau b_*$ of
$2S_0 b_{ij}$. At each distinct remaining offset reduce
the product below $\tau b_*$.

This is possible simultaneously. First assign every as yet unused
prime through a large fixed cutoff to avoid all vertices and
all first offsets. Such primes exceed $10k^2$, and this step
can only help the remaining offsets. Take the cutoff above
all absolute differences of the finitely many distinct offsets
and vertices, above their number, and above $1/(\tau b_*)$.
Now use fresh primes for each distinct offset, forcing
$t$ to be its negative modulo each such prime. Each affects
just that offset. Divergence of the prime reciprocal sum lets
us reach each target, with single steps of size below $\tau b_*$.

## 7. Passing to actual integers

Let $Z=\ln\ln X$, where $X$ tends to infinity after all the
choices above. At every remaining prime through $Z$ avoid all
vertices and the entire list of forward offsets. This is possible
by the cutoff choice. The resulting class $t\equiv t_0\bmod W$
has $W=(\ln X)^{1+o(1)}$ by the prime number theorem. Use
$0<t_0\le W$.

For $t=Wv+t_0$ the $k$ forms $(t+h_i)/d_i$ are admissible.
At primes dividing $W$ they take only unit values, and at
the others each has one root with $p>k$. Their positive slopes
and intercepts are $O(W)$. By
[Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with its parameter $1/10$, on $X\le v\le2X$ there are
$\gg X/(\ln X)^k$ choices with two or more prime hits.

Here is a bound on the still unassigned factors that works
even on this sparse sample. For any fixed $C>0$ and $Y\ge1$,
$$
 \sum_{w\le Y}\exp\left(CZ\sum_{\substack{p>Z\\p\mid w}}\frac1p\right)
 \le Y\prod_{p>Z}\left(1+\frac{\exp(CZ/p)-1}{p}\right)
 \ll_C Y .
$$
Expand the product over divisors and use
$\exp(CZ/p)-1\ll_C Z/p$. Each forward argument is an injective
integer function of $v$ bounded by $O(XW)$. The number for which
the inner reciprocal sum exceeds $\tau b_*$ on even one of the
fixed list of arguments is $O_C(XW\exp(-CZ\tau b_*))$. Choose
$C>(k+4)/(\tau b_*)$. The exceptional count is negligible
compared with the prime sample.

For a surviving hit we have
$$
 \left|V_{n+1}-S_0 b_{ij}\right|\le 4\tau b_*+O(1/n)
$$
by the first term, the small remaining products, the geometric
tail and the unassigned factors. Here replacing
$(n+1+l)/(n+1)$ by one costs $O(1/n)$ after summation.
Thus $|V_{n+1}/f(n+1)-S_0|<5\tau$ for large $X$.
Together with the estimate after (6), the identities in
Section 2 give the required real inequalities. Finally one of
the finitely many pairs occurs for unbounded $X$, giving a
fixed $m$ and infinitely many distinct $n$. This proves (1).

## 8. Parity and the location of the first bit

For even $n$ replace the small-prime exponent $i$ in the
prescription on $h_i$ by $k+1-i$. Multiply $d_1$ instead of
$d_k$ by the small primorial. Then $v_p(d_i)=k+1-i$ at
$p\le k$, so $d_i/g$ is even and $d_j/g$ odd for $i<j$.
The factor $\rho$ in (4) and (6) moves from the later to
the earlier index. Accordingly use $U=\rho f(A)/f(B)$ in (3),
approximating $R/\rho$ by $f(A')/f(B')$ in Section 2 and using
$\rho f(A')/f(B')$ for the 2-adic adjustment. In the choice
of $V$ and in $m_{ij}$ replace $f(A_{ij})$ by $\rho f(A_{ij})$,
and in $b_{ij}$ drop $\rho$. The same upper estimate on
$b_{ij}$ works. All other arguments are unchanged.

For either parity, once $G,x,y,\epsilon$ are fixed, the possible
first bits $m_{ij}$ are translates by $V$ of a fixed finite
list. All lower bounds on $V$ except $m_{ij}\ge H$ are
independent of $H$. Thus for every sufficiently large $H$ one
can even take $H\le m\le H+C$ where $C$ is the diameter of
that list, choosing $V$ to put its minimum at $H$. This bound
on the location of the bit leaves the sizes of the first
successful integers uncontrolled.
