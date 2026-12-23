# A pointwise width estimate for one weighted equation

Write
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\quad
 B=K+3,\quad a_n=\varphi(n)/2,\quad
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\quad F_j(y)=\sum_n y_n a_{n+j}.
$$
For an integer $H\ge1$ let $m$ be the minimum width for integral $y$ on
$[B,B+m-1]$ with $|y_n|\le H$ and
$$
 W(y)=\sum_{j=1}^K 2^{K-j}F_j(y)=0.
$$
Impose one of the following requirements, using the indicated parameter.

| Current pairing | $e$ |
|---|---|
| $F_0(y)$ odd | $K$ |
| $F_0(y)=1$ | $2\lceil K/2\rceil$ |

Define
$$
 f(e)=\sum_{p\nmid e}\frac1{p^2},\qquad
 P_e(N)=N^2 f(e)+KN,\qquad \alpha=2^{K+1}S ,
$$
where $p$ ranges over primes. Use $\|\cdot\|$ for distance to the
nearest integer and set $-\log_2 0=+\infty$.

**Theorem.** Put
$$
 D=\max_{1\le q\le2^K,\ q\ \mathrm{odd}}\min\left\{
 -\log_2\|q\alpha\|,\,
 \sqrt{\frac{2^K}{qHf(e)}},\,\frac{2^K}{qHK}\right\}.
$$
Uniformly for sufficiently large $K$ and all $H$,
$$
 \boxed{\quad K+m\asymp K+D .\quad} \tag{1}
$$
For $m/K\to\infty$ a [sharper formula](superlinear-width.md) determines $m$ up to a relative error tending to zero. In particular $m$ is always finite. This estimates superlinear widths
at each depth. At or below linear width it gives only an upper bound
of order $K$ and complements the [limiting width laws](width-rate.md).
The construction combines an odd-denominator test with a stronger
version of the [subset sum estimate](cube.md) for two or three
coordinates.

For ternary coefficients the unconditional bound is
$$
 m\ll \frac{2^{K/2}}{\sqrt{f(e)}}.
 \tag{2}
$$
If $S$ is rational, both widths have this order, with lower constants
depending on the odd part of its denominator. Indeed for that fixed odd
$q$ we eventually have $\|q\alpha\|=0$, and
$f(e)\gg (\ln(2e))^{-2}$ since the least prime missing from $e$ is
$O(\ln(2e))$ by Chebyshev's estimates. Thus under rationality, along
$K+1=\prod_{p\le x}p$ the ratio of the unit width to the odd width
tends to infinity. Here $f(K)\ge1/4$ while $f(K+1)\to0$.
A bound on that ratio along an unbounded subsequence of these depths
would prove irrationality. We do not establish such a bound.

## 1. The lower bound

Set $T_j=\sum y_n s_{n+j}$ and $U=\sum y_n2^{n-B}$. Since
$a_n+s_n\equiv 2^{n-1}S\pmod2$ for $n\ge4$, every witness satisfies
$$
 T_0=2U\alpha-h,\qquad T_K=2^KT_0,\qquad h\ \mathrm{odd},\qquad
 |U|< H2^m .
$$
Let $N=K+m$. If $e=K+1$ then $T_{-1}=(1+T_0)/2$ since $F_0=1$.
In both cases
$$
 2^K |T_0|\ll 1+|T_K-T_{K-e}|\ll H P_e(N).
 \tag{3}
$$
For the second bound write $g(n)=\varphi(n)/n$. Telescoping the
Euler products gives
$$
 |g(n+e)-g(n)|\le\sum_{p\nmid e}
 \frac{\mathbf1_{p\mid n}+\mathbf1_{p\mid n+e}}p .
$$
For each tail shift $j\ge1$, the $m$ arguments $n+K-e+j$ range over
a consecutive interval of size $O(N+j)$ in magnitude. Summing this
inequality there costs $O(m f(e)+\ln(2N+2j))$ by counting multiples.
Passing to $a_n$ costs a factor $O(N+j)$ and an additive $O(me)$.
Sum with weights $2^{-j}$ and use $N\ln(2N)\ll N^2 f(e)$.

If $H>2^K$, trivially $D\le1$. Otherwise an odd $q$ with
$-\log_2\|q\alpha\|>m+K+2$ satisfies
$|qT_0|\ge1-2|U|\|q\alpha\|\ge1/2$ by parity. Thus (3) gives
$2^K/(qH)\ll P_e(N)$, bounding at least one of the last two entries
in the minimum by $O(N)$. This proves $D\ll K+m$.

## 2. Width of the endpoint vectors

Take any integers $K+1\le N$. Let $\mathcal M$ consist of odd $r$
in $[0.35N,0.45N]$ and even $r$ in $[0.55N,0.65N]$. These are the
two bands of [the cube lemma](cube.md#1-a-subset-sum-result-for-arbitrary-shifts)
with endpoints $1/4,3/4$. Take shifts
$$
 J=\{1,1+K\}\quad\text{or}\quad J=\{0,1,1+K\},
 \qquad v_r=(a_{r+j})_{j\in J},
$$
respectively for the odd and unit cases. We claim that every Euclidean
unit vector $\xi$ satisfies
$$
 \sum_{r\in\mathcal M}|\xi\cdot v_r|\gg P_e(N).
 \tag{4}
$$

### 2.1. The first primes missing from the shift

On any interval of length $\asymp N$ at scale $N$, in either fixed
parity class, the mean over $n$ satisfies for even $2\le e\le N$
$$
 \mathbb E |g(n+e)-g(n)|\gg f(e).
 \tag{5}
$$
Here and below the interval endpoints divided by $N$ stay in a fixed
compact subset of $(0,\infty)$.

We give the uniformity details. In any fixed class $n\equiv b\bmod Q$
with $Q=N^{o(1)}$ the mean of $g(n+j)$ for $0\le j\le N$ is
$$
 \prod_{p\mid Q,\ p\mid b+j}(1-1/p)
 \prod_{p\nmid Q}(1-1/p^2)
 + O(Q\ln(2N)/N).
 \tag{6}
$$
Expand $g(n+j)=\sum_{d\mid n+j}\mu(d)/d$. The conditional density of
$d\mid n+j$ is $(Q,d)/d$ if compatible and zero otherwise, up to
$O(Q/N)$. The main sum extends from the largest argument to infinity
at cost $O(Q/N)$ and factors as stated.

Let $p_0$ be the first prime missing from $e$, so
$3\le p_0\ll\ln(2N)$. Put
$\mathcal P=\{p\nmid e:p_0\le p\le p_0^3\}$.
Then $\sum_{p\in\mathcal P}p^{-2}\gg f(e)$ by the trivial tail bound
and $\sum_{p\in\mathcal P}1/p=O(1)$ by partial summation from
Chebyshev's upper bound. For each $p\in\mathcal P$ let $E_p$ be the
event $p\mid n$ and no $q\in\mathcal P\setminus\{p\}$ divides either
$n$ or $n+e$. The events are disjoint. In the model of independent
uniform prime residues, conditioned on the given parity,
$$
 \mathbb E[(g(n+e)-g(n))\mathbf1_{E_p}]
 =\frac{c}{p^2}
 \prod_{q\in\mathcal P\setminus\{p\}}(1-2/q)\gg p^{-2}.
$$
Indeed $c$ is the factor $1$ or $1/2$ at two times the product of
$1-1/q^2$ over odd primes outside $\mathcal P$. Only the factor at
$p$ differs between the two conditional averages. Infinite products
in these model expectations can equivalently be read as limits over
finite prime sets.

The actual mean differs from this model value by $O((\ln N)^{-10})$.
For each of the two nonnegative weights $g(n),g(n+e)$, truncate
inclusion-exclusion over the forbidden events at
$R=\lceil\ln\ln N\rceil$ and $R-1$ to obtain upper and lower bounds.
Each term decomposes into at most $2^R$ classes modulo $2p$ times at
most $R$ primes of size $O((\ln N)^3)$. There are $N^{o(1)}$ classes
in total and every modulus is $N^{o(1)}$. By (6) and the ordinary
class counts, each truncated mean agrees with the model up to
$N^{-1+o(1)}$. In the model the difference between the bounds is
at most $(\sum_{q\in\mathcal P}2/q)^R/R!\ll(\ln N)^{-10}$.
Summing the signed lower bounds on the disjoint events proves (5).

### 2.2. Separating the last shift

Write $A=N^{-2}\sum_{r\in\mathcal M}|\xi\cdot v_r|$,
$\delta=K/N$, and $c_{\sigma j}=1$ if $\sigma+j$ is odd, $1/2$
otherwise. In each parity band take its two halves separately.
With $t$ the midpoint of such a half divided by $N$, averaging
$2\xi\cdot v_r/N$ and using (6) with $Q=2$ gives
$$
 \left|t\sum_{j\in J}c_{\sigma j}\xi_j+
        \delta c_{\sigma,1+K}\xi_{1+K}\right|
 \ll A+\ln(2N)/N=:A'.
$$
The common positive product over odd primes was divided out. For
the factor $r/N$ use partial summation, since the divisor count
in (6) has unnormalized error $O(\ln(2N))$ on every subinterval
for $Q=2$. The additional $1/N$ in the shift ratios is absorbed.
The two distinct midpoints show that both parity sums and
$\delta|\xi_{1+K}|$ are $O(A')$. The matrix of parity factors
has rows $(1/2,1)$ and $(1,1/2)$ on the two groups of even and odd
shifts. Thus the coefficient sum in each group is $O(A')$.

If the two shifts in the odd case have opposite parity this already
gives $A'\gg1$. Otherwise the last shift shares its parity with
exactly one other shift $i=1+K-e$. Unless $A'\gg1$, the unit norm
then forces $|\xi_{1+K}|\gg1$, $\delta\ll A'$, and $\xi$ differs by
$O(A')$ from the vector supported on $i,1+K$ with coefficients
$-\xi_{1+K},\xi_{1+K}$. Consequently the band mean of
$|a_{r+i+e}-a_{r+i}|/N$ is $O(A')$. Since $r+i\asymp N$ and
$e/N\ll A'$, (5) gives $f(e)\ll A'$. In all cases
$A'\gg f(e)+\delta$. The error $\ln(2N)/N=o(f(e))$ proves (4).

### 2.3. Exact integer targets

For arbitrary signs $\sigma_r$ let $b_r=-\sigma_r v_r$. Every integer
vector within $c_0 P_e(N)$ of $\frac12\sum b_r$ is a subset sum of
the $b_r$, with an absolute $c_0>0$. Indeed the symmetric convex body
$\sum_r[-1/4,1/4]b_r$ has support function
$\frac14\sum_r|\xi\cdot v_r|$. By (4) and separation it contains the
ball of that radius. Thus any such target $z$ has
$z=\sum p_r b_r$ with $1/4\le p_r\le3/4$.

For exact attainment apply [Sections 3–4 of the cube proof](cube.md#3-removing-rational-frequencies).
Their small-energy implication (6) applies unchanged to these bands,
signs and shifts, all at most $N$ in shift size. Their Fourier inversion
requires only the displayed bounds on the Bernoulli means and
$\sum p_r b_r=z$. In detail, outside
$\sum\|\xi\cdot b_r\|^2\le(\ln N)^2$ the modulus is at most
$\exp(-c(\ln N)^2)$. Inside, $|\xi|\le N^{-3/2}(\ln N)^{O(1)}$,
so the sum of absolute cubic remainders for centered factors is
$o(1)$ and the real part is positive. It is bounded below by a
positive constant on $|\xi|\le cN^{-3/2}$, proving positive mass at $z$.

## 3. Choosing the binary moment and switching pairs

Take $M=\lceil C(K+D)\rceil$ for a sufficiently large absolute $C\ge20$.
Dirichlet approximation gives a reduced $a/q$ with
$$
 1\le q\le2^M,\qquad |q\alpha-a|\le 2^{-M}.
$$
In Section 2 take $N=8M$ if $q>2^K$, and $N=\lfloor M/2\rfloor$
otherwise. In both cases $K+1\le N$. Use the disjoint pairs
$\{r,r+1\}$ at $r\in\mathcal M$. Put $H$ copies of initial digits
$(\sigma_r,0)$ on these pairs. Choose the first signs so that
$$
 \left|\sum_{r\in\mathcal M}\sigma_r(v_r,a_r,s_r,s_{r+K})\right|
 \ll N^{3/2}
$$
by the second moment for independent fair signs. Alternate these
signs and their negatives on successive copies. Thus the combined
initial high digits have magnitude at most one and the displayed
bound holds for their sum as well. Denote their binary moment by
$U_{\rm hi}$.

Write $U=U_{\rm hi}+U_{\rm lo}$ with $0\le U_{\rm lo}<q$.
Represent the low part in $\lceil\log_2 q\rceil$ signed binary
digits starting at $B$, plus a final carry. These positions end
strictly below the pairs since $\lceil\log_2 q\rceil\le M$ for
$N=8M$ and is at most $K$ for $N=\lfloor M/2\rfloor$.
For each choice the low contribution to the sums with coordinates
$(a_n,s_n,s_{n+K})$ can be kept $O(N^{3/2})$. As in
[the unit construction](width-unit.md#12-centering-the-targets),
scan the ordinary bits with incoming carry initially zero. For
even bit plus carry choose zero, for odd choose a fair sign, and
pass half the difference to the next bit. Before the final carry
these digits have conditional mean zero, so the expected squared
norm is $O(N^3)$. The final carry costs $O(N)$.

We can arrange $2U\alpha=h+\tau$ for an odd integer $h$ with
$$
 2^K|\tau|\ll 1+H P_e(D).
 \tag{7}
$$
Indeed if $q>2^K$, choose $U_{\rm lo}$ so that
$U_{\rm hi}\alpha+U_{\rm lo}a/q$ is within $1/(2q)$ of a half
integer. Replacing $a/q$ by $\alpha$ here costs at most $2^{-M}$.
Otherwise all digits lie below position $B+\lfloor M/2\rfloor$ and
$|U|\le 2^{M/2}$. Choose $U_{\rm lo}$ so that $Ua/q$ is exactly a
half integer for even $q$, within $1/(2q)$ for odd $q$. Replacing
$a/q$ by $\alpha$ now costs at most $2^{-M/2}$. For odd $q$ we have
$-\log_2\|q\alpha\|\ge M>D$, so one of the other two entries in
the minimum defining $D$ is at most $D$. Hence $2^K/q\le H P_e(D)$.
This proves (7).

For this initial vector $y$ set
$$
 z_0=-T_0+\tau,\qquad z_K=-T_K+2^K\tau,
 \qquad z_*=(1-F_0(y)+z_0)/2,
$$
where $T_j$ uses $y$. Then $z_0\equiv F_0(y)-h\pmod2$,
$z_K=2^Kz_0+W(y)$, and all three targets are integral.
Use $z=(z_0,z_K)$ in the odd case and $z=(z_*,z_0,z_K)$ in the unit
case. We have $|z|\ll N^{3/2}+1+H P_e(D)$.

Split $z$ into $H$ integer vectors each within $O(1)$ of $z/H$ by
rounding each coordinate up or down the required number of times.
The half sum on each copy has norm $O(N^{3/2})$ by the initial sign
choice. Since $P_e(D)\ll C^{-1}P_e(N)$ and
$N^{3/2}=o(P_e(N))$, every piece is within $c_0P_e(N)$ of its own
half sum for large enough $C$ and then large enough $K$.
Section 2.3 realizes these pieces by subsets on the corresponding
copies.

On each copy switch every selected pair from $(\sigma,0)$ to
$(-\sigma,\sigma)$ using that copy's sign. Summing the increments
gives $2w-Lw$, where $(Lw)_{n+1}=w_n$ and $w_r$ sums the selected
$-\sigma$ at $r$. Thus $F_1(w)=z_0$, $F_{K+1}(w)=z_K$, and in the
unit case $F_0(w)=z_*$. The new vector satisfies
$$
 W(y+2w-Lw)=W(y)+2^Kz_0-z_K=0,\qquad
 F_0(y+2w-Lw)=F_0(y)+2F_0(w)-z_0.
$$
The latter is odd and equals one in the unit case. Each copy remains
ternary, the low digits are disjoint, and the support lies in
$[B,B+8M-1]$. This proves the upper bound in (1).
