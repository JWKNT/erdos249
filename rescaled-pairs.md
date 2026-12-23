# Two positions with a shorter modulus by matching Euler products

Write $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_n=\varphi(n)/2$ for $n\ge3$.
For an integer $X$ let $I=[2.4X,2.7X]$. The label at an integer
$e\in I$ is
$$
       A_m(e)=\sum_{v=0}^{m-1}2^v a_{e-v}\pmod {2^m}.
$$
For any $X\le K\le1.05X$ and $m\le X$ this is $W_K(e-K)$
modulo $2^m$ in the [two-position test](prescribed-pair.md).
Write $\|t\|$ for distance to the nearest integer.

Fix a sufficiently small absolute $c>0$. Set
$$
 L=\ln X,\quad B=\ln L,\quad T=c\sqrt L,\quad y=L/8,\quad
 P=\prod_{\ell\le y}\ell,\quad Y=\exp(4T),\quad H=\lceil 6T\rceil ,
$$
with products over primes. Define a statistic using only the divisibility
of the next $H$ integers by primes up to $Y$ and the endpoint itself,
$$
 V(e)=\frac12\sum_{u=1}^{H}2^{-u}(e+u)
               \prod_{\substack{\ell\mid e+u\\\ell\le Y}}(1-1/\ell).
$$
Call two distinct endpoints **matched** when
$$
            P\mid e-f,\qquad |V(e)-V(f)|\le X\exp(-2T).           \tag{1}
$$
Call $f$ **clean** if for $1\le u\le H$
no prime in $(y,Y]$ divides $f+u$.

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. At unbounded integer scales $X$, simultaneously for every integer
   $m,q$ with
   $$
      \lceil\log_2(X\exp(-T))\rceil\le m\le\lceil\log_2 X\rceil,
      \qquad 1\le q\le\exp(T/3),
   $$
   some matched pair satisfies
   $$
      \left\|q\,\frac{A_m(e)-A_m(f)}{2^m}\right\|>1/10.           \tag{2}
   $$
3. At unbounded integer scales, for every $m$ in this interval some
   matched pair and a positive **odd** $w\le\exp(T/2)$ satisfy
   $$
      \left\|w\,\frac{A_m(e)-A_m(f)}{2^m}-\frac12\right\|
            \ll 1/T.                                            \tag{3}
   $$

In both tests we can require $f$ clean, $|e-f|\ll X/B$, and
$\gg X/L$ choices of $K$ with $e-K$ prime $3\bmod4$ and
$a_{f-K}$ even. The pair can depend on $m,q$. In (2) the integer
$q$ tests a difference with coefficients $+1,-1$. In (3) the
coefficients $+w,-w$ give an odd current pairing.

The lowest precision saves order $\sqrt{\ln X}$ bits relative to
$\log_2 X$. The [earlier uniform tail bound](matched-gaps.md)
only saves order $\log_2 B$ bits and allows a smaller gap.
Here (2) with $q=1$ gives separation from zero. Stage (3)
targets the midpoint at the cost of a multiplier.
Neither assertion gives an unconditional exact midpoint.

## 1. Why the matching test works in one direction

Put $s_e=\sum_{u\ge1}2^{-u}a_{e+u}$. Uniformly on $I$,
$$
    |V(e)-s_e|\ll X(L/Y+2^{-H})\ll X\exp(-3T).
$$
Indeed at most $O(L)$ distinct primes divide an integer of size
$O(X)$, and the cost of removing Euler factors is at most the
sum of their reciprocals. The omitted series beyond $H$ is bounded
using $a_n\le n/2$. Hence every matched pair has
$|s_e-s_f|\le 2X\exp(-2T)$ for large $X$. By the
[tail identity](prescribed-pair.md#1-the-digit-at-a-position),
$$
      \frac{A_m(e)}{2^m}\equiv 2^{e-m-1}S-\frac{s_e}{2^m}\pmod1.   \tag{4}
$$
If $S$ is rational with odd denominator part $q_0$, taking $q=q_0$
in (2) bounds the left side by $2q_0\exp(-T)$. Also multiplying
the expression inside the norm in (3) by $q_0$ gives distance
at least $1/2-2q_0\exp(-T/2)$ from an integer. This rules out
either test for all sufficiently large $X$, even at one precision.

## 2. Finding clean representatives in every short interval

Write $\delta=X\exp(-2T)/20$, $J=\lceil5T\rceil$.
Every interval of length $\delta$ inside $I$ contains, in **each**
residue class modulo $P$, an integer $f$ with all of $f,f+1,\ldots,f+J$
clean once $X$ is sufficiently large. Call these $f$ representatives.

Here is a sieve proof including the dependence on $T$. Let $k=H+J$.
For large $X$, $k<y/2$. Split the primes in $(y,Y]$ into nonempty
blocks indexed by $i\ge0$,
$$
        Y^{2^{-i-1}}<\ell\le Y^{2^{-i}}=:Y_i.
$$
There are $O(\ln L)$ blocks. The sum of reciprocals in each is at
most an absolute constant $C_1$, by partial summation from
$\pi(x)\ll x/\ln x$. If $h_i$ is the number of primes in block $i$
hitting one of the $k$ shifts, take $b_i$ the least even integer
at least $C(k+i+1)$ for a sufficiently large constant $C$. Put
$$
 I_i=1_{h_i=0},\quad U_i=\sum_{j=0}^{b_i}(-1)^j\binom{h_i}{j},
 \quad E_i=\binom{h_i}{b_i+1}.
$$
Bonferroni gives $0\le U_i-I_i\le E_i$, whence by telescoping
$$
     \prod I_i\ge\prod U_i-\sum_i E_i\prod_{j\ne i}U_j.          \tag{5}
$$
In the model of independent uniform residues at each prime, the
hit probabilities are $k/\ell$. Thus
$$
 \mathbb E U_i\ge\prod_{\ell\text{ in block }i}(1-k/\ell)
                   \ge\exp(-2C_1 k),\qquad
 \mathbb E E_i\le\left(\frac{\mathrm e C_1 k}{b_i+1}\right)^{b_i+1}
                   \le\exp(-2C_1 k-10-i).
$$
Independence between blocks makes the expectation on the right of
(5) at least $\frac12\prod_i\mathbb E U_i\ge\exp(-O(k\ln L))$.

Summing the right side of (5) in the prescribed progression on
the actual interval gives $\delta/P$ times that expectation with
an error at most
$$
       O(1+\ln L)\prod_i(1+kY_i)^{b_i+1}
                   \le\exp(C_2 T^2+o(L))
$$
for an absolute $C_2$. Each expanded term specifies residues at
distinct primes coprime to $P$ and costs at most one in counting
error by the Chinese remainder theorem. There are at most $k$
choices per prime, and $\sum_i(k+i+1)2^{-i}\ll k$, giving the bound.
Since $P=X^{1/8+o(1)}$ by the prime number theorem, the main term
is at least $X^{7/8-o(1)}$. Choosing $c$ with $C_2 c^2<1/2$
proves the claim.

## 3. Rescaling the endpoint

Suppose (2) fails for one allowed $m,q$, testing only pairs with
$f$ clean and $|e-f|\le C_3 X/B$ for a sufficiently large absolute
constant $C_3$. Put $x_e=q2^{e-m-1}S\bmod1$. Equations (1) and
(4) imply for every tested pair
$$
       \|x_e-x_f\|\le 1/10+2q\exp(-T)<0.11.                     \tag{6}
$$
The parity requirement does not restrict the pairs. For every pair
of distinct endpoints the [prime and even splitting argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ allowed depths with the stated parity.

First take representatives $f,g$ of the same residue in
$[2.41X,2.69X]$ with $|f-g|\le3\delta$. For $0\le j\le J$ the
Euler products in $V(f+j)$ and $V(g+j)$ agree term by term.
All primes through $y$ agree by the common residue and both
points are clean. Thus
$$
          |V(f+j)-V(g+j)|\le |f-g|/2.
$$
Apply (6) at every such shift. Since $x_{f+j}=2^j x_f\bmod1$
and $2(0.11)<1/2$, the distances double at every step, so
$\|x_f-x_g\|\le0.11\cdot2^{-J}$. We can join any two representatives
of this residue in the interior interval by $O(X/\delta)$ such
steps. Take one representative in each intervening full interval
of length $\delta$ using Section 2. It follows uniformly that
$$
            \|x_f-x_g\|\ll \exp(2T)2^{-J}=o(1).                 \tag{7}
$$

Now take **any** $e\in[2.48X,2.60X]$. Define the affine function
$$
 G_e(z)=\frac12\sum_{u=1}^H 2^{-u}(z+u)
          \prod_{\substack{\ell\mid e+u\\\ell\le y}}(1-1/\ell).
$$
For a representative $f\equiv e\bmod P$ we have $V(f)=G_e(f)$.
For each $e+u$ there are $O(L/\ln y)$ distinct prime factors
above $y$, whose reciprocals sum to $O(1/B)$. In particular
$$
       (1-O(1/B))G_e(e)\le V(e)\le G_e(e).
$$
Write $G_e(z)=\lambda_e(z+\theta_e)$ where $0<\lambda_e\le1/2$
and $1\le\theta_e\le H$. The solution $z$ of $G_e(z)=V(e)$
satisfies $|z-e|\ll X/B$ **even when the slope is small**.
By Section 2 choose a representative $f$ of the required residue
within $\delta$ of $z$. It lies in $[2.41X,2.69X]$, and
$|V(e)-V(f)|\le\delta/2$. Thus $\|x_e-x_f\|\le0.11$, also true
trivially if $e=f$.

Applying this twice and using (7) shows that **all** $e,e'$ of
the same residue in $[2.48X,2.60X]$ satisfy
$$
             \|x_e-x_{e'}\|\le 0.22+o(1)<1/4.                  \tag{8}
$$
Only the comparisons to the representatives need to be matched.
They absorb unusual medium prime factors by a change in the size
of the endpoint.

## 4. Passing between neighboring scales

Take $a=\lceil2.5X\rceil$, $n=\lfloor X/20\rfloor$ and
$e=a+j$, $e'=a+j+P$ for $0\le j\le n$. Since $P=o(X)$, (8)
applies throughout. Doubling again gives
$$
    \|D_X S\|\le 2^{-n}/4,\qquad
    D_X=2^{a-m-1}q(2^P-1).                                     \tag{9}
$$
If assertion 2 fails, every sufficiently large integer $X$ has
some failing $m_X,q_X$. Choose the corresponding (9) and let
$R_X$ be the closest multiple of $1/D_X$ to $S$. Then
$$
       |R_X-S|\le 2^{-2.5X-X/20+O(L)}.
$$
On the other hand $\operatorname{lcm}(D_X,D_{X+1})\le
2^{2.5X+o(X)}$ since the powers of two can be shared and both
$P$ and $\ln q$ are $o(X)$. Distinct neighboring approximants
would differ by at least the reciprocal of this least common
multiple. Consequently all sufficiently late $R_X$ are identical,
forcing rationality. This gives the simultaneous quantifiers in
assertion 2.

## 5. Getting an odd multiplier

Take $d=\lfloor c_4 T\rfloor$, $Q=\operatorname{lcm}(1,\ldots,d)$
with an absolute $c_4>0$ small enough that $Q\le\exp(T/3)$.
This uses $\ln Q=O(d)$, the Chebyshev bound.
Apply (2) at $q=Q$ and put $t=(A_m(e)-A_m(f))/2^m$.
By the pigeonhole principle there is $1\le v\le d$ with
$z=\|vt\|\le1/d$. Since $v\mid Q$,
$$
              1/10<\|Qt\|\le (Q/v)z.
$$
The points $(1+2jv)t\bmod 1$ advance by $2z$ in one of the
two directions. In $0\le j\le\lceil1/(2z)\rceil$ they come
within $2z$ of $1/2$. The corresponding $w=1+2jv$ is odd and
at most $1+10Q+2d\le\exp(T/2)$ for large $X$. This proves (3),
and the odd factor leaves the current pairing odd.
