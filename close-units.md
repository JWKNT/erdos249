# Many disjoint unit pairs with absolute error below 0.39

Put $a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$A_m(i)=\sum_{r=0}^{m-1}2^r a_{i-r}\bmod 2^m$ and
$S=\sum_{n\ge1}\varphi(n)2^{-n}$. We use coefficients $+1,-1$
throughout. For each large integer $X$ put
$$
 \begin{aligned}
 B&=2X+3,\quad H=\lfloor0.999 X\rfloor,\quad D=H+6,\\
 L&=\ln\ln X,\qquad k=\lfloor2L-20\sqrt{2L\ln L}\rfloor-1 .
 \end{aligned}
$$

**Unconditionally**, in $[B,B+H)$ there are at least $X/500$
pairwise disjoint pairs $i<j$ satisfying
$$
              A_k(i)=A_k(j)=0,\qquad |s_i-s_j|<0.39.           \tag{1}
$$
A deterministic search needs only the next $\lceil3\log_2 X\rceil$
terms at each endpoint, in addition to the low labels.
Each pair admits $\gg X/\ln X$ legal depths with odd current
pairing. At one common depth $\gg X/\ln X$ of these disjoint
pairs have odd current pairing simultaneously.

* If $S$ is irrational, at unbounded $X$ **every** pair in (1)
  gives an exact midpoint
  $A_m(i)-A_m(j)\equiv2^{m-1}\pmod{2^m}$ for some $k<m\le D$.
  At these scales the normalized error is at most
  $0.39/2^{k+1}=(\ln X)^{-2\ln2+o(1)}$. The precision can depend
  on the pair.
* If $S$ is rational, eventually **every** pair in (1) has
  $s_i=s_j$ exactly, and the labels agree through precision $X$.

Thus one can select a single pair by the finite search at each
scale. Proving that the selected pair splits infinitely often
would solve the problem. The small **absolute** error and unit
coefficients hold together here, at the cost of allowing precision
of order $X$. The [lower precision estimate](power-pairs.md)
gives unconditional splits with larger errors.

## 1. Concentration of the actual tails

For $t=0.73$ and $h=0.09$ use the triangular weight
$$
                  f(z)=(1-|z-t|/h)_+ .
$$
We claim that
$$
           \lim_{X\to\infty}\frac1X\sum_{i=B}^{B+X-1} f(s_i/X)
                     >0.23625 .                               \tag{2}
$$
Here is an [integer certificate](experiments/support/close_units.py)
using the [ordered tail calculation](experiments/support/quadratic.md).
The limiting variable is $Z=UG/2$, where $U$ is uniform on
$[2,3]$, independent of uniform residues $u_p\bmod p$, and
$$
              G=\sum_{j\ge1}2^{-j}
              \prod_{p:\ u_p+j\equiv0\bmod p}(1-1/p).
$$
That calculation proves convergence by truncation and the Chinese
remainder theorem. Condition on the residues through $13$ and
put $g=\mathbb E(G\mid (u_p)_{p\le13})$.
For $J(v)=\mathbb E(Z-v)_+$ and $J_0(v)=\mathbb E(Ug/2-v)_+$,
[Jensen's inequality and the variance bound](experiments/support/quadratic.md#2-a-finite-calculation-and-the-contribution-of-the-other-primes)
give
$$
        J_0(v)\le J(v)\le J_0(v)+\frac{27}{8v}\mathbb E(G-g)^2.
$$
Now $\mathbb Ef(Z)=(J(t-h)+J(t+h)-2J(t))/h$.
For the two outside terms the program uses the lower bound on
the conditional energy minus the threshold times the upper bound
on the mass. For the middle term it uses the upper bound on
the excess including the variance correction. All three use
the same $30{,}030$ residue classes with directed rounding.
Running `python3 -B experiments/support/close_units.py` gives
$\mathbb Ef(Z)\ge 0.236252869$.

## 2. Pairing nearby tails

Discard the last $X-H$ indices, then those with $A_k(i)\ne0$.
The [common divisor estimate](pair-split.md#1-why-a-pair-always-exists)
discards only $o(X)$ more, by the factors of the form $p-1$
in the totient formula. Since $0\le f\le1$, the remaining
weight is at least $(0.23625-0.001-o(1))X$.

Truncate each $s_i$ after $J=\lceil3\log_2 X\rceil$ terms.
The omitted part $2^{-J}s_{i+J}$ is $O(X^{-2})$ uniformly,
changing the sum of the weights by $o(1)$. Repeatedly remove
a pair of remaining truncated tails less than
$\rho=0.39-X^{-1}$ apart until none remains. This can be
done by sorting, with ties broken by index. Each chosen pair
satisfies (1) for large $X$.

For $0<u<1$ the set where $f(z)>u$ has length $2h(1-u)$.
Hence the unpaired tails contribute at most
$$
             \int_0^1(1+2h(1-u)X/\rho)\,du=1+hX/\rho
$$
to the weight. Each pair removes at most two, and
$$
       \frac12(0.23625-0.001-0.09/0.39)>1/500.
$$
This proves the disjoint count independently of the removal order.

## 3. The missing bit

For $0.9998X\le K\le X$ both positions $i-K,j-K$ are legal,
and $D\le K$ for large $X$. The
[prime and even partner argument](pair-split.md#4-obtaining-the-odd-pairing)
on this fixed positive fraction of the depth interval supplies
$\gg X/\ln X$ choices with $i-K$ prime $3\bmod4$ and
$a_{j-K}$ even. Double counting gives the common-depth assertion.

Let $d=B-D-1$ and $Q=2^H$. If $S$ is irrational, at unbounded
scales
$$
               \min_{1\le u\le Q}\|u2^dS\|\ge 1/(16Q).
$$
Indeed as $X$ increases by one, $d$ increases by one or two and
$Q$ stays fixed or doubles. In the event of perpetual failure,
write $|u2^d S-p|<1/(16Q)$ and use primes on symbols for the
next scale. Then $2^{d'-d}p u'-p'u$ is an integer of absolute
value at most $(4\cdot2+1)/16<1$. The rationals $p/(2^d u)$
would eventually coincide and converge to $S$.

For $i<j$ in the interval take $u=2^{j-B}-2^{i-B}<Q$.
Equality of the two labels through $D$ would imply
$$
        \|u2^d S\|\le |s_i-s_j|/2^D <0.39/(64Q)
$$
by the [tail identity](pair-split.md#2-when-the-equality-persists).
This contradicts the bound, so the first different bit works.
In the rational case with odd denominator part $q$,
$q s_i\equiv-q A_m(i)\pmod{2^m}$ eventually for all $m\le X$.
For a pair in (1), $q(s_i-s_j)$ is a multiple of $2^k$ smaller
than $0.39q$ in magnitude. It must vanish, forcing agreement of
all the stated labels. The argument leaves open which alternative
occurs.
