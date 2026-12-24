# Partners for every endpoint, and spacing of exceptions at short gaps

Put
$$
 a_n=\varphi(n)/2\quad(n\ge3),\qquad
 s_i=\sum_{h\ge1}2^{-h}a_{i+h},\qquad
 P_i=\sum_{n=3}^i2^{i-n}a_n,\qquad A_r(i)=P_i\bmod 2^r .
$$
We will match a given $s_e$ to many $s_j$ with $A_r(j)=0$.
The [conditional count for a forward record](forward-records.md#2-a-conditional-count-for-one-forward-record)
lets us choose the *prime factors* used to approximate the second tail.
In particular we can redistribute factors among its first few terms.
The main point is that two nearby endpoints cannot both need more
than the available primes.

## 1. Statements

Write
$$
 I=[2.4X,2.7X]\cap\mathbb Z,\quad
 L=\ln X,\quad B=\ln L,\quad r=\lfloor2B\rfloor .
$$
Fix $0<\epsilon<1$. In the range of the conditional count, take
$$
 \exp(L e^{-\delta B^{2/3}})\le H\le X,\qquad
 Y=\exp(c\sqrt{\ln H}),
$$
where $\delta>0$ is a sufficiently small absolute constant and
$c=c(\epsilon)>0$ is sufficiently small. Take $X$ sufficiently large
in terms of $\epsilon$. For **any** integer depth $X\le K\le1.05X$
a partner $j\ne e$ must satisfy
$$
          A_r(j)=0,\qquad a_{j-K}\text{ even},\qquad
          |s_e-s_j|<X/\sqrt Y .                              \tag{1}
$$

* **Every endpoint.** Take $H=X$. Each $e\in I$ has at least
  $X^{1-\epsilon}$ partners $j\in[2.3X,2.7X]$ with
  $|e-j|\le C_\epsilon X/B$. If $e\ge 2.4X+C_\epsilon X/B$
  we can take all these $j$ in $I$.
* **Short gaps.** For every $H$ in the stated range there is a set
  $\mathcal E\subset I$, independent of $K$, such that every
  $e\in I\setminus\mathcal E$ has at least $H^{1-\epsilon}$ partners
  $j\in I$ with $|e-j|\le H$. Distinct members of $\mathcal E$ are
  separated by more than
  $$
          \exp\left(\frac{c_\epsilon (\ln H)^2}
                              {L(\ln B)^2}\right)             \tag{2}
  $$
  for a constant $c_\epsilon>0$. For fixed $H=X^\eta$,
  $0<\eta\le1$, this is $X^{c_\epsilon\eta^2/(\ln B)^2}$.

These are individual partner counts. We do not require partners for
different endpoints to be disjoint. The second assertion allows a choice
from any two consecutive endpoints in $I$, including at the edges.

For $A_r(e)\ne0$ put $m=1+v_2(P_e)\le r$. Then
$A_m(e)-A_m(j)\equiv2^{m-1}\pmod{2^m}$. At every depth above with
$a_{e-K}$ odd, the two positions $e-K,j-K$ with signs $+1,-1$
give odd pairing and this midpoint. Indeed both positions belong to
$[K+3,2K+2]$ even with the enlarged endpoint interval, and
$\sum_{h=1}^K2^{K-h}a_{i-K+h}\equiv P_i\pmod{2^m}$ for $m\le K$.
There are $\gg X/L$ such depths for every $e$, by taking $e-K$
prime $3\bmod4$ and using the
[prime number theorem in progressions](https://dlmf.nist.gov/27.12.E8).
The partners can depend on the depth.

**Prime application.** Use the [single-bin prime test](prime-bin.md#1-the-test-with-no-correction-terms)
with $k=\lceil\log_2(LB^2)\rceil$ and
$b=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1$.
For *every* retained $p\equiv3\bmod4$ we can use $e=p+k$ at
$m=k+1$ in the first assertion. In the second we can always use
one of $p+k,p+k+1$, at $m=k+1,k+2$ respectively.
Indeed both endpoints are in $I$, $k+2\le b\le r$, and
$A_b(p+t)\equiv 2^t a_p\pmod{2^b}$ for $t=k,k+1$ since
$2^b\mid a_{p+h}$ for $1\le|h|\le b$. The central $a_p$ is odd.

The remaining error in (1) is large. For
$S=\sum_{n\ge1}\varphi(n)2^{-n}$ rational, with odd denominator
part $Q$, eventually $Q s_i\equiv -Q P_i\pmod{2^m}$ for the
indices here, by subtracting the prefix from $Q2^{i-1}S$.
The midpoint would force $|s_e-s_j|\ge 2^{m-1}/Q$.
We have no bound of order $o(2^m)$.

## 2. How much it costs to prescribe factors

Write $J=\lceil\log_2Y\rceil$ and $f(n)=\varphi(n)/n$. Define
$$
 F(e)=\sum_{h=1}^J2^{-h}f(e+h),\qquad
 G_z(e)=\sum_{h=1}^J2^{-h}
                \prod_{\substack{p\le z\\p\mid e+h}}(1-1/p).
$$
At $j$ prescribe its residue for each prime $p\le2J$. At each
larger prime through $Y$ specify which of $j+1,\ldots,j+J$ it
divides, or that it divides none. Every such prescription determines
$G=G_Y(j)$. Uniformly for $e,j\in[2X,3X]$,
$$
     2s_e=eF(e)+O(1+X/Y),\qquad
     2s_j=jG+O(1+XL/Y).                                      \tag{3}
$$
The linear numerators cost $\sum_{h\ge1}h2^{-h}=2$, and the tail
after $J$ costs $O(X/Y)$. Each $j+h$ has $O(L)$ prime divisors,
so the omitted factors above $Y$ cost $O(L/Y)$ in its Euler product.

Take $\nu=\min(\epsilon/4,1/20)$. Let $D$ be the product of primes
through $2J$ and larger primes specified to hit a shift. We will
always have $D\le H^\nu$. By the
[conditional count](forward-records.md#2-a-conditional-count-for-one-forward-record),
in any interval of length at least $H/Y$ inside $[2X,3X]$
there are at least
$$
       \frac{H}{YD}\exp(-O(JB))
               \left(L^{-1/8}-O(B^4/\sqrt{\ln H})\right)
                      \ge H^{1-\epsilon/2}                    \tag{4}
$$
realizations with $A_r(j)=0$ and $a_{j-K}$ even. Here $H/Y\ge H^{4/5}$,
$B^4/\sqrt{\ln H}=o(L^{-1/8})$ and $JB=o(\ln H)$ uniformly.
Discarding $j=e$ still leaves $H^{1-\epsilon}$ choices.

We use the following prime estimates, with sums over primes:
$$
 \lambda(p)=-\ln(1-1/p),\quad M(z)=\sum_{p\le z}\lambda(p)
       =\ln\ln z+C+O(1/\ln z),\qquad
 \sum_{p\le z}\ln p\le 2z                                    \tag{5}
$$
for large $z$. These follow by partial summation of the
[prime number theorem](https://dlmf.nist.gov/27.12.E5).
In the first estimate $\lambda(p)-1/p=O(1/p^2)$ has summable
tail $O(1/z)$, and the error in partial summation with
$\pi(t)=\operatorname{li}(t)+O(t/\ln^3 t)$ has tail
$O(1/\ln^2 z)$.

## 3. The construction for every endpoint

Set $H=X$ and $z=aL$ for a positive constant $a$ with $2a<\nu$.
Copy the residues of $e$ up to $z$, and require no hits at larger
primes through $Y$. Here $z>2J$, so $G=G_z(e)$ and
$D\le\exp(2z)$. The product loss beyond $z$ at every shift is
at most
$$
  \sum_{p\mid e+h,\ p>z}\frac1p
        \le\frac{\ln(4X)}{z\ln z}=O_\epsilon(1/B).
$$
Thus $j_0=eF(e)/G$ lies between $e-C_\epsilon X/(2B)$ and $e$.
Apply (4) on $[j_0-X/Y,j_0]$, which lies in $[2.3X,2.7X]$ for
large $X$, and in $[2.4X,2.7X]$ under the stated margin at the left.
Equation (3) gives $|s_e-s_j|\ll XL/Y<X/\sqrt Y$ and the claimed gap.

## 4. Redistributing factors for short gaps

Return to general $H$. Put
$$
 T=\ln H,\quad R=B^3,\quad d=\lceil10\ln B\rceil,\quad
 Z=aT,\quad C_0=M(Z)-M(R),
$$
now taking $a>0$ so small that $4a\le\nu/2$. We have
$2d<R<2J<Z$ for all sufficiently large $X$ and
$\ln T=B+O(B^{2/3})$, hence $C_0\sim\ln B$ by (5).
Measure the loss from primes above $R$ by
$$
   U_e=\sum_{\substack{p>R\\p\mid\prod_{h=1}^d(e+h)}}\lambda(p).
$$
Each such prime hits just one of these first $d$ shifts.
We prove the short-gap assertion at $e$ under either of
the following conditions, for a sufficiently small fixed $c_0>0$:
$$
            U_e\le C_0\qquad\text{or}\qquad
            f(e+1)>c_0/\ln B .                               \tag{6}
$$
In fact we will construct a record of cost $D\le H^\nu$ with
$|G-F(e)|\le 2/Y$. Then take an interval of length $H/Y$
starting or ending at $e$ inside $[2.4X,2.7X]$, whichever fits.
Equations (3) and (4) suffice since $H\le X$.

### A first approximation from above

Copy $e$ at the primes through $R$. Write
$$
 g_h=\prod_{p\le R,\ p\mid e+h}(1-1/p),\quad
 G_0=\sum_{h=1}^d2^{-h}g_h,\qquad
 F_0=\sum_{h=1}^d2^{-h}f(e+h).
$$
First choose residues through $Z$, temporarily with no hits
above $Z$, to give a value $G_1$ satisfying
$$
                  0\le G_1-F(e)\le 2/R+2^{1-d}.              \tag{7}
$$
If $G_0\le F_0+2^{-d}$, copy $e$ all the way through $Z$.
Then $G_1=G_Z(e)\ge F(e)$, and $G_1\le G_0+2^{-d}$
proves (7).

Otherwise we can choose $l_h\ge0$ with
$$
         \sum_{h=1}^d l_h\le C_0,\qquad
         \sum_{h=1}^d2^{-h}g_h e^{-l_h}=F_0+2^{-d}.           \tag{8}
$$
Indeed under the first condition in (6) use the losses
$\ln(g_h/f(e+h))$ scaled by a common factor in $[0,1]$,
by continuity. Without scaling they sum to $U_e$.
Under the second condition take
$u=\lceil\log_2(8\ln B/c_0)\rceil<d$ and use losses
$u\ln2$ on the first $u$ shifts only. The total is
$O((\ln\ln B)^2)<C_0$, and the resulting sum is at most
$2^{1-u}<F_0$. Scale these losses as before.

Assign to each successive shift $h\le d$ unused primes
$R<p\le Z$, in increasing order, until the next would make
their total $\lambda$ exceed $l_h$. Keep that prime available
for the next shift. The deficiency at each shift is at most
$2/R$, since every summand is at most $2/R$ and all the target
losses together are at most the total available. Prescribe the
residue $-h$ at a prime assigned to $h$ and residue zero
at unused primes in this range. This realizes the chosen losses
up to the deficiencies on the first $d$ shifts. Primes at most
$J$ may also hit other shifts above $d$. Their entire effect
is allowed for by bounding the part after $d$ between zero
and $2^{-d}$. In particular (8) gives
$$
        F_0+2^{-d}\le G_1\le F_0+2^{1-d}+2/R
$$
using $|e^{-x}-e^{-y}|\le |x-y|$ for nonnegative arguments.
This proves (7) including the required direction.

### Final adjustment at one shift

The first summand $v$ of $G_1$ is at least
$\tfrac12\exp(-M(Z))\gg1/B$ by (5).
We wish to multiply it by $e^{-w}$, where
$$
          w=-\ln(1-(G_1-F(e))/v)=O(B^{-2}).
$$
All further primes are larger than $J$, so assigning them to
shift one changes just this summand. First use primes in
$(Z,2Z]$ in increasing order. Subtract $\lambda(p)$ from
the remaining $w$ when the result would be nonnegative, and
otherwise skip the prime. By the prime number theorem the
available sum is $\gg1/B$, so at least one prime is skipped.
After a skip the remainder is less than the skipped term.
It stays below the last term inspected, since consecutive
primes in this range have ratio $1+o(1)$ and consecutive
$\lambda$ values thus differ by a factor below two.
The last prime is $(2-o(1))Z$, so the final remainder is
less than $0.6/Z$.

While the remainder $w'>2/Y$, choose a prime
$$
                        1.4/w'<p<1.6/w'.
$$
The prime number theorem applies uniformly since $1/w'\gg Z$.
It gives $p>2Z$ at the first step, and always $p<Y$.
We have $0.6w'<\lambda(p)<0.8w'$ for large $X$.
Subtract it and repeat. The selected primes strictly increase,
since the remainder shrinks by a factor below $0.4$.
There are $O(\ln Y)$ steps with absolute implied constant.
Require every prime used in the adjustment to hit shift one,
and no other hits above $Z$. The final record satisfies
$$
              0\le G-F(e)\le2/Y,\qquad
              \ln D\le4Z+O((\ln Y)^2)\le\nu\ln H
$$
by (5) and our choice of a sufficiently small $c$. This proves
the claim under (6).

## 5. Two nearby endpoints cannot both fail (6)

Define $\mathcal E$ by failure of both alternatives in (6).
We will use the simple bound, for $t>R$ and integer $N\ge1$,
$$
       \sum_{p>R,\ p\mid N}\lambda(p)
          \le M(t)-M(R)+\frac{2\ln N}{t\ln t}.                \tag{9}
$$
There are at most $\ln N/\ln t$ prime divisors above $t$.

Let $e<e'$ and $g=e'-e$. First suppose $1\le g<d$ and
$e\in\mathcal E$. Then $f(e+1)\le c_0/\ln B$, whereas the
product at $e+1$ from primes through $R$ is at least
$\exp(-M(R))\gg1/\ln B$. Choose $c_0$ so small that
the primes above $R$ dividing $e+1$ contribute at least
one unit of $\lambda$ in total. They are disjoint from those
counted by $U_{e'}$ because $g+d<2d<R$. Applying (9) to
$(e+1)\prod_{h\le d}(e'+h)$ with $t=dL$ gives
$$
          1+U_{e'}\le M(dL)-M(R)+O(1/B)=C_0+o(1).
$$
Here and below the shift products start at $h=1$.
Thus $e'\notin\mathcal E$.

Now suppose
$$
                   d\le g\le\exp(\xi T^2/(Ld^2))              \tag{10}
$$
for a small fixed $\xi>0$ to be chosen. Count $U_e+U_{e'}$
by taking the union of the two prime sets and then their
intersection. For the union apply (9) to
$\prod_{h=1}^d(e+h)(e'+h)$ with $t_1=dL$.
Every prime in the intersection divides
$$
                   N=\prod_{h=1-d}^{d-1}(g+h).
$$
This is a positive integer since $g\ge d$. Also
$\ln N\le 2d\ln(2g)\le 3\xi T^2/(Ld)$ eventually.
Apply (9) to $N$ with $t_2=\xi T^2/(Ld)$.
Both $\ln t_i\sim B$ uniformly in $H$, so we have
$$
 \begin{aligned}
 U_e+U_{e'}&\le M(t_1)+M(t_2)-2M(R)+O(1/B)\\
            &\le 2C_0+2\big(\ln\ln(\sqrt\xi\, T)
                               -\ln\ln(aT)\big)+O(1/B).
 \end{aligned}
$$
The second line uses (5) and the arithmetic-geometric mean
inequality on $\ln t_1,\ln t_2$, since $t_1t_2=\xi T^2$.
The constants in $O(1/B)$ are absolute for fixed $a,\xi$
once $X$ is sufficiently large in terms of them.
The difference in parentheses times $B$ tends uniformly to
$\ln(\sqrt\xi/a)$. Choose $\xi$ sufficiently small in terms
of $a$ to obtain $U_e+U_{e'}<2C_0$. This excludes simultaneous
membership in $\mathcal E$ throughout (10). As $d\le11\ln B$
eventually, (2) follows with $c_\epsilon=\xi/121$.
