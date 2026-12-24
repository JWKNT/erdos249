# How long can the same adjacent pair keep working?

Let $a_i=\varphi(i)/2$ for $i\ge3$ and write
$$
 P_i=\sum_{k=3}^i2^{i-k}a_k,\qquad
 s_i=\sum_{k\ge1}2^{-k}a_{i+k},\qquad D_i=s_i-s_{i-1}.
$$
The two coefficients are $+1,-1$ at adjacent positions. We
require small real error at **every** depth of a run. We can
also specify a different sign and size for every error.

## 1. The maximum length

Use natural logarithms. Write $L=\ln X$, $B=\ln L$, $W=\ln B$.
For primes $r$ and integers $u\ge1$ put
$$
 \lambda_r=\ln\frac{r}{r-1},\qquad C=\sum_r\frac{\lambda_r}{r},
 \qquad
 R(u)=-\ln\min_{1\le k\le u}\frac{\varphi(k)}k,\qquad
 H_*=\max\{u\ge1:u(R(u)-C)\le W\}.
$$
Thus $R(u)$ is the sum of $\lambda_r$ over the longest initial
list of primes with product at most $u$. This follows by replacing
each prime by the smallest available one and dropping repetitions.
By the prime number theorem and
[Mertens' product theorem](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/),
$$
 R(u)=\ln\ln\ln u+\gamma_{\rm E}+o(1)
$$
with Euler's constant $\gamma_{\rm E}$.

**Theorem.** Let $H(X)$ be the longest run $i=n,\ldots,n+h-1$
inside $[2.4X,2.7X]$ for which $|D_i|\le X/L$ throughout. Then
$$
 H(X)=H_*+O\left(\frac{\ln\ln H_*}{R(H_*)}\right)
     =\frac{W}{\ln\ln\ln W+\gamma_{\rm E}-C+o(1)}.               \tag{1}
$$
The estimate still holds with exact midpoints, odd pairing and
much smaller real errors, as follows.

Fix any $\eta>0$. There are small $c=c(\eta)>0$ and $c_0>0$.
Set $T=c\sqrt L$ and choose any integer $1\le m\le c_0 T$. For
$$
 h=H_*-\left\lceil A\frac{\ln\ln H_*}{R(H_*)}\right\rceil
$$
with a sufficiently large absolute $A$, prescribe any real
$d_1,\ldots,d_h$ with $|d_j|\le e^{-T}$. There are at least
$X^{1-\eta}$ primes $p\in[2.47X,2.50X]$ such that for
$1\le j\le h$ simultaneously,
$$
 \begin{aligned}
 P_{p+j}-P_{p+j-1}&\equiv 2^{m+j-2}\pmod {2^{m+j-1}},\\
 D_{p+j}/p&=d_j+O(e^{-2T}).                                    \tag{2}
 \end{aligned}
$$
Here $n=p+1$. In particular one may take
$d_j=\pm e^{-\alpha_j T}$ with arbitrary independent signs and
$1\le\alpha_j\le3/2$. This lets the error on the side with the
higher precision be exponentially smaller in $\sqrt L$.

For each such $p$ there are $\gg X/L$ depths $K\in[X,1.05X]$
with $q=p-K$ prime $3\bmod4$ by the prime number theorem in this
progression. The **same positions** $q+1,q$ work at all depths
$K+j-1$. Indeed $a_q$ is odd and $a_{q+1}$ even since $4\mid q+1$.
They are legal positions in $[K+j+2,2(K+j-1)+2]$ by the margins
on $p,K$. At depth $k$ the column
$W_k(v)=\sum_{l=1}^k2^{k-l}a_{v+l}$ agrees with $P_{v+k}$
modulo $2^k$, so (2) gives exactly the required midpoint.

This extends [fixed adjacent runs](adjacent-runs.md). It also
sets a limit on arguments seeking a very long sequence of real
cancellations at gap one, even if no bit conditions are imposed.
The real error bound $O(Xe^{-T})$ still grows much faster than
$2^{m+h}$. Irrationality would follow from unbounded instances
with $|D_{p+j}|/2^{m+j-1}\to0$ by the
[two-position criterion](midpoint-law.md#1-statement-and-the-two-position-test).

## 2. Why the upper bound holds

We have $2D_i=s_i-a_i$ and $a_{i+1}-a_i=2D_i-D_{i+1}$.
Consider a run of length $u\asymp H_*$. Put $f(i)=\varphi(i)/i$.
Throughout the run $f(i)=f(n)+O(u/L)$. Some term is a multiple
of the primorial defining $R(u)$, so every term has
$f(i)\le e^{-R(u)}+O(u/L)$. Hence
$$
 u R(u)-o(1)\le\sum_{i=n}^{n+u-1}-\ln f(i)
                  \le Cu+W+O(1+\ln\ln u).                        \tag{3}
$$
Indeed each prime $r\le u$ hits $u/r+O(1)$ times. Each larger
one hits at most once. Through $uL$ the larger primes cost at
most $\ln\ln(uL)+O(1)=W+O(1)$ in total. Above $uL$ there
are at most $O(uL)$ divisors that are prime, each costing
$O(1/(uL))$. These estimates use the same
[Euler factor count](small-tail-pairs.md#2-a-bound-on-the-available-euler-factors)
as for two close tails.

Beyond $H_*+1$ the left side of the defining inequality for
$H_*$ increases by at least $R(H_*)-C$ per step. Thus (3)
excludes even a subrun of length
$H_*+\lceil A\ln\ln H_*/R(H_*)\rceil$ for large enough $A$.
For the asymptotic in (1), first $H_*=W^{1+o(1)}$ by the growth
of $R$. Use both defining inequalities at $H_*$ and $H_*+1$.
The displayed additive error in (1) changes $W/H_*$ by $o(1)$.

## 3. The desired products and the bits

Use $h$ from Section 1 and put
$$
 g=\lceil 12R(H_*)\rceil,\qquad u=h+g,\qquad
 \rho=(1-1/h)e^{-R(u+1)}.
$$
In particular $u+1\le H_*$ eventually since
$R(H_*)^2=o(\ln\ln H_*)$. We want
$$
 \begin{aligned}
  2s_{p+h}/p&=\rho+O(e^{-2T}),\\
  f(p+j)&=F_j+O(e^{-2T}),\quad
  F_j=\rho-2\sum_{k=j+1}^h d_k-4d_j\qquad(1\le j\le h).        \tag{4}
 \end{aligned}
$$
In fact if $S_j=2s_{p+j}/p$, then
$S_{j-1}=(S_j+(1+j/p)f(p+j))/2$. The prescribed values
$S_j^*=\rho-2\sum_{j<k\le h}d_k$ obey this recurrence with $F_j$
in place of $(1+j/p)f(p+j)$. Errors accumulate with geometric
weights, so (4) gives $D_{p+j}/p=(S_j-S_{j-1})/2$ as in (2).

Use the [prime in a class with exclusions](small-tail-pairs.md#3-a-prime-in-a-class-with-many-further-exclusions)
with $H=\lceil8T\rceil$, $Y=e^{5T}$, $z=L^{4/5}$ and modulus
$M\le X^\delta$ for a sufficiently small $\delta$. We specify
a reduced class for $p$ modulo $M$ containing a power of two and
every odd prime through $z$. As in the
[exceptional character rule](small-tail-pairs.md#arranging-the-exceptional-sign)
if the possible exceptional conductor has a prime factor above
$z$, omit one such factor from $M$. If instead a sign is
required, reserve its largest odd prime $r_*\gg B$ through $z$.
At that prime we may avoid any $o(r_*)$ hits and set the required
character sign after the other smaller primes are specified.

Require $p\equiv1+2^m\bmod 2^{m+1}$. Put $b=m+h$. At each
nonzero shift $1-m\le j\le h$ introduce a distinct prime
$q_j\in(e^{3T},2e^{3T}]$ congruent to one modulo $2^{b+1}$.
Take $p\equiv-j\bmod q_j$. The
[prime supply for labels](small-tail-pairs.md#4-the-label-conditions)
applies since $b\le 2c_0 T$ for large $X$ and $c_0$ can be
taken sufficiently small. Each $a_{p+j}$ at those nonzero shifts
is divisible by $2^b$ and $v_2(a_p)=m-1$. Consequently
$v_2(P_p)=m-1$ and the valuation rises by exactly one on each
of the next $h$ steps. Taking differences gives (2). These
primes cost $O(T^2)$ in $\ln M$ and change any forward product
by $O(T e^{-3T})$, so we omit them from the product calculations.

## 4. Distributing the prime factors among the terms

Write $U_j$ for the current product of $1-1/r$ over primes
assigned $p\equiv-j\bmod r$. We must tune the $h$ individual
products and one weighted sum after them. Use as the adjustable
term of the sum the unique $t\in\{h+1,h+2\}$ with $t+1$ odd.

Impose $p\equiv1\bmod r$ at all odd primes through $u+1$.
Then $U_j=f(j+1)$ for $1\le j\le u$, since $p$ is odd.
Every such product is at least $e^{-R(u+1)}$. At $t$ it is at
least $2e^{-R(2u+2)}=(2+o(1))\rho$ by considering $2(t+1)$.
Use the following initial targets,
$$
 G_j=F_j\quad (1\le j\le h),\qquad
 G_t=3\rho/2,\qquad G_j=\rho\quad(h<j\le u,\ j\ne t).
$$
They are all smaller than the respective products, using
$h e^{-T}=o(\rho/h)$. For primes $u+1<r\le z_0=L^{1/100}$ a unit
residue can hit any one of these shifts or avoid all of them.

We check that the total log decrease needed fits. Counting the
initial prime factors as in (3), with $u/r+O(1)$ hits and
$u\sum_{r>u+1}\lambda_r/r=O(1)$, gives
$$
 \begin{aligned}
 \sum_{j=1}^u\ln(U_j/G_j)
   &=u(R(u+1)-C)+O(1+\ln\ln u)\\
   &\le W-(H_*-u)(R(H_*)-C)+O(1+\ln\ln u).
 \end{aligned}
$$
The available sum of $\lambda_r$ is
$W-\ln\ln u+O(1)$ even omitting a reserved prime. Thus for
large enough $A$ we have room to spare. In sequence for each
$j$ take successive primes until just before overshooting,
discarding that next prime from the supply. This loses only
$O(u/u)=O(1)$ in total. Give unused primes residues avoiding all
$u$ terms, including the reserved prime if present here.
We now have $0\le\ln(U_j/G_j)\le2/u$ for the whole list.

## 5. Simultaneous fine adjustments

For a cutoff $J$, our last target for $U_t$ is now
$$
 B_t(J)=2^{t-h}\left(\rho-
     \sum_{\substack{1\le k\le J\\ h+k\ne t}}2^{-k}U_{h+k}\right).
$$
Together with the targets $F_1,\ldots,F_h$ this controls (4).
Use $J=\lceil20B\rceil$ first. We have
$$
 B_t(J)=\rho+O(\rho/u+2^{-g})=(1+o(1))\rho.
$$
In fact the other terms through $g$ have relative errors $O(1/u)$
and $2^{-g}=o(\rho)$. It follows that $U_t>B_t(J)>0$.
The total remaining log decrease across the $h+1$ products is
at most $2+\ln(3/2)+o(1)$.

With primes $z_0<r\le z_1=L^{2/3}$ repeat the preceding procedure,
now avoiding all unintended hits through shift $h+J$. This is
possible since $z_0\gg h+J$, and the available log sum tends to
$\ln(200/3)>4$. The discarded primes cost $O(h/z_0)$.
The log excesses are reduced to at most $2/z_0$ each.

Extend $J$ to $H$. This can only decrease $B_t$, by at most
$4\cdot2^{-20B}=o(\rho/z_0)$, including all earlier prime hits
on those new terms. From here on we can control the whole list
through $h+H$, since $z_1/(h+H)\to\infty$. With primes
$z_1<r\le z/2$ the available log sum tends to $\ln(6/5)$,
whereas the remaining total log demand is $O(h/z_0)=o(1)$.
Reduce each excess again to at most $2/z_1$. Repeat with
$z/2<r\le z$ to leave at most $5/z$ per term, since the
available sum is $\gg 1/\ln z$ and $h/z_1=o(1/\ln z)$.
Throughout these steps any reserved prime is assigned last in
its range, avoiding the entire current list of shifts.

For the last stage apply the
[short prime interval adjustment](small-tail-pairs.md#final-adjustment)
to each term. Explicitly, while its log excess $v>e^{-2T}$,
use eight fresh primes in
$$
 \left[w+w/\ln w,\ w+2w/\ln w\right],\qquad w=8/v.
$$
We have $w\ge8z/5$ and all these primes are below $e^{3T}$.
Each hits just the desired term. Their $\lambda_r$ sum leaves
a nonnegative remainder $O(v/\ln w)$. Thus $\ln(1/v)$ increases
by at least $\tfrac12\ln B$ at each step with positive remainder.
In total we use $O(hT/\ln B)$ primes. This is negligible compared
with the $\gg w/(\ln w)^2$ candidates at every step, so we may
always avoid repetitions and the possible excluded prime. The
log cost is $O(hT^2/\ln B)=o(L)$ since $h=o(W)$.

## 6. Actual primes

The modulus obtained by the Chinese remainder theorem satisfies
$\ln M=O(T^2)+o(L)$, including $O(z)$ for all primes through
$z$. Take $c$ small enough for $M\le X^{\min(\delta,\eta/2)}$
and for the prime estimate of Section 3. At every remaining prime
through $Y$ forbid all hits on shifts $1,\ldots,h+H$, at most
$2H$ exclusions. We obtain at least $X^{1-o(1)}/\varphi(M)$
primes $p$ as required.

Primes above $Y$ cost $O(L/Y)$ per product. Reinstating the
$q_j$, replacing $f(p+j)$ by $(1+j/p)f(p+j)$ in the weighted
tail and restoring terms beyond $H$ cost
$O(T e^{-3T}+(h+H)/X+2^{-H})=o(e^{-2T})$. The individual
products and the last weighted sum therefore satisfy (4),
which finishes the proof.
