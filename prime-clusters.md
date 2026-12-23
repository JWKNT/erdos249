# Polynomial separation at consecutive prime depths

Let $a_n=\varphi(n)/2$ for $n\ge3$ and $t_n=\sum_{j\ge1}2^{-j}a_{n+j}$.
Use the notation of [height-product.md](height-product.md) at a prime
$P\equiv3\pmod4$, $d=P-1$. In particular,
$$
 V_i=2^d t_{d+i}-t_{2d+i},\qquad
 m_i=\binom{a_{d+i}}{a_{2d+i}}\quad(i\ge1).
$$
The heights $H_h,E_h$ minimize $\|y\|_\infty$ in the kernel of
$(V_0,\ldots,V_{h-1})$ with $F_0(y)=\sum_i y_i a_{d+i}$ odd,
or with $F_0(y)$ even and $y_0$ odd, respectively.
Write $g_h=\gcd_{0\le i<h}V_i$, and let $\delta_h$ denote the gcd
of the two-row minors of $m_1,\ldots,m_{h-1}$.

**Theorem.** Fix integers $r\ge1$, $w\ge3$ and $0<\epsilon<1$.
There are constants $c>0$, $D,k\in\mathbb N$ such that for all large $X$
there are $\gg X/(\ln X)^k$ runs of $r$ consecutive primes in $(X,2X]$
of diameter $\le D$ with the following properties at every prime $P$ of
the run. We have $P\equiv11\pmod{12}$, and every nonzero integer linear
combination with coefficients of magnitude at most $X^c$ of the $2w+2$
numbers
$$
 t_d,\quad t_{2d},\quad
 a_{P+i},\quad a_{2P-1+2i}\quad(0\le i<w)
 \tag{1}
$$
has absolute value greater than $X^{1-\epsilon}$.
Here nonzero refers to the coefficient vector.

In particular, reducing $c$ if necessary, at these primes simultaneously
for $3\le h\le w$,
$$
 \begin{split}
 &\|y\|_\infty>X^c\qquad
  (0\ne y\in\mathbb Z^h,\ \textstyle\sum_{i<h} y_iV_i=0),\\
 &\delta_h\ll X^{2-c(h-3)},\qquad
 H_h\ll 2^d X^{1-c(h-2)}/g_h .
 \end{split}
 \tag{2}
$$
Thus $E_3>X^c$ and, for $w\ge4$, $\delta_3/\delta_4\gg X^c$ on the
same runs. The exponents here may be very small. This count allows sparse runs. An almost-all-primes result holds at the smaller height
$\exp(c_0\sqrt{\ln X})$ by [height-product.md §3](height-product.md#3-separation-at-the-shifted-prime-start).

Section 4 gives the consequences for the actual heights under rationality
and a factorization of $\delta_3/\delta_4$.

## 1. Rough tuples with many prime values

Take $k$ large and fixed in terms of $r$. Let $L>w$ be a fixed multiple
of $12\prod_{p\le k}p$ and put
$$
 N=12n+11,\qquad \mathcal T=\{0,L,2L,\ldots,(k-1)L\},
 \qquad D=(k-1)L .
$$
The forms $N+j$ for $j\in\mathcal T$ are admissible. Modulo 2 and 3
they never vanish, at other primes $\le k$ they exclude just one
residue, and at larger primes at most $k$ residues.

There are fixed $\eta,C_0>0$ such that at least
$C_0 X/(\ln X)^k$ integers $n$ satisfy
$$
 X<N\le N+D\le 2X,\qquad
 \#\{j\in\mathcal T:N+j\text{ prime}\}\ge3r,
 \qquad
 p\mid\prod_{j\in\mathcal T}(N+j)\Longrightarrow p>X^\eta
 \tag{3}
$$
for every prime $p$. We use the proof of
[Maynard, *Dense clusters of primes in subsets*, Theorem 3.1, equations (6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=8).
Specifically take $x=\lfloor X/12\rfloor$, $x\le n<2x$, all integers
and all primes, $B=1$, $\theta=1/3$ and fixed $k$. The finitely many
boundary positions cost $O(1)$. For each form the prime count is
$(1+o(1))12x/(\varphi(12)\ln x)$, so the density hypothesis holds
with $\delta=1/2$. In Hypothesis 1, integer counts follow from interval
lengths. Prime counts in a class $n\equiv a\pmod q$ use the modulus
$12q$ and normalizer $\varphi(12q)/\varphi(12)$. Thus the required
summed estimate follows from
[Bombieri–Vinogradov](https://encyclopediaofmath.org/wiki/Bombieri_prime_number_theorem)
with an arbitrarily large fixed power of the logarithm, including the
error for modulus 12 summed with weights $\varphi(12)/\varphi(12q)$
whose sum is $O(\ln x)$.

The roughness in (3) is part of the proof. In (6.2) a positive summand
requires the absence of prime factors below $x^\rho$ at every form
since $B=1$. Take the integer parameter $m=3r-1$ and $k$ sufficiently
large that the bracket in (6.10) is positive with a fixed margin.
The lower estimate there is $\gg x(\ln x)^k$, while (6.3) bounds each
positive summand by $O((\ln x)^{2k})$ for fixed $k$ and the fixed
$\rho>0$ chosen after (6.7). This proves (3) with $0<\eta<\rho$.

## 2. Separating the local totients

Put $J=D+w-1$ and consider the fixed list of $M=2(J+1)$ forms
$$
 A_s=N+s,\qquad B_s=2N-1+2s\qquad(0\le s\le J).
$$
Call $A_j$ for $j\in\mathcal T$ the tuple forms. All other forms,
including all $B_s$, will be called external. For all primes $p>C$,
where $C$ is fixed sufficiently large, their divisibility conditions
prescribe $M$ distinct residues of $n$ modulo $p$. Indeed, as affine
functions of $N$, their roots are distinct integers or half-integers.

**Claim.** There is $\lambda>0$ such that for $\gg X/(\ln X)^k$
of the integers in (3), every external form is composite and
$$
 \left|\sum_F u_F a_{F(n)}\right|>X^{1-\epsilon/2}
 \tag{4}
$$
for all $|u_F|\le X^\lambda$, $u_F\in\mathbb Z$, with some nonzero
coefficient at an external form. Here $F$ runs over the whole list.

To prove the claim choose $0<\sigma<\min(\eta,1/8)$ sufficiently small
depending only on the fixed list. We will sift by $k$ or $k+1$
forbidden classes per prime $C<p\le X^\sigma$, possibly omitting
a single prime. In any prescribed progression modulo $Q\le X^{1/8}$
coprime to the sieving primes, the upper bound is
$$
 \ll \frac XQ\prod_p(1-r_p/p)+O(X^{6/100}),
 \qquad r_p\in\{k,k+1\}.
 \tag{5}
$$
This follows from the proof in
[odd-valuations.md §1.1](odd-valuations.md#11-a-sieve-in-one-progression)
with local densities $r_p/p$. The mean logarithm there is at most
$(k+1)\sum_{p\le X^\sigma}(\ln p)/p$, below $(\ln X)/200$ on making
$\sigma$ small. The CRT error bound uses only $r_p\le p$. The
interval for $n$ has length at most $X$.

Take $0<\alpha<\min(\sigma,\epsilon/2)$ and $0<\beta<\alpha/4$,
to be chosen successively. Put $Y=X^\alpha$ and $z=X^\beta$.
Record each prime $C<p\le Y$ that divides some form, with that
form as label, and let $R$ be their product. Also keep the residue
of $n$ modulo $\prod_{p\le C}p$, at a bounded cost.

Among the integers in (3), the number with $R>X$ is
$O(\alpha X/(\ln X)^k)+o(X/(\ln X)^k)$. Indeed, for each prime
$p\le Y$ above $C$ and each label, apply (5) in the corresponding
progression of modulus $p$, excluding the $k$ tuple classes at every
other sieving prime. By Mertens' estimates the count is
$\ll X/(p(\ln X)^k)+O(X^{6/100})$. Multiply by $\ln p$, sum, and
divide by $\ln X$. The total error is negligible since $\alpha<1/8$.

For each external form, the number in (3) with no prime
$z<q\le Y^{1/4}$ dividing that form is
$O((\beta/\alpha)X/(\ln X)^k)+o(X/(\ln X)^k)$. Apply (5) with $Q=1$
and additionally exclude the external residue in this band. The
extra factor in the sieve product is
$$
 \prod_{z<q\le Y^{1/4}}\left(1-\frac1{q-k}\right)
 \ll\frac{\ln z}{\ln(Y^{1/4})}
$$
by Mertens' estimates. All implied constants here are independent of
the two exponents for sufficiently large $X$. Choose first $\alpha$,
then $\beta$, so the total loss over the fixed list is less than half
the lower bound in (3). Retain $R\le X$ and a prime in this band for
every external form. In particular those forms are composite.

Now take $0<\lambda<\min(\alpha/4,\beta/(2M))$. If (4) fails, choose
an external form $F_*$ with $u_{F_*}\ne0$, and remove one of its primes
$q$ in the band from the record. Write $R_0=R/q$ and let $f_F$ be the
product of $1-1/p$ over divisors $p\le Y$ of $F(n)$ still recorded,
including the small primes determined by the extra residue.
Put $s_F=1$ for the forms $A_s$ and $s_F=2$ for $B_s$.
Dividing the failed inequality by $N/2$ gives
$$
 \left|\sum_F u_F s_F f_F-
      \frac{u_{F_*}s_{F_*} f_{F_*}}q\right|
 \ll X^{-\epsilon/2}+X^\lambda(1/X+(\ln X)/Y).
 \tag{6}
$$
Indeed $F(n)/N=s_F+O(1/X)$ and there are $O(\ln X)$ prime divisors
above $Y$ for any one form. For each residual record, coefficient
vector and $F_*$, at most one $q$ works. Distinct choices give values
separated by at least $f_{F_*}Y^{-1/2}\gg Y^{-1/2}/\ln Y$ by
[Mertens' product bound](carry-density.md#2-an-exponential-sum-over-primes),
and the right side in (6) is little-oh of this quantity.

A completed record prescribes a residue modulo $R_0q\le X$, hence
at most $2X/(R_0q)$ integers. Summing without any absence conditions,
the number of failures is
$$
 \ll X^{1+M\lambda-\beta}
   \prod_{C<p\le Y}(1+M/p)
 \ll X^{1+M\lambda-\beta}(\ln X)^M
 =o(X/(\ln X)^k).
$$
This proves the claim. It uses one prime reinsertion as in
[four-columns.md §1](four-columns.md#1-almost-all-primes),
with the rough tuple providing the sieve normalization.

## 3. Eliminating both tails

Fix a retained $n$. Write $d_j=N+j-1$ for $j\in\mathcal T$.
Call a prime position $j$ bad if (1) fails at $P=N+j$ for
$0<c_0<\min(\lambda/4,\epsilon/8)$ in place of $c$.
At each bad position choose one combination of magnitude at most
$X^{1-\epsilon}$, and denote its two tail coefficients by $U_j,V'_j$.
They cannot both vanish. Otherwise (4) applies, or the only term
left is a nonzero multiple of $a_{N+j}=(N+j-1)/2$ since $L>w$.

If three positions are bad, take a minimally dependent subset
$\mathcal J$ of their vectors
$(2^j U_j,2^{2j}V'_j)$. Its size is two or three. There are nonzero
integers $\theta_j$ bounded by $O(X^{2c_0})$ giving a dependence,
by a nonzero coordinate in the two-vector case or the signed
two-row minors in the three-vector case. Here $2^{2D}$ is a fixed
constant. Multiply the chosen combinations by $\theta_j$ and add.
The two initial tails cancel by
$$
 \begin{split}
 t_{d_j}&=2^j t_{N-1}-
     \sum_{s<j}2^{j-1-s}a_{A_s},\\
 t_{2d_j}&=2^{2j}t_{2N-2}-
     \sum_{s<j}\left(2^{2(j-s)-1}a_{B_s}
           +2^{2(j-s)-2}\nu_s a_{A_s}\right),
 \end{split}
$$
where sums start at zero and $\nu_s=1$ for $A_s$ odd, $2$ otherwise,
since $\varphi(2A_s)=\nu_s\varphi(A_s)$.

Write $j'<j''$ for the last two elements of $\mathcal J$.
At $s=j'+w<j''$ both forms are external and only the last tail
expansion can contribute. If $V'_{j''}\ne0$ the coefficient of
$a_{B_s}$ is nonzero. Otherwise the coefficient of $a_{A_s}$ is
nonzero because $U_{j''}\ne0$. All coefficients are $O(X^{3c_0})$,
and the absolute value is $O(X^{1-\epsilon+2c_0})$. This contradicts
(4), so there are at most two bad primes.

At least $3r$ positions are prime. Deleting at most two bad primes
leaves a block of at least $r$ successive good primes, and there
are no other primes between them because all external $A_s$ are
composite. A given first prime occurs in at most $k$ translates.
This proves (1) with $c_0$.

For (2) take $c=c_0/2$. Throughout the rest of the proof we may use (1) with the original $c_0$, absorbing fixed factors in bounds of order $X^c$. A nonzero vector $y$ of height at most
$X^c$ gives
$$
 \sum_{i<h}y_i t_{d+i}
 =U t_d-\sum_{i=1}^{h-1}c_i a_{d+i},\qquad
 c_i=\sum_{s=i}^{h-1}2^{s-i}y_s,\qquad U=\sum_{i<h}2^i y_i .
$$
The coefficients are $O_w(X^c)$ and not all zero since the change is
unimodular. A kernel vector would make the absolute value at most
$2^{-d}\sum_i |y_i|t_{2d+i}\ll_w2^{-d}X^{1+c}$, contrary to (1).

The kernel lattice has dimension $l=h-1$ and Euclidean covolume
$D'=\|(V_i)_{i<h}\|_2/g_h\ll_w 2^d X/g_h$. Indeed append to a basis
of the lattice a vector pairing to one with the primitive normal
$(V_i)_{i<h}/g_h$. The resulting integer basis has volume one and
height $1/D'$ over the kernel. Its lattice points in the kernel
are separated by more than $T=X^c$. Hence there are $l$ independent
kernel vectors of length $O_w(D'/T^{l-1})$. To check this, translates
in the kernel span of a ball of radius $R$ contain on average
$\operatorname{vol}_l(B_R)/D'$ lattice points by integration over
a fundamental region. Disjointness of balls of radius $T/2$
gives $D'\gg_l T^l$. For $R=C_l D'/T^{l-1}$ with $C_l$ large,
the average exceeds $(1+2R/T)^{l-1}$, the packing bound if the
points lie in an affine hyperplane. Take independent differences
in a translate exceeding that bound. Finally an odd vector exists by
[three-columns.md §1](three-columns.md#1-the-matrix-with-odd-determinant).
Express it in this real basis of short vectors and subtract even
integer multiples of the vectors to reduce all coefficients to
$[-1,1]$. Parity is preserved, proving the upper bound for $H_h$.

For the minors, note that
$$
 \Delta=\det(m_1,m_2)=a_P^2-a_{P+1}a_{2P-1}\asymp X^2
 \tag{7}
$$
since $12\mid P+1$ gives $a_{P+1}\le(P+1)/6$, and
$a_{2P-1}\le P-1$. Let $\Lambda_h$ be the span over $\mathbb Z$ of
$m_1,\ldots,m_{h-1}$. The quotient by the span of the first two has
order $|\Delta|/\delta_h$, by the index formula in
[height-product.md §2](height-product.md#2-the-exact-index-for-every-width).
All sums $\sum_{i=3}^{h-1}e_i m_i$ with integers $0\le e_i\le X^c$
are distinct modulo this latter span. A collision gives a nontrivial
relation with the first two coefficients $O_w(X^c)$, by (7) and
Cramer's rule, contradicting (1) in the first row. Counting proves
the bound on $\delta_h$.

## 4. The factor determining odd heights under rationality

Suppose $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational, with reduced
denominator of odd part $b$. The following identities and comparison
apply to **every** sufficiently large prime $P\equiv11\pmod{12}$ at
fixed width $h\ge3$. Let
$$
 v=\binom{bt_d}{bt_{2d}},\qquad
 \widetilde\delta_h=\gcd\big(\delta_h,\det(v,m_i):1\le i<h\big),
 \qquad J_h=\widetilde\delta_h/g_h .
$$
Then $J_h$ is an odd integer and
$$
 \boxed{\displaystyle H_h\asymp_{b,h}\frac{2^d}{X}J_h}
 \quad(X<P\le2X).
 \tag{8}
$$
Set $M_h=\delta_h/\widetilde\delta_h$. This is the order of $v$
modulo $\Lambda_h$, and at width three it is the order $m$ of the
short direction in [height-product.md §4](height-product.md#4-the-short-relation-under-rationality).
There is an exact splitting into three positive integer factors
$$
 \frac{\delta_h}{\delta_{h+1}}
 =\frac{M_h}{M_{h+1}}\cdot\frac{g_h}{g_{h+1}}\cdot
   \frac{J_h}{J_{h+1}} .
 \tag{9}
$$

To see this, let $u_i=bt_{d+i}$ and $v_i=bt_{2d+i}$. Since
$2^{m-1}S-t_m$ is an integer of parity $a_m$ for $m$ sufficiently
large, $u_i,v_i$ are integers, $\gcd(b,u_0)=1$ and $u_i\equiv
a_{d+i}\pmod2$. The lattice $\mathcal L_h$ of the columns
$(u_i,v_i)^{\mathsf T}$, $0\le i<h$, is generated by $v$ and
$b m_i$ for $1\le i<h$, by the tail recurrence. Its index is
$$
 b\gcd\big(b\delta_h,\det(v,m_i):1\le i<h\big)
 = b\widetilde\delta_h .
$$
Indeed the gcd of the determinants with $v$ divides
$u_0\det(m_i,m_j)$ for each $i,j$, by expansion, and hence divides
$u_0\delta_h$. Coprimality with $b$ of $u_0$ gives the equality.

The unimodular map $(s,t)\mapsto(s,2^d s-t)$ sends $\mathcal L_h$
to a lattice whose second coordinates form $b g_h\mathbb Z$.
Its intersection with the horizontal axis therefore has positive
step $J_h$, by the index just computed. Thus $g_h\mid
\widetilde\delta_h$ and $J_h$ is odd since $\delta_h\mid\Delta$
is odd. Equivalently,
$$
 \mathcal L_h\cap\mathbb Z(1,2^d)=J_h\mathbb Z(1,2^d).
$$
This proves $J_{h+1}\mid J_h$. Adjoining $v$ to $\Lambda_h$
gives index $\widetilde\delta_h$ in $\mathbb Z^2$, proving the
order formula for $M_h$ and $M_{h+1}\mid M_h$. At width three
the projected point $m(b,b2^{d-1}S)$ is attainable exactly when
$m v\in\Lambda_3$, since the lift requires $(A,B)^{\mathsf T}=m v$.
Together these facts give (9).

An odd pairing has $\sum_i y_i u_i$ odd, so its output in
$\mathcal L_h$ is a nonzero multiple of $J_h(1,2^d)$. The bound
$|v_i|\ll_{b,h}X$ gives the lower half of (8). Conversely lift
$J_h(1,2^d)$ using $v,bm_1,\ldots,bm_{h-1}$. Reduce all coefficients
except those of $bm_1,bm_2$ modulo $b^2|\Delta|$ by adjusting those
two, possible by the adjugate formula. The reduced terms contribute
$O_{b,h}(X^3)$ in each coordinate. Inverting $(bm_1,bm_2)$ using (7)
bounds the two other coefficients by
$O_{b,h}(2^d J_h/X+X^2)$. The change back to the original columns
has bounded coefficients by the tail recurrence. This yields an odd
pairing at the asserted height, proving (8).

At the runs of the theorem, (1) also gives
$$
 \widetilde\delta_h\ll_{b,h} X^{2-c(h-2)},\qquad
 J_h\ll_{b,h} X^{2-c(h-2)}/g_h .
 \tag{10}
$$
Indeed include $v$ as one more column in the distinct-sums proof
after (7). The first coordinate of $v$ is $bt_d$, so (1) still
rules out a collision. In particular $g_3\ll_b X^{2-c}$ and
$M_3\gg_b X^c$. The splitting (9) leaves open which factor absorbs
the drop in $\delta_3/\delta_4$. A polynomial gain in (10) remains
compatible with the exponential size of the odd height under
rationality.
