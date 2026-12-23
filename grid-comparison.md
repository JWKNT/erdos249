# A rational comparison at frequencies just below the forced grid

Let
$$
 S=\sum_{j\ge1}2^{-j}\varphi(j),\qquad
 T_n=\sum_{j\ge1}2^{-j}\varphi(n+j),\qquad
 A_n=\sum_{j=1}^n2^{n-j}\varphi(j),\qquad e(x)=e^{2\pi i x}.
$$
Use the [common power of two](prime-collisions.md#1-a-common-divisor-on-a-short-block)
$$
    L=\ln\ln X,\qquad
    k(X)=\lfloor2L-20\sqrt{2L\ln L}\rfloor,\qquad G=2^{k(X)}.
$$
If $S$ is rational with odd denominator part $q$, then
$qT_n\equiv-qA_n\pmod G$ for $X\le n\le 2X$ and all large $X$.
In particular $qT_n$ is on the grid $G\mathbb Z$ for almost
all these $n$. The corresponding frequency of $T_n/X$ is $qX/G$,
far beyond the [band estimates](bands.md).

Here is an obstruction to propagating this observation into
the lower bands solely by the carry recurrence, the low residues
and bounded Fourier tests. It works even up to normalized frequencies
$o(X/G)$ and allows an arbitrary fixed set of prime laws. It
does not apply to proofs requiring full multiplicativity or
other unstable information about the coefficients.

The [infinite-prime extension](grid-infinite.md) allows all
identities at primes in any fixed set with counting function
$o(\ln X)$.

## 1. Simultaneous data in a single rational comparison

Fix $0<\epsilon<1/4$, positive integers $B,w,P$ and any positive
odd $q$. There is **one** positive integer function $f$ with
the following properties, writing $T_n^f,A_n^f,S_f$ for the
same sums with $f$ in place of $\varphi$.

* The odd part of the reduced denominator of $S_f$ is $q$.
  Also $\varphi(n)\le f(n)\le n$ and $f(n)\equiv\varphi(n)\bmod 4$
  everywhere. There is equality with $\varphi$ through $B$ and
  at every integer with at most $w$ distinct prime factors.
* For every prime $p\le P$ and every $n$,
  $f(pn)=(p-1+\mathbf1_{p\mid n})f(n)$.
* At all but $O(X^\epsilon)$ positions in $[X/2,4X]$ we have
  simultaneously
  $$
     f(n)\equiv\varphi(n),\qquad A_n^f\equiv A_n,\qquad
                        q T_n^f\equiv -q A_n\pmod G.           \tag{1}
  $$
  In particular $G\mid qT_n^f$ at almost all positions.
* For every fixed $0<\rho<1$,
  $$
    \frac1X\sum_{X/2\le n\le4X}
       (|f(n)-\varphi(n)|^\rho+|T_n^f-T_n|^\rho)
                       \ll_\rho G^\rho .                      \tag{2}
  $$
  Constants may also depend on the initial fixed parameters.

Thus this example preserves the prescribed low bits even at
nearly all the rare prime centers. Its tails are close to the
actual tails at the scale of the grid itself.

### Construction

Use the [smooth-factor construction](comparison.md)
with a growing digit unit. Call an integer smooth if all its
prime factors are $\le P$. Let $R$ be the product of $w+1$
distinct primes $>P$, and $W=R\prod_{p\le P}p$. Use the arithmetic
progression $r_i\equiv R\bmod W$ of all integers above a large
threshold $B'>B$ in increasing order. Each is coprime to all
smooth integers. Set
$$
    g(r)=2^{k(r^{4/\epsilon})},\qquad
    u_i=g(r_i)\sum_{s\ \mathrm{smooth}}\varphi(s)2^{-s r_i}.
$$
The threshold is taken large enough that $k$ is increasing
in the weak sense and $g(r)$ is divisible by four. We have
$g(r_i)2^{-r_i}\le u_i\le 2g(r_i)2^{-r_i}$ by comparison with
$\sum_{s\ge1}s2^{-s r_i}$. In particular $u_{i-1}/u_i\le2^{W+1}$.

Take a rational $D$ with odd denominator part $q$ in
$(S,S+u_1)$, possible by using numerators $1\bmod q$ over
denominators $2^a q$ with $a$ arbitrarily large. Start with
$z_0=D-S$, and put
$$
              c_i=\lfloor z_{i-1}/u_i\rfloor,\qquad
              z_i=z_{i-1}-c_i u_i .
$$
Since $0\le z_i<u_i\to0$, the digits $0\le c_i\le2^{W+1}$
satisfy $\sum c_i u_i=D-S$. Define
$$
     f(s r_i)=\varphi(s r_i)+c_i g(r_i)\varphi(s)
                       \qquad(s\ \mathrm{smooth})
$$
and take $f=\varphi$ otherwise. Unique factorization makes
the sets of indices disjoint and gives all the prime laws
in the statement. Since $g(r)=r^{o(1)}$ and
$r_i-\varphi(r_i)\ge r_i/R$, choosing $B'$ large guarantees
$f(s r_i)\le s r_i$. Every altered argument has at least
$w+1$ distinct prime divisors. The digit identity gives $S_f=D$.

Call the factor remaining after dividing by the largest smooth
divisor the rough part. For every $n\in[X/3,5X]$ with rough
part at least $X^{\epsilon/3}$
we have $f(n)\equiv\varphi(n)\bmod G$. Indeed
$r^{4/\epsilon}\ge X^{4/3}$ for such rough parts $r$. Smaller
rough parts account for $O(X^{\epsilon/3}(1+\ln X)^{\pi(P)})$
indices by listing their smooth multipliers. Discard these
exceptions and their next $k(X)$ successors. On the rest of
$[X/2,4X]$ the last $k(X)$ terms determine the prefix modulo $G$,
and $q2^n S_f$ is an integer divisible by $G$. This proves (1).

For $r\le5X$, $g(r)\ll_\epsilon G$ by the formula for $k$.
Consequently
$$
 \sum_{n\le5X}|f(n)-\varphi(n)|^\rho
     \ll_\rho XG^\rho\sum_{s\ \mathrm{smooth}}s^{\rho-1}
     \ll_\rho XG^\rho
$$
since the last sum is a finite product of convergent geometric
series. Apply subadditivity of the $\rho$ power to the tail,
summing the last estimate with weights $2^{-j\rho}$ for
$1\le j\le X$. Beyond $X$ use $f(n+j)\le n+j$. This proves (2).

## 2. What linked shifts and twists see

Let $n$ be uniform on $[X,2X)$ and use any $J$ shifts $h_i$
with $n+h_i\in[X/2,4X]$ throughout. Allow arbitrary integer
multipliers $a_i(n)$, arbitrary complex weights $|b(n)|\le1$
and real modulations $|\xi_i(n)|\le t_i$. For $0<\rho<1$
we have
$$
\begin{aligned}
 &\left|\mathbb E_n b(n)
   e\left(\sum_{i=1}^J
     \left(\frac{a_i(n)}G+\frac{\xi_i(n)}X\right) qT^f_{n+h_i}
             \right)\right.\\
 &\qquad\left. -\mathbb E_n b(n)
   e\left(\sum_{i=1}^J
     \left(-\frac{a_i(n)}G qA_{n+h_i}
           +\frac{\xi_i(n)}X qT_{n+h_i}\right)
             \right)\right|\\
 &\hspace{3cm}\ll_{\rho}
           J X^{-1+\epsilon}
                  +\sum_{i=1}^J (t_i G/X)^\rho.               \tag{3}
\end{aligned}
$$
Indeed (1) handles the grid characters outside the union of
the exceptional translates. The remaining error follows from
$|e(u)-e(v)|\ll_\rho|u-v|^\rho$ and (2). One may freely insert
analogous low modulations of $f(n+h_i)$ and characters of its
residue modulo $G$, replacing them by $\varphi(n+h_i)$ on the
second side at the same cost. Any bounded function of the
listed low coefficient and prefix labels agrees off the
exceptional translates, even if it is used to choose all the
multipliers.

For fixed $J$ and $\max t_i=o(X/G)$ the error tends to zero.
For $J=X^{o(1)}$ and $\max t_i\le X^{1-\delta}$ with fixed
$\delta>0$ it is a negative power of $X$. Under rationality
of the original $S$ with the same odd denominator part, the
second phase in (3) is exactly its own first phase, with
$T^f$ replaced by $T$. Thus even after connecting many shifts,
the low-frequency data with the prescribed grid identifications
are consistent up to the displayed error with one genuine
rational sequence. The conclusion concerns approximations at
the stated accuracy.

The same estimates with $a_i=0$ hold for any fixed affine
forms $d_i n+h_i$, $d_i\ne0$, taking values in the same interval,
since each input is counted at most once. For the grid terms
the same injectivity transfers the exceptional-set estimate.
The modulations may include an arbitrary linear or nonlinear
twist through $b(n)$.

### Progressions, including powers of two

For a residue class $n\equiv a\bmod d$, $d\le X^{1/2}$, sample
the $\asymp X/d$ points of the class in $[X,2X)$. Write $d_s$
for the largest smooth divisor of $d$. For $0<\rho<1/2$ the
right side in (3) can be replaced by
$$
      J d X^{-1+\epsilon}
             +\sum_{i=1}^J(t_i d_s G/X)^\rho .                 \tag{4}
$$
Indeed at a fixed shift the fraction of sampled points divisible
by a smooth $s\le5X$ is $O((s,d)/s+d/X)$. In the moment
estimate the contribution from the second term, after removing
$G^\rho$, is $O(dX^{\rho-1}(1+\ln X)^{\pi(P)})=o(1)$.
For the first term,
$$
   \sum_{s\ \mathrm{smooth}} s^{\rho-1}(s,d)
           \ll_{\rho,P} d_s^\rho
$$
by splitting each geometric series at $v_p(d)$. This proves
(4), again using subadditivity for the tails. In particular $d_s=1$ when
every prime divisor of $d$ exceeds $P$.

In particular the estimates of the
[tail Fourier theorem](carry-density.md#1-precise-statements)
on its full progression range, for $T_n/X$ and for $T_n/n$,
hold unchanged with $f$ in place of $\varphi$. Apply (4)
with one frequency $t\le\exp(C\sqrt{\ln X})$ and $a_1=0$.
The negative power of $X$ in the error is smaller than $t^{-A}$
for every fixed $A$. The
[band estimate (1)](bands.md#1-statements) for the
tail also transfers, since for $2l\le\tfrac12\log_2 X$ the
sum of all errors is a negative power of $X$, and for larger
$l$ the asserted bound follows trivially. For the negative
prefix this last conclusion follows directly by the same Gram
argument as there, since only short sums of the coefficients
occur in the inner products and (2) applies to each shift.

## 3. Exact local windows on a density-one set

Here is an alternative strengthening when there is some flexibility
in the frequency. Given **any** nonnegative integer lengths
$H(X)=o(\ln X)$, a variant of the construction keeps all the
conclusions of Section 1 except that in (2) the bound becomes
$X^{o(1)}$. Moreover, for all but $o(X)$ positions
$n\in[X/2,4X]$, simultaneously
$$
       f(n+j)=\varphi(n+j)\qquad(|j|\le H(X)).                \tag{5}
$$
Thus one can also use the exact values in arbitrarily prescribed
sublogarithmic windows in the comparison of Fourier tests. In
(3) and (4) replace the factor $G$ in the modulation error by
$X^{o(1)}$. In particular every conclusion above concerning
$t\le\exp(C\sqrt{\ln X})$ still holds. The exceptional set
in (5) is for ordinary integer sampling.

To see this, for large $x$ let
$$
   h(x)=\sup_{y\ge x^{1/3}}\frac{H(y)+1}{\ln y}.
$$
This tends to zero. In the progression of Section 1 use a
subsequence with gaps
$$
     r_{i+1}-r_i
        =W\left\lceil (\ln r_i)\sqrt{h(r_i)}\right\rceil .
$$
These gaps are $o(\ln r_i)$ and the bound for $c_i$ becomes
$r_i^{o(1)}$. This still leaves $f\le n$ by increasing the
initial threshold, and it gives the stated change in (2).
The low congruences are unaffected.

In $[X/3,5X]$ the arguments whose rough part is below
$\sqrt X$ account for $O(\sqrt X(1+\ln X)^{\pi(P)})$
indices. Above $\sqrt X$ the gaps between consecutive selected
rough parts in this interval of sizes $[\sqrt X,5X]$ are
at least $(\ln X)\sqrt{h(5X)}/2=:D_X$, and
$D_X/(1+H(X))\to\infty$ since $h(5X)\ge(H(X)+1)/\ln X$.
Summing over smooth $s\le5X$ there are at most
$$
    \sum_{s\ \mathrm{smooth},\ s\le5X}
               O\left(1+\frac{X}{sD_X}\right)
           \ll_P (1+\ln X)^{\pi(P)}+X/D_X
$$
indices of the form $s r_i$ in this second category. Each altered
index excludes at most $2H(X)+1$ windows. This proves (5).

Neither construction keeps all prime laws. In particular, a proof
relating the high-frequency tail to the actual coefficient values
on a logarithmic window would still have access to information
that the density-one comparison leaves out.

### Preserving longer residue records at the same time

The variant in Section 3 can preserve any prescribed
$k_1(X)=o(\ln X)$ low bits in (1), and simultaneously any
increasing integer modulus $d(X)$ with $d(X)\mid d(Y)$ for
$Y\ge X$ and $\ln d(X)=o(\ln X)$ **on the coefficients**.
Indeed take $k_1$ nondecreasing and at least $k$, by passing
to a running maximum if needed. Replace the digit unit by
$$
       g(r)=2^{k_1(r^{4/\epsilon})}d(r^{4/\epsilon}).
$$
It is nondecreasing and $r^{o(1)}$, so every bound in Section 3
still holds. The argument for (1) now discards $k_1(X)$
successors of each exceptional index. For instance
$d(X)=\prod_{p\le L^2}p^{\lfloor L^2\rfloor}$ includes the
entire common divisor from the
[repeated-tail estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
for large $X$. The changes to early coefficients can affect
the prefix modulo the odd part of $d(X)$. Across stretches
with no exceptional index the difference of the two prefixes
follows exact doubling modulo $d(X)$.

In particular, both the sparse modifications and the low
residues work simultaneously in this version. They leave
the carry recurrence, the fixed prime laws, short sublogarithmic
windows at almost all starts, and the actual low-frequency
Fourier averages up to $X^{1-\delta}$ with any fixed $\delta>0$
mutually compatible with rationality at the accuracy of (3)
with its stated replacement for $G$.
