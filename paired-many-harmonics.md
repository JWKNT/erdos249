# Simultaneous Fourier estimates for the actual alternating sums

Use $A=A_M$, $E=E_M$, $I$ from [the alternating test](paired-alternating.md#1-statement).
These are the original length-$m$ lists on the strict pair. Put
$$
 e(x)=\exp(2\pi i x),\quad B=\ln m,\quad \sigma=(mB)^{-1/2},
 \qquad \mu_A(k)=\frac1{|I|}\sum_{t\in I}e(k A(t)).
$$
Keep any allowed gap. The results hold for all but a proportion $o(1)$
of pairs consisting of an allowed auxiliary prime and an even length
$M\in[N,2N]$. They are unconditional.

**Theorem.** Set $K_0=m/B^4$ and $\Delta=1/\sigma$. For every set
$\mathcal K$ of $K$ positive integers at most $K_0$ at mutual distances
at least $\Delta$,
$$
             \frac1K\sum_{k\in\mathcal K}|\mu_A(k)|
                \le \frac{\ln 2+o(1)}{\ln K}
                \qquad (K\longrightarrow\infty).                  \tag{1}
$$
The estimate is simultaneous in the choice of the set. In particular,
for each fixed $\epsilon>0$ all frequencies in $[1,K_0]$ with bias
at least $\epsilon$ lie in $O_\epsilon(1)$ intervals of length
$2\Delta$. Take a maximal separated subset and apply (1). More
quantitatively, for $0<c<1/2$ and $a>(\ln 2)/c$, all but
$O(m^c\Delta)$ frequencies in that range have bias at most $a/B$.
Indeed a separated subset of size $\lceil m^c\rceil$ among the
exceptions would violate (1). For example, choosing $c=1/4$
bounds the bias by $3/\ln m$ outside $m^{3/4+o(1)}$ exceptions.

This estimates a family of exponential sums of the **integer labels**,
even when their frequencies have no common doubling sequence. The
frequency one remains uncontrolled. Rationality would allow the
cancellation proved here. In Section 5 we show why the constant in
(1) is optimal if the initial point of the doubling orbit is free.

## 1. A growing block of omitted sums

Put $T=\lceil B^2\rceil$, $R=P^2/2$ with $P=m/10$.
In averaging over $t$ we can omit the final $T$ positions of $I$.
Partition the resulting interval into pieces of lengths comparable
to $X^{.9}$. Write $t_0$ for a representative of each piece.
Use the notation of [the prime model](paired-concentration.md#3-prime-bands-for-short-sums)
with $3H$ written explicitly to avoid a conflict with $T$. Thus
$$
 \begin{aligned}
 b_p(z)&=\sum_{r=N}^{N+M-1}(-1)^r
       (\mathbf1_{p\mid z+3H+6Hr}-\mathbf1_{p\mid z+6Hr}),\\
 f_{\delta,h}&=\frac{t_0+\delta G}{2^m}F_P(t+m+h+\delta G),\\
 Y_j(t)&=-\sum_{P<p\le R}\frac1p
   \sum_{h=j+1}^{2T}2^{j-h}
   \sum_{\delta=0,1}(-1)^{1-\delta}f_{\delta,h}b_p(t+m+h+\delta G)
                         \quad(0\le j<T).
 \end{aligned}                                                     \tag{2}
$$
The prime functions have mean zero and absolute value at most two.
Uniformly for $j<T$,
$$
                   \|E(t+j)-Y_j(t)\|_2\ll 1/(m\sqrt B).            \tag{3}
$$
In fact [the divisor truncation (4)](paired-alternating.md#1-statement)
has this error at $R$, and only primes occur. As in the prime model,
partial summation removes the changes in the linear factors at cost
$O((X^{.9}+NH+m)/X)$ since $\sum_{P<p\le R}p^{-1}\ll1$.
Removing the factor at $p_*$ costs $O(1/p_*)$, and the model
slots past $2T$ cost $O(2^{-T})$. These additional errors are smaller
than the bound in (3).

## 2. Keeping coincident residues

Work on one piece and one residue class modulo $\Pi$. Sample $t\bmod p$
independently and uniformly over the primes in (2), keeping the $f$'s
fixed. For $z\in\mathbb R^T$ put
$$
       g_h=\sum_{0\le j<\min(h,T)}2^{j-h}z_j
                \qquad(1\le h\le 2T).
$$
Each prime sees the coefficients $f_{0,h}g_h,-f_{1,h}g_h$ at the
respective shifts $h,G+h$, with a common $1/p$.

Take the primes $100m<p\le200m$ not dividing $G$. They have total
weight $\sum p^{-2}\asymp\sigma^2$ by the prime number theorem and
$\ln G\le m$. Group them by the unique integer $d$ with $|d|<2T$
and $G\equiv d\bmod p$, if there is one. It is nonzero. There is
also one group with no such integer. Write $w_d$ for the sum of
$p^{-2}$ in each group, using $d=\infty$ for the last. Discard groups
with $w_d<\sigma^2/B^4$. The retained groups still have total weight
$\asymp \sigma^2$.

Within a group combine the coefficients at equal residues. For $d>0$
the coefficient at $h$ for $1\le h\le T$ is
$$
           L_{d,h}=f_{0,h}g_h-f_{1,h-d}g_{h-d}
$$
where the second term is omitted for $h-d\le0$ or $d=\infty$.
For $d<0$ take the negative of the coefficient at $G+h$,
$$
           L_{d,h}=f_{1,h}g_h-f_{0,h+d}g_{h+d}.
$$
Thus $L_{d,h}$ is affine in $z_{h-1}$ with slope at least
$a_h/2$ where $a_h=\min_\delta f_{\delta,h}$, and otherwise depends
only on earlier coordinates. This order is useful even when different
primes produce many different coincidences.

For typical parameters, the independent variance satisfies
$$
       \operatorname{Var}(z\cdot Y)\gg
                 \sum_{d\ {\rm retained}} w_d\sum_{h=1}^T L_{d,h}^2.
                                                                    \tag{4}
$$
To verify this, for each retained group form the matrix of
$p^{-2}$-weighted correlations of the translates of $b_p$ at **distinct**
residues after combination. The list of coincidences is identical
throughout a group. The proof of
[the short-band estimates (6)](paired-concentration.md#3-prime-bands-for-short-sums)
applies to these groups. More explicitly, the diagonal divided by $w_d$
has mean bounded below by a positive constant over $M$ and variance
$O(1/(m^2w_d)+m^2/N)$. Indeed a fixed positive proportion of even
residues of $M$ give disjoint nonempty supports of sizes at least $p/4$
in the two progressions after reducing $M$ modulo $2p$. For the
off-diagonal entries the two shifts differ modulo every prime in the
group. With $M$ fixed, sample $p_*$ first over integers in
$[m^3,2m^3]$, setting a prime term to zero at multiples of $p$.
Over units modulo $p$ the shift difference divided by $3H$ is
uniform on the nonzero residues. The correlation therefore averages
to $O(1/p)$ by the zero mean of $b_p$. For distinct $p,q$ the joint
residue distribution has total variation error $O(pq/m^3)$.
Thus the off-diagonal second moment after division by $w_d$ is
$O(1/(m^2w_d)+1/m)$. Restricting to allowed primes $p_*$ costs a
factor $O(B)$.

Since $1/(m^2w_d)\le B^5/m$, Chebyshev's inequality and a union bound
over $O(T^3)$ entries show that all normalized diagonals are bounded
below and all normalized off-diagonals are at most $B^{-6}$ in
absolute value, with probability $1-o(1)$. Each matrix has at most
$4T$ rows. Diagonal dominance gives (4) by retaining just the displayed
coefficients from each group. Other primes add nonnegative variance.

## 3. Characteristic functions

Let $\mathbb E_*$ denote the actual mean over one piece and one residue
class modulo $\Pi$. With $\omega_d=w_d/\sum_{d'}w_{d'}$ on the retained
groups, uniformly for $|z_j|\le 2K_0$,
$$
 |\mathbb E_* e(z\cdot Y)|
 \le \sum_d\omega_d\exp\left(-c\sigma^2\sum_{h=1}^T L_{d,h}^2\right)
                                  +\exp(-c' m/B^2).              \tag{5}
$$
Indeed each centered prime summand in the independent model is
$O(TK_0/p)=o(1)$. Squaring its characteristic function in modulus
and comparing two independent copies bounds the product by
$\exp(-c_0\operatorname{Var}(z\cdot Y))$ since $1-\cos u\gg u^2$
near zero. Apply (4) and convexity of the exponential.

For the passage to the actual mean, use Taylor comparison through
the least even degree $s\ge m/B^2$. Each monomial through degree $s$
in the linear form $2\pi z\cdot Y$ uses a product of distinct prime
moduli at most $R^s$. The sum of the absolute coefficient bounds
through this degree is at most $m^{O(s)}$, by (2). The Chinese
remainder theorem gives an overall error at most
$m^{O(s)}\Pi X^{-.9}=X^{-.7+o(1)}$ or smaller. The sum of squared
prime bounds is $O(T^2K_0^2\sigma^2)=O(m/B^5)$. By the exponential
moment inequality for bounded independent centered variables,
the absolute moment of order $s$ is at most
$(C\sqrt{s m/B^5})^s$. The comparison at the even degree $s$ transfers
the moment estimate. Dividing by $s!$ bounds the Taylor remainder
after degree $s-1$ in both models by $O(\exp(-c'm/B^2))$, proving (5).

## 4. Joint optimization over the unknown phase

Choose $|u_k|=1$ so that
$$
 F(x)=K^{-1}\sum_{k\in\mathcal K}\operatorname{Re}(u_ke(kx))
 \quad\text{satisfies}\quad
 \mathbb E_{t\in I}F(A(t))=K^{-1}\sum_{k\in\mathcal K}|\mu_A(k)|.
$$
By [the exact phase relation](paired-concentration.md#1-a-doubling-orbit-and-a-moving-center),
$A(t+j)\equiv E(t+j)+2^j\beta(t)\pmod1$. Averaging over the $T$
translations, applying (3) and $|F'|\le2\pi K_0$, then optimizing,
gives
$$
 \mathbb E_{t\in I}F(A(t))\le
 \mathbb E_t\max_{x\in\mathbb R/\mathbb Z}
       T^{-1}\sum_{j<T}F(Y_j(t)+2^j x)
                    +O(T/X+B^{-9/2}).
$$
A grid of $J=\lceil m^2 2^T\rceil$ equally spaced points suffices
at additional cost $O(1/m)$.

Take $\lambda=\ln K-2\ln\ln K$ for $K$ sufficiently large.
The polynomial
$$
         Q(x)=1+\lambda F(x)+(e^\lambda-1-\lambda)F(x)^2
$$
majorizes $\exp(\lambda F(x))$ since $|F|\le1$. Its Fourier
coefficients are supported in $[-2K_0,2K_0]$ and have total
absolute sum at most $e^\lambda$. After subtracting the constant
polynomial one, the coefficient mass on **every** interval of
length $\Delta$ is $O(e^\lambda/K)$. For $F$ this follows from
spacing, counting both signs, and for $F^2$ fix the first frequency
and sum over choices of the second.

Apply (5) to the expanded product of the $T$ translates of $Q$.
The last error in (5) costs at most $e^{\lambda T-c'm/B^2}=o(1)$.
For a fixed retained group sum over the Fourier indices
$z_{T-1},\ldots,z_0$ successively. With earlier coordinates fixed,
$$
 \sum_{z_{h-1}}|\widehat Q(z_{h-1})|
                    \exp(-c\sigma^2 L_{d,h}^2)
       \le 1+C\frac{e^\lambda}K(1+a_h^{-1}).
$$
Indeed the constant polynomial contributes at most one. Partition the
line into intervals of length $\Delta$ around the root of the affine
form and use $\sigma\Delta=1$ and the slope bound. The sum of the
Gaussian suprema over these intervals is $O(1+a_h^{-1})$. All earlier
forms are independent of this index. Thus for every grid point $x$,
$$
 \mathbb E_*\exp\left(\lambda\sum_{j<T}F(Y_j(t)+2^jx)\right)
 \le \exp\left(C\frac{e^\lambda}K\sum_{h=1}^T(1+a_h^{-1})\right)+o(1).
$$
Bound the exponential of the maximum by the sum over the grid and
apply Jensen's inequality on each piece and class. Only **after taking
the logarithm** average over the pieces and classes. The average of
each $a_h^{-1}$ is bounded because $(t_0+\delta G)/2^m\gg1$ and
the average of $F_P^{-1}$ over the classes equals
$\prod_{p\le P}(1+1/(p(p-1)))\ll1$, up to negligible rounding.
This bounds the mean of the grid maximum of the normalized sum by
$$
 \frac1\lambda\left(\frac{\ln J}{T}+O(e^\lambda/K)+o(1)\right).
$$
Now $\ln J/T=\ln2+O(1/B)$ and $e^\lambda/K=o(1)$, proving (1).

## 5. What can be attained by a free orbit

Replace $A(t)$ modulo one by $E(t)+2^{t-\min I}\alpha$ with arbitrary
$\alpha$. All preceding bounds still hold. For frequencies
$\mathcal K=\{a,2a,\ldots,Ka\}$ with integer $a\ge\Delta$ and
$Ka\le K_0$, we show that some $\alpha$ attains the leading constant
of (1).

Take $d=\lceil\log_2 K+3\log_2\ln K\rceil$. Prescribe successive
$d$-digit binary blocks of $a\alpha$ modulo one to ensure
$\|a(E(t)+2^{t-\min I}\alpha)\|\le2^{-d}$ whenever $d\mid t-\min I$.
This works by specifying the first $d$ digits of $-aE(t)$ modulo one
on disjoint blocks, with arbitrary continuation. The polynomial
$$
      \frac{2}{K(K+1)}\sum_{\ell=1}^K
          (K+1-\ell)\cos(2\pi\ell x)
       =\frac{|\sum_{j=0}^K e(jx)|^2}{K(K+1)}-\frac1K
$$
is at least $1-o(1)$ at these points $x=a(E(t)+2^{t-\min I}\alpha)$
and at least $-1/K$ everywhere. Thus if $S_j$ is the sum of the
first $j$ absolute biases for this orbit,
$$
 \frac{2}{K(K+1)}\sum_{j=1}^K S_j\ge\frac{\ln2-o(1)}{\ln K}.
$$
The upper bound (1) gives $S_j\le(\ln2+o(1))j/\ln K$ uniformly
for $K/\ln K\le j\le K$. Smaller $j$ contribute $O(1/\ln^2 K)$
by $S_j\le j$. If $S_K$ falls short of $K\ln2/\ln K$ by a fixed
positive fraction along a subsequence, the bound $S_j\le S_K$ on
the last fixed positive fraction of terms contradicts the display.
This proves sharpness for a free orbit. The choice of $\alpha$ here
has no asserted connection to the original totient series.
