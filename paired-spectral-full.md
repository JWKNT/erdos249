# Superpolynomial class discrepancy on the full interval

The [spectral growth theorem](paired-spectral-growth.md#1-result-and-parameters)
holds with $N'=N$ for a set of integer scales $X$ of natural density one.
In fact, put $X_0=2^{m-1}$, $B=\ln m$ and $D_0=\lfloor10^{-5}m/B\rfloor$.
Among the scales $X_0\le X<2X_0$ all but $O(X_0 e^{-D_0})$ have
this property simultaneously for all allowed gaps and steps.
Thus for each such scale and each allowed gap and step there are an
allowed $t$, a $P$-smooth modulus $q=X^{.7+o(1)}\le X^{.7}$ and two
equal-size classes $c,c'$ in $[N,2N)$ for which
$$
 \left|\sum_{\substack{N\le r<2N\\ r\equiv c\bmod q}} A_t(r)
       -\sum_{\substack{N\le r<2N\\ r\equiv c'\bmod q}} A_t(r)\right|
                     \ge m^{m^\delta/5},\qquad \delta=10^{-8}.
$$
This unconditional lower bound on the actual first harmonic remains
within the [upper bound under rationality](paired-smooth-means.md#1-bounds).

## 1. Smaller prime bands

Keep the notation of the spectral growth theorem, including
$A=\lceil m^\delta\rceil$, $J=10^5A$ and $D=m^J$.
Change the two bands defining $\mathcal U,\mathcal V$ to $[y,2y]$
and $[3y,4y]$, respectively, with $y=10^{-6}m/B$.
Again let $S_0$ be the product of all primes in the two bands.
By the prime number theorem $\ln S_0=(2+o(1))y=(.2+o(1))D_0$.
Each band contains $\gg m/B^2$ primes. Taking all products of $J$
distinct primes in a band gives
$$
 \min(|\mathcal U|,|\mathcal V|)
         \ge (c_1 m/(B^2J))^J=D m^{-(\delta+o(1))J}
$$
with $c_1>0$ absolute. Every product lies between $y^J$ and $D$,
so $d=2uv\ge2y^{2J}\gg D^{3/2}$ for $u\in\mathcal U,v\in\mathcal V$.
These are precisely the size estimates used in the
[frequency argument](paired-spectral-growth.md#3-concentration-near-rational-frequencies).

## 2. Aligning the endpoint

Adapt the [density-one construction for neighboring classes](paired-class-lower.md#7-the-full-interval-on-a-set-of-density-one)
to target an odd multiple of $S_0$. Put $k_0=30D_0$ and take the
largest power of two
$$
                    Q\le X_0^{.7}/(2D^2 m^{k_0}).
$$
Choose $2k_0$ distinct primes in $(P/2,P]$ and pair them.
There are enough by the prime number theorem, and these primes are
outside the two bands of Section 1 for large $m$.
For each binary word of length $k_0$ let $b$ be the product formed by
choosing the indicated prime from each pair. Retain a family
$\mathcal B$ of at least $e^{3D_0}$ products with distinct words differing
in at least $k_0/4$ positions. This follows by greedy choice, discarding
at most $3^{k_0/4}(4/3)^{k_0}$ words per choice by the binomial theorem.
For every candidate $q_0=Qb$ we have
$$
       X_0^{.7}/(4D^2 20^{k_0})\le q_0\le X_0^{.7}/(2D^2),
$$
so $q_0=X^{.7+o(1)}$ uniformly and $q_0$ is $P$-smooth.

Put $w=\lfloor N/Q\rfloor$. First give $w$ the uniform distribution
over the interval of integers between its extreme values on the block.
The length $T_0$ of this interval satisfies $T_0\asymp X_0^{.8}/Q\gg X_0^{.1}$.
Consider the events
$$
          E_b=\{w\bmod (2S_0 b)\in [S_0 b,S_0 b+b/4)\},
                         \qquad b\in\mathcal B ,
$$
using least nonnegative residues. Uniformly for $b\ne b'$,
$$
 \Pr(E_b)=\frac{1+O(e^{-2D_0})}{8S_0},\qquad
 \Pr(E_b\cap E_{b'})=\frac{1+O(e^{-2D_0})}{64S_0^2}.
$$
Indeed the two moduli have greatest common divisor
$g=2S_0\gcd(b,b')$ with
$$
              \frac{g}{\min(b,b')}\le 2S_0(20/m)^{k_0/4}
                                    \ll e^{-2D_0}.
$$
The counts in each window per residue modulo $g$ have relative error
$O(e^{-2D_0})$. By the Chinese remainder theorem the number of compatible
pairs is therefore $(1+O(e^{-2D_0}))bb'/(16g)$, each giving one residue
in the common period $(2S_0)^2bb'/g$. The period is at most
$2S_0m^{2k_0}=X_0^{.0006/\ln 2+o(1)}$, so incomplete periods cost a
relative $O(e^{-2D_0})$. The single event estimate follows by counting
in one window.

For $Z=\sum_{b\in\mathcal B}\mathbf1_{E_b}$ this gives
$$
    \mathbb E Z\gg |\mathcal B|/S_0\ge e^{(2.8+o(1))D_0},
    \qquad \operatorname{Var}(Z)\le\mathbb E Z+
                    O(e^{-2D_0}(\mathbb E Z)^2).
$$
Chebyshev's inequality leaves $O(T_0 e^{-D_0})$ exceptional $w$.
Each $w$ arises from at most $O(QX_0^{.2})$ scales by the mean value
theorem applied to $X^{.8}$. This proves the stated exceptional count,
and summing over dyadic blocks gives natural density one.

## 3. Transfer to full classes

For a successful $b$, take $q_0=Qb$. There is an odd multiple $M$ of
$S_0$ with
$$
          0\le N/q_0-M<1/4+1/b<1/3,\qquad M=X^{.1+o(1)}.
$$
For every $d=2uv$ as above we have $M\equiv d/2\bmod d$, and
$q=q_0d$ meets the size and smoothness conditions.
For $0\le a<d/2$ the class $N+q_0a\bmod q$ has exactly
$(M+d/2)/d$ members in $[N,2N)$. Indeed the classes on
$[N,N+q_0M)$ have this count, and the extra interval of length
less than $q_0/3$ starts at offset $q_0d/2$ modulo $q$ relative
to $N$, missing all these classes.

Consequently [the telescoping identity (3)](paired-spectral-growth.md#2-smooth-steps-and-the-ends-of-the-progression)
applies unchanged with the full interval. The sizes of $M,q_0$ preserve
all translation and cutoff bounds. Section 1 above gives the required
bilinear and geometric sum estimates, and $P$-smoothness of $q_0$
preserves the coprimality conditions at primes above $P$.
The rest of Sections 3–6 of the spectral growth proof now gives the
claimed discrepancy.
