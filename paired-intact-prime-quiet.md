# Small omissions at the occurrences of one large prime

Keep the original proper-divisor lists and odd pairing.
At a large prime divisor $d$ of order $X/m$, the complementary
factor in the scan is necessarily prime when it passes the
roughness test. Although this leaves only $O(m/\ln m)$
choices of the cofactor, the omitted unit is close to one
at more than $.81$ of the resulting occurrences. Almost every
prime $d$ works simultaneously for all legal steps and gaps.
The proof averages a discrepancy bound over $d$ before
the shifts of the other columns are chosen.

## 1. Uniform statement

Use [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs).
Thus $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{p\le P}p$ and
$$
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,
 \qquad Y=X2^{-L},\qquad
 m e^{\sqrt B/4}\le Y<2m e^{\sqrt B/4}.
$$
Let $h=2p_*\Pi$ and $G$ be any legal step and strict gap.
With $\Delta_h f(x)=f(x+h)-f(x)$, write
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),\\
 D_k(x)&=\sum_{j=1}^k2^{-j}\Delta_h\Delta_G V(x+j),
                           && k=L,\infty,\\
 W(x)&=e(D_L(x)-D_\infty(x)), &&e(y)=\exp(2\pi\mathrm i y).
 \end{aligned}
$$

Put $D=X/m$. For all but a proportion $m^{-1/4+o(1)}$
or less of the primes $d\in[D,2D]$, the following holds
**simultaneously** for all $G,h$, all
$\sigma\in\{0,h,G,G+h\}$ and all intervals of length
at least $.01m$ in $[.5m,5m]$. Take $q$ uniform among
the primes of the interval and $j$ uniform on $1,\ldots,L$
independently. Then for $x=qd-\sigma-j$,
$$
 \boxed{\displaystyle
    \Pr\big(|W(x)-1|\le B^{-1/8}\big)
        \ge 1-\frac{1}{8\ln2}-o(1)>.81.}                       \tag{1}
$$
All errors are uniform. Indeed a cofactor in $[.5m,5m]$
coprime to $\Pi$ must be prime since $P^2>5m$ eventually,
and all these primes are above $P$. Thus the address
$x+\sigma+j=qd$ contributes the actual term $\varphi(d)$
to its proper-divisor list.

The proof allows $j$ to be uniform on any consecutive
subinterval of $1,\ldots,L$ of length at least $m^{.8}$.
It also works down to $D=2^L$ with the cofactor interval
rescaled, as specified in §4. This is an estimate on
the true omission at occurrences of the chosen divisor.
It does not establish a strict gain for the intact lists.

## 2. Interval discrepancy after multiplication by $d$

Let $Q=5m$, $N_Q=\pi(Q)$, and for each prime
$P<p\le m^6$ put
$$
  \mathcal E_p(d)=\sup_{I,J}
 \left|\frac{1}{N_Q}
       \sum_{\substack{q\le Q,\ q\in I\\ q\ \mathrm{prime}}}
       \left(\mathbf1_{dq\bmod p\in J}-\frac{|J|}p\right)\right|.
$$
Here $I$ ranges over ordinary intervals in $[1,Q]$ and $J$
over circular intervals of residues modulo $p$.
We claim that, uniformly in $p$,
$$
           \mathbb E_{d\ \mathrm{prime}}\mathcal E_p(d)
                                \ll B^{5/2}m^{-1/2}.           \tag{2}
$$

Indeed the law of $d\bmod p$ has each point mass $O(1/p)$
by Brun–Titchmarsh and the prime number theorem, since
$p\le m^6$ and $\ln D\asymp m$. For each nonzero frequency
$a\bmod p$ and any subset $\mathcal Q$ of the primes
through $Q$, comparison with the uniform residue law gives
$$
    \mathbb E_{d\ \mathrm{prime}}
       \left|\sum_{q\in\mathcal Q} e(adq/p)\right|^2
       \ll \#\{q,q'\in\mathcal Q:q\equiv q'\pmod p\}
       \le |\mathcal Q|(1+Q/p)
$$
by orthogonality. Decompose the integers in $I$ into
at most two dyadic intervals per scale in a binary
partition of $[1,2^{\lceil\log_2 Q\rceil}]$. At a fixed
scale the expected maximum absolute exponential sum is
bounded by the square root of the sum of the second
moments over the disjoint intervals at that scale.
Consequently
$$
   \mathbb E_{d\ \mathrm{prime}}\sup_I
       \frac1{N_Q}\left|
       \sum_{\substack{q\le Q,\ q\in I\\q\ \mathrm{prime}}}
                     e(adq/p)\right|
     \ll B\sqrt{(1+Q/p)/N_Q}\ll B^{3/2}m^{-1/2}.
$$
The normalized Fourier coefficients of any circular
interval of residues have absolute value at most
$1/(2\min(a,p-a))$ for $1\le a<p$, by summing a geometric
progression. This interval-independent bound costs $O(B)$
in sum, proving (2).


## 3. A common set of primes for all shifts

By (2), Mertens' theorem and Markov's inequality, outside
the asserted exceptional fraction of primes $d$ we have
$$
      \frac1Y\sum_{P<p\le Y}\mathcal E_p(d)
         +\sum_{P<p\le m^6}\frac{\mathcal E_p(d)}p
                                    \le m^{-1/4}.              \tag{3}
$$
Fix such a $d$. The number of primes in each cofactor
interval of §1 is $\gg N_Q$ by the prime number theorem.
Write $R\ge m^{.8}$ for the number of consecutive tested
depths. For any integer shift $s$,
$$
       \Pr_{q,j}(p\mid qd+s-j)
              \le 1/p+O(\mathcal E_p(d)/R).                    \tag{4}
$$
Indeed complete periods in the $R$ consecutive depths
give an exact constant, and the remainder asks membership
in one residue interval. This bound is uniform even if
one chooses $s$ separately for each prime.

Take $K=\lceil 3\sqrt B/\ln2\rceil$ and $Y_a=Y2^{-a}$.
At omitted slot $L+a$ and column $\sigma'$ the input is
$$
                 n'=qd+\sigma'-\sigma+L+a-j .
$$
Call a pair $(q,j)$ quiet if none of these inputs for
$1\le a\le K$ has any prime divisor $P<p\le Y_a$.
By (3)–(4) and the union bound over the four columns,
$$
 \begin{aligned}
   \Pr(\text{not quiet})
       &\le4\sum_{a\le K}\sum_{P<p\le Y_a}1/p
                              +O(KYm^{-1/4}/R)\\
       &=1/(8\ln2)+o(1).
 \end{aligned}                                                  \tag{5}
$$
The main sum is [Poisson (9)](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
at frequency one. Explicitly the inner sum is
$B^{-1}(\ln(Y/P)-a\ln2)_++O(1/B)$ by Mertens,
and $\ln(Y/P)=\sqrt B/4+O(1)$. The error from (3) is
$o(1)$ since $Y=m^{1+o(1)}$.

By [Disjoint (4)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
the absolute tail through $3m$ omitted slots is bounded by
a constant times the sum of
$$
                 Y_a\sum_{p>P,\ p\mid n'}1/p
$$
over these slots and the four columns. All these inputs
are $\asymp X$ by the ranges, $G\le .075X$ and $h=o(X)$.
Primes above $m^6$ cost $O(Ym^{-5})$ uniformly by counting
prime factors. On the quiet event we need only primes
above $\max(P,Y_a)$, since $Y_a<P$ also for every $a>K$.
Apply (4) with the indicated reciprocal weights to obtain
$$
 \begin{aligned}
   \mathbb E\big[\mathbf1_{\rm quiet}|D_L(x)-D_\infty(x)|\big]
       &\ll\sum_{a\ge1}Y_a\sum_{p>\max(P,Y_a)}p^{-2}
               +Ym^{-1/4}/R+Ym^{-5}+Y2^{-3m}\\
       &\ll 1/\sqrt B .
 \end{aligned}                                                  \tag{6}
$$
Here the prime-square sum costs $O(1/B)$ per slot through
$K$ by the prime counting upper bound, then a geometric
tail. The infinite tail beyond $3m$ uses $V(n')\le n'$.
Now (5)–(6), $|e(y)-1|\le 2\pi |y|$ and Markov's
inequality give (1).

## 4. Other divisor sizes

One may prescribe any $D$ in $[2^L,X/m]$ and replace
$[.5m,5m]$ by $[.5X/D,5X/D]$ with minimum length
$.01 X/D$. Take $Q=5X/D$ in the discrepancy proof.
Then $5m\le Q\le 5Y$, so $\ln Q\asymp B$,
$N_Q\asymp Q/B$ and
$$
               (1+Q/p)/N_Q\ll B/m
$$
throughout. Hence (2)–(6) are unchanged, and $5Y<P^2$
still holds eventually. The exceptional fraction applies
at each prescribed $D$ with the same uniform bounds.
