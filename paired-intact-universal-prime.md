# One prime index for every gap and step

At each scale one can choose **one prime** $d$ before
the trial. Delete $\varphi(d)$ at every occurrence in the
four remote columns and make no other change. Both signed
gains become positive with the same bounded positive
weight at every trial. In fact the proportion of primes in the
specified band giving this conclusion simultaneously for
all gaps and steps tends to one.

At each fixed row this changes $O(m^2/\ln m)$ starts
in a scan of length comparable to $X$. The proof allows
coincidences modulo $d$ between columns, including $d\mid G$.
It also allows the original discrepancy to be concentrated
at exactly these rare positions. In that case we detect it
using the **intact** comparison with a marked reference.

## 1. Result

Use [Routes §1](paired-intact-routes.md), the full row
interval and central taper. Put
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad
 N=\lfloor X^{.8}\rfloor,\\
 h=2p_*\Pi,\quad \Sigma=\{0,h,G,G+h\},\quad
 \epsilon_{0}=\epsilon_{G+h}=1,\quad \epsilon_G=\epsilon_h=-1,\\
 L=\left\lfloor\log_2\frac X{m e^{\sqrt B/4}}\right\rfloor,\quad
 x=t+2rh,\quad s=t+ih,\quad \delta=(2r-i)h,\quad i=0,1.
 \end{gathered}
$$
Thus $\overline{f}$ is the average in $t$ with the taper
$\lambda$ of [Charge §1](paired-intact-charge.md) on the
central plateau $[2.557X,2.633X]$, and $\mathbb E_r$
takes $N\le r<2N$. Write $[f]_\Omega=\overline{\Omega f}/
\overline{\Omega}$. Use $e(y)=\exp(2\pi\mathrm i y)$ and
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{b\mid n,\ 1<b<n\\(n/b,\Pi)=1}}\varphi(b),
 &D_k(x)&=\sum_{\sigma\in\Sigma}\epsilon_\sigma
                   \sum_{j=1}^k 2^{-j}V(x+\sigma+j),\\
 A_i&=D_L(x)-D_m(s), &Y_i&=D_\infty(x)-D_\infty(s),\\
 U_i&=A_i-Y_i,& H_i(t)&=\mathbb E_r\|Y_i\|.
 \end{aligned}
$$
A mark at $u$ means that at some $\sigma\in\Sigma$ and
$1\le j\le L$,
$$
                 u+\sigma+j=dq,\qquad (q,\Pi)=1.
$$
Let $M(u)$ indicate any mark and put
$Z(u)=\sum\epsilon_\sigma 2^{-j}(d-1)$ over its marks.
Use the gains
$$
 g_i(t)=\Re\mathbb E_r(e(U_i)-e(A_i)),\quad
 g_{i,d}(t)=\Re\mathbb E_r(e(U_i)-e(A_i-Z(x))).
$$

**Theorem.** For a proportion tending to one of the primes
$d\in[X/m,2X/m]$, simultaneously at every legal gap and
step, with $p=4L/(Bd)$, one has
$$
  \boxed{\displaystyle [g_{i,d}]_\Omega
                \ge 1.47\bar H_i+.14p\qquad(i=0,1).}            \tag{1}
$$
Use the weight $\omega$ from
[Routes §2](paired-intact-routes.md), with sufficiently
small fixed tolerance, and
$$
        \Omega(t)=\omega(t)+1000(M(t)+M(t+h)).
$$
The same bound holds when deleting $d$ also in the remote
omission. The mean number of occurrences removed from the
actual list at each row is $(1+o(1))p$. This tends to zero
like $m^2/(X\ln m)$.

## 2. Marked sites

Write $I_0$ for the central plateau and $T=Nh$. Averages
against a bounded test supported on $M(x)=1$ can be
computed over $x\in I_0$, unweighted, at cost $o(p)$
in the original normalized expectation. Here one substitutes $t=x-2rh$ inside the test.
One can also replace the averaging interval for $x$ by
any translate of $I_0$ by $O(T)$. The same holds for $M(t)$ and $M(t+h)$.

Indeed the quotients $q$ in the scan are in $[.5m,5m]$,
so roughness means precisely primality for large $m$.
For each column there are $(1+o(1))|I_0|/(dB)$
such primes in $(I_0+\sigma)/d$, by the prime number
theorem. They give a common rectangle of $L$ slots per
prime up to $O(L)$ endpoints. Even a strip of width $mT$
near either end changes this count by $O(L)$ marks,
since $mT=o(d)$. Farther out the taper is exponentially
small in $m$ and there are only $O(mL)$ possible marks.
Also $\sum_t\lambda(t)=(1+o(1))|I_0|$. This proves the
assertion, as well as the stated mean count.

Multiple marks at a site cost $o(p)$. Given two columns
there is at most one lag $j'-j$ for which
$d\mid \sigma'-\sigma+j'-j$, since $d>2L$. For distinct
addresses the resulting quotient difference $a$ is
nonzero by disjointness and $|a|=O(m)$. The number of
prime pairs $q,q+a$ in this range is
$$
       \ll \frac m{B^2}\prod_{\ell\mid a,\ \ell>2}
                       (1+1/(\ell-2)) \ll m(\ln B)/B^2
$$
by the upper bound sieve for two linear forms and Mertens
(split the prime factors at $B$). Odd $a$ gives no pairs.
This is $o(m/B)$ and there are only $O(L)$ choices of
the two labels per column pair. In particular
$\mathbb E_{x\in I_0} M(x)=(1+o(1))p$.

## 3. Comparing with the genuine omission at marked sites

Put $W(x)=e(D_L(x)-D_\infty(x))$. For a proportion tending
to one of the primes $d$ in the stated range, uniformly
at every trial,
$$
 \begin{aligned}
 \left|\frac1L\sum_{j=1}^L e((d-1)/2^j)\right|&\le.01,\\
 \mathbb E_{x\in I_0} M(x)|W(x)-1|&\le(.38+o(1))p.              \tag{2}
 \end{aligned}
$$
For the first line take a uniform integer $a$ in $[0,2^m)$.
The terms $e(a/2^j)$ are bounded martingale differences
as we expose its bits from the least significant onward.
The probability of the offending event is $e^{-\Omega(m)}$
by the bounded increments inequality on real and imaginary
parts. The candidate integers $a=d-1$ have probability
$\gg1/m^2$ by the prime number theorem.

For the second line use [Prime Quiet](paired-intact-prime-quiet.md)
on each of the four rectangles in §2. Their prime intervals
have length at least $.038m$ up to rounding. The estimate
gives $|W-1|=o(1)$ except on at most $.19+o(1)$ of
each rectangle. Bound the remaining chord by two.

The weight $\omega$ is bounded by $2.82$. By Routes (3)
its average over the scan and its mean on every progression
$t=x-2rh$ at fixed $x\in I_0$ lie between $.99$ and $1.01$
for sufficiently small fixed tolerance and all large $X$.
By [Disjoint (5)](paired-disjoint.md),
$e(U_i)=W(x)+o(1)$ uniformly. Conditioning first on $x$
after §2 and using (2) now gives
$$
 \Re\overline{\omega\mathbb E_r e(U_i)(1-e(-Z(x)))}
       \ge (.99^2-2\cdot1.01\cdot.38-o(1))p>.20p.               \tag{3}
$$
Indeed the mean of $1-\cos(2\pi Z(x))$ on the plateau
is at least $(.99-o(1))p$ by (2) and the multiple-mark
bound. A factor $|1-e(-Z)|$ costs at most $2M(x)$ in
the error term.

## 4. Moving a discrepancy to the reference

Set $f(u)=e(D_\infty(u))$,
$z_i(s)=\mathbb E_r f(s+\delta)$ and
$$
             b_i(s)=1-\Re(z_i(s)\overline{f(s)})\ge0 .
$$
In expressions involving complex numbers the line over a
single complex value means conjugation.
Suppose first that $\bar H_i\le 10^6p$.

We claim that uniformly within $5T$ of the plateau,
$$
          \mathbb E_r|f(s\pm\delta)-z_i(s)|=o(1)
                         \quad\text{for both signs}.           \tag{4}
$$
Indeed in the entire region within $30T$ the taper is
bounded below by an absolute constant. Thus there are only
$O(m^3)$ exceptional vertices $u$ with $H_i(u-ih)>1/m$.
Two nonexceptional vertices of the same residue modulo
$2h$ within distance $Nh$ have at least $N/2$ common
outgoing neighbors. Their $f$ values differ by $O(1/m)$
by averaging the chord triangle inequality through those
neighbors. All the vertices $s\pm\delta$ belong to one
residue modulo $2h$, even at $i=1$. All nonexceptional
ones can be connected by a bounded number of these
comparisons. For example split the intervening progression
into blocks of $\lfloor N/5\rfloor$ sites and choose one
nonexceptional site in each full block. There are
$O(m^3/N)=o(1)$ exceptional sites in proportion on either
list. This proves (4).

By [Poisson (1)](paired-poisson.md),
$\mathbb E_r e(U_i)=\rho+o(1)$ uniformly, with
$\rho=\exp(-1/(8\ln2))$. Since
$e(A_i)=e(U_i)f(x)\overline{f(s)}$, equation (4) gives
$$
               g_i(s-ih)=\rho b_i(s)+o(1).                     \tag{5}
$$
This also holds for $g_{i,d}$ since any fixed start
has at most $4L$ marked rows, by $d>N$ and $(d,2h)=1$.

Put $R_i=\mathbb E_{x\in I_0}M(x)b_i(x)$. By (5) and §2
$$
       \overline{(M(t)+M(t+h))g_{i,d}(t)}
                    \ge \rho R_i-o(p).
$$
Here keep the mark at $s$ and use nonnegativity of $b_i$
for the other mark. Conversely, at a marked remote site
$x$, the reference is $x-\delta$. By (4) in the opposite
direction and $|f(x)-z_i(x)|^2\le 2b_i(x)$,
$$
 \overline{\mathbb E_r M(x)|f(x)-f(s)|}
           \le \sqrt{2pR_i}+o(p)
$$
by Cauchy and §2. This controls the cost of replacing
$e(U_i)$ by $e(A_i)$ in (3) after multiplication by
$2\sup\omega<6$.

## 5. Signed conclusion

Routes (1) gives
$\overline{\omega g_i}\ge1.508\bar H_i-o(p)$,
since its boundary cost on this plateau decays faster
than every power of $X^{-1}$. Insert (3) and §4. When
$\bar H_i\le10^6p$ we obtain
$$
 \begin{aligned}
   \overline{\Omega g_{i,d}}
     &\ge 1.508\bar H_i+.20p-6\sqrt{2pR_i}
                              +1000\rho R_i-o(p)\\
     &\ge 1.508\bar H_i+.17p ,
 \end{aligned}
$$
by completing the square. When $\bar H_i>10^6p$,
directly bound the change of gain by $2M(x)$ before
averaging, and use $g_{i,d}\ge-2$ at the two marked
references. This gives
$$
     \overline{\Omega g_{i,d}}\ge 1.508\bar H_i-4010p .
$$
Since $\overline{\Omega}\le1.01+o(1)$, both bounds imply
(1) with room to spare.

Finally for each $j>L$ and column, divisibility by $d$
at a fixed row costs $O(1/d)$ over starts. Hence deleting
the same index in the true omission costs $O(2^{-L})=o(p)$
in mean chord even with the bounded weight. This proves
the last assertion. No estimate here excludes $Y_i=0$
modulo one throughout the intact comparison.
