# A single global divisor index on the full scan

Fix any legal trial and first keep one row. Take the unaltered
finite harmonic of the original odd pair. Choose **one integer**
$d$ in the band below and delete just $\varphi(d)$ at every
occurrence in the four remote columns. For almost every such
integer the response, to leading order, is a specified factor
times the original first harmonic. We bound the error
on the scale of the affected set of starts.

## 1. Statement

Use [Literal Band §1](paired-intact-literal-band.md) with
the same uniform consecutive starts $t$, step $h$, gap $G$,
row $r$, references $i=0,1$, and original units $e(A_i),e(U_i)$.
Write $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{p\le P}p$, $v=\varphi(\Pi)/\Pi$, and
$$
   D=\sqrt X\exp(-B^4),\quad M=\lfloor m/2\rfloor,\qquad
   \mathcal D=[D,D(1+1/B)]\cap\mathbb N,\qquad
   p_d=4M v/d.
$$
For $d\in\mathcal D$ let $Z_d=Z_{\{d\}}$ be its full signed
contribution in the remote finite list. Let $H_d$ be the event
of at least one such hit in the first $M$ slots of those
columns. Use uniform $d\in\mathcal D$ independently of $t$.

**Theorem.** For any common test $|F(t)|\le1$, independent
of the index being examined, and fixed integer $k$,
$$
 \boxed{\displaystyle
   \mathbb E_d\left|
       \frac{\mathbb E_t \mathbf1_{H_d} F(t)e(k Z_d)}{p_d}
                    -\mathbf1_{k=0}\mathbb E_t F(t)
     \right|\ll_k \frac1{\sqrt B}.}                              \tag{1}
$$
This holds uniformly in all trial parameters, including
the fixed row. Thus at a typical index the conditional sample
of starts on which this term occurs early retains the mean
of any specified bounded test, and on it the individual term
is asymptotically uniform modulo one even against that test.
One can use any fixed bounded continuous test of the two
intact phases for instance.

For $k\ne0$ the corresponding difference estimate is
$$
 \mathbb E_d\left|
   \frac{\mathbb E_t F(t)(1-e(kZ_d))}{p_d}
                              -\mathbb E_t F(t)\right|
                                        \ll_k B^{-1/2}.           \tag{2}
$$
In particular write $C_i=\Re\mathbb E_t e(A_i)$ at the fixed
row, $g_i=\Re\mathbb E_t(e(U_i)-e(A_i))$ and $g_{i,d}$ for
the analogous signed gain with just $d$ deleted.
Then
$$
     \mathbb E_d\left|\frac{g_{i,d}-g_i}{p_d}-C_i\right|
                                           \ll B^{-1/2}.        \tag{3}
$$
This follows with $k=-1$, $F=e(A_i)$. We can even delete
the same index from the true remote omission for (3).
Its mean absolute change is $O(2^{-L})$ since the
divisibility probability in each slot is $O(1/d)$ and
$\varphi(d)\le d$. This is $o(p_d/\sqrt B)$.


All three bounds persist when averaging over the original
rows, even taking the absolute discrepancy before averaging
over $r$. They also apply with the central taper.
For example under rationality we have $g_i=0$ and
$C_i=\rho+o(1)$ on the full scan and row average, by
[Disjoint](paired-disjoint.md) and [Poisson](paired-poisson.md).
Then $g_{i,d}=(\rho+o(1))p_d$ for all but a vanishing
fraction of indices simultaneously at both references
for each trial. This is consistent with equality of the
unmodified phases. The exceptional set can depend on the
trial and tests.

## 2. Reduction to a weighted second moment

Let $\Lambda=m/B^2$. By Mertens,
$p_d\asymp\Lambda/|\mathcal D|$ throughout this band.
For the four remote offsets $b=2rh+\alpha h+\beta G$
write $\epsilon_b=(-1)^{\alpha+\beta}$ and set
$$
   T_d(k)=\sum_{b,\,1\le j\le M}
       \mathbf1_{\{d\mid t+b+j,\ ((t+b+j)/d,\Pi)=1\}}
                         e(k\epsilon_b\varphi(d)/2^j).
$$
Only $X^{o(1)}$ indices can occur twice through depth
$L$ at the same start. Indeed they divide a nonzero
difference of two of the $O(m)$ distinct offsets $b+j$,
by [Disjoint §2](paired-disjoint.md). For those indices
the total expected number of hits is $X^{-1/2+o(1)}$
by counting multiples. For every $d$ the expected absolute
contribution of depths above $M$ is
$O(2^{-M}\varphi(d)/d)=o(p_d/\sqrt B)$.

Thus in (1) we can replace $\mathbf1_{H_d}e(kZ_d)$ by
$T_d(k)$ at an acceptable cost. Outside $H_d$ the
same late-depth estimate allows (2) by subtraction.
By duality it now suffices to show, for arbitrary complex
weights $|w_d|\le1$,
$$
    \left\|\sum_{d\in\mathcal D}w_d
             (T_d(k)-\mathbf1_{k=0}p_d)\right\|_{L^2(t)}
                  \ll_k \Lambda/\sqrt B.                         \tag{4}
$$
Indeed align all the scalar expectations against $F$ in
the same direction before applying Cauchy.

For $k=0$ and weights indicating an arbitrary subset,
[Orders (1)](paired-intact-literal-orders.md) bounds
the squared norm by $O(\Lambda+\Lambda^2/B)$.
Decompose the real and imaginary parts of the weights
into positive and negative parts and integrate indicators
of their superlevel sets. The triangle inequality proves
(4) at zero. For $k\ne0$, expand the square. All pairs
of hits at the same physical address, including identical
hits, again cost $O(\Lambda+\Lambda^2/B)$, by subtracting
the second line of Orders (1) from the third.

## 3. Distinct addresses

Round each weight to the nearest complex grid point of
mesh $1/m$. This costs $O(\Lambda^2/m)$ in the squared
estimate by Orders (1). Fix two columns $b,b'$ and a lag
$s=j'-j$, $|s|<M$, with $\Delta=b'-b+s\ne0$.
Use the common measure of
[Digits §§2–3](paired-intact-literal-digits.md) on
$$
          y+b=dq,\qquad y+b+\Delta=d'q',\qquad
                     (qq',\Pi)=1,\qquad d,d'\in\mathcal D.
$$
Here $y=t+j$ is given the original scan weights, at
cost $X^{-1+o(1)}$ per depth pair by the divisor bound.
Discard $(d,d')>\exp(B^3)$ and the exceptional totient
preimages there. This costs $O(m^{-10})$ per depth pair,
since those bounds only use $D\le d,d'\le2D$.

Let $W_s$ denote the remaining mass. We have
$\sum_s W_s\ll\Lambda^2/m$. Indeed allow depths
$1\le j,j'\le 2M$, so each lag occurs at least $M$
times. The resulting total incidence is $O(\Lambda^2)$
by Orders (1), with negligible cost to undo the shifts.
Lags with $W_s<m^{-3}$ contribute $O(m^{-1})$ in total.

Otherwise normalize the measure. As in Digits §4 each
pair of totients has probability at most
$2^{-2M}\exp(O(B^4))$ by the preimage bound and the CRT
count $O((d,d')/D^2)$ per divisor pair before normalizing.
The two rounded weights use only $O(B)$ bits. Thus the
conditional entropy deficit of the pair of $M$-bit strings
given those weights is $O(B^4)$ in nats.

Take $w=\lceil\log_2 m\rceil$ fractional bits of
$\varphi(d)/2^j,\varphi(d')/2^{j+s}$ at each allowed
$j$ for which $j,j+s\ge w$. In each residue class modulo
$w$ these pairs of bit blocks are disjoint, so the sum
of their conditional entropy deficits over all $j$ is
$O(w B^4)$. By Pinsker and Cauchy the sum of the expected
conditional total variation errors is $O(\sqrt{m w B^4})$.
The product grid average at frequencies
$(k\epsilon_b,-k\epsilon_{b'})$ is zero once $2^w>|k|$.
Restoring the shorter depths and the discarded digits
therefore costs in total, including the variation error,
$$
  \ll_k\sum_s W_s\left(\sqrt{m w B^4}+w+m2^{-w}\right)
         \ll_k\Lambda^2\sqrt{B^5/m}.
$$
This proves (4), hence (1)–(3).

## 4. Positive gains on the scale of a single index

Use both row and start averages with the central taper
of [Charge §1](paired-intact-charge.md), slope constant
sufficiently large, and weight $1\le\omega\le K_*$ from
[Four Advances](paired-intact-four-advances.md). Use
the same weight evaluated on the intact lists throughout.
Write $G_i$ and $G_{i,d}$ for the corresponding normalized
signed gains before and after deleting $d$, and
$\bar H_i=\overline{\mathbb E_r\|A_i-U_i\|}$ with
just the taper. At every trial, for all but a vanishing
proportion of indices, simultaneously for both references,
$$
 \boxed{\displaystyle
      G_{i,d}\ge 2.57(1-p_d)\bar H_i+(\rho-o(1))p_d.}             \tag{5}
$$
In particular both modified weighted gains are strictly
positive unconditionally. The branch with $\bar H_i=0$
still attains the lower bound to leading order.

Indeed apply (2) with $k=-1$ to $\omega e(A_i)/K_*$.
The intact weighted actual mean is $\rho-G_i+o(1)$,
since the omitted cosine mean over rows is
$\rho+o(1)$ uniformly in $t$. Thus outside a vanishing
fraction by Markov,
$$
           G_{i,d}=(1-p_d)G_i+(\rho+o(1))p_d.
$$
Apply Four Advances to $G_i$. Its central boundary cost
is $\exp(-X^{.2-.1/\ln2+o(1)})=o(p_d)$.
This proves (5), also when removing the same divisor in
the remote omission.

For sharper rates in (1)–(3), apply
[Orders (6)](paired-intact-literal-orders.md) directly in
§2. The two dual errors after normalization are respectively
$m^{-\delta+o(1)}$ and $m^{-1/4+o(1)}$ with
$\delta=1-(1+\ln\ln2)/\ln2$. The exceptional and late
errors stay negligible even at $|k|\le m^{C_0}$ for any
fixed $C_0$. Thus one may use $m^{-\delta+o(1)}$ in
(1)–(3), or $m^{-1/4+o(1)}$ in (1) for $k\ne0$.
