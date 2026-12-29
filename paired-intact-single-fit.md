# One finite row fit above its omitted error

Fit the original first harmonic by one complex multiple of the
last $m-L$ slots on each interval of rows. **Both original signed
gains control the excess squared error over the omitted error
with only a boundary term.** The excess itself can be measured
to $O(X^{-3})$ using at most $4m$ slots. There is also a sign
test using just $m$ slots. These conclusions leave open whether
a positive excess above the error terms occurs at unbounded scales.

## 1. Statements

Use [Charge §1](paired-intact-charge.md) with the central plateau
or uniform full scan and [Fourteen §1](paired-intact-fourteen.md).
At any legal gap and step, write
$$
 s=t+2rh,\quad f(s)=e(D_L(s)),\quad z(s)=e(D_\infty(s)),\quad
 W=f\bar z,\quad W_*=e(D_L-D_m).
$$
Use a fixed partition of $N\le r<2N$ into $1\le K\le N$
consecutive pieces as equal as possible. At each start select
a piece proportional to its size, and draw two independent
uniform rows $r,r'$ in that piece. Write $s'=t+2r'h$.
Use $\mathbb E$ for all these choices including the tapered
average of starts, and set
$$
 \begin{aligned}
 R(F)&=\mathbb E\operatorname{Var}_{r\mid t,\mathrm{piece}}
                       (F(s)\overline{W_*(s)}),\\
 D_K&=\mathbb E\operatorname{Var}_{r\mid t,\mathrm{piece}}z(s),\\
 P_-&=\Pr\{\Re e(D_m(s)-D_m(s'))\le0\}.
 \end{aligned}
$$
Thus $R(f)$ and $R(W)$ are the least squared errors fitting
$e(A_i)$ and $e(U_i)$, respectively, by a multiple of $W_*$
on each piece. The reference only gives a common rotation.

One bounded weight determined by the finite data gives
simultaneously for $i=0,1$, at all sufficiently large scales,
$$
 \boxed{[g_i]_\omega\ge
      \max\{cD_K,\ c(R(f)-R(W)),\ c'P_-\}-O(\mathcal B).}        \tag{1}
$$
Use $(c,c')=(.6546,.9819)$ for all $K$, or $(.7263,1.0895)$
when $K\to\infty$ at any prescribed lower rate. Moreover,
with $B=\ln m$ and $T=Nh$,
$$
 R(f)-R(W)=(1+O(1/B))D_K+O(\mathcal B/(BT)).                     \tag{2}
$$
To compute $R(W)$ replace $D_\infty$ by $D_{4m}$ at extra
cost $O(X^{-3})$ by the geometric tail bound $V(n)\le n$.
After division by $W_*$ this uses only slots $m+1,\ldots,4m$.
The gains in (1) always use the true omissions.

## 2. Relative comparison and signs

Put $Y=D_\infty(s)-D_\infty(s')$, $v=-\Re e(Y)$ and
$\delta=(D_m-D_\infty)(s)-(D_m-D_\infty)(s')=O(1/B)$
by [Disjoint (5)](paired-disjoint.md). By pairwise variance,
$$
 D_K=\mathbb E(1+v),\qquad
 R(f)-R(W)=\mathbb E\Re\big(e(\delta)(1-e(Y))\big).
$$
With $x(t)=\|Y\|$, exact doubling gives
$x(t)\le x(t+1)/2+\mathbf1_{x(t)\ge1/4}/2$.
The indicator is at most $1+v$, so the one-step taper ratio
$1+O(1/T)$ and endpoint mass $O(\mathcal B/T)$ give
$\mathbb E x\ll D_K+\mathcal B/T$. The chord bound proves (2).

Each sign counted in $P_-$ has $v\ge-O(1/B)$. If also $v<.5$
then $v(t+1)=1-2v^2>.5$, so the next sign is counted too
if in range. These pairs are disjoint and their combined
cost in $D_K$ is $3+v-2v^2\ge3-O(1/B)$. All other counted
positions cost at least $1.5$ except possibly the last. Thus
$$
 D_K\ge(1.5-O(1/B))P_--O(\mathcal B/T).
$$
In fact even one sign occurrence at a central plateau start
for two specified rows in one piece gives $D_K\gg1/(NX)$.
Their squared chord is at least $2-O(1/B)$ on the exact units.
The sum of their squared distances to the piece mean is at
least half this value, and the start has mass $\gg1/X$.
The central boundary cost is negligible at this scale.

## 3. The unweighted means

Let $p=\rho,\ S=1-D_K$, and $a(t),b(t)$ be the full row
means of $z(s),f(s)$, respectively. For the tapered $L^2$
norm, $\|a\|_2\le\sqrt S$ by projection. We claim
$$
 \bar C_i\le\sqrt S+o(1),\qquad
 \bar C_i\le S+1.153(1-p)\sqrt S+o(1)\quad(K\to\infty).           \tag{3}
$$
Indeed $C_i=\Re(b(t)\overline{z(t+ih)})+o(1)$ uniformly.
Translating by $O(T)$ costs $o(1)$ in averages of bounded
functions. Move the remote endpoint to the base and average
the reference on the reversed full progression, a translate
of $a$. Cauchy gives the first bound. Alternatively,
$$
 \bar C_i=\Re\mathbb E z(s)\overline{b(s-ih)}+o(1).
$$
The second factor varies by $O(1/K)$ within a piece by sliding.
Projection onto piece constants gives $\bar C_i\le
\sqrt S\|b\|_2+o(1)$ when $K\to\infty$.

To conclude we show $\|b-a\|_2\le1.153(1-p)+o(1)$.
For arbitrary joint unit variables $Z,W'$ with $W'$ Haar, put
$c_j=|\mathbb E Z^{2^j}((W')^{2^j}-1)|$. Then
$$
                       (c_0^2+c_1^2)/2<1.153^2.                 \tag{4}
$$
Indeed take $A,B'>0$ with $A^2+(B')^2=2$ and $W'=\exp(2ix)$
for $x$ uniform in $[0,\pi]$. Rotating each expectation gives
$$
 (Ac_0+B'c_1)/2=\mathbb E[A\sin x\cos y+
                                 B'\sin(2x)\cos(2y+\alpha)]
$$
for $y=\arg Z+x+$ constant and fixed $\alpha$. Pair $x$ and
$\pi-x$ with arbitrary conditional draws $y,y'$. Putting
$u=(y-y')/2$, sum and difference identities bound the paired
average by $A\sin x|\cos u|+B'|\sin(2x)||\sin(2u)|$.
Subtracting from $A\sin x+B'|\sin(2x)|$ leaves at least
$A\sin x\,\ell(2|\cos x|/t')$, with $t'=A/B'$ and
$$
 \ell(r)=\tfrac12\min_{0\le v\le1}\{v+r(1-2v)^2\}
     =\begin{cases}r/2&r\le1/4,\\1/4-1/(32r)&r>1/4.\end{cases}
$$
Use $v=\sin^2u$ and $1-\sqrt{1-z'}\ge z'/2$.

For $t'\ge3$ already $2(A+B')/\pi<1.153$. Otherwise the
loss integrates to
$A(1/2-3t'/64-(t'/32)\ln(8/t'))/\pi$.
Using $\ln(8/t')\le\ln(64/7)-1+7/(8t')$ and
$\ln(64/7)<2.215$ gives the upper bound
$$
 F(t')=\frac{\sqrt2}{\pi\sqrt{1+(t')^2}}
                  \left(2+\tfrac{391}{256}t'+.085(t')^2\right).
$$
Its derivative has the sign of $391/256-1.83t'+.085(t')^3$.
This cubic decreases on $[0,1]$, is convex on $[0,3]$,
positive at $.864$ and negative at $.865,3$. On
$[.864,.865]$ we have $|F'|<.002$ and $F(.864)<1.1524$.
This proves (4) by duality.

At any sequence of starts, in a weak limit of the joint row
law of $z,W$ the second marginal is $p\delta_1$ plus Haar
of mass $1-p$, and the next law is its joint square by
[Fourier Union §2](paired-intact-fourier-union.md).
The atom contributes zero to both chords. Applying (4) on
the remaining mass bounds the mean square of $b-a$ on any
two successive starts by $1.153^2(1-p)^2+o(1)$ uniformly.
Averaging proves the claim and (3).

## 4. A common finite rule

We prove the first bound of (1) with $.65464$ or $.7264$,
respectively. The strict slack then gives (1) by §2.
Note that
$$
 D_K\le D_1\le4\pi\bar H_0,\qquad R(f)|_{K=1}=D_1+o(1).
$$
Indeed compare $z(s)$ to the constant $z(t)$, and use (2)
with $R(W)\ll B^{-2}$. Also $g_i=\widehat g_i+o(1)$ uniformly,
where $\widehat g_i=p-C_i$.

If $R(f)|_{K=1}>.41$, we have $D_1>.4$. Thus for every
mixture of the two proxies its value exceeds $.6262$ on
tapered mass bounded below uniformly, by
[Two Edges §3](paired-intact-two-edges.md) in Charge (2).
Otherwise along a sequence $\bar H_0=o(1)$ since
$\mathcal B=o(1)$ and $\ell\le1/2$ there. Boosting this event
by a sufficiently large fixed factor gives proxy mean at
least $.6261$. The uniform weight is also allowed. Using
(3) and $.8349888<p<.835$,
$$
 \begin{aligned}
 \max\{.6261,p-\sqrt S\}&\ge.65465(1-S),\\
 \max\{.6261,p-S-1.153(1-p)\sqrt S\}&\ge.72645(1-S).
 \end{aligned}
$$
For the first split at $S=(p-.6261)^2$, for the second
at $.13815$. Take the weight maximizing the smaller
normalized proxy mean in a sufficiently large fixed box
$1\le\omega\le K_*$. By minimax as in Fourteen §3 it
achieves these mixture bounds up to $o(1)$ simultaneously.
The strict coefficient margins absorb this error and the
proxy error for $D_K\ge.8$. Otherwise $.6261>.8\cdot.7264$
suffices.

In the remaining case $D_1\le.42$. Use the three events
$E_0,E_1,E_*$ of [Adaptive §4](paired-intact-adaptive-weight.md)
and let $q$ be their smallest tapered mass. By (7),(9)
there $D_1\ll q+\mathcal B$ and $\bar g_i\ge-O(q+\mathcal B)$.
Form the matrix
$$
        A_{ij}=\overline{\mathbf1_{E_j}(\widehat g_i-.33)}.
$$
A probability vector $b$ maximizing the lesser component
of $Ab$ gives $(Ab)_i\ge.03q$ by minimax, since for
each mixture some event gives mixed proxy at least $.3619$
there. For $\Gamma=.7264D_1\le.32$, uniformly
$g_i-\Gamma\ge\widehat g_i-.33$. Thus for sufficiently large
fixed $L_*$ the choice $\omega=1+L_*\sum_j b_j\mathbf1_{E_j}$
gives $\overline{\omega(g_i-\Gamma)}\ge-O(\mathcal B)$.
This completes the proof at arbitrarily small discrepancies.
