# A larger rank range by retaining part of a denominator

The unconditional [Incidence](paired-intact-incidence.md)
theorem for the first harmonic of the original odd pair
holds throughout
$$
       \boxed{\displaystyle
       \exp(m e^{-V_0\sqrt B})\le n\le N^{2/3}.}                  \tag{1}
$$
This includes the assertion about individual Fourier magnitudes.
All constants, choices of starts and the two factorizations
are as there. We still obtain a selectable rank and list.
The bound is compatible with exact agreement at every start.

Beyond $\sqrt N$, close rational approximations need not agree.
We use two different ways to sample a second denominator.
If a frequency index has many possibilities even after all
other indices are given, counting alone forces agreement of the
approximations. Otherwise we keep half the primes fixed in
each new draw, choosing which half to keep from the previous
intersections.

## 1. Targets above the square root

Use the notation of Incidence §§1–3. We need only consider
$\sqrt N<n\le N^{2/3}$, so $\ln n\asymp m$.
Retain its $k$ and prime set of size $\mathcal L$. Write
$\mathcal D$ for a set of $k$ such primes and
$D=\prod_{p\in\mathcal D}p$ for its product. With
$T=\sqrt B$, $q=(u+v)/T$ and $Q=q\ln n$, we have
$$
       L=(2Y_0)^k\le n\exp(-19Q),\qquad
       \ln\binom{\mathcal L}k=Q+o(Q),\qquad
       \sum_{\mathcal D} D\le n\exp(-18Q+o(Q)).
$$
Here $Y_0=Y B^{10}$ and $k\sim\ln n/B$.

Take the target fractions of Incidence §2 and delete both
members of each distinct pair at distance $\le 10m^2/N$.
The number deleted is
$$
       \ll \frac{m^2}N\left(\sum_{\mathcal D} D\right)^2
                   = o(|\mathcal T|).
$$
Indeed at products $D,D'$ the differences of arbitrary fractions
on the two grids are uniform over the grid of denominator
$[D,D']$, their least common multiple. Exclude the zero difference
before counting, and use
$|\mathcal T|=\exp(\ln n-20Q+o(Q))$. Also the summed error
for the smoothed tests is $N^{-1+o(1)}\sum_{\mathcal D}D=o(1)$
by the same estimate as in Incidence §2.

Thus all the arguments through (4) of Incidence, including
$\mathcal I=O(Q)$, remain valid. We prove the needed entropy
inequality for the law constructed there. Recall that $\mathbf X$
is the tuple of grid indices and $\mathcal D$ their target set
of primes, determined by the tuple. We use natural logarithms
and write $H_i=H(X_i)$. It suffices to prove
$$
            I(X_i:\mathcal D)\ge q H_i-o(Q)                   \tag{2}
$$
for each $i$. Indeed by conditional subadditivity,
$$
   \mathcal I=\sum_i H_i-H(\mathbf X)
       \ge\sum_i I(X_i:\mathcal D)-H(\mathcal D).
$$
This gives Incidence (5), and its §5 finishes the proof.

## 2. Many possibilities after sampling

For fixed $i$ write $Z=X_i$ and let $Y^0$ denote the tuple
of other indices. Put $\mathcal D_0=\mathcal D$. Take a
subsequence along which $H_i/\ln n\to a\in[0,1]$.
At the selected ranks of Incidence §3 we have
$$
       \ln r_i-H_i=O(Q).
$$
Indeed all these differences are nonnegative and their sum
is at most $\sum_i \ln(r_i c_{r_i}(g_i))-Q+o(Q)$ by
Incidence (4). Each term of the latter sum before subtraction
is at most $2Q+O(1)$ by the hypothesis on $R_n$.

Take $b=\lceil B^{1/4}\rceil$. At each round $1\le l\le b$
choose a set $C_l\subseteq\mathcal D_0$ by a rule
using the existing variables. Draw $Y^l$ independently of
everything given $(Z,C_l)$ from the conditional law of
$Y^0$ given $(Z,C_l)$. Crucially this is the law **with
the selection rule applied**. Then $(Z,C_l,Y^l)$ has the
same marginal law as $(Z,C_l,Y^0)$. Write $\mathcal D_l$
for the target prime set of $(Z,Y^l)$ and $D_l$ for its
product. Thus $C_l\subseteq\mathcal D_l$.

Reveal the data
$$
       \mathcal R=\big((Y^l,\mathcal D_l)_{0\le l\le b},
                         (C_l)_{1\le l\le b}\big).
$$
We claim $H(Z\mid\mathcal R)\ge H_i-o(\ln n)$.
Indeed each set revealed costs $O(Q)$ by the subset
count in Incidence §4, and $I(Z:Y^0)\le\mathcal I$.
With $P_l$ the data already revealed through $C_l$,
$$
  I(Z:Y^l\mid P_l)\le I(Z,P_l:Y^l)
   = I(Z,C_l:Y^l)= I(Z,C_l:Y^0)\le\mathcal I+H(C_l).
$$
This proves the claim by $bQ=o(\ln n)$.
Consequently the number $M$ of possible values of $Z$
at the revealed data satisfies
$$
           M\ge n^{a-o(1)}\quad\text{with probability }1-o(1).
                                                                  \tag{3}
$$
In fact $\ln M\le\ln r_i$ and its expected deficit from
$\ln r_i$ is $o(\ln n)$.

Fix the data and a possible value $z'$ of $Z$. For each
other possibility $z$ the difference $(z-z')/N$ is within
$2m^2/N$ of a fraction of denominator dividing $D_l$ for
every $l$, by subtracting Incidence (3).
If all $[D_0,D_l]<N/(4m^2)$, these fractions agree modulo
one. Their common denominator then divides the product
of primes of
$$
        S_b=\bigcap_{l=0}^b \mathcal D_l,\qquad
        M\le(4m^2+1)(2Y_0)^{|S_b|}.
$$
In particular (3) then forces $|S_b|\ge(a-o(1))k$.

## 3. More than half the rank exponent

For $a>1/2$ use $C_l=\varnothing$ always. For each $l$,
if $[D_0,D_l]\ge N/(4m^2)$, the number of pairs of
fractions on these two grids at distance at most $4m^2/N$
is
$$
       \ll(m^2/N)D_0 D_l
$$
by the same grid count as in §1, now including zero.
Each pair allows at most $4m^2+1$ choices for $z$.
Thus $M\ll m^4 n^2/N\le n^{1/2+o(1)}$, impossible on
the event in (3). It follows that
$\mathbb E |S_b|\ge (a-o(1))k$.

Conditional on $Z$ the sets $\mathcal D_l$ are independent
with the same distribution. Write $p_r$ for the conditional
inclusion probability of prime $r$. For
$S=\{r:p_r\ge1-b^{-1/2}\}$ we have
$$
    \mathbb E |S|\ge(a-o(1))k,\qquad
    \mathbb E|S\setminus\mathcal D_0|=o(k).
$$
Indeed the conditional mean size of $S_b$ is $\sum_r p_r^{b+1}$
and the contribution outside $S$ is $o(k)$ since
$\sum_r p_r=k$. Also $|S|\le 2k$. Given $Z$, encode the
part of $\mathcal D_0$ in $S$ in $O(k)$ bits and the rest
by the subset entropy bound of Incidence §4. The latter
set has mean size at most $(1-a+o(1))k$. This gives
$$
    H(\mathcal D_0\mid Z)\le (1-a)Q+o(Q),
$$
as needed in (2).

## 4. At most half the rank exponent

For $a\le1/2$ write $S_{l-1}=\bigcap_{j=0}^{l-1}\mathcal D_j$.
Choose $A_l$ to be the smallest
$\min(|S_{l-1}|,\lfloor k/2\rfloor)$ primes of $S_{l-1}$.
Use
$$
       C_l=\mathcal D_0\setminus A_l.
$$
Then the least common multiple in §2 is always at most
$(2Y_0)^{3k/2}\le n^{3/2}\exp(-28Q)<N/(4m^2)$.
Hence with probability $1-o(1)$ we have
$|S_b|\ge(a-o(1))k$ and so
$\mathbb E|C_l|\le(1-a+o(1))k$ uniformly.

The successive losses $|S_{l-1}\setminus S_l|$ sum to
at most $k$. Choose one deterministic round $l$ for
which the expected loss is at most $k/b$. We have
$$
   \mathbb E|\mathcal D_0\setminus\mathcal D_l|
     \le k/b
$$
because $\mathcal D_l$ contains $C_l$ and
$A_l\subseteq S_{l-1}$.
Conditional on $(Z,C_l)$ the new set $\mathcal D_l$
is independent of $\mathcal D_0$. Thus
$$
  H(\mathcal D_0\mid Z,C_l)
   =H(\mathcal D_0\mid Z,C_l,\mathcal D_l)=o(Q),
$$
by encoding the part inside $\mathcal D_l$ in $k$ bits
and using the subset estimate on the difference.
Finally $H(C_l)\le(1-a)Q+o(Q)$ by that same estimate.
This proves (2) also in this case. Since every sequence
admits the convergent subsequences used here, the claimed
uniform extension follows.
