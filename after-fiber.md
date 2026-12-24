# Bounding repetitions immediately after equal totients

Let $S=\sum_{i\ge1}2^{-i}\varphi(i)$, $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$,
$s_n=\sum_{i\ge1}2^{-i}a_{n+i}$. Take
$$
      D=\lceil\log_2(16X)\rceil,\qquad
      \lambda=1/64\quad\text{or}\quad\lambda=5/8 .
$$
The first choice uses [partial smoothness](partial-smooth.md).
The second uses [the stronger count](double-fiber-count.md)
with the smooth-predecessor preprint assumed as there.

At each large scale we can select $X^{\lambda-o(1)}$ centers
$c\in[2.4X,2.7X]$ having a single common $\varphi(c)$.
At every fixed odd shift $j$ the values $\varphi(c+j)$
are separately injective for large enough $X$. For every integer
$k\ge1$ and every residue $b$,
$$
 \#\{c:P_{c+1}\equiv b\bmod 2^k\}
       \le X^{\lambda/2+o(1)}\max(1,X/2^k).                 \tag{1}
$$
The multiplicity of any exact real $s_{c+1}$ is also at most
$X^{\lambda/2+o(1)}$. In particular there is one subfamily of
$X^{\lambda/2-o(1)}$ centers on which the $P_{c+1}$ modulo $2^D$
are all different and the $s_{c+1}$ are all different.

The point here is the specified slot immediately **after** a
constant totient. The choice of the fiber matters. The method
does not prove (1) in an arbitrary fiber. Section 6 uses multiple
fibers to keep a near-linear number of disjoint pairs, with a
power saving on the real error at this specified slot.

## 1. One more simple factorization

Take the sample of the double fiber count, whose integers $n$
have the form
$$
               n=avbc-1,\quad q\mid n-1
$$
with all parameters as in [Sections 1–3](double-fiber-count.md#1-parameters-for-the-triple-convolution).
We can keep the stated size $X^{1-o(1)}$ with both $a_n$
and $a_{n+2}$ separately injective, and in fact $a_{n+j}$
separately injective at every fixed $j\ne-1,1$.

Indeed for any fixed finite list of such $j$, require few
distinct prime divisors of each $n+j$.
In the count with a prime $p\le X^\kappa$ replace the test
$avbc\equiv1\bmod p$ by $avbc\equiv 1-j\bmod p$.
Omit the fixed primes dividing $2(j-1)(j+1)$ from this test,
counting them trivially. Otherwise the required class is a
unit and differs from $2$, so the same $p^2$ error bound
and the very same principal and nonprincipal estimates apply. In particular
$p\nmid q$ is automatic on solutions, and $v$ is restricted
to one class modulo $p$. The mean number of factors remains
$O(\ln\ln X)$ for each shift. Keep a constant fraction with
$O(\ln\ln X)$ factors at every listed shift, allowing the
constant to depend on the list. By the ordered-factorization
estimate there, each shifted totient has multiplicity $X^{o(1)}$
and greedy deletion gives joint separate injectivity. The same
proof works for the partial version. Taking the fixed lists
to grow sufficiently slowly by diagonalization proves the claim.

Keep a single value at both $a_{n-1}$ and $a_{n+1}$ by
pigeonholing on the ordered pair. The two counts in the linked
results give at least $N=X^{\lambda-o(1)}$ remaining centers,
where we may trim to make this an equality. If desired we may
first space them by $\lceil(\ln X)^3\rceil$ and fix the low
$\lfloor\sqrt{\ln X}\rfloor$ bits of all three labels
$P_{n-2},P_n,P_{n+2}$ at subpower cost.

## 2. The two possible fibers

Use the two labels
$$
       A_n=P_n\bmod2^D,\qquad B_n=P_{n+2}\bmod2^D .
$$
These are the post-fiber labels for centers $n-1,n+1$ respectively.
The graph with edges $(A_n,B_n)$ is simple because
$$
            B_n-4A_n\equiv2a_{n+1}+a_{n+2}\pmod{2^D}
$$
recovers $a_{n+2}$ exactly, hence $n$. On each side at most
$\sqrt N/2$ vertices have degree above $2\sqrt N$. Consequently
at most $N/4$ edges have both endpoints of this high degree.
At least $3N/8$ edges are incident on a low-degree endpoint
on one common side. Use $c=n-1$ or $c=n+1$ accordingly, and
retain these edges. For both choices every odd shift
from $c$ is an even shift from $n$ and so has separate injectivity.

The degree bound proves (1) by passing from $D$ bits to $k$
bits. Any equality $s_e=s_f$ at $e<f$ implies rationality
of $S$ from $P_e+s_e=2^{e-1}(S-3/4)$ and its counterpart at
$f$. For rational $S$ equal tails at these endpoints imply
equal labels at precision $D$ for all large scales by the
same identity after clearing the odd denominator. For irrational
$S$ there are no repetitions. This proves the assertion for
exact real tails and the subfamily of distinct labels.

## 3. What happens in a large atom, even in another fiber

Here we need only a constant $a_c$ and injective $a_{c+1}$.
This applies in particular to the near-linear family from
[equal fibers](equal-fibers.md#2-a-common-value-with-separately-injective-neighbors)
if its external prime input is used. Let
$D_*=D+\lceil\log_2\ln X\rceil$ and call a class of equal
$P_{c+1}\bmod2^{D_*}$ an atom. Write $\nu=v_2$.
For distinct members $c,c'$ of one atom put
$$
  p_i=P_{c+i}-P_{c'+i},\qquad
  t_i=s_{c+i}-s_{c'+i},\qquad d=a_{c+1}-a_{c'+1}.
$$
Then
$$
    p_1=4p_{-1}+d,\quad 0<|d|<2^{D-2},\quad
    m=1+\nu(p_{-1})=\nu(d)-1 .
$$
In particular the first three levels are $m,m+1,m+2+G$,
where $G\ge D_*-\nu(d)$, and the third is an exact tie.
These are full prefix levels. We assert a corresponding
finite-column conclusion at the last slot only if that level
is within the column length.

There is a quantitative consequence for **one common anchor**.
If an atom has $H\ge X^\alpha$ members, $0<\alpha<1$ fixed,
take fixed positive $\beta,\gamma,\tau$ with
$\beta+\gamma+\tau<\alpha$. All but $o(H)$ anchors in the
atom admit at least
$$
      (\alpha-\beta-\gamma-\tau-o(1))\log_2 X
$$
different first levels $m\ge\beta\log_2 X$, each with at least
$X^\tau$ partners in that atom and with $G\ge\gamma\log_2 X$.
Thus avoiding long jumps on the full prefixes in a large fiber
forces a dispersion much stronger than (1).

Indeed the $P_{c-1}$ at precision $D$ are distinct in this
atom by the displayed identity. In their low-bit tree call a level
rich if its opposite child has at least $\lceil X^\tau\rceil$
leaves. By the [binary tree count](many-splits.md#2-counting-levels-with-many-choices),
all but $o(H)$ paths have at least
$(\alpha-\tau-o(1))\log_2 X$ rich levels. For example subtract
$4\log_2\ln X$ from $(\alpha-\tau)\log_2 X$ in applying the count.
Deleting the bottom $\lceil\beta\log_2 X\rceil$ and top
$\lceil\gamma\log_2 X\rceil$ levels gives the assertion.
One may space the centers first by a polylogarithmic factor if
needed, at subpower cost in the atom size.

If $S$ is rational, then for every such atom and all large
scales we have exactly
$$
 t_1=0,\qquad t_0=d/2,\qquad t_{-1}=d/4,\qquad
            |t_{-1}|/2^m=\tfrac12 |d/2^{\nu(d)}| .
$$
Indeed for its fixed odd denominator part $q$,
$q(p_1+t_1)\in2^{D_*}\mathbb Z$ eventually, and
$|qt_1|=O_q(X)=o(2^{D_*})$. The recurrence gives the rest.
In this case the high jump is necessarily hidden at every
comparison depth in the indicated range, since the third prefix
difference is divisible by $2^{K+2}$ for every $K\in[X,1.05X]$ at large scales.

Suppose instead that $S$ is irrational. There are unbounded
integer scales at which every pair in **every** such atom
satisfies
$$
      1+\nu(p_1)\le Y+\lceil10\log_2 X\rceil,\quad
      N=\lfloor2.4X\rfloor,\quad Y=\lceil .3X\rceil+1 .         \tag{2}
$$
Indeed apply [the successive-scale test](narrow-prime-collisions.md#1-an-exact-test)
with endpoint multiplier $2|2^{c-N}-2^{c'-N}|$ and delay
one. It is nonzero and below $2^{Y+\lceil2\log_2 X\rceil}$.
The proof there applies since $N-1-Y-10\log_2 X\to\infty$,
the increments of $N,Y$ are bounded and the tail difference
is $O(X)$. For any prescribed narrower interval $[N,N+Y]$
obeying these same conditions one may replace $N,Y$ accordingly
in (2), but there is no assertion that a large atom must lie
in this narrower interval.

In particular for the whole interval, if any atom contains a
pair, its last split is visible by depth $K$ at those scales, and its normalized error is
$O(X2^{-D_*})=o(1)$. The first two splits double as usual.
For each pair the [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/\ln X$ depths. For a fixed
anchor take equally many partners at each selected rich level.
Among depths giving a prime $3\bmod4$ at the anchor, the
fraction losing a given partner is $O(\ln\ln X/\ln X)$ by
[the two-prime upper sieve](prime-fiber-levels.md#5-many-depths-simultaneously)
if both current positions are odd. One may take a largest
parity class of centers in the atom before applying the tree
argument to ensure this proviso, retaining at least half
the members. Averaging over depths keeps at least half the partners at all but $o(\ln X)$
selected levels simultaneously at $\gg X/\ln X$ depths.

## 4. Short jumps imply near-injectivity

Take any family as in Section 3 of size $N=X^{\sigma+o(1)}$,
$\sigma>0$. Let $g_0$ be the maximum gain $G$ among its
pairs in the same atom, with $g_0=0$ if there are none.
Within an atom the distinct integers $a_{c+1}$ agree modulo
$2^{\max(0,D_*-g_0)}$ by the inequality $G\ge D_*-\nu(d)$.
Thus the maximum atom size is
$$
                 H\ll 1+2^{g_0}X/2^{D_*}.
$$
This is a bound in terms of *full* prefix jumps, even those
which could be invisible at finite depth. It needs no assumptions
on $S$.

For example suppose the near-linear family ($\sigma=1$) has
only $g_0=o(\ln X)$ at a sequence of scales. Then $H=X^{o(1)}$
and at those scales there are $X^{1-o(1)}$ disjoint pairs
split at the specified slot $+1$ by level $D_*$ with absolute
error $X^{o(1)}$. More precisely these pairs can have first
differing bit at $+1$ above any prescribed integer
$b=o(\ln X)$. Bin $s_{c+1}$ to width
$X H 2^b (\ln X)^2/N$ and group also by the $b$ low bits
of $P_{c+1}$. Take maximal matchings of distinct full labels
within these groups. At most $H$ remain unmatched per group
and the total loss is $o(N)$. The usual odd pairing holds at
$\gg X/\ln X$ common depths after a logarithmic loss.

Conversely an atom of size $X^{\alpha+o(1)}$, $\alpha>0$,
forces $g_0\ge(\alpha-o(1))\log_2 X$, with the many-level
strengthening in Section 3. This leaves open which alternative
occurs and does not imply vanishing normalized error.

## 5. A larger family on the selected side

Before pigeonholing on the two totients, the two possible
centers $c=n-1,n+1$ take at most $X^{\alpha+o(1)}$ and
$X^{\beta+o(1)}$ different totients respectively, where
$$
  (\alpha,\beta)=(39/64,3/8)\quad\text{or}\quad (3/8,0),
  \qquad \lambda=1-\alpha-\beta .
$$
One obtains a stronger size alternative by using the graph
with vertices $(a_{n-1},A_n)$ and $(a_{n+1},B_n)$.
It is still simple by exactly the same identity.
For $N=X^{1-o(1)}$ edges put
$T_L=2\sqrt N X^{(\beta-\alpha)/2}$ and
$T_R=2\sqrt N X^{(\alpha-\beta)/2}$.
At most $N^2/(T_L T_R)=N/4$ edges have both degrees
above their respective thresholds. Take one common low-degree
side on $\ge3N/8$ edges, and pigeonhole only on the totient
on that side. Thus at least one of the following is available,
with the same odd-shift injectivity and the same multiplicity
bound for exact tails as for the indicated labels.

* A family of size $X^{1-\alpha-o(1)}$ on the left with maximum
  label multiplicity at precision $D$ at most
  $X^{1-\alpha-\lambda/2+o(1)}$.
* A family of size $X^{1-\beta-o(1)}$ on the right with maximum
  label multiplicity at precision $D$ at most
  $X^{1-\beta-\lambda/2+o(1)}$.

In particular with the stronger prime input either we keep
a near-linear family with maximum multiplicity $X^{11/16+o(1)}$
or a family of size $X^{5/8-o(1)}$ with maximum multiplicity
$X^{5/16+o(1)}$. In either case the saving relative to the
family size is $X^{5/16-o(1)}$.

## 6. A split at the specified step after doubling

Fix $b,r\ge0$ with $b+r<\lambda/2$. At each sufficiently
large scale there are $\gg X/\ln X$ common depths
$K\in[X,1.03X]$, each with $X^{1-o(1)}$ disjoint pairs
$c>c'$ as above satisfying
$$
 \begin{aligned}
  \varphi(c)&=\varphi(c'),&
  a_{c-1-K}-a_{c'-1-K}&\equiv1\pmod 2,\\
  b\log_2 X &< m=1+v_2(P_{c+1}-P_{c'+1})\le D,&
  |s_{c+1}-s_{c'+1}|&\le X^{1-r}.
 \end{aligned}
$$
One common $m$ works for these pairs. On the same positions
$c-1-K,c'-1-K$ at depths $K,K+1,K+2$ the two differences
double at the first transition and the last depth has an
exact midpoint at level $m$. This does not assert that the
first two levels are visible or that the last transition is
a tie.

Indeed take the common side of low degree in Section 5 **before**
pigeonholing on its totient. Write $\zeta=\alpha$ on the left
and $\zeta=\beta$ on the right. Group by $a_c$, the low
$\lfloor b\log_2 X\rfloor$ bits of $P_{c+1}$ and a bin of
width $X^{1-r}$ for $s_{c+1}$. In each group take a maximal
matching between distinct labels modulo $2^D$. Any remaining
vertices in a group have the same label and the same $a_c$,
so their number is at most the degree bound on the chosen side.
The total loss is at most
$$
 X^{\zeta+b+r+o(1)} X^{1-\zeta-\lambda/2+o(1)}=o(N).
$$
Pigeonholing the exact level costs $O(\ln X)$. The
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ suitable depths per pair and hence as
many common depths retaining $X^{1-o(1)}$ pairs each. The
positions are legal throughout and $D<K$. This proves the claim.

Taking $b$ slowly to zero with $b\ln X\to\infty$ and $r$ slowly
to $\lambda/2$ gives a growing $m$ and absolute error at most
$X^{127/128+o(1)}$, or $X^{11/16+o(1)}$ with the stronger input.
These bounds still allow a growing normalized error.
