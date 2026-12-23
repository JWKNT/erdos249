# Where an unsplit pair test forces short periods in the binary digits

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$, with fractional digits
indexed from one and the terminating convention at dyadic rationals.
Use $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 A_i(d)=\sum_{j=0}^{d-1}2^j a_{i-j}\pmod{2^d}.
$$
Let $X$ run through large integers, $L=\ln\ln X$, $k=\lfloor2L\rfloor$,
$r=\lceil\log_2(XL)\rceil$. Take $g=\lfloor c\sqrt{\ln X}\rfloor$
with $c>0$ a sufficiently small absolute constant as in
[the affine bound](affine-pairs.md), and put
$$
 I=[\lceil 9X/4\rceil,\lfloor11X/4\rfloor]\cap\mathbb Z,
 \qquad D=\lfloor Xe^{-g/100}\rfloor,\qquad
 H=\lfloor Xe^{-g/50}\rfloor.
$$
A split means a pair of distinct endpoints in $I$ with equal
labels at $r$ but different labels at $D$. Put
$$
 E=X2^{-2L}\exp(\kappa\sqrt L)L^{16},
 \qquad \kappa=-\sqrt6\int_0^\infty \ln\Phi(t)\,dt
$$
as in [the rare endpoint estimate](rare-pairs.md), where $\Phi$
is the standard normal distribution function. Here
$\log X\ll H=o(D)$, $D=o(E)$ and $E=o(X)$.

**One-scale implication.** If there is no split, there are disjoint
intervals in $I$, at most $O(1+E/D)$ in number, covering all but
$O(E)$ positions. On each interval the corresponding digits of $S$
agree with a periodic word of period at most $2H$. The total number
of length-$|I|$ binary strings admitting this description is at
most $2^{O(E)}$.

**Multiple-scale implication.** If $S$ is irrational, at unbounded
$X$ there is a subinterval of $I$ of length at least $D/2$ in
which, apart from $O(Xe^{-g/3})=o(D)$ endpoints, each label at
$D$ occurs only once in the whole of $I$. If there is also no
split at such a scale, the same uniqueness holds already at $r$.

In particular suppose that for every sufficiently large $X$,
every subinterval of $I$ of length $\lceil D/2\rceil$ contains
at least $Xe^{-g/4}$ endpoints whose labels at $r$ occur at least
twice in $I$. Under this recurrence hypothesis, irrationality
is equivalent to splits at unbounded scales with the upper
precision $D$ above. The hypothesis concerns only the low labels.
Independently of it, failure of the periodic description at
unbounded scales also suffices for splits. We do not establish
either of these sufficient conditions for the actual series.

Each split gives a signed two-column difference at its first
differing precision $r<m\le D$, equal to $2^{m-1}$ modulo $2^m$.
Indeed for $0.95X\le K\le X$ the columns $i-K$ and $j-K$ lie
in $[K+3,2K+2]$ and their length-$K$ weighted sums reduce to
$A_i(m)$ and $A_j(m)$. As in [the pair criterion](pair-split.md#4-obtaining-the-odd-pairing)
one can also require an odd current pairing for $\gg X/\ln X$
choices of $K$. Conversely rationality precludes all such splits
for sufficiently large $X$, by [the tail identity](pair-split.md#2-when-the-equality-persists).

## 1. A line or a short period

Partition $I$ into consecutive blocks of length $H$, with possibly
a shorter last block. For a full source block starting at $a$ and
any target block starting at $b$ (possibly the same block), call
$(u,v)$ a match if $i=a+u$ and $j=b+v$ belong to the respective
blocks, $i\ne j$, and $A_i(D)=A_j(D)$. Mark a full source block
if for some one target block there are two matches with different
values of $v-u$.

Across **all** unmarked full source blocks the total number of
ordered matches is
$$
                         O(X e^{-g/3}).                 \tag{1}
$$
Indeed for each ordered block pair in this count the matches,
if any, lie on one line $j-i=\delta\ne0$. The single-line
estimate [(3) for affine pairs](affine-pairs.md), applied
with $y=(1,0,\ldots,0)$, bounds the number for any prescribed
$\delta$ by
$$
            O\left(Xe^{-g/2}+\frac{Xg}{D-\log_2 X}\right),
$$
uniformly, so we may sum over the $O((X/H)^2)=O(e^{g/25})$
lines selected from these blocks. This proves (1).

Suppose now that a source block is marked by matches
$(u_1,v_1),(u_2,v_2)$ into the same target block. Write
$x_a=2^{a-D-1}S$, and similarly for $b$. Since
$$
 A_i(D)\equiv 2^{i-1}S-s_i\pmod{2^D},\qquad
 s_i=\sum_{j\ge1}2^{-j}a_{i+j}\le(i+2)/2,
$$
each match implies
$$
      \|2^{u_t}x_a-2^{v_t}x_b\|_{\mathbb R/\mathbb Z}
              \le 2X2^{-D}\qquad (t=1,2).
$$
Eliminating $x_b$ gives
$$
  \|(2^{u_1+v_2}-2^{u_2+v_1})x_a\|_{\mathbb R/\mathbb Z}
           \le 4X2^{H-D}.
$$
The absolute difference $p$ of the two exponents is between
one and $2H$. Multiplying by a power of two to raise the
smaller exponent to $2H$ gives
$$
    \|(2^p-1)2^{2H}x_a\|_{\mathbb R/\mathbb Z}
       \le4X2^{3H-D}<2^{-(D-4H)}.                       \tag{2}
$$

Consequently the digits on
$$
             J_a=[a-D+2H,a-2H)\cap\mathbb Z
$$
agree with a two-sided periodic word of period $p\le2H$.
Indeed the fractional part of $2^{2H}x_a$ is within
$2^{-B}/(2^p-1)$ of $j/(2^p-1)$, where $B=D-4H$ and
$0\le j\le2^p-1$. If the latter is interior to $(0,1)$,
its distance from the grid $2^{-B}\mathbb Z$ is at least
$2^{-B}/(2^p-1)$, so the first $B$ digits are the same as
those of the periodic fraction. At the two boundary values
these digits are respectively all zero or all one. The
starting index of the $B$ digits is exactly $a-D+2H$.

Two such intervals with starting indices at distance at most
$D-8H$ overlap in at least $4H$ digits, so their periodic
extensions agree everywhere. In fact if two words of periods
$p,q$ agree on $p+q$ consecutive positions then the first word
is invariant under the $q$-shift on $p$ consecutive positions,
hence everywhere, proving agreement globally.

## 2. Counting the exceptions

Assume no split. Put $\rho=\exp(-\kappa\sqrt L)L^{-15}$.
By [(1) of the rare endpoint estimate](rare-pairs.md#1-selecting-endpoints)
at least $\rho H$ endpoints in each full block have $A_i(r)$
a multiple of $2^k$. Among those in the unmarked blocks,
all except $O(Xe^{-g/3})$ have unique labels in $I$ already
at $r$, by (1) and the no-split assumption. There are only
$2^{r-k}$ possible multiple labels. Thus the total length
of the unmarked full blocks is at most
$$
             \rho^{-1}\left(2^{r-k}+O(Xe^{-g/3})\right)
                       =O(E).                         \tag{3}
$$

Group the marked blocks in order by joining consecutive marked
starts at distance at most $D-8H$. Between two groups there
are more than $D-9H>D/2$ unmarked positions, so there are
$O(1+E/D)$ groups. In a group whose first and last starts
are $a_0$ and $a_1$, the digits agree with one periodic word on
the union of all the $J_a$ there, and hence on
$$
              [a_0-D+2H,\ a_1+H-D+2H).
$$
These smaller intervals are disjoint across groups. They
cover the translation by $-D+2H$ of every marked block.
Intersecting with $I$ loses at most $O(D)$ further positions
from $I$ beyond the $O(E)$ unmarked positions and the possible
partial block of length $<H$. This proves the first assertion.
Specifying endpoints, periods and seeds costs at most
$O((1+E/D)(\log X+H))=O(E)$ bits. The uncovered digits cost
another $O(E)$ bits.

## 3. Changing scale

Without assuming anything about low labels, suppose at every
sufficiently large $X$ there is no run of consecutive unmarked
full blocks of total length at least $D/2$. All marked blocks
then form one group since $D/2+H<D-8H$. The first and last
marked starts are within $D/2+2H$ of the respective boundaries
of $I$. Thus their common periodic extension agrees with the
digits of $S$ throughout $[2.3X,2.7X]\cap\mathbb Z$ for large
$X$, because $D=o(X)$. The intervals at $X$ and $X+1$ overlap
in $\gg X$ digits, exceeding the sum of the two period bounds.
The extensions therefore agree everywhere by Section 1, forcing
eventual periodicity and rationality. Under irrationality, at
unbounded scales there must instead be such a run. Applying
(1) on the run proves the multiple-scale assertion.
