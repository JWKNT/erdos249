# Two matched edges at square-root-log precision

Write $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ for $i\ge3$. Use
$$
 W_i=2a_i+a_{i+1},\qquad T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}.
$$
Extend $W,T,A,P$ linearly to signed centers, using $A([i])=a_i$
and $P([i])=P_{i-1}$. An edge $e=[n]-[v]$ has $n>v$ and $W_n=W_v$.
We compare two edges by $y=e-e'$. In particular $W(y)=0$, so
the three labels and errors are
$$
   P(y),\ 2P(y)+A(y),\ 4P(y),\qquad
   T(y),\ 2T(y)-A(y),\ 4T(y).
$$

## 1. Results

There are absolute constants $c,c_1,c_2>0$ with the following
properties. Put
$$
 R_0=\lfloor2B-B^{4/5}\rfloor,\quad
 H=X\exp(-c_1 L/\sqrt{B\ln B}),\quad r=R_0+u
$$
for a nonnegative integer $u$. For every large $X$ and all
$\lambda\ge0$ with $u\ln2+\lambda\le c\sqrt L$, there are
$X^{1-o(1)}$ pairwise disjoint quadruples in $[2.4X,2.7X]$
of diameter $\le H$, consisting of two edges $e,e'$ with
**different** common $W$ values, such that $y=e-e'$ satisfies
$$
 \begin{gathered}
  r<m=1+v_2(P(y))\le 4H,\qquad
  1+v_2(A(y))\le r-B/3,\\
  X\exp(-\lambda-u\ln2-B)<|T(y)|\le X\exp(-\lambda).
 \end{gathered}                                                   \tag{1}
$$
The two edges separately have visible strict returns with
entering level in $(R_0,4H]$ and middle level below $R_0-B/3$.
The four signs give equal signed normalized endpoint errors,
bounded in magnitude by $X\exp(-\lambda-u\ln2)$. Each quadruple
has $\gg X/L$ choices of $K\in[X,1.03X]$ with just one designated
center odd in the current pairing at positions $i-1-K$.
There are $\gg X/L$ common depths supporting $X^{1-o(1)}$
disjoint quadruples each.

There is also an **unconditional precision bound without visibility**.
One may take $0\le u\le c_2 L$ and $0\le\lambda\le c\sqrt L$
if one drops the lower bound on $|T(y)|$ and the upper bound on
$m$ in (1). In particular one has a strict drop with a fixed
power saving on the normalized endpoint error for the full
prefixes by choosing $u=\lfloor c_2 L\rfloor$. We still obtain
the small diameter, individual visible edges and odd pairing.
Under irrationality [the two-edge visibility
argument](comparing-returns.md#3-visibility-and-the-interior-dichotomy)
also gives $m\le\lfloor .9X\rfloor$ at unbounded integer scales.
The power bound $X^{1-\Omega(1)}$ still grows, so there is no
converse here.

## 2. A real window on a prime line

We first extend the [real window estimate](chen-windows.md)
to $\Lambda\le 3c\sqrt L$. Use two distinct affine forms
$n(t),v(t)$ of positive slopes with values in $[2.4X,2.7X]$
on an interval of $V\ge X^\delta$ consecutive parameters, and
four further affine forms of nonzero slopes and distinct rational
roots required to be primes above $X^\delta$. All coefficients
are integers of size $X^{O(1)}$, and $\delta>0$ is fixed.
We take the four prime forms to be $n,n+1,v,v+1$ each
divided by a positive integer. Set $J_0=\lceil B^2\rceil$.
Call the line regular if at most $B^{10}$ primes in
$(\exp(B^{1/3}),L^2]$ divide either slope or any nonzero
determinant among
$$
               n+j,\ v+j\qquad(0\le j\le J_0+1).
$$
Here we refer to the slopes of $n,v$.
For any real $z$, impose
$$
       |(T_{n+2}-T_{v+2})/X-z|\le e^{-\Lambda}.
$$
On a regular line the count of parameters obeying this and
the four primality requirements is
$$
            \ll V L^{-4}\exp(-\Lambda+o(B)).                  \tag{2}
$$
On every line we have the same bound with $O(B)$ replacing
$o(B)$, uniformly in $z$. The constant $c$ may be taken small
enough in terms of the fixed length exponent $\delta$.

### 2.1. Comparison including the small prime tests

Take $D=3c\sqrt L$, $J=\lceil10D\rceil$ and $Z=e^{5D}$.
Divide the parameter interval into $\lceil e^{3D}\rceil$
pieces of nearly equal lengths $V_0$, and freeze the prefactors
at any representative $t_*$ of a piece. Define
$$
  F(w)=\prod_{p\le Z,\ p\mid w}(1-1/p),\qquad
  R=\sum_{j=2}^{J+1}2^{-j}
     \left(\frac{n(t_*)+j}{X}F(n+j)
               -\frac{v(t_*)+j}{X}F(v+j)\right).
$$
The difference from $(T_{n+2}-T_{v+2})/X$ is
$O(2^{-J}+L/Z+e^{-3D})=o(e^{-D})$.

At primes $p\le Z$ use independent uniform residues of $t$.
Record the hit pattern of the $2J$ tail forms and the four
prime forms. Impose the four nonvanishing conditions at each
such prime. Their independent probability over all these primes
is at most $B^{O(1)}(\ln Z)^{-4}$, since the slope and determinant
product of the four forms has logarithm $O(L)$. Indeed the
primes dividing this product cost at most $B^{O(1)}$ by
splitting at $L^2$ and using Mertens. Ignore a line if the
probability is zero. Given survival, the residues remain
independent, uniform outside at most four disallowed classes
per prime.

The [band comparison of the finite records](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
gives a nonnegative upper expansion of the joint event of
survival and $|R-z|\le2e^{-\Lambda}$. Its mean in the
independent model exceeds the desired probability by at most
$O(e^{-3D})$, and it has at most $\exp(CD^2)$ signed CRT tests
for an absolute $C$. To see the constants directly, at primes
through $8J+20$ record the entire residue. Above this there
are at most $2J+4$ hit residues per prime after deterministic
outcomes are removed. The expected number of hits on a band
$(Z^{2^{-i-1}},Z^{2^{-i}}]$ is $O(D)$. Bound overflow by the
factorial moment of order $b+1$ for the least even $b\ge C'D$.
For records with at most $b$ hits per band prescribe the hit
residues and apply even inclusion-exclusion through order $b$
to the remaining primes of each band. Their no-hit probability
is at least $e^{-O(D)}$. Taking $C'$ large makes the relative
excess $\le e^{-5D}$ per band by the factorial moment bound.
Summation uses disjoint record probabilities. The number of
tests including multiplicities is at most $\exp(O(D^2))$
since there are $O(\ln D)$ bands, each using at most $2b+1$
primes, and $\sum_i 2^{-i}\le2$.

Multiply by the [upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
for the four prime forms at $Z<p\le V_0^\sigma$, with fixed
$\sigma>0$ sufficiently small. Its mean is
$\ll(\ln Z/L)^4$ and its expansion has at most $V_0^{1/2}$
tests. The primes in the two expansions are disjoint. Choosing
$c$ small enough, CRT rounding therefore costs $O(V_0^{3/4})$,
negligible even at $\Lambda=D$. It remains to bound the window
probability in the independent model **conditional on survival**.

### 2.2. Fourier decay at every relevant scale

Put $w=|u|$. For $e(x)=\exp(2\pi i x)$ we have
$$
         |\mathbb E e(uR)|\ll w^{-2},\qquad w\le e^D,          \tag{3}
$$
for $w\ge e^{\sqrt B}$ on regular lines, or $w\ge e^{C_0B}$
on all lines for a sufficiently large absolute $C_0$.
We give the details justifying the frequency dependence and
the conditioning in the [marked-prime proof](chen-windows.md#2-fourier-estimate-with-excluded-primes).

At frequency $w$ keep only shifts through
$J_w=\lceil8\ln w\rceil$ with a change $O(w^{-3})$ in the
characteristic function. In the band
$w^\alpha<p\le w^{1/2}$, for a sufficiently small fixed
$\alpha>0$, omit primes dividing the two slopes or any
nonzero determinant of slots $0,\ldots,J_w$ on the two sides.
The omitted reciprocal mass is $O(w^{-\alpha/3})$.
Indeed for $w\le e^{C_0 B}$ regularity bounds the loss
through $L^2$ by $B^{10}w^{-\alpha}$ and beyond it the loss
is $O(J_w^2L/\max(L^2,w^\alpha))\ll w^{-\alpha/3}$.
For $w\ge e^{C_0B}$ use $O(J_w^2 L/w^\alpha)$ directly,
taking $C_0>10/\alpha$.
At every remaining prime the four excluded roots are distinct
since the prime forms divide their corresponding affine forms
up to a fixed integer factor, and those affine slopes are units.
The multipliers here may depend on $X$.

When slopes differ, choose $\gg\ln w$ private roots in the
larger-slope form among $2\le j\le (\log_2 w)/4$. If the
slopes are $N>V'$ use those with
$N/(N,V')\nmid n(0)+j$ as in
[the root calculation](chen-tail.md#3-deleting-one-prime).
These avoid all four excluded roots. At equal slopes start
with the larger form, and in each shared slot combine identical
Euler products, with relative factor $1-2^{-h}\ge1/2$ where
$h$ is the positive integral shift. Such early roots avoid
the excluded roots as well. Thus at each available prime the
probability of a hit on any specified available root is $1/(p-4)$.
The chance of missing all but a fixed number of the early roots
is $O(w^{-4})$ for small enough $\alpha$, by summing over
possible hit sets and using the reciprocal mass
$\ln(1/(2\alpha))+o(1)$ in this band. The total number of
occupied primes in the band among retained slots is
$O_\alpha(\ln w)$ outside probability $O(w^{-4})$ by the
factorial moment estimate.

One detail for the longer prime cutoff is the lower bound
on each product $F$. The primes through $L^2$ cost at most a
factor $O(B)$ by Mertens. Among primes above $L^2$ dividing
a slope the reciprocal mass is $O(1/L)$. At the rest each
hit on a fixed slot has probability $\le 2/p$. Thus the
sum of $1/p$ over hits in a given slot from this last set
has exponential moment at parameter $L$ at most
$\exp(O(L\sum_{p>L^2}p^{-2}))=O(1)$.
For the marking proof condition first on residues **outside**
the band. Except for probability $O(J_w e^{-L})$ their
products at all retained slots are $\gg 1/B$. Inside the band
the bound on the number of occupied primes makes the additional
loss $1+o(1)$, also after deleting or restoring a fixed
number of marks.

Mark one hit prime uniformly at each of the first $l$ hit
early roots for a sufficiently large fixed $l$. Delete these
hits and sum over their possible restorations. If there are
$b_p$ available distinct roots at $p$, the weight ratio per
restoration is $1/(p-4-b_p)$, with $b_p=O(J_w)$ constant
through the available band. Uniform marking factors depend only
on the hit counts, and the choices of the first $l$ roots and
the cap on the number of occupied primes are unchanged by
varying the restored labels. The phase factors are
$e(\pm v_*/p)$, one per mark with
$w^{3/4}/B\ll v_*\le 4w$, since marked groups use disjoint
slots. By [the reciprocal-prime estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation each restoration sum is $O(w^{-\xi})$
for a fixed $0<\xi<\alpha/3$. Indeed at dyadic scale $P$
the ratio $v_*/P$ lies between $P^{1/4}$ and $P^{O(1/\alpha)}$.
The exclusions, occupied primes and denominator change cost
$O(w^{-\alpha/3}+J_w w^{-\alpha})$.
A coincidence of $j\ge2$ prime labels contributes at most
$O_j(w^{-\alpha(j-1)})$ by absolute values, so enforcing
distinctness by inclusion-exclusion preserves the product
bound. Taking $l\xi>4$ absorbs the $O_l((\ln w)^l)$ root choices,
as the remaining assignment probabilities sum to at most one
for each list. This proves (3).

The squared-sinc majorant from the same marked-prime proof
now gives conditional window probability
$\ll\exp(-\Lambda+\sqrt B)$ on regular lines and
$\ll\exp(-\Lambda+C_0 B)$ on all lines. Together with the two
sieve means this proves (2) in both forms.

## 3. A shifted and localized line bound

Use the **unweighted** choice of
[the short-gap construction](chen-short.md#1-a-larger-pool-of-primes),
with $s=\lfloor\nu\sqrt{B\ln B}\rfloor$ for a sufficiently
large fixed $\nu$, $R=X^{\epsilon_0/s}$ and fixed hierarchy
$0<\epsilon_0\ll\epsilon_1\ll\epsilon_2\ll\epsilon_3$ there.
Let $G=2^s G_o$ and $\mathfrak P$ be the multiplier mass there.
Define
$$
        M=X\mathfrak P/L^2,\qquad E=XG\mathfrak P^2/L^4.
$$
Here $M,E=X^{1-o(1)}$ and $E/M\to\infty$ by (2) there.
Use the sample of (3) there of size $\gg M$, keeping one
prime or semiprime type. Thus $2^{R_0}\mid P_{n-1}$ at every
center, $G\mid 2W_n$ and
$$
            a_n=(G/2)C(p-1),\qquad n=cp .
$$
In this section $C$ is the odd integer $\varphi(c)/G$, and
$c$ in $cp$ is a multiplier. The small constant in (1) is
unrelated. Use
$$
          D(e)=2A(e)/G=C(p-1)-C'(p'-1),\qquad
          Z(e)=4T(e)=T_{n+2}-T_{v+2}.
$$
The second identity follows from $W(e)=0$.

For any integer $a$, real $z$, interval $I$ of length $Y$
with $H/4\le Y\le X$ and $k\le 2c_2 L$ a nonnegative integer,
the count of edges in the sample satisfying
$$
     n\in I,\qquad D(e)\equiv a\pmod{2^k},\qquad
             |Z(e)/X-z|\le e^{-\Lambda}
$$
is at most
$$
      E\frac YX (k+1)2^{-k}\exp(-\Lambda+o(B)),
                  \qquad 0\le\Lambda\le 3c\sqrt L.             \tag{4}
$$
Constants are chosen after fixing the parameters of the short-gap
construction. In particular take $c_2$ sufficiently small compared
to $\epsilon_1$ and the line length exponent there.

Here are the details of the uniformity. Start from
[the length and determinant estimates](chen-short.md#3-the-length-and-determinant-estimates),
with their $j,t,t',Z_*,Z_*',g,J,H,H',D_0$ locally, so $H,H'$
in the arithmetic below denote slopes. In the variable $2W_n/G$
the increasing map to $n$ has slope $cut/H\asymp G$ by (4)
of [the variable multiplier calculation](chen-variable.md#2-a-uniform-collision-bound).
Thus the interval bound on a common line acquires a factor
$Y/X$. A translated congruence uses precisely the same step
multiplier $2^k/J$ if soluble. The resulting length bound is
$$
              \ll \frac{YG}{cd c'd'2^k}
                         \frac{gJ}{Z_* Z_*' t t'} .              \tag{5}
$$
The unrounded right side still exceeds a fixed power of $X$
even throughout the larger $k$ range. We may discard all lines
with fewer than $X^{\delta/2}$ parameters exactly as there,
where $\delta$ is the original semiprime exponent margin.
Their total size is $O(X^{1-3\delta/2+O(\epsilon_3)})$
by counting lines. Likewise the exceptions $D_0=0$ or
$t=t'$ on distinct fixed tuples cost $X^{1-\Omega(1)}$ even
ignoring the translated congruence, window and localization,
by the same argument using $Z_1=X^{\epsilon_1}$.
These savings precede the choice of $c_2$ and suffice in (4).
Apply Section 2 with length exponent $\delta/2$ to the other
lines, since each of $n,n+1,v,v+1$ is a fixed integer times
its prime variable. The four roots are distinct as checked in
the short-gap proof.

For $D_0\ne0$ the progression sum (5) of that proof remains
$$
              \sum_{t,t'} gJ/(tt')\le (k+1)B^{O(1)} .         \tag{6}
$$
In fact $|D_0|\le T_{\min}^{1/10}$ as there, with $T_{\min}$
the lower bound on $t,t'$. Take $c_2$ small enough that all
moduli $m2^{k+O(1)}$ for odd $m\mid D_0$ are below
$T_{\min}^{1/5}$. The same Brun–Titchmarsh bound still applies.

We check that the lines failing regularity have total weight in
(6) at most $(k+1)\exp(-B^3)$. This is needed since one cannot
afford to bound $J$ by $2^k$ throughout this larger range.
Use [the determinant test](chen-short.md#4-bad-lines-with-large-determinants)
with slots $0,1$ included. Fix the exact $m=g/4$.
If $m$ has at least $B^7$ prime factors in
$(\exp(B^{1/3}),L^2]$, insert $2$ per such factor into the
divisor sum in (6), giving a factor $2^{-B^7}$ with the same
$B^{O(1)}$ Euler product bound. Otherwise, as there,
$O(B^7)$ primes in this band divide $mbb'$, with $b,b'$ the
fixed factors multiplying $(t-1)(q-1)$ on the two sides.
At all remaining primes $\ell$, the test exceptions are contained
in residue pairs of density $O(B^4/\ell)$ in $(t,t')$.
Indeed the Laurent root formula there holds also at slots 0
and 1, with the same nonzero linear coefficient $-b$.
The translated congruence only changes the affine parameter.
At $\ell\nmid HH'$ the change is invertible since its
additional step factor is a power of two.

To see the bound with $J$ retained, majorize $gJ$ by
$4m\sum_{i=0}^k 2^i\mathbf 1_{2^{i+2}\mid E_*}$, where
$E_*$ is the numerator denoted $E$ in
[the common step formula](chen-variable.md#2-a-uniform-collision-bound).
Both variables lie in a prescribed class modulo $m$ each,
and for fixed odd $t'$ the 2-adic condition restricts $t$ to
one class modulo $2^{\max(0,i+2-1-3j)}$ by
[the progression sum](chen-variable.md#4-summing-the-progression-weights).
Thus the density of this combined condition among all integer
pairs is $O(2^{-i}/m^2)$, treating parity explicitly.
At least $h=\lceil B^7\rceil$ further exceptional primes as
above are necessary. The combined CRT modulus per coordinate
is $\le m2^{k+O(1)}L^{2h}\le T_{\min}^{1/4}$.
Count all integers on full dyadic boxes, allowing a fixed
factor for rounding. The reciprocal cost per box is
$$
          \ll \frac{2^{-i}}{m^2 h!}
            \left(CB^4\sum_{\ell\le L^2,\ \ell\ \mathrm{prime}}
                              1/\ell\right)^h
             \ll \frac{2^{-i}}{m^2}\exp(-B^6) .
$$
Multiply by $4m2^i$, use $\sum_{m\mid |D_0|}1/m\le B^{O(1)}$,
and sum over $i$ and $O(L^2)$ boxes. This proves the asserted
exceptional cost. The weaker version of (2) on exceptional
lines loses only $\exp(O(B))$ relative to regular lines,
so summing (5) proves (4) using the two multiplier masses
and the bounded reciprocal sums of the fixed auxiliary primes.

## 4. Matching two edges

Choose $c_1$ small enough that $Xs/R=o(H)$, returning to
the notation of Section 1. Every edge has gap $O(Xs/R)$
by [the short-gap estimates](chen-short.md#6-matching).
On **any** subset with at least a fixed positive multiple of
$M$ centers there are $\gg E$ edges. This follows from
Cauchy–Schwarz on $O(X/G)$ possible $W$ values, since
$M^2 G/X=E$ and $E/M\to\infty$. One may trim the initial
sample to size $\asymp M$. Discard edges for which
$$
          2^{\lfloor B\rfloor}\mid D(e)\qquad\text{or}\qquad
                        |Z(e)|\le X e^{-B}.
$$
The loss is $o(E)$ by (4), using a fixed number of unit
windows for unrestricted $Z(e)/X$. The retained edges each
enter above $R_0$ and have $1+v_2(A(e))<s+B<R_0-B/3$.
Keep exactly $\asymp E$ of these edges.

Group them according to the following three data.

* The interval of length $H/2$ containing their larger center,
  in a fixed partition.
* The residue of $P(e)$ modulo $2^r$. There are at most $2^u$
  choices.
* The bin $\lfloor Z(e)e^\lambda/X\rfloor$.

The number of ordered pairs within groups is at least
$$
                   \gg E^2(H/X)2^{-u} e^{-\lambda}.             \tag{7}
$$
We can exclude edges with the same $W$ value as one another.
Indeed a fixed $W$ permits at most $X^{1/2-\delta+O(\epsilon_3)}$
centers. After fixing $(c,d,z_1,z_2,z_3)$ and the smaller prime
of the semiprime if needed, $W$ determines $p$ by the affine
formula. This proves the stated bound by counting those choices.
Hence each edge has $O(X^{1-2\delta+O(\epsilon_3)})$ potential
partners of the same $W$, negligible in (7) for small enough
$c_2$. This also removes all overlaps of endpoints.

Put $k=\lfloor r-s-B/3\rfloor$. For each edge apply (4) to
the other one with $a=D(e)$, $z=Z(e)/X$ and $\Lambda=\lambda$.
The fraction relative to (7) with
$2^k\mid D(e)-D(e')$ is
$$
    \ll (k+1)2^{u-k}\exp(o(B))
      \le\exp\big((1-(5/3)\ln 2+o(1))B\big)=o(1).
$$
Here $k+1=O(L)$ and $k\le2c_2 L$ eventually.
The surviving comparisons have $A(y)\ne0$ with
$1+v_2(A(y))=s+v_2(D(e)-D(e'))\le r-B/3$.
They have $2^r\mid P(y)$ and $|T(y)|\le Xe^{-\lambda}/4$.
In the range $u\ln2+\lambda\le c\sqrt L$ also discard
$|T(y)|\le X\exp(-\lambda-u\ln 2-B)$.
For each first edge apply (4) at $k=0$ with the same $z$
and $\Lambda=\lambda+u\ln 2+B-\ln4$, still $\le 3c\sqrt L$.
This removes at most $\exp(-B+o(B))$ of (7).
The parameters of all four centers lie in a common interval of
length $H$ by the gap bound.

In both versions there is therefore a further good quadruple
until fewer than half the trimmed centers remain. Removing
its four sites and repeating gives $\gg M=X^{1-o(1)}$
disjoint quadruples. Nonzero ternary prefixes are nonzero
integers since $P_i$ exceeds the sum of all earlier prefixes.

## 5. Visibility and depth

For each partition interval all supports are in an interval
of length $H$. Apply
[the visibility determinant](chen-tree.md#3-removing-invisible-combinations-in-advance)
there to the quadruples in (1) and to the individual edges
in both versions. Explicitly, for leftmost possible index $b$
put $q_y=\sum_i y_i2^{i-b}$. For two rows on at most four
sites in this interval with entering level above $4H$,
$$
        q_{y'}T(y)-q_yT(y')=q_yP(y')-q_{y'}P(y)
                              \in 2^{\lfloor4H\rfloor}\mathbb Z.
$$
Its absolute value is $O(X2^H)$, forcing zero.
The sizes of $q_y$ are within constant factors of $2^{l-b}$
where $l$ is the largest site, by the four-term bound in
the cited proof. Since all tails under consideration have
absolute value between $X\exp(-O(\sqrt L))$ and $O(X)$,
the largest sites of all invisible rows here lie within
$O(1+\sqrt L)$ of each other. Hence disjointness costs
$O((1+\sqrt L)X/H)=X^{o(1)}$ quadruples on discarding all
such rows. This proves the visibility claims.

Finally use [the translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
at the four distinct sites and count incidences. The positions
$i-1-K$ are unchanged through the successive depths
$K,K+1,K+2$ and the levels below $4H+2$ are visible throughout.
In the precision-only version this last assertion applies to
the two edges, with visibility of their difference left open.
