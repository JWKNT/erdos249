# Joint bits down to the original prime cutoff

In the [fixed-slot family](paired-divisor-family.md) one can include **every prime above the original cutoff** $P=m/10$
through any prescribed $Y=X^{o(1)}$, keeping all the divisors at
once. The key is to bound the sum of the absolute Fourier
coefficients of the exact relations. Absence of all relations
at the smoothing cutoff is unnecessary.

## 1. The result

Use a fixed interior slot $\varepsilon m\le j\le(1-\varepsilon)m$
and input $n=t+c+j$ on any fixed original list, with the
consecutive scan in [the middle-bit theorem](paired-proper-middle.md).
Put $B=\ln m$, $e(x)=\exp(2\pi i x)$ and
$$
 b=\prod_{P<p\le Y}p^{v_p(n)},\quad D=\tau(b),\qquad
 Y_1=2^{-j}V_P(n),\qquad Y_r=2^{-j}\varphi(n/r)\quad(1<r\mid b).
$$
Take $P<Y=X^{o(1)}$, with $Y$ now denoting the **upper**
prime endpoint and $Z=X^{1/B^{24}}$. Preserve the original odd
pair, signs, gap, step and reference. Retain the [original prime record](paired-odd-resampling.md#1-the-conditional-law), $b$,
and $v_2(\varphi(n))$, denoted together by $\mathcal D$.
Use failure symbols when $b$ is not squarefree or $b=n$.
Their total probability is $o(1)$, since squares cost $O(1/P)$
and $\mathbb E\ln b\ll\ln Y=o(m)$. Thus each $Y_r$ with
$r>1$ is a literal scaled summand of $V_P(n)$ on the retained
set. If $Y=Z$, then $D=m^{\ln2+o(1)}$ in probability.

For any $\Lambda\to\infty$ the first $\lfloor B/\Lambda\rfloor$
fractional bits of **all** the $Y_r$, jointly given $\mathcal D$,
are within $o(1)$ in mean total variation of independent fair
bits. In fact the total site $Y_1$ may have any prescribed
$s_1=o(m)$ initial fractional bits, and the literal terms allow the larger lengths
in Section 2. Before reading the words one can multiply every
coordinate by a common arbitrary odd integer and add a separate
real affine function of $n$ to each, all chosen using $\mathcal D$.
Section 5 allows replacement of the total by the remainder after
removing an arbitrary record-chosen subset of these summands.
Without affine twists we can also read the full totient to depth
$o(m)$ alongside the rest. For $Y\ge P^2$ the common depth
$o(\ln m)$ of the literal terms is sharp.

## 2. Lengths for individual terms

Set $L_i=2^i\ln P$, and use shells
$I_i=(e^{L_i},e^{2L_i}]$, $i\ge0$, cut off at $Y$.
For squarefree $b$, let $N_{i,k}(b)$ count its primes in
shells $i$ through $k$, and put
$$
 R_i(b)=\max_{k\ge i}\{N_{i,k}(b)-.95(k-i)\},\qquad
 S_i(b)=\lfloor .001 L_i 2^{-R_i(b)}\rfloor .
$$
For $r>1$ let $s_r=S_i(b)$ where the least prime of $r$ is
in $I_i$. Any reductions of these lengths are allowed by
projection. Note that $S_i$ is nondecreasing in $i$ since
$R_{i+1}\le R_i+.95$. It increases weakly on removing prime
factors from $b$.

For each prescribed $i$ one has
$\Pr(R_i>x)\ll(3/2)^{-x}$. Indeed the squarefree expansion
and the $O(1/d)$ divisibility bound give
$$
  \mathbb E(3/2)^{N_{i,k}}
       \ll\prod_{e^{L_i}<p\le e^{2L_k}}(1+1/(2p))
       \ll 2^{(k-i+1)/2}.
$$
Sum the tail estimates over $k$ using $\sqrt2<(3/2)^{.95}$.
In particular $S_0\ge B/\Lambda$ with probability $1-o(1)$.
The usual two divisibility moments give
$\omega(b)\le (1+o(1))B$ in probability and
$\omega(b)=(1+o(1))B$ when $\ln\ln Y\sim B$. We restrict to
$$
    D\le m^{.72},\qquad R_0(b)\le\tfrac12\log_2 B.              \tag{1}
$$
These restrictions cost $o(1)$. For every $k$ we have
$$
 \sum_{\substack{1<r\mid b\\P^+(r)\le e^{2L_k}}}s_r
  \le .001\sum_{i=0}^k L_i 2^{-R_i}2^{N_{i,k}}
  \le\frac{.001 L_k}{1-2^{-.05}}<.030L_k.                     \tag{2}
$$
Thus the total literal depth is $O(\ln Y)=o(m)$.

## 3. The weighted relation bound

Use frequency cutoffs $H_r=\lceil m^{.9}2^{s_r}\rceil$ and
weights
$$
 W_r(u)=\mathbf1_{|u|\le H_r}\min(1,2^{s_r}/|u|),\qquad W_r(0)=1.
$$
For squarefree $b$ consider the sum over nonzero integer
vectors
$$
   \mathcal E(b)=
     \sum_{\substack{u\ne0\\-u_1+\sum_{1<r\mid b}u_r/\varphi(r)=0}}
                               \prod_{r\mid b} W_r(u_r).
$$
On (1), $\mathcal E(b)=o(1)$ outside a further set of
probability $o(1)$. We give the counting details.

A relation on the support of its vector is minimal if there
is no nonempty proper vanishing subsum. Write $M(b)$ for the
weight sum over minimal relations. Every relation is a disjoint
union of minimal ones, and the weights multiply on disjoint
supports. Hence
$$
                         \mathcal E(b)\le e^{M(b)}-1.
$$
In fact in the exponential series each such unordered
decomposition contributes its weight.

For a minimal relation remove the common gcd $g$ of its indices
by multiplying the equation by $\varphi(g)$, using squarefreeness.
For each remaining index $r>1$ the original length $s_{gr}$
is at most $s_r$, by least-prime monotonicity. The coefficient
of a unit index, if present, would have to vanish. Indeed
$$
 \sum_{1<r\mid b}\frac{H_r}{\varphi(r)}
 \ll m^{.9}\sum_{p\mid b}\frac{p^{.001\ln2}}{p-1}
                    \prod_{q\mid b}(1+1/(q-1))
 \ll m^{-.1+.001\ln2} B=o(1).                                \tag{3}
$$
Here $2^{s_r}\le p^{.001\ln 2}$ at the least prime $p$ and
$\omega(b)=O(B)$ on (1). In particular the original $s_1$
does not enter the estimates of minimal relations. The
reduced support has no unit and has gcd one.

Let $q$ be the largest prime in that reduced support, lying
in shell $k$, and $d$ the product of the other primes in the
support. For fixed $d,k$ use a symbolic prime in shell $k$
in place of $q$ and put $b'=dq$. Its shell counts are known,
and $R_0(b')\le R_0(b)$. The weights at reduced indices
$r>1$ can only increase if calculated with $b'$ in place
of $b$. For each array of reduced coefficients on $r\mid b'$,
$r>1$, there is at most one possible $q$ giving a minimal
relation. Indeed it has the form $C+D'/(q-1)=0$, both parts
nonempty by the gcd condition and both coefficients nonzero
by minimality. The possible original common factors $g$
multiply the weight bound by at most $m^{.72}$ on (1).

For the reduced arrays the sum of their product weights,
even without imposing minimality or the relation, is bounded by
$$
 \prod_{1<r\mid b'}\sum_u W_r(u)
          \le\prod_{1<r\mid b'} (C B\,2^{s_r(b')})
          \le e^{.04L_k}                                      \tag{4}
$$
for large $X$. The first bound uses
$\ln(H_r/2^{s_r})=O(B)$. In the last one use (2) and
$2^{N_{0,k}(b')}\ln(CB)\le B^{1/2}2^{.95k}\ln(CB)=o(L_k)$
uniformly in $k$. Using $\Pr(dq\mid n)\ll1/(dq)$ and
$\sum_d1/d\le\prod_{P<p\le e^{2L_k}}(1+1/p)\ll2^{k+1}$,
we obtain
$$
 \mathbb E[\mathbf1_{(1)}M(b)]
           \ll m^{.72}\sum_{k\ge0}2^{k+1}e^{-.96L_k}
           \ll m^{-.24}.
$$
The counting here is over all possible reduced supports before
averaging over the unspecified additional factors of $b$.
In particular no probability for those additional factors
has been charged. Restricting to $M(b)\le m^{-.1}$ now gives
the claimed bound.


## 4. Bounded tests and removal of the smoothing

Restrict first to the good $b$ above and the
[large-prime exposure](paired-odd-linear.md#3-exposing-the-large-primes)
with fixed small $\delta$ and margin $\varepsilon/2$.
Write $n=a\prod_i p_i$, $a\le X^{\varepsilon/8}$. All
restrictions on $b$ are restrictions on $a$ since $Y<X^\delta$
eventually. No record probability is divided out. Use the
original measure restricted to this good set.

Independently add to each output angle a circle noise with
density proportional to
$$
            \left|\sum_{l=0}^{\lfloor H_r/4\rfloor} e(lx)\right|^8 .
$$
Its degree is at most $H_r$, and the probability of a shift
larger than $\Delta_r=m^{-.75}2^{-s_r}$ is
$O((H_r\Delta_r)^{-7})=O(m^{-1.05})$.
Indeed the normalizing integral is $\gg H_r^7$ by restricting
to $|x|\le1/(10H_r)$ and the numerator is $O(\|x\|^{-8})$.
The sum of these probabilities over the array is $o(1)$.

Test any bounded function of the data and the noisy word
array, bounded by one. Its preconvolution function on the
torus is constant on the product mesh. Its Fourier coefficient
at $u$ is at most
$$
             \prod_{r:u_r\ne0}\min(1,2^{s_r}/|u_r|)
$$
in absolute value, by integrating over each mesh interval
and summing the cell volumes. Consequently after convolution
the coefficient is at most $\prod_r W_r(u_r)$. This also
holds for the indicator of **no** noisy coordinate within
$\Delta_r$ of a boundary. That function is a product of
one-dimensional indicators, each supported on the interiors
of $2^{s_r}$ shrunken intervals and obeying the same bound.

Subtract the Haar mean, and discard the terms with an exact
relation from Section 3. The pointwise cost is at most
$\mathcal E(b)=O(m^{-.1})$, uniformly over all data and
translations. In particular the remaining test is bounded
by three. Its frequency count is $X^{o(1)}$ by (2) since
$$
 \sum_{r\mid b}\ln(2H_r+1)\ll D B+s_1+\ln Y=o(m).
$$
Apply the [stopped record expansion](paired-proper-middle.md#3-adaptive-record-and-bits)
to this **bounded** test, keeping the outputs and the
argument of the affine functions formal, before using its
remaining Fourier expansion. The selector here is just a
fixed slot. Each formal evaluation is at fixed $a,b$ and
exposed valuations. The factorial remainder and all counts
are unchanged. In a remaining mode the coefficient of
$\prod_i(p_i-1)$ up to an affine phase is $h C_a/2^j$,
where $h$ is the common odd multiplier and
$$
 C_a=-u_1\varphi(a)+\sum_{1<r\mid b}u_r\varphi(a/r)
     =\varphi(a)\left(-u_1+\sum_{1<r\mid b}u_r/\varphi(r)\right).
$$
This integer is nonzero, and $|C_a|\le a\max_r H_r\le
X^{\varepsilon/8+o(1)}$ by the divisor sum identity.
The [multilinear estimate](paired-proper-middle.md#2-a-multilinear-estimate)
therefore gives a fixed power saving for each fixed $\delta$
uniformly in the affine twist. It absorbs the $X^{o(1)}$
mode count and all the residue and box splits. Thus both
types of noisy tests have their Haar means up to $o_\delta(1)$.

Under Haar the union of the boundary strips costs at most
$2D m^{-.75}=o(1)$. The same follows for the noisy outputs
by the no-boundary test. Outside these strips and the large
noise event, the original and noisy words coincide. This
proves the conditional conclusion by integrated duality,
restoring the omitted mass once and taking $\delta$ to zero
after $X$ grows.

## 5. Changing the total and adding the full totient

Replacing $Y_1$ by $Y_1-\sum_{r>1}e_rY_r$, with
$e_r\in\{0,1\}$ chosen using $\mathcal D$, changes the
coefficient of $-u_1$ in the relation to
$1+\sum_{r>1}e_r/\varphi(r)\ge1$. By (3) any exact relation
still has $u_1=0$. Thus the same proof applies and the
literal words remain independent of the word of the
remaining site in the stated total variation sense. The modified
bound on $|C_a|$ is $2a\max_r H_r$. The same argument allows
signed integers $|e_r|\le m^{1-\eta}$ for any fixed $\eta>0$,
since $\sum_{1<r\mid b}1/\varphi(r)\ll B/m$ on (1), and the
extra factor $1+m^{1-\eta}$ is $X^{o(1)}$.

Here is a second extension for the unchanged total, allowing
record-dependent rotations but no slopes. Add
$2^{-j}\varphi(n)$ to the literal terms, with their common odd
multiplier, at any prescribed depth $o(m)$. The total may have a
different odd multiplier.

Discard squares above $P$ at cost $O(1/P)$. Since
$\mathbb E\ln b\ll\ln Y$, one may take a deterministic $L=o(m)$
with $\ln b=o(L)$ in probability and $\ln m=o(L)$. Enlarge $L$
likewise to dominate all requested depths. In the
[large prime exposure](paired-odd-linear.md#3-exposing-the-large-primes)
$b$ is determined by $a$ since $Y<X^\delta$ for each fixed $\delta$.
The [two-coordinate proof](paired-proper-middle.md#4-two-numbers-at-the-same-site)
gives independent fair $L$-bit words for the two angles on
$V(n),\varphi(n/b)$ up to mean TV $o(1)$. The coefficient matrix
before odd multipliers is
$$
             \begin{pmatrix}aF_P(a)&0\\-\varphi(a)&\varphi(a/b)\end{pmatrix}.
$$
Its determinant is a nonzero integer of size at most $a^2$, exactly
as required. The extra conditioning on $b$ costs nothing at fixed $a$. Separate odd multipliers preserve the argument
as the largest denominator still has at least one odd numerator.

Couple these two words to the prefixes of independent Haar variables
given the record. On agreement each angle changes by at most $2^{-L}$.
Put $d_r=\varphi(b/r)$ and let $x$ denote the second Haar variable.
Each totient angle before rotation can now use $d_r x$, since
$\varphi(n/r)=d_r\varphi(n/b)$ on the squarefree event. The
boundary cost per angle of depth $s_r$ is $O(2^{s_r}b2^{-L})$ by
Haar invariance. It is negligible in sum since there are at most
$b$ divisors. Thus only the one-dimensional Haar problem remains.

Use Sections 3 and 4 on the coordinates $d_r x$ with $r\mid b$.
Index one now denotes the full totient. Reverse the sign of its
Fourier index, which preserves every weight. All nonrelation
modes integrate to zero in $x$. The estimates for relation
weights, noise and boundary strips are unchanged. The independent
Haar variable for the total supplies its word separately.

## 6. A sharp common depth

For every fixed $c_0>0$, taking $s_r=\lfloor c_0 B\rfloor$
for **all** the literal terms cannot give vanishing joint
distance in general, even without twists, if $Y\ge P^2$.
Choose a fixed $k$ so large that
$$
             (2^k-2)c_0\ln2>2k .
$$
With probability bounded below there are at least $k$ primes
dividing $n$ in $(P,P^2]$. Indeed the first and second
moments of the count of $k$-subsets are bounded above, and
the first tends to $(\ln 2)^k/k!$ by counting multiples
and Mertens. Exclude squares as before and let $b_0$ be the
product of the first $k$ such primes, determined by $b$.
For all $1<r\mid b_0$ the outputs are exactly
$$
                 \varphi(b_0/r)\,x,\qquad
                   x=2^{-j}\varphi(n/b_0).
$$
As $x$ varies modulo one, the number of possible word arrays
is at most $2^{s_r}\sum_{r\mid b_0}\varphi(b_0/r)
=2^{s_r}b_0$ by counting the mesh boundaries and using
right-continuity. This is $o(2^{(2^k-1)s_r})$ since
$b_0\le P^{2k}$. Thus the conditional distance on these
records tends to one. This explains the distinction between
the record-adaptive lengths above and any common deterministic
positive multiple of $\ln m$.
