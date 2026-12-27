# Joint bits of a family of actual summands at one fixed slot

The first fractional bits of the full proper-divisor contribution
and those of a growing collection of its individual summands have
a joint uniform law. The collection uses **all nonempty subsets**
of the prime factors in one band. A separate integer argument
rules out bounded relations even for the complete collection of
eligible summands at a typical input.

This yields a deletion result at a prescribed slot, complementary
to [the largest-term result on progressions of slots](paired-largest-deletion.md).
The ordinary, undeleted first harmonic is still open.

## 1. The family

Take a single fixed interior argument $n=t+c+j$ from any of the
eight columns of the [original disjoint comparison](paired-disjoint.md#1-the-statistic)
on the consecutive start scan. Preserve the signs and odd pairing.
Use $m$ for the bit length of $X$, $B=\ln m$, $P=m/10$ and
$\epsilon m\le j\le(1-\epsilon)m$ for fixed $0<\epsilon<1/2$.
Let $s\ge1$ be an integer and take parameters satisfying
$$
 s+B=o(\ln Y),\qquad \ln Z'=o(m),\qquad
                 L_*=\frac{\ln Z'}{\ln Y}\to\infty .
$$
Thus every $s=o(m)$ is possible, for instance with
$\ln Y=(m(s+B))^{1/2}$ and $\ln Z'=(m\ln Y)^{1/2}$.
Put
$$
 b=\prod_{Y<p\le Z',\ p\mid n}p,\qquad M=2^{\omega(b)} .
$$
Give the [middle-bit record](paired-proper-middle.md#1-statements)
and additionally $b$ and $v_2(\varphi(n))$, calling these data
$\mathcal D$. The argument is fixed before the start is sampled.
Use $W_s(x)=\lfloor2^s\{x\}\rfloor$.

**Theorem.** With probability tending to one,
$M=L_*^{\ln 2+o(1)}$ and $b<n$. Put
$$
            G_1=V(n),\qquad
            G_r=\varphi(n/r)\quad (1<r\mid b).
$$
Every $G_r$ for $r>1$ is a separate summand of $G_1$ when $b<n$.
For any common odd integer $h$ and real $\lambda_r,\nu_r$, all
chosen from $\mathcal D$, the vector
$$
 \left(W_s(h2^{-j}G_r+\lambda_r t+\nu_r)\right)_{r\mid b}          \tag{1}
$$
has mean conditional total variation $o(1)$ from $M$ independent
uniform $s$-bit words. This comparison keeps the actual distribution
of the data, including the dimension. Use default entries on failure.

For example take $\ln Y=m^\gamma$, $Z'=X^{1/B^{24}}$ and
$s=\lfloor m^\beta\rfloor$, $0<\beta<\gamma<1$. The number of
words is $m^{(1-\gamma)\ln2+o(1)}$ in probability. At
$\gamma=2/5$ the theorem thus gives $m^{.4158\ldots+o(1)}$
words of any fixed smaller exponent $\beta<.4$.

## 2. An integer relation bound

Here is a general observation valid for any $Y\to\infty$. Let
$b_\infty$ be the product of **all** distinct prime divisors of
$n$ above $Y$. For $H_0\ge1$ with $\ln(2H_0+1)=o(\ln Y)$, with
probability $1-o(1)$ there is no relation
$$
             \sum_{r\mid b_\infty}\frac{c_r}{\varphi(r)}=0,
     \qquad c_r\in\mathbb Z,\quad |c_r|\le H_0                  \tag{2}
$$
except the zero vector. The same holds for $\varphi(n/r)$ in
place of $1/\varphi(r)$, since the chance of a prime square
above $Y$ is $O(1/Y)$. In particular, taking $Y=P$ proves the
integer assertion for every original summand at this site, even
adjoining $\varphi(n)$ itself.

For $k\ge0$ let $N_k$ count
prime divisors of $n$ in $(Y,Y^{2^{k+1}}]$. For $a=3/2$,
expansion into squarefree divisors gives
$$
 \mathbb E a^{N_k}\ll
       \prod_{Y<q\le Y^{2^{k+1}}}(1+(a-1)/q)
                \ll 2^{(k+1)(a-1)} .
$$
Here $\Pr(d\mid n)\ll 1/d$ for $d\le4X$ suffices. Choose
$A\to\infty$ slowly with $2^A\ln(2H_0+1)=o(\ln Y)$.
Since $2^{a-1}<a$, a union bound gives $N_k\le A+k$ for
all $k$ outside probability $O(a^{-A})$.

Suppose a nonzero relation (2) holds and discard zero terms. Take a minimal
nonempty vanishing subsum, retaining its coefficients. Remove the common
prime factors of all its indices, multiplying by their common
totient factor. At least two distinct indices remain. Let $q$
be the largest prime still appearing and take $k$ with
$Y^{2^k}<q\le Y^{2^{k+1}}$. Let $d$ be the product of all
the other primes appearing. For fixed $d$, the coefficients
on indices $r$ and $qr$, $r\mid d$, have at most
$$
       (2H_0+1)^{2\cdot 2^{A+k}}=Y^{o(2^k)}
$$
possibilities, with the little-oh uniform in $k$. Each array
permits at most one $q$. Indeed the relation has the form
$C+D/(q-1)=0$ with both constants nonzero by minimality and
the removal of common factors. The event $dq\mid n$ has
probability $\ll1/(dq)$. The sum of $1/d$ over the possible
squarefree $d$ is at most
$\prod_{Y<p\le Y^{2^{k+1}}}(1+1/p)\ll2^{k+1}$.
The resulting total cost is
$\ll\sum_{k\ge0}2^{k+1}Y^{-2^k+o(2^k)}=o(1)$, as claimed.

## 3. Joint uniformity

We may even give the larger product
$$
             b_0=\prod_{P<p\le Z',\ p\mid n}p
$$
in $\mathcal D$. The mean of $\omega(b)$ is $\ln L_*+O(1)$ and
its variance is $O(1+\ln L_*)$, by Mertens' estimate and interval
counting with total rounding error $O((Z')^2/X)$ in the second
moment. Also $\mathbb E\ln b_0\ll\ln Z'=o(m)$. Thus we may restrict
to $b_0<n$ and $M\le L_*^{.8}$, where $M(s+B)=o(m)$. Exclude
squares in $(P,Z']$, meaning repeated factors with prime in this
interval. Use (2) with $H_0=\lceil 2^{4s}m^{12}\rceil$ and impose
the no-relation condition just on the divisors of $b$. All
exclusions have probability $o(1)$.

Take any record-dependent union of the mesh cubes for (1).
Enlarge it by $\xi=2^{-2s}m^{-4}$ in the supremum metric and
convolve with the product of normalized Fejér kernels of order
$H_0$ and bandwidth $H_0-1$. The extra volume is $O(M2^s\xi)=o(1)$
by the grid boundaries. The kernel mass beyond radius $\xi$ is
$O(M/(H_0\xi))=o(1)$ by the geometric sum estimate. Dividing by
the mass within that radius gives an upper majorant bounded by
two, with Haar mean within $o(1)$ of the original volume. Subtract
this mean. The resulting polynomial has at most
$(2H_0+1)^M=X^{o(1)}$ modes of bounded coefficients and no constant.

Use [the large prime exposure](paired-odd-linear.md#3-exposing-the-large-primes)
with margin $\epsilon$ and small fixed $\delta$. We have
$n=a\prod_i p_i$ with $a\le X^{\epsilon/4}$ and distinct
$p_i>X^\delta>Z'$. Both $b_0,b$ and all restrictions above are
fixed by $a$. At given cofactor, boxes and prime valuations the
valuation of $\varphi(n)$ is known. Apply the
[record expansion](paired-proper-middle.md#3-adaptive-record-and-bits)
to the **bounded centered majorant before summing its modes**.
This pays the truncation error just once. For each formal record
and nonzero frequency vector $(l_r)$ the phase up to an affine
function of $n$ is
$$
 \frac{hC}{2^j}\prod_i(p_i-1),\qquad
 C=-l_1\varphi(a)+\sum_{1<r\mid b}l_r\varphi(a/r).
$$
Indeed $V(n)=nF_P(a)-\chi(a)-\varphi(n)$ by the
[proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Since $\varphi(a/r)=\varphi(a)/\varphi(r)$, (2) gives $C\ne0$.
Also $|C|\le H_0a$ by summing totients over divisors of $a$.
The reduced denominator therefore lies between $X^{3\epsilon/4-o(1)}$
and $O(X^{1-\epsilon})$ by oddness of $h$. The
[multilinear estimate](paired-proper-middle.md#2-a-multilinear-estimate)
saves a power uniformly in every twist. The lower bound has
slack since even after the small-denominator split it remains
$X^{3\epsilon/4-\delta/10-o(1)}$.

As in the linked summation, the power saving at fixed $\delta$
absorbs the $X^{o_\delta(1)}$ formal evaluations, residue splits,
modes, valuation choices and box tuples, with $O(X/\prod_i P_i)$
cofactors per tuple of box scales $P_i$. Take $X\to\infty$ before
$\delta\to0$ to remove the exposure loss. This bounds the mean
probability of the chosen sets above by their mean uniform mass
plus $o(1)$. Choosing conditional positive excess sets proves (1).

## 4. All subset deletions down to the original cutoff

For ordinary harmonics use **all** the complementary divisors
in $\mathcal I=\{r>1:r\mid b_0\}$. Here we only require
$\ln Z'=o(m)$ and $\ln Z'/\ln P\to\infty$. Thus at
$Z'=X^{1/B^{24}}$ the family size is $m^{\ln2+o(1)}$ in
probability by the same moments. Use $D$ consisting of the
middle-bit record, $v_2(\varphi(n))$, $b_0$ and also
$W_q(2^{-j}V(n))$ for any $q=o(m)$.

Let $A=D_K(2r_*)-D_m(i)$ be the fixed actual comparison, where
$r_*$ is the prescribed remote row, $i$ is the reference and
$K=L$ or $m$. For each $S\subseteq\mathcal I$, write
$$
 A_S=A-\sigma 2^{-j}\sum_{r\in S}\varphi(n/r),
$$
with the original sign $\sigma$ of the slot, deleting only
those terms. Leave the omitted tails unchanged. On the event
$b_0\ge n$ use defaults. For every fixed integer $l\ne0$ there
is a common $\eta_D\ge0$ of mean $o(1)$ such that
$$
 \boxed{\displaystyle
   \sum_{S\subseteq\mathcal I}
   \left(\left|\mathbb E(e(l A_S)\mid D)\right|-\eta_D\right)_+^2
   \le 1 .}                                                    \tag{3}
$$
Here $e(x)=\exp(2\pi i x)$. The empty set is included. One can
replace $e(lA)$ by any common weight $f(t)$ of modulus at most
one. In particular, one can first subtract the intact omitted
comparison $U=A-D_\infty(2r_*)+D_\infty(i)$.

To prove this, first observe that for any $d=o(m)$ the first
$d$ fractional bits of both
$$
            2^{-j}V(n),\qquad R=2^{-j}\varphi(n/b_0)
$$
are jointly uniform up to $o(1)$ mean TV given the data before
adjoining the word of $V$. In the
[two-number proof](paired-proper-middle.md#4-two-numbers-at-the-same-site)
the matrix sending the two Fourier numerators to the coefficients
of $\prod p_i,\prod(p_i-1)$ becomes
$$
            \begin{pmatrix}
               aF_P(a)&0\\
               -\varphi(a)&\varphi(a/b_0)
            \end{pmatrix}.
$$
Use margin $\epsilon/2$ there to accommodate both words.
The matrix still has nonzero integer determinant at most $a^2$. All
the remaining bounds apply unchanged since $b_0$ is fixed by
$a$.

Choose $d\ge q$ with $d=o(m)$, $d\to\infty$ and
$\Pr(b_0>2^{d/2})=o(1)$, using the expectation of $\ln b_0$.
By the triangle inequality the second word has mean conditional
TV $o(1)$ from uniform even given $D$. Couple $R$ to a circle
variable $x$ uniform conditional on $D$, by matching the words
and filling the remaining digits of $x$ independently. Outside
conditional probability $\tau_D$ of mean $o(1)$ we have
$\|R-x\|\le2^{-d}$, no repeated factors in the band, $b_0<n$,
$b_0\le2^{d/2}$ and (2) on the divisors of $b_0$ with $Y=P$,
$H_0=1$. On this event
$$
  2^{-j}\sum_{r\in S}\varphi(n/r)=c_S R,\qquad
  c_S=\sum_{r\in S}\varphi(b_0/r)\le b_0 .
$$
All $c_S$ are distinct by (2) after division by $\varphi(b_0)$.
Their distinctness is determined by $D$. Thus if $\tau_D<1$ the
characters $e(l\sigma c_S x)$ are orthonormal conditional on $D$.
Apply Bessel to $e(lA)$ on the coupled space. Every correlation
changes by at most $\eta_D=2\tau_D+2\pi |l|2^{-d/2}$ on replacing
$x$ by $R$ and using the displayed factorization. This proves (3),
which holds trivially also for $\tau_D=1$.

For any fixed $\lambda>0$, outside $o(1)$ of the records at most
$4/\lambda^2$ masks have conditional harmonic modulus above
$\lambda$. In particular at most one can exceed any fixed
$\lambda>1/\sqrt2$ there, by (3) with its vanishing error. If
the intact comparison with the omitted one subtracted has modulus
one in conditional mean, the bound forces **all** nonempty
deletions to give $o(1)$ modulus on typical records for that same
subtraction.

The same bound holds when deleting these divisor indices from
the entire comparison. On $b_0\le2^{d/2}$ the indices $n/r$ are legal at $n$ and
at least $X^{1-o(1)}$. For any other input $y$ through slot $2m$,
$y-n$ is fixed and nonzero by the auxiliary prime exclusion.
The event $(n,y)>X^{1/2}$ costs $X^{-1/2+o(1)}$ by summing
$\Pr(a\mid n)\ll1/a$ over divisors of $|y-n|$, even after summing
over all these inputs. Thus no further occurrence
arises there with probability $1-o(1)$. Any tail change beyond
slot $2m$ is $O(X2^{-2m})=O(X^{-1})$ by the totient divisor sum.
Include these errors in $\eta_D$.

## 5. Bits after deletion and additional observations

Return to the band of Section 1 with $s=\lfloor m^\beta\rfloor$,
$\ln Y=m^\gamma$, $Z'=X^{1/B^{24}}$ and $0<\beta<\gamma<1$.
Use only masks on $\mathcal J=\{r>1:r\mid b\}$ and put
$N_b=M-1$, $q=2s$, $L_0=2^q$. Use $D$ as in Section 4.
By (1) at depth $q$ and the triangle inequality, conditional on
$D$ we can couple the words of $\sigma2^{-j}\varphi(n/r)$ for
$r\in\mathcal J$ to independent uniform residues $U_r\bmod L_0$
with failure probability $\zeta_D$ of mean $o(1)$. Include
$b_0\ge n$ among the failures.

For an arbitrary additional message $W(t)$ of $w$ bits, common
to the masks, put
$$
 E_S(D)=\mathbb E_{W\mid D}\,
 d_{\rm TV}\big(\mathcal L(W_s(A_S)\mid D,W),{\rm Unif}_{2^s}\big).
$$
There is a common $\rho'_D$ of mean $o(1)$ such that for **every**
family $\mathcal C$ of linearly independent incidence vectors over
$\mathbb F_2$,
$$
               \sum_{S\in\mathcal C}(E_S(D)-\rho'_D)_+^2
                          \le (\ln2)(q+w)/2 .                 \tag{4}
$$
In particular this applies simultaneously to all singletons.

Indeed $U_S=\sum_{d\in S}U_d\bmod L_0$ for $S\in\mathcal C$ are
independent uniforms, since a full minor has odd determinant.
Reveal $W'=(W_q(A),W)$. On each fixed record $D$,
$$
        \sum_{S\in\mathcal C} I(U_S;W'\mid D)
              \le I((U_S)_{S\in\mathcal C};W'\mid D)\le q+w
$$
in bits, by conditional subadditivity of entropy. Pinsker bounds
the square of each mean conditional TV from independent uniform
by $\ln(2)/2$ times the corresponding information. Under the
independent law, $(W_q(A)-U_S)/L_0$ has uniform $s$-bit reading.
In the coupling the true $A_S$ is within $(1+N_b)/L_0$ of this grid
point except for probability at most $\zeta_D$. Under the independent
law grid points within that distance of a coarse boundary have
mass $O((1+N_b)2^{-s})$. Thus probabilities of arbitrary conditional
test sets are bounded above by their uniform masses plus the
information-based TV error and
$\rho'_D=\min(1,\zeta_D+C(1+N_b)2^{-s})$. This proves (4) using
one TV error by enlarging each conditional test set before comparing.
One can replace $A$ by $A-U$ and $A_S$ by $A_S-U$ throughout.

For fixed $\lambda>0$, on records of probability $1-o(1)$ the
masks with $E_S(D)>\lambda$ therefore span a space of dimension
$O((s+w)/\lambda^2)$, by taking a basis among them. The fraction
of exceptional singletons tends to zero for $s+w=o(N_b)$ on
typical records. With $w=O(s)$ the power condition is
$$
 \beta<(1-\gamma)\ln2,\quad \beta<\gamma,
 \qquad\text{allowing all }\quad
                  \beta<\frac{\ln2}{1+\ln2}.
$$

For example $W$ may give the first $2s$ bits each of $A$ and $U$.
One can take deterministic ranks. Order $\mathcal J$ increasingly
and take the first $\lfloor m^\alpha\rfloor$ ranks, for any
$\beta<\alpha<(1-\gamma)\ln2$. They exist with probability
$1-o(1)$ by Section 1. Set the common error to one on failure.
By Jensen, (4) for these singletons still holds on replacing
$E_S(D)$ and $\rho'_D$ by their respective means. Thus only
$O_\lambda(s+w)$ ranks have mean error above $\lambda$.
An individual rank could remain exceptional. In particular, none
of these estimates excludes concentration at the empty mask.

[Exact finite checks](experiments/paired_divisor_family.py)
verify the signs, coefficient identities, individual deletions,
possible changes in later occurrences and independence in small
ideal examples. They use illustrative bands and give no
asymptotic estimate.
