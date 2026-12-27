# A joint law for signed differences of intact prefixes

Near the upper end of the bit range the full proper-divisor
sums at fixed translates satisfy a joint equidistribution
estimate. This applies on the full consecutive scan for every
original trial and preserves its signs and odd pairing.

It controls differences across a growing number of lengths.
Those differences alone also occur on the omitted side. The
application to coefficients on all eight intact lists uses the
actual values at the first slots. The ordinary first harmonic
of the full comparison remains open.

## 1. General statement

Take $t$ uniform on the [consecutive scan](paired-alternating.md#1-statement)
and $k$ distinct specified arguments $n_i=t+c_i\in[X,4X]$.
Use the [original proper-divisor function](paired-disjoint.md#1-the-statistic)
$V$, or use $\varphi$ at any of the sites. Put $F_i$ for that choice and $e(x)=\exp(2\pi i x)$.
Let $m$ be the bit length of $X$. Choose positive integers $u,r,s$
depending on $X$, with
$$
 r k u=o(m),\qquad 1\le r\le k,\qquad
                r(s+\ln m)=o(u).                                 \tag{1}
$$
Fix $C\ge 2$ and $Y=\exp((C+10)u)$. Choose $v$ such that
$$
  \ln m+s=o(v),\qquad rv=o(u).
$$
Mark $r$ distinct sites and form a record $\mathcal R$ with the
following information.

* The cell in a partition into at most $e^{u/50}$ intervals, and
  $t\bmod D$ for any $D=X^{o(1/r)}$.
* Divisibility by every prime through $Y$ at all unmarked arguments
  and through $e^v$ at the marks.

Unused sites are permitted. With $W_s(x)=\lfloor 2^s\{x\}\rfloor$
use the $r$ outputs
$$
 W_s\left(\sum_{i=1}^k H_{ai}2^{-j_i}F_i(n_i)+\theta_a t+\lambda_a
       \right),\quad 1\le a\le r,                               \tag{2}
$$
where $m-Cu\le j_i\le m+Cu$ are integers, and $j_i\le m-u$ at
every mark. The matrix $H$ has integer entries of size $\le e^{2u}$
and its marked square submatrix is nonsingular over $\mathbb Q$.
All coefficients, exponents and real affine twists may depend on
$\mathcal R$.

**The joint distribution of (2) has mean conditional total variation
$o(1)$ from $r$ independent uniform $s$-bit words.** In particular
any mask given by the shifted prime factorizations in the record
and having probability bounded below retains the conclusion.
For two fixed sites take the two registers to be a difference and
its second term, using the same bit positions at arbitrary distinct
original translates. This permits $\ln m=o(u)$, $u=o(m)$ and
$s=o(u)$. No hypothesis on common divisors of the shifts is used.
When all $\theta_a=0$ we can relax $rku=o(m)$ to $ku=o(m)$
and allow $D=X^{o(1)}$.

## 2. A consequence for intact first harmonics

Fix any [original trial](paired-disjoint.md), with signs and odd
pairing unchanged. Set
$$
       A_K=D_K(2r_0)-D_m(i)
$$
at the same $t$, keeping $r_0,i$ fixed. Choose
$\ln m=o(u)$, $u^2=o(m)$, and any chain
$$
 K_0<K_1<\dots<K_{r-1}<K_r,\qquad
 m-2u\le K_0,\quad K_{r-1}\le m-u-1,\qquad K_r=L\ \text{or}\ m .
$$
Retain (1) with $k=O(u)$. The $r$ words of the **actual** differences
$A_{K_a}-A_{K_{a-1}}$, at the ordinary frequency, are jointly fair
as above. Use as each mark one remote corner in the first slot
of its block. The marked submatrix is diagonal with unit entries.
All unmarked slots of all these blocks can be recorded through $Y$.
Alternatively vary both cutoffs in parallel, including all eight
corners and their original signs. The same proof applies.
The record can include the primes through $Y$ at the first $u$
omitted slots of the longest lists. With equal cells of length
$O(X e^{-u/51})$ this also determines the omitted comparison there
up to $O(e^{-u/60})$ by the elementary tail approximation below,
since $X2^{-L}=m^{1+o(1)}$.

Here is an ordinary-frequency consequence leaving the common angle
free. Let $\mathcal I_0,\ldots,\mathcal I_r$ be record-chosen circle
arcs of lengths $b_a$, and permit separate record-chosen affine
twists on $A_{K_a}$. When $s\gg \ln(2r)$ with
$r^3 2^{-s}=o(1)$, the conditional probability that every twisted
angle belongs to its corresponding arc is at most
$$
       \min\left(1,\sum_{a=0}^r \prod_{d\ne a} b_d\right)+o(1)
                                                                    \tag{3}
$$
in mean positive excess. Couple the words to independent uniform
circle increments, with error $2^{-s}$ in each increment and
failure probability $o(1)$. The resulting cumulative sums starting
at zero are independent Haar after the initial vertex. There
must exist a common translating angle putting them in the arcs
enlarged by $r2^{-s}$ on either side. If this is possible a
boundary point of some translated arc can be chosen as the
common angle, using only left endpoints. For each such choice
the other differences from that vertex are independent Haar.
A union bound gives (3), using the enlarged lengths first.
The enlargement costs $O(r^3 2^{-s})$ by the product difference bound.

In particular for $r\to\infty$ this excludes simultaneous concentration
in any arcs of a common length strictly less than one. For example
without slopes take $u=\lfloor\sqrt m/\ln\ln m\rfloor$,
$r=\lfloor u/(\ln m)^2\rfloor$ and $s=\lceil10\ln m\rceil$.
This uses nearly $\sqrt m$ prescribed intact lengths. The unknown common
angle may still make the longest individual comparison concentrate.
The argument does not use rationality. In fact these differences
are exactly $U_{K_a}-U_{K_{a-1}}$ for the corresponding omissions,
since subtracting the infinite comparison removes the same angle
at every length.

There is also an immediate bound for the conditional means of the
intact angles when $r2^{-s}=o(1)$. In the coupling above the characters
of the cumulative sums, including the constant at the first vertex,
are orthonormal given the record. Bessel against the unknown initial
phase gives, for a common error $\eta_{\mathcal R}$ of mean $o(1)$,
$$
 \sum_{a=0}^r
  (|\mathbb E(e(A_{K_a})\mid\mathcal R)|-\eta_{\mathcal R})_+^2\le1 .
$$
One can take the error to be twice the conditional coupling failure
probability plus $2\pi r2^{-s}$. Any record-dependent affine twists
can be included by applying (2) to their differences.

## 3. Asymptotic sieve with an extra frequency

Write $\mathcal P$ for all prime hits through $Y$ at **every** site,
together with the original cell and residue. Its local model takes
a uniform continuous point on the scan interval (use half-open
unit intervals for integers), independently of uniform compatible
residues at all tested moduli. The residue model may always be
enlarged by further moduli. At a prime not dividing $D$ the
possible outcomes are no hit or one of at most $k$ hit residues,
each prescribing the full set of sites hit there.

We need the following transfer formula, including frequencies
chosen after the hit pattern. For any $|f(\mathcal P)|\le2$ and
real $\omega(\mathcal P)$,
$$
 \mathbb E_t f(\mathcal P)e(\omega(\mathcal P)t)
  = \mathbb E_{\rm loc} f(\mathcal P)
       e\big((\omega-\xi)x+\xi T\big)+o(1).                    \tag{4}
$$
Here $x$ is the continuous point, $T$ the local residue variable.
For each formal pattern take $\xi$ to be the unique rational
of denominator at most $X^{1/8}$ within $X^{-1/2}$ of $\omega$
if it exists, and zero otherwise. Include all these denominators
in the residue model. Only their finite least common multiple
is meant. The error in (4) is uniform for bounded tests. The
case $\omega=0$ gives transfer of the hit pattern itself.

To verify (4), divide the primes into bands
$(Y^{2^{-j-1}},Y^{2^{-j}}]$, $j\ge0$, omitting empty final bands.
Their model expected hit counts are $O(k)$ by Mertens.
At primes dividing $D$ everything is already prescribed by the
residue. At other primes expand at the all-blank record by
inclusion-exclusion, keeping at most
$d_j=\lceil A(k+j+1)\rceil$ hits in each band. Choose $A\to\infty$
so slowly that $rA(k+1)u=o(m)$.
By the [stopped expansion](paired-dyadic-bits.md#4-expanding-the-record)
the error at hit counts $n_j$ for a bounded test is at most
$$
    2\left(\prod_j\left(1+2^{d_j+1}
                       \binom{n_j}{d_j+1}\right)-1\right).
$$
The local expectation tends to zero by independence across bands
and the factorial bounds $(C_1 k/(d_j+1))^{d_j+1}$ on the added
terms. The total number of terms counted with absolute coefficient
sizes, including the majorants, cells and residues, is
$$
  \le D e^{u/50}\exp\left(O\left(\sum_j(d_j+1)2^{-j}\ln Y\right)\right)
        =X^{o(1)} .
$$
Indeed each prescribed prime has at most its own size in choices
of hit residue. The moduli in these terms are $X^{o(1/r)}$.
Ordinary CRT counting gives the same $o(1)$ mean error on the
actual interval. These pointwise bounds allow the formal frequency
to vary across patterns since one holds the argument $t$ fixed
during expansion. On the model side hold $x,T$ fixed instead.

For one expanded term on a cell $C$ and a residue $a\bmod d$,
the frequency and its approximant are fixed. If the approximant
exists and its denominator divides $d$, averaging over $T$ gives
the constant $e(\xi a)$ on this class. Replacing the remaining
geometric sum by the integral of $e((\omega-\xi)x)$ on $C$
divided by $d$ costs $O(1+X^{1/2})$ before normalization, by
total variation. If the denominator does not divide $d$, the
model mean over $T$ vanishes and $\|d\omega\|\gg X^{-1/8}$.
If there is no approximant, $\|d\omega\|\ge X^{-1/2}$ and the
model integral with $\xi=0$ also costs $O(X^{1/2})$.
Thus all termwise rounding errors sum to $X^{-1/2+o(1)}$ after
normalization. This proves (4). In applying it to many harmonics
one must pay the stopped error just once on a bounded combined
test, as detailed below.

## 4. An unrevealed prime at a mark

On the full pattern replace $F_i(n_i)$ by $g_i(t+c_i)+b_i$,
where
$$
 g_i=\prod_{p\le Y,\ p\mid n_i}(1-1/p),\quad b_i=0
$$
for a totient. For $V$ replace $g_i$ by $F_P(n_i)-g_i$
and take $b_i=-\mathbf1_{(n_i,\Pi)=1}$. This follows from the
[proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Each error is $O(Xm/Y)$, since at most $O(m)$ prime factors
are omitted. Thus the outputs before taking bits change in
turns by $O(km e^{(2+C\ln 2-C-10)u})=O(e^{-4u})$ using (1).

Choose an integer harmonic cutoff $M$ with
$s+\ln(2r)=o(\ln M)$ and $\ln M=o(v)$, possible by the
choice of $v$. Consider all vectors $z\ne0$ with
$|z|_\infty\le M$. For each the slope of the affine approximation
is
$$
  \omega_z=\sum_a z_a\theta_a+
           \sum_i (z^t H)_i 2^{-j_i}g_i .
$$
I claim that in the full local model outside probability $o(1)$,
simultaneously
$$
        |\omega_z-\xi|> e^{u/4}/X
          \quad\text{for every rational }\xi
                       \text{ of denominator }\le X^{1/8}.      \tag{5}
$$
In particular this includes zero. Conditional on the coarse
record $\mathcal R$ all candidate rationals in (5) for one $z$
are within $X^{-1+o(1)}$ of $\sum z_a\theta_a$, so there is
at most one by rational spacing.

Use primes $e^v<p<e^{u/20}$ excluding divisors of $D$ and
of all nonzero site differences. The reciprocal cost of the
exclusion is $O((1+k^2)m e^{-v})=o(1)$.
Each remaining prime hits distinct site residues. We may replace
these categorical hits by independent Bernoulli variables of
probability $1/p$ per prime and site, changing total variation
by $O(k^2e^{-v})=o(1)$. This replacement is made once before
testing any slope.

For each $1\le h\le r$ the chance that at least $h$ marks have
no hit in $(e^{hv},e^{u/20})$ is at most
$\binom rh(O(hv/u))^h\le(O(rv/u))^h$ by Mertens and independence.
Their sum is $o(1)$. Outside this exceptional event, a vector
$z$ with $h$ nonzero coordinates of $z^t H$ at the marks can
use a hit above $e^{hv}$ at one of these $h$ marks.
For each fixed set of $h$ marked coordinates, at most
$(2M+1)^h$ such vectors need testing. Indeed imposing the
other $r-h$ zeros leaves an $h$-dimensional subspace by
nonsingularity, with an injective projection onto some $h$
original coordinates of $z$.

Condition on the coarse record, independent of the unrevealed
band hits in the Bernoulli model. For a fixed vector and one
of those $h$ marks $i$, bound the bad probability with such
a hit by summing over a hit at $p>e^{hv}$.
Equivalently sample the whole band, then force the hit at $p$
in the test and sum with weights $1/p$. Terms where the hit
was already present cost $O(e^{-hv})$ by summing $1/p^2$.
Otherwise the slope changes from the sampled value by
$$
         \pm (z^t H)_i\, 2^{-j_i}
           \prod_{q\le Y,\ q\mid n_i}(1-1/q)\cdot p^{-1}.
$$
The product in this expression uses the sampled hits and is
$\gg1/\ln Y$ even for a formal sample. The coarse record and
candidate rational stay fixed. Distinct choices of $p$ therefore
give slopes separated by at least
$\gg 2^u e^{-u/10}/(X\ln Y)>2e^{u/4}/X$.
At most one forced hit can be bad, of weight at most $e^{-hv}$.
Summing $O(h\binom rh(2M+1)^h e^{-hv})$ over $h$ gives $o(1)$,
proving (5).
This argument uses no independent replacement for the central
arithmetic bits themselves.

## 5. Paying the sieve error once for all Fourier coefficients

The scalar formula (4) alone would lose the number of harmonics
in the sieve truncation error. We need a coherent choice of
approximations to preserve the bounded joint test.

At each formal $\mathcal P$ let $\Omega$ be the vector of slopes
of the $r$ outputs, so $\omega_z=z^t\Omega$.
For each $|z|_\infty\le M$ admit an approximation only if
$|\omega_z-\xi_z|\le X^{-1/2}$ with denominator at most
$X^{1/(10r)}$. All the admitted $\xi_z$ can simultaneously be
written as $z^t\Xi$ for a single rational vector $\Xi$. In fact
choose a maximal independent set of admitted vectors. By the
minor expansion every other admitted vector satisfies an integer
relation with these, with coefficients at most $r!M^r=X^{o(1)}$.
The same combination of rationals has absolute value at most
$X^{-1/2+o(1)}$ and denominator at most $X^{(r+1)/(10r)}$,
so is zero. Solve the independent rational equations and set
the free coordinates to zero.

The transfer (4) now works for a trigonometric polynomial of
the $r$ affine outputs, bounded by two, with frequencies in
the indicated box and coefficients depending on $\mathcal P$.
Use the vector $(\Omega-\Xi)x+\Xi T$ plus the same intercepts
in the model. The model and actual tests are bounded before
the stopped expansion, so the two factorial errors stay $o(1)$.
Then expand each formal test into $X^{o(1)}$ harmonics and repeat
the termwise rounding check in (4), since every modulus $d$ there
is eventually below $X^{1/(10r)}$. For an unadmitted $z$ the
actual geometric sum costs $O(X^{1/2})$. Its model term vanishes
unless $z^t\Xi$ has denominator dividing $d$. In that case the
residual slope has magnitude greater than $X^{-1/2}$, giving
the same bound for the integral. This proves the joint transfer.
All auxiliary rationals can be chosen cell by cell before the
expansion, and the sums over the extra residue moduli are exact.

Multiply the polynomial test by the indicator of (5), a function
of $\mathcal P$. The excluded event has probability $o(1)$ in both
models by (4). Conditional on the local residues and the cell,
every nonzero model frequency has residual slope of magnitude
$>e^{u/4}/X$. Indeed if it was admitted use (5).
Otherwise $z^t\Xi$ has denominator at most
$r!M^r X^{1/10}< X^{1/8}$ by Cramer's rule on the independent
system, so (5) still applies. Integrating in $x$ and summing over
cells bounds the total nonconstant contribution by
$$
           O\left((2M+1)^r e^{u/50-u/4}\right)=o(1).
$$
Residue averages here can be taken over the same enlarged uniform
residue for every cell. The constant term is the Haar integral
of the test, transferred back to the actual record by (4).

Finally for each record take any union of product cells of side
$2^{-s}$ in the output torus. Enlarge in the maximum norm by
$2M^{-1/2}$, convolve with the product of the order-$M$ Fejér
kernels, and divide by their joint mass in the cube of radius
$M^{-1/2}$. This mass is $1-O(rM^{-1/2})$. The result majorizes
the original indicator evaluated on the true phases when applied
to the affine approximations, since their error is $O(e^{-4u})$.
The test is bounded by two. The increase of Haar integral is
$O(r 2^s M^{-1/2})=o(1)$ by the coordinate boundaries.
The preceding estimate therefore bounds every record-chosen
union's probability by its mean Haar measure plus $o(1)$.
Taking each conditional positive discrepancy set proves the
claimed total variation bound.

When there are no linear twists, put $\Xi=0$ from the beginning.
All frequencies then have magnitude $X^{-1+o(1)}$, since
$r\ln M=o(u)$, so transfer just compares each oscillatory sum
on a residue class to its integral at cost $X^{o(1)}$ per term.
The stopped expansion only needs $A(k+1)u=o(m)$ and $D=X^{o(1)}$,
with no denominator requirement for the vector argument. This
justifies the relaxed range in Section 1.

The sieve works here because the hidden affine approximation
requires only primes through $\exp(O(u))$ and the total modulus
cost of the stopped expansion is subpower. Applying it to the
ordinary harmonic of the entire longest list would require
control of the earlier entries as well. Their aggregate phase
may still compensate every measured difference.
