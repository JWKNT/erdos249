# A certified first-harmonic gap at all 137,676 starts of a finite scan

Use the [finite strict pair](paired-disjoint.md#6-a-finite-comparison-on-518-disjoint-intervals)
at $X=2^{22}$ with centers $10826222,10822538$, original depth
$4194314$, and gap $G=3684$. This retains the odd pairing and
the two unit signs. We keep the reduced parameters $P=7$,
$H=140$, $N=128$ of that example, with $m=23$. This is a
**finite result**. The choices of step, row count, sieve and
shorter cutoff differ from the asymptotic prescription.

Let $t=3n-3+j$ with $4\mid n$, $0\le j\le11$ and
$$
                      3573548\le n\le3619436 .
$$
These are all starts in the prescribed $n$ range for which
the last remote start $n+(4N-1)H$ and its next eight times
still fit through $.88X$. The 518 input intervals have minimum
start spacing 96 at each $t$. Use both references $i=0,1$, all
$N\le r<2N$, and
$$
 A_K=D_K^t(2r)-D_m^t(i),\qquad
 U_K=A_K-D_\infty^t(2r)+D_\infty^t(i),\qquad e(y)=\exp(2\pi i y).
$$

## 1. Uniform bounds in this scan

For **every** $t,i$ the [integer check](experiments/paired_intact_lattice.py)
certifies the following, averaging over all rows.

| $K$ | Upper bound on $\lvert\mathbb E_r e(A_K)\rvert$ | Lower bound on $\lvert\mathbb E_r e(U_K)\rvert$ | Lower bound on $\Re\mathbb E_r(e(U_K)-e(A_K))$ |
|---|---:|---:|---:|
| 22 | .247 | .739 | .100 |
| 23 | .264 | .927 | .100 |

Moreover every one of the $35\,245\,056$ triples $t,r,i$
satisfies $\|A_K-U_K\|>5.23\cdot10^{-8}$ in turns, a test
independent of $K$. For every permitted $n$, **all 259 starts**, including
the three reference starts, yield a forbidden five-weight
reading at the start or within the next six times.

## 2. Integer certification

Run `python3 -B experiments/paired_intact_lattice.py`. The script
checks the original strict pair and visibility, computes the
proper-divisor entries using the exact sieve identity, and
compares a subsample against direct enumeration. All list
angles are computed on the $2^{-80}$ grid. On advancing the
start by one the numerator doubles, the first slot drops out
and one new slot enters. Reduction modulo the grid denominator
is exact.

For an input with initial argument $a$, the contribution of
slots beyond 80 has absolute value at most $(a+82)2^{-80}$
by $V(v)\le v$. Here $a+82<3X$, so $24X$ grid units cover
all eight tails. To test every $r$ for the pointwise bound,
the script keeps a sorted list of the 128 remote values
$D_{80}^t(2r)$ modulo one, sliding by one row when $t$
advances by $6H$. The nearest value to $D_{80}^t(i)$ is a
circular predecessor or successor. Over the entire scan
the minimum distance in grid units is
$63\,334\,865\,828\,097\,332$, before subtracting $24X$.

For the hit count take $j=0$. If a remote pair has no hit,
[the nine-time estimate](paired-disjoint.md#4-what-avoidance-requires)
places $D_\infty^t(2r)$ within $2(14/1024)8^{-6}$ of a common
angle independent of $r$, by affine cancellation. Its finite
error is at most $12X$ grid units. The script checks the
maximum number of remote values in **any** closed circular
interval of width
$$
                    4(14/1024)8^{-6}+24X2^{-80}
$$
at each such $t$. This maximum is one. Thus at least 127 remote pairs contain a hit even without using
the common angle.

For the stronger individual result the script restores the
small-prime terms from the sieve identity. For each multiple
of four $x$ from $3573548$ through $3619436+511H$, it calculates
$
      \sum_{j=1}^{80} 2^{-j}
       (\varphi(3x-3+G+j)-\varphi(3x-3+j)).
$
These 29,358 tests include all original and remote starts
at offset zero. The minimum distance in grid units is
$7\,858\,679\,857\,079\,446\,364$. Subtracting $6X$ grid units
for the two remaining tails still gives
$\|2^{3x-3}(2^G-1)S\|>6.5\cdot10^{-6}$, exceeding
$(14/1024)8^{-4}$. Indeed seven consecutive avoidances give the
[three-time bound](five-weights.md#2-the-local-implication)
at the first five times. The nearest integers to twice the phase
multiply by eight for four steps, and the
[half-integer exclusion](paired-one.md#2-why-the-affine-terms-disappear)
applies at $x$ since $4\mid x,g$. This proves the stated hit
count. The seven-time windows at a fixed $n$ are disjoint since
$H=140$.

## 3. First-harmonic bounds

For each remote or reference factor use the argument rounded
down modulo one to the grid of $2^{15}$ points. Compute cosine
by its degree-17 Taylor polynomial about zero on the centered
interval, using $355/113$ for $\pi$, then round down to a
multiple of $10^{-6}$. Sine uses the same table with a quarter
turn. The coordinate error, including the geometric tail for
an omitted angle, is below $.0002$. Indeed the four errors sum
to at most
$$
  2\pi(2^{-15}+24X2^{-80})+3\cdot10^{-7}
            +\frac{(355/113)^{18}}{18!}+10^{-6}<.0002 .
$$
Here $|\pi-355/113|<3\cdot10^{-7}$ follows for instance from
$\pi=16\arctan(1/5)-4\arctan(1/239)$ by the alternating series
through the term of degree 11.

Slide the two complex remote means on each residue class of
$t\bmod 6H$. Each modulus has error at most $.0004$, and is
unchanged by the true reference rotation. The dot product with
the reference has error at most
$2(.0002)(2+.0002)<.001$ for each cosine mean. Subtracting
$.002$ from the difference of computed dot products gives
the last column of the table, including both references.

As a separate check on the first 4,096 starts the script also
uses $1-20\|x\|^2\le\cos(2\pi x)\le1-8\|x\|^2$. These coarser
bounds alone certify the sign of the gap at 4,094 or 4,095
of the starts in each case. The table method covers them all.

The same script checks [the joint lattice](paired-intact-lattice.md#3-finite-certificate-for-both-lengths-and-both-references)
of the two cutoffs on the first 4,096 starts.
