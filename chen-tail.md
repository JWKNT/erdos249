# Small real differences on a line of matched blocks

Write $a_m=\varphi(m)/2$, $s_m=\sum_{j\ge1}2^{-j}a_{m+j}$,
$L=\ln X$ and $D=L^{1/5}$. Fix $\delta>0$ and $C>0$.
Suppose
$$
              n(t)=Nt+n_0,\qquad v(t)=Vt+v_0
$$
have integer coefficients of size $O(X^C)$ and positive unequal
slopes. On an interval of $T\ge X^\delta$ consecutive integer
parameters suppose both values lie in $[2.4X,2.7X]$.
Then for an absolute constant $c>0$ and all sufficiently large $X$,
$$
 \#\{t: |s_{n(t)+1}-s_{v(t)+1}|\le X\exp(-3D)\}
                  \ll T\exp(-cD).                              \tag{1}
$$
In particular this is $o(T/(\ln X)^A)$ for every fixed $A$.
We can drop the primality tests entirely in this upper bound.

## 1. A finite record of the real tails

Exchange the forms if necessary so that $N>V$.
Set $J=\lceil6D\rceil$, $Y=\exp(2D)$. Consider all $2J$ forms
$$
            n+j,\ v+j\qquad (2\le j\le J+1).
$$
For each prime $p\le Y$, record which of them are divisible by $p$.
Include identically zero forms modulo $p$ deterministically.
For a slot $w$ write $f_Y(w)=\prod_{p\le Y,\,p\mid w}(1-1/p)$.
Since $w=O(X)$, the difference from $\varphi(w)/w$ is $O(L/Y)$.

Split the parameter interval into $\lceil e^{2D}\rceil$ consecutive
subintervals as equal in size as possible. On each, freeze the
linear prefactors at a representative $t_*$ in it and put
$$
 R=\frac12\sum_{j=2}^{J+1}2^{1-j}
 \big((n(t_*)+j)f_Y(n+j)-(v(t_*)+j)f_Y(v+j)\big).
$$
This depends only on the record. The omitted tails cost
$O((X+J)2^{-J})$, and the variation of either prefactor is
$O(Xe^{-2D})$ since $N(T-1),V(T-1)\ll X$.
Consequently
$$
   s_{n+1}-s_{v+1}=R+O(XL e^{-2D}).
$$
For large $X$ every parameter counted in (1) has
$|R|\le X e^{-1.8D}$.

## 2. Independence with a sufficiently small error

On any one subinterval replace the residue of $t$ at each
$p\le Y$ by an independent uniform residue. The probability of
any record event changes by $O(e^{-D})$ uniformly. Here is a
direct verification.

Call the outcome at $p$ nonempty if at least one form with
nonzero slope modulo $p$ vanishes. There are at most $2J$
nonempty residues. One may record the actual residue in the
nonempty case. Thus deterministic divisibilities and coincident
roots cause no difficulty. In the independent model the expected
number of nonempty primes is
$$
           \nu\le 2J\sum_{p\le Y}1/p\ll D\ln D
$$
by Mertens. Put $m=\lceil D^2\rceil$. More than $m$ nonempty
primes are bounded using the expectation of the binomial
coefficient of order $m$, at most $\nu^m/m!$ in the model.
For each record with at most $m$ nonempty primes, prescribe those
residues and use inclusion-exclusion through orders $m-1,m$ on
the remaining primes. The sum over these records of the widths
of the two Bonferroni bounds in the model is at most
$e^\nu\nu^m/m!\ll e^{-2D}$.

Every expanded term requires one residue at each of at most
$2m$ primes, hence one class modulo their product $d\le Y^{2m}$
by CRT. For each $d$ there are at most $(4J)^{2m}$ terms, up
to an absolute factor, since at each prime one chooses the
residue and whether it was prescribed or added. This also
covers the binomial coefficient estimate. The error per term
in normalized counts is $O(e^{2D}/T)$ by rounding. The total
error is at most
$$
 O\left(Y^{2m}(4J)^{2m}e^{2D}/T\right)=X^{-\delta+o(1)}
 \quad\text{as an upper bound},
$$
since $D^3=o(L)$. Summing the two bracketing inequalities proves
the comparison.

## 3. Deleting one prime

Use the slots $n+j$ for
$2\le j\le1+\lfloor D/2\rfloor$ with
$$
                       N/\gcd(N,V)\nmid n_0+j .
$$
There are at least $D/5$ for large $D$, since the modulus is at
least two. None of these slots has the same rational root as
any $v+h$, since coincidence requires
$V(n_0+j)=N(v_0+h)$. Their roots are also distinct from those
of all other $n$ slots.

Take primes $e^{D/3}<p\le e^{D/2}$ not dividing $NV$ or any
nonzero determinant of two of the $2J$ forms. The exclusions cost
$o(1)$ in reciprocal sum, since the product of all these nonzero
integers has logarithm $O_C(J^2L)$.
The remaining primes have reciprocal sum $\ln(3/2)+o(1)$
by Mertens. At such a prime a hit on any of the selected slots
is the only hit, and each selected slot has probability $1/p$.
Thus the probability in the independent model of no selected hit
at all is $\ll e^{-cD}$.

From any record with a selected hit and $|R|\le X e^{-1.8D}$,
delete one selected hit, say at the least such prime, changing
its outcome to empty. Fix the resulting record and the slot
$n+j$ of the deleted hit. Inserting a prime $p$ back at this
slot would lower $R$ by
$$
         \frac{2^{-j}(n(t_*)+j)}p f_Y(n+j),
$$
where the product is evaluated in the resulting record before
reinsertion. This product is at least
$\prod_{p\le Y}(1-1/p)\gg 1/D$, even for a model record.
For distinct possible primes $p,p'$ one has
$|1/p-1/p'|\ge e^{-D}$. The corresponding two values of $R$
would therefore differ by at least a constant times
$$
             X D^{-1}\exp(-(1+(\ln 2)/2)D)
                       >2X e^{-1.8D}
$$
for all sufficiently large $X$. At most one prime per slot can
yield a preimage. A preimage has probability at most
$2e^{-D/3}$ times that of the resulting record, because the
mass of the empty outcome at the changed prime is at least
$1-2J/p\ge1/2$. Summing over all resulting records and slots
costs $O(D e^{-D/3})$.

This proves the model upper bound. Section 2 transfers it to
each subinterval, and summation proves (1).

## 4. Equal slopes

The estimate also holds for equal positive slopes when the two
forms are distinct. Order them as $n=v+h$ with $h\ge1$.
Use every slot $n+j$ in the same initial range. At a prime
outside the exclusions above, a hit there also hits $v+j+h$
if that slot is included. There are no further hits. In the
deletion argument the two slots are then the very same integer
form with identical products before reinsertion, so the displayed
change in $R$ acquires the factor $1-2^{-h}\ge1/2$. The separation,
the probability of a selected hit and the count of possible
preimages still give (1).
