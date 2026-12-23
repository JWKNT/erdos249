# A single subset sum modulo $2^g-1$

We can replace the three [mask labels](modular-masks.md) by
one residue and require the signed pattern to repeat with
opposite signs. The two copies are adjacent. There is one more
mask than available residues.

Write $S=\sum_{j\ge1}\varphi(j)2^{-j}$, $a_j=\varphi(j)/2$ for
$j\ge3$ and $s_b=\sum_{j\ge1}2^{-j}a_{b+j}$. At scale $X$ set
$$
 b=2X+3,\quad n=\lceil\log_2 X\rceil,\quad
 g=n+2\lceil\log_2 n\rceil,\quad M=2^g-1.
$$
Compute the $g$ integers
$$
 w_i=\sum_{t=1}^g 2^{g-t}a_{b+i+t},\qquad 0\le i<g.
$$
These use just $2g-1$ consecutive totients. For $0\le k\le M$
take the sum of the $w_i$ selected by the one bits of $k$,
modulo $M$. Pick any two masks $j<k$ giving the same sum.
For example, stop at the first repeated residue.

Subtract their digits to get $y_i=k_i-j_i$ and let
$$
 R_0=0,\quad R_i=2R_{i-1}+a_{b+i},\quad
 V=k-j,\quad P=\frac1M\sum_{i<g}y_i(R_{g+i}-R_i),\quad
 v=\frac V{\gcd(V,P)}.
$$
Here $P$ is integral since $R_{g+i}-R_i=M R_i+w_i$.
Use the doubled pattern $z=(-y,y)$, of length $2g$. Define
$$
 A_u(d)=\sum_{t=0}^{d-1}2^t a_{u-t},\qquad
 B_d=\sum_{i<2g}z_i A_{b+i}(d)\pmod {2^d}.
$$
Call the first $m$ with $B_m\ne0$ a split. It gives exactly
$B_m=2^{m-1}\bmod 2^m$.

**Theorem.** For every rule choosing the two masks at every scale,
the following are equivalent.

1. $S$ is irrational.
2. The reduced denominators $v$ are unbounded.
3. There are splits with $m\le g$ at unbounded scales.
4. At unbounded scales the following integer is nonzero, with
   primes denoting the next scale $X+1$,
   $$
   D=4PV'-P'V-(2a_{b+1}+a_{b+2})VV'.
   $$

Under rationality with odd denominator part $q$, every choice
eventually gives $v=q$ and $B_d=0$ through $d=X$. Under
irrationality all choices split simultaneously by $g$ at
unbounded scales. At each split by $g$ for large $X$, we can
choose $0.95X\le K\le X$ so the coefficients $z_i$ at columns
$b+i-K$ also give **odd** $F_0$. This last assertion is the
[prime-square parity argument](modular-masks.md#4-odd-parity-for-any-nonzero-mask-difference).
The signed vector has coefficient sum zero.

## 1. Why one odd modulus suffices

The binary moment of $z$ equals $MV$ and its sum against the
$R_i$ equals $MP$. The identity $s_{b+i}=2^i s_b-R_i$ gives
$$
 E=V s_b-P=\frac1M\sum_{i<g}y_i(s_{b+g+i}-s_{b+i}),
 \qquad |E|\le\frac{2Xg}{M}\le\frac6n
$$
for large $X$, since $0<s_u\le(u+2)/2$. The exact dyadic identity is
$$
 B_d\equiv M(V A_b(d)+P)\pmod {2^d}.                    \tag{1}
$$
If $S$ is rational, $s_b$ has reduced denominator exactly $q$
eventually since $s_b\equiv 2^{b-1}S\pmod1$. Thus $qE$ is an
integer of magnitude less than one. We obtain $P/V=s_b$ and
$v=q$. Also $A_b(d)=2^d s_{b-d}-s_b$, so (1) vanishes through
$d=X$ by oddness of $q$.

Conversely if $v$ is bounded, $D/(VV')$ has bounded denominator.
It equals $-4E/V+E'/V'$ and tends to zero, so $D=0$ eventually.
Eventual vanishing makes $E'/V'=4E/V$ and hence $E=0$ eventually.
One exact equality $P/V=s_b$ already makes $S$ rational. This
proves the equivalence of 1, 2 and 4.

## 2. A direct bit bound from adjacent fractions

If $D\ne0$, at least one of the two doubled patterns splits by
$1+\nu_2(D)$ whenever this precision is in range. Indeed
$$
 A_{b+2}(d)\equiv4A_b(d)+2a_{b+1}+a_{b+2}\pmod {2^d}.
$$
If both patterns vanish at precision $d$, (1) and oddness of
both moduli imply $2^d\mid D$. Furthermore, for large $X$,
$$
  |D|\le 30\max(V,V')/n,\qquad
  vv'\ge n\min(V,V')/30\quad(D\ne0).
$$
The first follows from the errors above and the second from
$|D|/(VV')\ge1/(vv')$. In particular $1+\nu_2(D)\le g$
eventually when $D\ne0$ since $g'\le g+3$. This proves 3 under
irrationality without using any other large-scale estimates.

A second shortcut concerns just one scale. If $v$ is even then
$$
                  m=1+\nu_2(\gcd(V,P)).
$$
Indeed, after removing this gcd the numerator is odd and the
denominator even, so (1) has the indicated valuation.

## 3. Simultaneous splits for every choice

Set $N=2^g$ and $x=2^{b-g-1}S$. For irrational $S$ there
are unbounded scales with
$$
            \|u x\|\ge1/(64N)\qquad(1\le u<N),
$$
where the norm denotes distance to an integer. Otherwise take
violations $|u x-p|<1/(64N)$ at all large scales. Write
$\lambda=2^{2+g-g'}=A/B$ in lowest terms. Then $x'=\lambda x$,
$1\le A\le4$, $1\le B\le2$ and $1\le N'/N\le8$. Consequently
$$
 |A p u'-B p'u|<(A N'/N+B N/N')/64<1 .
$$
The integer is zero. Thus $p/(2^{b-g-1}u)$ is eventually
constant with limit $S$, a contradiction.

At such scales $V<N$ for every matching pair. We have
$$
 V A_b(g)+P=2^g V s_{b-g}-E,
 \qquad s_{b-g}\equiv x\pmod1 .
$$
The distance to $2^g\mathbb Z$ is at least $1/64-6/n>0$
eventually. Now use (1). A separate application of the
[small-denominator argument](modular-masks.md#5-a-shorter-test-using-the-reduced-denominator)
at anchor $b=2X+3$ also gives unbounded scales where every
matching pair has $v>n/128$.

## 4. First repetitions in finite data

[Exact search output](experiments/mersenne.txt) records $X=2^n$,
$10\le n\le27$. All 18 first repetitions split by bit five and
12 split at bit one. At $n=27$ the first collision has
$k=4326017$, $j=822590$ and $v=3503427$. Its 32 signed positions
give $m=3$ and $F_0=-34714495$ at $K=X$. At $n=10$ the adjacent
fractions give $D=0$ even though $m=1$. Thus a single zero
determinant can miss a split. The column `det_nu2` uses `inf`
for this case.

Run `python3 -B experiments/mersenne.py`. The [search](experiments/mersenne.py)
minimizes $k$, then $j$, exactly. The two masks cannot share a
set bit at the first collision, since clearing it would decrease
both. Loop over the largest occupied bit, which has sign plus.
Split the lower ternary digits in half and keep the least pair of
positive and negative masks at each residue in the lower half.
For each upper half there is just one complementary residue.
This finds the first match with a number of operations of order
$3^{t/2}$ up to polynomial factors in $g$ when $k$ has $t$ bits.
The code checks small searches against ordinary enumeration and
recomputes the weighted sums, midpoint and odd pairing directly.

The observations do not prove unbounded success. A concrete
sufficient target is to find first matches with **even** reduced
denominator at unbounded scales.
