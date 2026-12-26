# Comparing two corrected cutoffs on the same odd pair

Compare the [corrected Möbius sums](paired-mobius-correction.md#6-applying-the-correction-on-the-original-pair)
at two cutoffs. This removes the unknown phase exactly. The two
sums can differ on a positive fraction of the scan even for an
arbitrarily small fixed relative change in the logarithmic parameter.
We obtain a leading constant both at exponentially small distances and
in any fixed arc away from zero.

## 1. Result

Use $m=\lfloor\log_2 X\rfloor+1$, $L=\ln X$, $b=\ln2$.
Keep any original strict gap $G$ and the consecutive scan of
$M=.078X+O(1)$ starts $t=3n-3+j$. Put
$$
 Y_a=\sqrt X e^{-a/2},\qquad
 B_a(t)=\sum_{h=1}^{2m}2^{-h}
                 \big(F^*_a(t+G+h)-F^*_a(t+h)\big)
$$
where $F^*_a$ is the corrected formula at parameter $a$ and cutoff
$Y_a$. Take real parameters
$$
          (\ln m)^2\le r<R\le\frac{L\ln\ln m}{10\ln m},
      \qquad u=R-r\ge1,\qquad \rho=\frac{uR^2}{L^2}.
$$
Write $\Pr$ for the uniform fraction of starts and
$V=B_r(t)-B_R(t)$.

**Theorem.** For each fixed circle interval $J$ whose closure
avoids zero,
$$
    \Pr(V\bmod1\in J)
     = \frac{2 |J| u}{3b L^2}(R^2+Rr+r^2)
                        +o(\rho)+O(\rho^2).                     \tag{1}
$$
For every fixed $c>0$, uniformly over $r\le\lambda\le R$,
$$
 \Pr(\|V\|>c e^{-\lambda})
      =\frac{2u}{3b L^2}
          \big(R^2+Rr+r^2+3\lambda(R+r)\big)
                        +o(\rho)+O(\rho^2).                     \tag{2}
$$
The bounds are uniform in the pair. The remainders give
asymptotics for $\rho=o(1)$, and lower bounds of order $\rho$
for $\rho$ at most a sufficiently small constant and $|J|>0$.
In particular if $u=o(R)$ and $\rho=o(1)$ the leading terms are
$2|J|\rho/b$ and $6\rho/b$ respectively.

For longer intervals of parameters there is a bound against **any**
common prediction $\beta(t)$, including $2^t(2^G-1)S$ or zero.
Take any interval of length $H$ inside $[A,2A]$ within the parameter
range, put $W=L^2/A^2$, and take $0<\nu<1$. The number of integer
$a$ in the interval for which
$$
                 \Pr(\|B_a(t)-\beta(t)\|>1/8)<\nu
$$
is at most
$$
                      O\big((1+H/W)(1+\nu W)\big).             \tag{3}
$$
The same bound applies to Lebesgue measure for real $a$.
Thus when $A\gg m^{2/3}$ and $H\asymp A$, a vanishing failure
fraction can occur only on a vanishing proportion of parameters.
One may fix $\beta=B_{a_0}$ at any reference cutoff, including one
outside the interval. This gives a bound for most large changes.
[Section 7](#7-a-growing-list-at-each-parameter) permits a list of
up to $\sqrt A/(\ln A)^2$ short arcs chosen separately at each cutoff.
The estimate leaves individual prescribed long jumps open.

## 2. The inputs that change

By [the exact input error](paired-mobius-correction.md#7-the-leading-constant-at-the-full-cutoff),
for $X\le l\le4X$ the difference $F^*_r(l)-F^*_R(l)$ vanishes
except on inputs
$$
 \mathcal P=\{l=DPQ:\quad Y_R<P\le Y_r,\quad P<Q,\quad
                                P,Q\ \text{prime}\},            \tag{4}
$$
and two negligible sets described below. On (4) it equals
$d(D)=2\varphi(D)$. Indeed both hidden primes exceed $Y_R$ and
at most one exceeds $Y_r$. If both were above $Y_r$, the errors
at the two parameters would agree exactly. The bound $D\le4e^R$
makes the representation in (4) unique.

The two sets we discard are multiples of a prime square above
$Y_R^2$ and integers supported on primes at most $4e^R$.
The first has fraction $O(1/Y_R)$. For the second put
$z=4e^R$, $v=L/R$, $\sigma=(\ln v)/(2R)$ and
$S_z(l)=\prod_{p\le z}p^{v_p(l)}$. The mean of $S_z(l)^\sigma$
is bounded by
$$
 \ll \prod_{p\le z}\frac{1-1/p}{1-p^{\sigma-1}}
 \le\exp\left(O\left(\sum_{p\le z}(p^\sigma-1)/p\right)\right)
 \le\exp(O(\sqrt v\ln v)).
$$
Indeed expand in nonnegative divisor weights with local coefficients
$p^{j\sigma}-p^{(j-1)\sigma}$ at $p^j$ and count multiples.
For the final inequality use $p^\sigma-1\ll\sigma\sqrt v\ln p$
and $\sum_{p\le z}(\ln p)/p\ll R$. Thus $S_z(l)\ge X$ costs a
fraction $\ll\exp(-\tfrac12 v\ln v+O(\sqrt v\ln v))\le m^{-5+o(1)}$
by the range of $R$. Both sets together cost $o(\rho)$ even after
summing over the two lists of $2m$ slots.

Use only $1\le h\le K=\lceil4R\rceil$. Outside those exceptions
there is a deterministic tail bound
$O(e^R 2^{-K})=o(e^{-R})$ because $d(D)\le8e^R$.

## 3. Two translated inputs

For $0<|j|\le4X$ we have uniformly
$$
 \#\{l:\ l,l+j\in\mathcal P\cap[X,4X]\}
       \ll X\left(\frac{uR}{L^2}\right)^2.                       \tag{5}
$$
Apply the [two-input sieve](paired-mobius-law.md#2-two-inputs-at-any-fixed-separation)
at parameter $R$. Its proof needs only $R=o(L)$ and $R\ge(\ln m)^2$.
Write $l=DPQ$, $l+j=D'P'Q'$. Since $u\ge1$ we now have
$$
 \#\{\text{dyadic intervals for }P'\}\ll u,\qquad
 \sum_{Y_R<P\le Y_r}1/P\ll u/L.                                 \tag{6}
$$
This replaces two factors of $R$ by $u$ in the sum of main terms.
The remaining small-factor sum is still $O(R^2)$ uniformly in
$j$, and the total power errors remain $O(X^{.79+o(1)})$.

## 4. The first and second counts

Let $N_t$ count occurrences in (4) at the $2K$ inputs
$t+\nu+h$ with $\nu=0,G$ and $1\le h\le K$. These arguments are
distinct since $G\ge m^{1.08}$. Summing (5) over
the $O(R^2)$ ordered pairs gives
$$
                   \mathbb E_t N_t(N_t-1)\ll \rho^2.             \tag{7}
$$

For each slot, count the inputs in (4) with a fixed $D$.
Uniformly in the slot and $D\le4e^R$, the fraction is
$$
     \frac{2}{DL^2}\big(W_D+E_D\big),\qquad
     W_D=(R-\ln D)_+-(r-\ln D)_+,\qquad
     \sum_{D\le4e^R}\frac{|E_D|}{D}=o(uR),                      \tag{8}
$$
where one may also take the maximum of $|E_D|$ over slots inside
the last sum. Indeed let $[a,a+M)$ be the translated scan. For
$Y_R<P\le\min(Y_r,\sqrt{a/D})$ the count of $Q>P$ is
$(2+o(1))M/(DPL)$ uniformly, ignoring a possible endpoint.
For an upper bound replace $a$ in that square root by $a+M$
and allow all $Q$ in the interval. In either case the reciprocal
sum on $P$ is
$$
      \frac{1}{L}\left(W_D+o(u)+O(\mathbf1_{D>e^r})\right).
$$
In fact the logarithmic length of the prime interval is $u/2$
for $D\le e^r$ and $W_D/2+O(1)$ otherwise, and all logarithms
are $L/2+O(R)$. This uses partial summation of the prime number
theorem, with endpoint errors $o(1/L)$ since $u\ge1$.
The range $e^r<D\le4e^R$ has harmonic mass $O(u)$, proving (8).

## 5. Counting the distances for one input

We use an elementary fact about the binary digits of $d(D)=2\varphi(D)$.
For each fixed circle interval $I$, let
$$
      H_I(D)=\#\{1\le h\le\lfloor\log_2 d(D)\rfloor:
                              d(D)/2^h\bmod1\in I\}.
$$
Then
$$
    \sum_{D\le4e^R}\frac1D
        \left|H_I(D)-\frac{|I|\ln D}{b}\right|=o(R^2).          \tag{9}
$$

Here is a proof to account for multiplicities of the totient.
Let $\Omega$ count prime factors with multiplicity. Except for a
set of $D$ of harmonic mass $o(1)$ we have
$\Omega(D)\le C_0\ln R$ and $\Omega(p-1)\le C_0\ln R$ for every
prime $p\mid D$, for a sufficiently large constant $C_0$.
Indeed $\sum_{n\le4e^R}(3/2)^{\Omega(n)}/n\ll R^{3/2}$ by the
Euler product. For the second exclusion sum $O(R/p)$ over bad
$p$ and apply the same estimate to $p-1$.

For the retained inputs $\Omega(\varphi(D))\ll(\ln R)^2$.
Any given totient value comes from at most
$\exp(O((\ln R)^2\ln\ln R))$ retained inputs. To count them,
choose at most $C_0\ln R$ ordered prime-power factors for $D$,
first specifying their local totients by allocating the prime factors
of $\varphi(D)$ among them. A prescribed local totient admits $O(R)$
prime powers, since the exponent is $O(R)$ and fixing it leaves at
most one prime. This proves the bound, including factors with local
totient one.

For binary strings of length $l$ and a fixed word of length $j$,
the number whose frequency of that word differs from $2^{-j}$ by
a fixed positive tolerance is $O(2^l e^{-c l})$. Partition starting
positions modulo $j$ into classes of disjoint words and apply a
binomial tail bound on each class. The same estimate for any fixed
tolerance holds when prescribing the leading bit, by increasing
the constant. For a dyadic interval of length $2^{-j}$,
$H_I(D)$ counts such words in the bits of $d(D)$ up to $O(j)$
end positions. Approximate any fixed interval from within and without
by finite unions of these intervals, allowing any choice of endpoints.
For $D\ge e^{\sqrt R}$ the multiplicity bound above is
$\exp(o(l))$ since $\ln d(D)=\ln D+O(\ln(2R))$ by Mertens'
product estimate. Each such $D$ has weight $O(2^{-l})$ by
$d(D)\le2D$. Thus apart from harmonic mass $o(1)$ the frequency
error is within any fixed tolerance. Smaller $D$ have harmonic
mass $O(\sqrt R)$, which suffices for (9) by letting the tolerance
tend to zero.

For a fixed interval $J$ away from zero, the count through
$1\le h\le K$ of $\pm d(D)/2^h\bmod1$ in $J$ has the same estimate
(9), since only $O_J(1)$ further positions can contribute. For the
test $\|d(D)/2^h\|>c e^{-\lambda}$ the analogous main term is
$(\ln D+\lambda)/b$. Indeed through $\lfloor\log_2 d(D)\rfloor$
we lose $o(R^2)$ in the weighted sum by bounding the excluded
positions with any fixed sufficiently small arc around zero
and using (9). Beyond this point there is at most one transition
position before $d(D)/2^h\le1/2$, then $\lambda/b+O_c(1)$ further
positions in total satisfy the test. The endpoint is below $K$.
These estimates are uniform over $r\le\lambda\le R$.

## 6. Combining the counts

On starts with $N_t\le1$ and without the exceptions of Section 2,
the test measures just the one signed value $d(D)/2^h$ if present,
up to $o(e^{-R})$. Thus for (1) we can sum occurrences using fixed
slightly smaller and larger intervals and then let their lengths
tend to $|J|$. For (2) we can use $2c$ and $c/2$ in the two
bounds. Discarding starts with multiple occurrences costs at most
(7), including in the counts with multiplicity, since
$N_t\le N_t(N_t-1)$ when $N_t\ge2$.

The errors in (8) summed over the $2K$ slots cost $o(\rho)$.
Since $W_D\le u$, (9) and its extensions also cost $o(\rho)$
after multiplication by $O(u/L^2)$. For both signs together the
remaining main terms are
$$
 \frac{4}{bL^2}\sum_{D\le e^R}\frac{W_D}D
            \begin{cases}|J|\ln D &\text{for (1)},\\
                          \ln D+\lambda&\text{for (2)}.
            \end{cases}
$$
By integral comparison,
$$
 \sum_{D\le e^R}\frac{W_D}D=\frac{R^2-r^2}{2}+O(u),\qquad
 \sum_{D\le e^R}\frac{W_D\ln D}D=\frac{R^3-r^3}{6}+O(uR).
$$
For the second error bound one may integrate $W(x)x$ against
the harmonic sum on the logarithmic scale, where
$W(x)=(R-x)_+-(r-x)_+$. Its total variation on $[0,R]$ is
$O(uR)$. These evaluations prove (1) and (2).

Finally divide the parameter interval in (3) into
$O(1+H/W)$ blocks of length at most $c_0W$, with $c_0>0$
a sufficiently small absolute constant. For two parameters $r<R$
in one block at distance $u\ge1$, (1) with $J=(1/4,3/4)$ gives
$$
                  \Pr(\|B_r-B_R\|>1/4)\gg u/W.
$$
Indeed $\rho\le4c_0$ and $\rho\ge u/W$. If both parameters meet
the strict inequality in (3), the triangle inequality bounds this
probability by $2\nu$. Thus the parameters meeting it in any one
block have diameter $O(1+\nu W)$, which proves (3).
This argument uses only the differences of corrected formulas.
The possibility of an individual exceptional cutoff, and the
fractional part of the original series, remain open.

## 7. A growing list at each parameter

There is a stronger form of (3). Fix an integer
$1\le k\le\sqrt A/(\ln A)^2$. Allow an arbitrary union $U_a$ of
at most $k$ circle intervals of length $1/(4k^2)$, chosen separately
for every $a$. The common prediction $\beta(t)$ is unrestricted as
before. The bound (3) still holds for the parameters satisfying
$$
           \Pr(B_a(t)-\beta(t)\bmod1\notin U_a)<\nu .             \tag{10}
$$
One can take a supremum of the covered fraction over the lists at
each parameter. For real parameters the bound holds even for outer
Lebesgue measure. In particular one may set $\beta=0$ to test the
corrected arithmetic sums themselves.

To prove this, in a block as in Section 6 take $r,R$ separated by
$u\ge1$. If (10) holds for both, then $V$ lies in $U_r-U_R$
outside a fraction at most $2\nu$ of starts. This difference set
is covered by at most $k^2$ arcs of length $1/(2k^2)$. We show
that the fraction outside any such cover is $\gg\rho$ uniformly
for $\rho\le c_0'$ with a sufficiently small absolute $c_0'>0$.
Only the constant in the block length in Section 6 needs to change.

Take a power of two $Q=2^j\in[128k^2,256k^2)$. For
$R/4\le\ln D\le R/2$ and $l$ the bit length of $d(D)$, the
frequency among $1\le h\le l-1$ in each of the $Q$ dyadic cells
of the points $d(D)/2^h\bmod1$ is at most $3/(2Q)$, apart from
a set of $D$ of harmonic mass $o(1)$. Indeed $l\asymp R$ and
$l/(Qj)\gg(\ln R)^3$ since $R\in[A,2A]$. The proof of (9),
using the binomial upper tail at $5/4$ times the mean within each
class of disjoint words, bounds the fraction of exceptional binary
strings at each length by
$$
                   O\big(j Q\exp(-c l/(jQ))\big).
$$
The first $j-1$ positions contribute at most $j/(l-1)=o(1/Q)$
to a frequency. The exponential saving absorbs the multiplicity
$\exp(O((\ln R)^2\ln\ln R))$ of Section 5 and the sum over $l$.

After enlarging the covering arcs by the tail error in Section 2,
at most $Q/2+3k^2$ dyadic cells suffice to cover their union.
This also holds for the reflected arcs. Thus for either sign at
least a fixed positive fraction of the $l-1$ positions stay outside.
By (8), using $W_D\ge u/2$ on this range, the resulting count
of individual occurrences divided by $M$ is
$$
              \gg \frac{u R}{L^2}
                  \sum_{e^{R/4}\le D\le e^{R/2}}\frac1D
              \gg\rho .
$$
The errors of (8) and the exceptional $D$ cost $o(\rho)$ here.
Discard the exceptional starts of Section 2 and all multiple
occurrences using (7). This preserves the lower bound for
$\rho\le c_0'$ and proves the assertion by the same diameter
argument as in Section 6.
