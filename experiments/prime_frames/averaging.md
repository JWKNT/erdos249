# Averaging the exceptional centers over shapes

The need for a sieve on the full CRT modulus disappears in
[the four-block proof](translated.md)
and [the three-block proof](triples.md).
Only the distinguished block needs an upper bound on its residual
valuation. The other blocks can be counted in the free shape variables.

Write $\theta=0.4736$, $L=\ln X$ and
$m=\lfloor c\sqrt{\log_2 X}\rfloor$. For $B$ blocks assume
$$
 0<c<\sqrt{2\theta/B}.
$$
Then the conclusions about **total endpoint quadruples and translations
per quadruple** in the two linked notes hold up to the following limits.

| Blocks $B$ | Upper limit on $c$ | Endpoint quadruples, at least | Depths per quadruple |
|---:|---:|---:|---:|
| 4 | $\sqrt{\theta/2}$ | $X^3\,2^{-2m^2-O_c(m\log m)}$ | $\gg X/L^4$ |
| 3 | $\sqrt{2\theta/3}$ | $X^2\,2^{-3m^2/2-O_c(m\log m)}$ | $\gg X/L^{k+2}$ |

Here $k$ is the fixed Maynard tuple size from the three-block proof.
In fact a positive proportion of the respective shape boxes have the
indicated number of quadruples divided by the size of that box, up to
constant factors. For each quadruple the four columns $e_i-K$ are
primes in $[K+3,2K+2]$ at every counted depth, with
$F_0=1$ and midpoint $W_K\equiv 2^{m-1}\pmod {2^m}$.
This precision is still much smaller than the quadratic modulus uses.

## 1. Shape variables and prime choices

In the three-block case the offsets are $(0,a,a+d,2a+d-2)$ with
$d$ bounded and fixed at scale $X$. In the four-block case they are
$(0,2a,2b,2a+2b+2)$. Let $\mathbf a$ denote the one or two shape
variables and $s=B-2$ their number. Sections 1 and 2 of the
three-block proof, or Section 1 of the four-block proof with the
finite list of prime intervals in its Section 3, supply
$\gg X^s$ good shapes in the respective boxes. This statement is
independent of all subsequent prime pool choices.

Choose $\alpha>1/\theta$ sufficiently close to $1/\theta$ that
$$
 w=\alpha c^2/2,\qquad Bw<1.
$$
Fix $A>0$. We will take $C=\lceil C_0\log_2 m\rceil$ for a sufficiently
large fixed $C_0$. Write
$$
 B_0=2^{m-C+1},\qquad E=B_0u,\quad u\text{ odd},\qquad
 1.45X\le E\le1.55X.
$$
Use the requests of the linked proofs. At the offset $d_i$ request
valuation $m+1-\max(0,-v)$ for $\varphi(E+d_i+v)$ at
$-m+1\le v\le C$, always omitting the distinguished position $d_i+v=0$.
Combine overlapping requests by taking the maximum.
Each of the $B$ resulting blocks costs $m^2/2+O_c(m\log m)$ bits.
The relative positions and costs in each block are independent of
$\mathbf a$. In particular the merged block has fixed internal gap $d$.

For each relative request of $b$ bits choose a distinct odd prime $P$
as in the [Harman pools](../../harman.md#2-replacing-the-auxiliary-pools)
with $q=2^{\lceil8\log_2 m\rceil+b+1}$,
$$
 P\equiv1+q/2\pmod q,\qquad q^\alpha/(\log(q^\alpha))^2<P\le q^\alpha.
$$
Each successive choice has $\gg_\alpha q^{\alpha-1}/\log q$ options.
The choices are made **before** specializing the shape. Let $Q_0$ be
the product in the distinguished block at offset zero and $Q_1,\ldots,
Q_{B-1}$ the remaining block products. Then
$$
 Q_i=X^{w+o(1)},\qquad
 Q=2B_0\prod_i Q_i=X^{Bw+o(1)}.
$$
Require $E+d_i+v\equiv0\bmod P$ at each relative position.
Besides $E\equiv B_0\bmod 2B_0$, the anchor congruences prescribe one unit class
for $u\bmod Q_0$ since $0<|v|<P$. **No unit condition is needed at
the other blocks**, even if $P\mid d_i+v$ for the chosen shape.
Divisibility by $P$ always forces the requested lower bound.

## 2. Moving the exceptional set

For each fixed good shape, the CRT gives $\asymp X/Q$ centers $E$.
For fixed $E$ satisfying the anchor conditions, the other blocks
restrict the shape variables instead. The number of compatible
shapes in the full box is at most
$$
 O\left(\frac{X^s}{Q_1\cdots Q_{B-1}}\right).                 \tag{1}
$$
For $B=3$ each other congruence has slope 1 or 2 in $a$, hence fixes
its residue at the odd prime in question. For $B=4$ each congruence
cuts out exactly one affine hyperplane modulo its prime. Counting
modulo $Q_1\cdots Q_{B-1}<X$ in each coordinate gives (1) by the CRT.

Apply [the uniform valuation estimate, equation (9)](../../crt-density.md#3-uniform-control-of-the-other-prime-factors)
to $Y=X/B_0$ and modulus $Q_0$, with its parameter $K=m$.
The modulus is odd squarefree, its largest prime factor is
$2^{O_c(m)}=Q_0^{o(1)}$, $\log Q_0\asymp m^2$ and
$\log Y/\log Q_0\to1/w>B\ge3$. It follows, on fixing $C_0$
sufficiently large, that all but
$$
 o\left(\frac X{B_0Q_0}m^{-A}\right)
$$
of the anchor centers have $v_2(\varphi(u))\le C$. The implied
constant in the valuation cutoff may be fixed uniformly for all
these moduli using a fixed compact interval around $1/w$.
The estimates on the moduli hold for any fixed $C_0$.
By (1) the exceptional centers cost only
$$
 o\left(\frac{X^{s+1}}Q m^{-A}\right)                         \tag{2}
$$
pairs of centers and shapes. In particular for all but $o(X^s)$
good shapes at least a fixed positive fraction of the centers remain.

For a remaining center, oddness of $u$ gives
$m-C\le v_2(\varphi(E))=m-C+v_2(\varphi(u))\le m$.
Take $j_0=m-v_2(\varphi(E))$ and $e=E+j_0$. The first endpoint
label is the midpoint, and all others are zero modulo $2^m$ by
the requests above. The prime translations for the shape therefore
give the desired assertions just as in the linked proofs.

## 3. Multiplicity

For each prime assignment the total number of compatible centers
per shape before deletions is $O(X/Q)$. Summing over assignments,
the available weight $\sum X/Q$ is at least
$$
 X\,2^{-Bm^2/2-O_c(m\log m)}
$$
by the successive pool bounds and the inequality $P\le q^\alpha$.
The uniform loss in (2) implies that all but $o(X^s)$ good shapes
retain a fixed fraction of this weight, by summing the loss first
over assignments and then over shapes. For fixed shape and $E$,
each chosen prime divides its prescribed positive integer of size
$O(X)$, so the multiplicity is at most
$(O(\log X))^{O_c(m)}$. The map to $e$ costs at most another $C+1$.
Both fit in the stated error, proving the table and the claim on
shape counts.
