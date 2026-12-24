# Counting limits for two ways of preparing adjacent midpoints

Write $\nu=v_2$, $L=\ln X$, $B=1+\ln L$, $G=\lfloor c\sqrt L\rfloor$,
$G\le m\le CG$ and $H=m+G$, with $c,C>0$ fixed. All centers
lie in $[X,C_0X]$ for fixed $C_0>1$. The quantity relevant to
a spacing argument over a real interval of length $X$ is
$$
             \frac{2^H}{X}\#\{\text{distinct centers}\}.
$$
The following upper bounds hold over unions of constructions,
so duplicating representations or changing all the auxiliary
primes at once does not increase the bounds.

* Forcing a fixed prefix residue throughout a progression by congruences
  gives at most $X2^{-H^2/2+o(H^2)}$ centers. For the actual
  flat divisibility conditions in
  [the two-error construction](both-sides.md#5-selecting-the-prime-hits)
  the exponent is $-H^2+o(H^2)$.
* Even if the past is free, the balanced prime pairs of
  [Section 4 there](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain)
  give at most $X2^{-H-G+o(G)}$ centers. This estimate allows
  **every** residue of the progression parameter, all offsets
  and all multipliers subject to the size and single prime
  condition below.

These are limitations on a count argument. They do not give
lower bounds on individual real errors or rule out clustering.

## 1. Harmonic costs

For $0<a<1$ and $z\ge1$ we have
$$
 \sum_{d\le X}\frac{z^{\omega(d)}2^{a\nu(\varphi(d))}}{d}
 \le \left(1+\frac{O(z)}{1-a}\right)
             \exp\left(O\left(\frac{zB}{1-a}\right)\right).       \tag{1}
$$
Here $\omega$ counts distinct prime factors. The Euler factor
at two is bounded by the parenthesis. The log of the product
over odd primes is bounded by
$z\sum_{2<p\le X}2^{a\nu(p-1)}/(p-1)$. Grouping by $\nu(p-1)$
and using [the harmonic progression bound for powers of two](crt-density.md#3-uniform-control-of-the-other-prime-factors)
$\sum_{p\le X,\ p\equiv1\bmod2^j}1/p\ll B/2^j$
gives (1). In particular taking $z=1$, $a=1-\sqrt{B/m}$ gives
uniformly for $-1\le b\le m$
$$
 \sum_{\substack{d\le X\\\nu(\varphi(d))\ge b}}\frac1d
                 \le 2^{-b+O(\sqrt{mB})}.                        \tag{2}
$$

## 2. The cost of termwise preparation of the past

Let $0\le h_j\le H+1$ be integers for $1\le j\le H$. Count all
$n$ for which there exist divisors $d_j\mid n-j$ with
$$
       \nu(\varphi(d_j))\ge h_j,\qquad
       D=\operatorname{lcm}(d_1,\ldots,d_H)\le X.
$$
Sharing primes is allowed. The count is at most
$$
             X2^{-\sum_j h_j+O(H^{3/2}\sqrt B)}.                 \tag{3}
$$
Indeed
$$
     \nu(\varphi(D))\ge \sum_j\nu(\varphi(d_j))-O(H\ln H).
$$
For an odd prime $p$ occurring more than once, the number of
additional occurrences is at most $H/p$, and $p\le H$. Their
contribution is at most $\sum_{p\le H}(H/p)\log_2 p=O(H\ln H)$
by the elementary Chebyshev bound and partial summation.
For two, count the occurrences of each power $2^a$, $a\ge2$,
after the first, at most $H/2^a$.

For fixed $D$, each maximal prime power in it divides one of the
$n-j$, so there are at most $H^{\omega(D)}$ classes modulo $D$.
Each costs $O_{C_0}(X/D)$ centers. Apply (1) with $z=H$ and
$a=1-\sqrt{B/H}$ to obtain (3).

### Rigidity even for congruences with cancellation

Let $P_{n-1}=\sum_{i=3}^{n-1}2^{n-1-i}\varphi(i)/2$.
Suppose that on a class $t\bmod A$ with $A\le X$,
$P_{n-1}$ has a **constant** residue modulo $2^H$ for all
sufficiently large $n$ in the class. This residue must be zero.
Indeed impose, for all $1\le i\le H$, $n\equiv i\bmod q_i$
at distinct fresh primes $q_i>H$ with $q_i\equiv1\bmod 2^{H+1}$.
The Chinese remainder theorem gives arbitrarily large such $n$,
and kills all terms of the prefix modulo $2^H$.

Individual terms must then be highly divisible. We claim
$$
    d_j=(t-j,A)\qquad\Longrightarrow\qquad
    \nu(\varphi(d_j))\ge H-j.                                    \tag{4}
$$
Impose the same extra conditions as before except at $i=j$.
This gives a class $t'\bmod A'$ with
$(t'-j,A')=d_j$, since the primes exceed $H$. The unit
$(t'-j)/d_j\bmod A'/d_j$ is a product of one or two classes
of primes $3\bmod4$. If $4$ divides the modulus, use one factor
for a target $3\bmod4$ and two for $1\bmod4$. Otherwise one
suffices. In the two-factor case take the first class to be
$-1$ modulo the modulus and solve for the last one. The Chinese
remainder theorem and Dirichlet's theorem give distinct
arbitrarily large such primes avoiding $d_j$. Taking their
product times $d_j$ as $n-j$ gives $\nu(\varphi(n-j))\le
\nu(\varphi(d_j))+2$. Since all terms except the one at $j$
vanish, this remaining $2^{j-1}\varphi(n-j)/2$ is divisible by
$2^H$. This proves (4).

Consequently the union of **all** progressions of this kind
contributes at most $X2^{-H^2/2+O(H^{3/2}\sqrt B)}$ centers by
(3) with $h_j=H-j$, since the lcm divides $A$. This test only
needs the residue condition on the infinite progression. It does
not apply if it holds solely on a finite interval or on the
subset passing prime tests.

### Even a small menu of residues costs almost as much

More generally take $0\le s\le H$ integral. Suppose that on
$t\bmod A$ the prefix $P_{n-1}\bmod 2^H$ eventually takes at
most $2^s$ values, with the list allowed to depend on the class.
For $J=H-s>B$ the union over all such classes with $A\le X$
costs at most
$$
          X2^{-J^2/2+O(J^{3/2}\sqrt B)}.
$$
In fact, for each $j$ the set of residues attained infinitely
often contains the entire subgroup of multiples of
$2^{\nu(\varphi(d_j))+j+2}$ modulo $2^H$.

To prove this, again isolate $j$ with the progression $t'\bmod A'$
above. Put $N=A'/d_j$. Lift $(t'-j)/d_j\bmod N$ to a unit $b$
modulo $[N,2^{H+4}]$. Take $c'=1$ if $b\equiv3\bmod4$,
and otherwise a prime $c'\equiv3\bmod4$ avoiding $A'd_j$.
Then $b'=b/c'\equiv3\bmod4$. In the same modulus let $q$
vary over unit classes $1\bmod4$ and set $p=b'/q$.
The residues
$$
      F(q)=(q-1)(b'/q-1)
$$
cover $8\mathbb Z/2^{H+4}\mathbb Z$. Indeed each is divisible
by eight, and
$$
        F(q)-F(q')=(q-q')\big(b'/(qq')-1\big)
$$
has the second factor exactly divisible by two. Thus the
$2^{H+1}$ inputs $1\bmod4$ modulo $2^{H+3}$ give distinct
outputs. Each input can be lifted to a unit at the odd primes.

Choose arbitrarily large distinct primes in the classes $p,q$
avoiding $d_j c'$, and set $n-j$ equal to their product times
$d_j c'$. The only surviving term is congruent to
$2^{j-2}\varphi(d_j)\varphi(c')F(q)$ modulo $2^H$.
Since $\nu(\varphi(c'))\le1$, this proves the subgroup claim,
also for $j=1$ thanks to the spare binary precision. Thus
$\nu(\varphi(d_j))\ge H-s-j-2$. Apply (3) with $J$ in place
of $H$ and the positive parts of these bounds. Its proof only
needs $J>B$ to choose $a=1-\sqrt{B/J}$.

### The actual backward primes

In the two-error proof a distinct prime
$1\bmod 2^{M+1}$ divides each $n-j$ for $1\le j\le H\le M$.
Their product divides $W\le X^{0.001}$. Taking $h_j=H+1$ gives
the stronger exponent, even after varying $W$. In this prime
case one can also sum the reciprocal costs directly to bound
the count by $O_{C_0}(X)(O(B)2^{-H})^H$. In particular neither
version reaches the spacing count even on a real interval of
length $X\exp(-O(G))$.

## 3. Balancing the two prime hits without any past conditions

Suppose $n=uP$, $n+1=wQ$ with $P,Q$ odd primes, $P\nmid u$,
$Q\nmid w$, and $u,w\le Y$ with $Y^2 2^{H+1}\le X$.
Assume
$$
 \nu(\varphi(n))=\nu(\varphi(n+1))=m,\qquad
 \nu(\varphi(n)+\varphi(n+1))\ge H.                             \tag{5}
$$
Suppose at least one of $u,w$ contains a prime $r$ with
$$
           \nu(r-1)\ge F,\qquad r\ge2^{F+G},\qquad 1\le F\le m.
$$
The number of centers is at most
$$
                     X2^{-H-F+O(\sqrt{m B})}.                 \tag{6}
$$
The constants may also depend on $c,C,C_0$.

Write $A=\varphi(u)/u$, $B'=\varphi(w)/w$ and set
$$
 \alpha=\min(\nu(A),\nu(B')),\qquad
 d=\min\big(G,\nu(A+B')-\alpha\big).
$$
We have $-1\le\alpha\le m-1$, $0\le d\le G$.
For fixed $u,w$ the admissible $n$ lie in one class modulo
$2^{H-\alpha-d}$. If $d<G$, use the affine congruence
$$
    A(n-u)+B'(n+1-w)\equiv 0\pmod{2^H}
$$
from (5), whose slope has valuation $\alpha+d$. If $d=G$,
then $\nu(A)=\nu(B')=\alpha$ and $\nu(n-u)=m-\alpha$ works.
Let $s_{\rm odd}=s/2^{\nu(s)}$. Combining the class with the
coprime odd parts of $u,w$ costs at most
$$
                O_{C_0}\left(\frac{X}{u_{\rm odd}w_{\rm odd}}2^{-H+\alpha+d}\right)
                                                                    \tag{7}
$$
centers since the combined modulus is at most $X$.

The gain from cancellation of the slope in (7) is paid back by
the prime $r$. Suppose it divides $u$, and write $u=r^j v$,
$r\nmid v$, $l=\nu(r-1)$, $f(v)=\varphi(v)/v$. Fix
$\alpha,d,l,w,v$. For $d>0$ we have $\nu(f(v))=\alpha-l$ and
$$
        1-1/r\equiv -B'/f(v)\pmod {2^{l+d}}.
$$
This prescribes a single odd class of $r$ modulo $2^{l+d}$.
For $d=0$ use $r\equiv1\bmod 2^l$. In either case
$$
 \sum_{r}\sum_{j\ge1}\frac1{r^j}
      \ll 2^{-F-G}+(1+\ln Y)2^{-l-d}
      \ll (1+\ln Y)2^{-F-d}.
$$
Here the outer sum is over eligible primes up to $Y$. Bound the
first term by the lower size cutoff and the remaining terms by
the harmonic sum on the progression. Summing $1/v_{\rm odd}$ costs
$O((1+\ln Y)^2)$ by splitting off powers of two. The sum of
$1/w_{\rm odd}$ is bounded by $O(1+\ln Y)$ times (2) with
$b=\alpha$, since $\nu(\varphi(w_{\rm odd}))\ge\nu(B')\ge\alpha$.
In (7) this cancels $2^{\alpha+d}$ and saves $2^{-F}$.
Summing over $O((1+L)^3)$ possibilities for $\alpha,d,l$
and including the reverse orientation proves (6).

For the prime pairs in the two-error construction take
$u=d_i/g_e$, $w=d_j/g_e$. They are $\exp(O_k(G))$ in size,
so $Y^2 2^{H+1}\le X$ holds. The final private prime $r_i$ survives
division by the gap. It exceeds $e^{4G}$ and satisfies
$\nu(r_i-1)=l_i\ge G$ by
[the balancing congruence](extra-bits.md#4-equalizing-the-factors-at-the-individual-indices).
Thus $F=G$ applies, uniformly over all choices of data, with
no restriction on the progression parameter other than (5)
and the two prime hits. Even summing over all $m$ the resulting
weighted count $X^{-1}\sum_n 2^{m+G}$ is $\le2^{-G+o(G)}$.

A method exploiting cancellation within a subset of the
progression may avoid Section 2. It would still have to address
the separate loss in (6) to use spacing on the full scale $X$
with these balanced multipliers.
