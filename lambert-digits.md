# Short gaps between totients with a large odd part

This strengthens the low-precision trade in
[the adjacent criterion, §3](adjacent-criterion.md#3-fewer-bits-at-greater-height).
Write $\operatorname{odd}(t)$ for the odd part of a positive integer $t$ in this note.
Set $\delta=1/75$.

**Gap bound.** Fix any $C>0$. For all sufficiently large integers
$J$ and every integer $z>2J^2$, some $n\in[z,z+J]$ satisfies
$$
                        \operatorname{odd}(\varphi(n))>C J^{1+\delta}.           \tag{1}
$$

**Consequence for adjacent positions.** Fix $b,\eta>0$. Irrationality
of $S=\sum_{t\ge1}\varphi(t)2^{-t}$ is equivalent to the existence
of arbitrarily large $n$ with an exact midpoint on adjacent positions,
coprime positive coefficients $v,w$, odd current pairing, and
$$
 m\le\left\lfloor\log_2\frac{n}{(\ln n)^{1+\delta}}\right\rfloor,
 \qquad \max(v,w)\le n^{1+\eta},\qquad
 |v s_n-w s_{n-1}|\le (\ln n)^{-b},                           \tag{2}
$$
where $a_t=\varphi(t)/2$ for $t\ge3$ and
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. The multiplier height in this
argument is still superlinear. In particular this does not prove
irrationality or achieve the sublinear height test at the same precision.

## 1. Counting continuations of a binary residue

For $F\ge2$, let $L=\lceil\log_2 F\rceil$. Given integers $D\ge0$,
$R\ge1$, and a single residue class modulo $2^D$, the positive integers
$q$ in that class with $\operatorname{odd}(\varphi(q))\le F$ occupy at most
$$
                 (R+1)^2 2^{27L}\binom{R+3L}{L}              \tag{3}
$$
classes modulo $2^{D+R}$. The independence from $D$ is important.

For a nonzero starting residue, remove the fixed power of two
dividing $q$, reducing $D$ by the same exponent. For the zero
residue, write $q=2^D q'$. There is one possible continuation when
$2^R\mid q'$, and otherwise at most $R$ choices for the exponent
of two in $q'$. For each such choice we may bound the count using
odd integers at starting depth zero and length $R$. Removing powers
of two preserves $\operatorname{odd}(\varphi(q))$. Thus it costs at most a factor
$R+1$ to reduce to odd integers.

For odd $q$ factor
$$
 q=c\prod_{p\mid q}p,\qquad p=1+b_p2^{e_p},\qquad
 c=\prod_{p\mid q}p^{v_p(q)-1},\qquad c\prod_{p\mid q}b_p\le F ,
$$
with all $b_p$ odd. When $b_p=1$, $e_p$ must be a power of two
since $x^t+1$ is divisible by $x+1$ for odd $t$. Call such primes
Fermat factors. The remaining primes have $b_p\ge3$ and number
at most $L$. Ignore prime factors in the displayed product with
$e_p\ge D+R$, retaining $c$ unchanged. Fix $c$ at cost $2^L$.

### 1.1. The Fermat factors can vary in only a short range

Compare two candidates having this same $c$ and the prescribed
residue. Cancel $c$ and all common primes, and omit factors of
exponent at least $D$. If anything remains, the two resulting
products are distinct, coprime, and congruent modulo $2^D$.
At the smallest remaining exponent $e$, comparison modulo
$2^{e+1}$ forces an even number of factors of exponent $e$
in total. At most one can be a Fermat factor, so at least one
is a non-Fermat factor.

List the remaining non-Fermat exponents on both sides together as
$$
             s_1=e\le s_2\le\cdots\le s_t<D,
             \qquad t\le2L,\qquad s_{t+1}=D .
$$
For $1\le j\le t$ put $P_j=L+\sum_{i=1}^j s_i$.
We claim $s_{j+1}<16P_j$. Let $h$ be the smallest power of two
at least $2P_j$, so $h<4P_j$. Suppose $s_{j+1}\ge4h$.
Work modulo $2^{4h}$ and keep just factors of exponent below $4h$.
Both products are still distinct by unique factorization since
the first differing factor is retained. On each side the product
of the non-Fermat primes retained is below $2^h$. Indeed its
binary logarithm is at most $2L+2\sum_{i\le j}s_i$, using
$1+b_p2^{e_p}<b_p2^{e_p+1}$ and the bound on the product of the
$b_p$ on both sides. The bound is strict for any nonempty product.

The product of *all* numbers $1+2^u$ over powers of two $u<4h$
is $2^{4h}-1$. One side must have size at least $2^{4h}$
by the congruence and distinctness. It must contain both
$1+2^h$ and $1+2^{2h}$ since omitting either makes that size
impossible. The other side contains neither. We thus have
$$
        U\frac{2^{4h}-1}{2^h-1}\equiv V\pmod{2^{4h}},
                      \qquad 1\le U,V<2^{2h}.
$$
Here the Fermat factors below $h$ have product at most $2^h-1$.
Multiplication by $2^h-1$ gives the impossible divisibility
$2^{4h}\mid U+(2^h-1)V$. This proves the claim.

Iterating gives $D\le17^{2L}(L+e)$. If $D\ge2L\cdot17^{2L}$,
any differing Fermat exponent below $D$ is at least
$D/(2\cdot17^{2L})$. That interval up to $D$ contains at most
$12L$ powers of two. If $D<2L\cdot17^{2L}$ the entire range
below $D$ contains at most $12L$ powers of two. Thus, relative
to any one candidate, at most $12L$ fixed possible locations
below $D$ can vary. In $[D,D+R)$ there are at most
$1+\log_2(R+1)$ powers of two. Fixing all Fermat factors costs
at most $2^{12L+1}(R+1)$ choices.

### 1.2. The other exponents

Order the remaining primes by increasing exponent, breaking
ties by increasing $b_p$, and fix the resulting ordered list
$b_1,\ldots,b_t$. This costs at most $2^{2L+1}$ choices since
$\prod b_i\le F$ and
$$
 \sum_{t\ge0}\sum_{b_1,\ldots,b_t\ge3}\prod_i b_i^{-2}
       =\left(1-\sum_{b\ge3}b^{-2}\right)^{-1}\le2.
$$
Write $\ell_i=\lceil\log_2(1+b_i)\rceil$. Since $b_i$ is an
odd integer at least three, $\ell_i\le1+\log_2 b_i$, so
$\sum_i\ell_i\le2L$.

Group consecutive exponents into blocks as follows. Start at
the next exponent $e$. While the block has cost $P$, the sum
of its $\ell_i$, append the next exponent if it is at most
$e+P$, and otherwise close the block. The sum of the linear
terms $b_i2^{e_i}$ from this block is at most $2^{e+P}$
at every stage. Appending a term enlarges the preceding upper
bound by a factor at most $1+b_i$. All later blocks start
above $e+P$ for the final cost $P$.

When $e>P$, the product of this and all later blocks minus
one has valuation in $[e,e+P]$. Indeed the included linear
terms have positive sum at most $2^{e+P}$, and all later
linear terms and all terms of degree at least two have
valuation above $e+P$. The residue of this remaining product
modulo $2^D$ is known once the earlier factors have been fixed,
by division by odd integers.

Record the block boundaries, and optionally mark one final
step where all remaining exponents are encoded at once. There
are at most $2^t(t+1)\le2^{2L}$ choices. At an ordinary step
there are at most $P$ choices with $e\le P$. If $e>P$ and the
valuation just determined is $v<D$, there are at most $P+1$
choices since $v-P\le e\le v$. The other exponents in the
block have nondecreasing offsets in $[0,P]$ and there are at
most $P$ of them. Thus there are at most
$(2P+1)\binom{2P}{P}\le2^{4P}$ choices at this step.

If $e>P$ and the remaining product is one modulo $2^D$, use
the marked final step. Then $e\ge D-P$, so the remaining
at most $L$ exponents form a nondecreasing list in
$[D-2L,D+R)$. Its length is fixed by the original list and
the previous steps. This gives at most $\binom{R+3L}{L}$
choices by counting multisets. The ordinary steps together
cost at most $2^{8L}$. Multiplying all the counts, including
the initial reduction to odd numbers, proves (3).

## 2. A line through the multiples of many primes

Suppose (1) fails throughout the interval. Take each prime
$r\in[J/2,J]$, $r\equiv3\pmod4$, and choose a multiple
$$
                   z+h_r=rq_r,\qquad 0\le h_r\le J .
$$
There are $\gg J/\ln J$ such primes by the prime number
theorem in fixed progressions. The $h_r$ are distinct since
two such prime factors would give an odd totient part
$\gg J^2$. Also
$$
                         \operatorname{odd}(\varphi(q_r))\le 5C J^\delta .
$$
Indeed multiplying $q_r$ by $r$ multiplies its totient by
$r$ or $r-1$, whose odd parts are at least $J/5$ for large $J$.

Use (3) with $F=5C J^\delta$, $R=\lceil4\log_2 J\rceil$.
For any $D$ its bound is below $J^{0.495}$ eventually, since
$\binom{R+3L}{L}\le (\mathrm e(R+3L)/L)^L$ and
$$
       \delta\left(27+\log_2(\mathrm e(4/\delta+3))\right)<0.495 .
$$
First apply this with $D=0$. More than $J^{1/2}$ of the primes
have $q_r$ in one residue class modulo $2^R$. On this group
$h_r$ is affine in $r$ modulo $2^R$. Every determinant of
three rows $(1,r,h_r)$ has magnitude at most $2J^2<2^R$,
so it vanishes over the integers. Taking any two of the rows
gives integers $A,B,c$ such that
$$
       c h_r=Ar+B,\qquad 1\le c\le J,\quad |B|\le2J^2,
       \qquad c q_r=A+N/r,\qquad N=cz+B\ne0 .
$$
Here $c$ is the positive difference of the chosen two primes.

Put $D=v_2(N)-v_2(c)$. Subtracting the equations for those
two primes gives $v_2(N)=v_2(q_{r_1}-q_{r_2})\ge R$, so $D\ge0$.
For any two distinct members of the group,
$$
           v_2(q_r-q_{r'})=D+v_2(r-r')\in[D,D+R).
$$
They therefore occupy a single residue class modulo $2^D$
and more than $J^{1/2}$ distinct continuations modulo $2^{D+R}$,
contradicting (3). This proves (1).

## 3. Application to the adjacent criterion

We give the parameters to check the transfer. For large integer
$d$ put $E=(\ln(2d))^{-b}$ and $Q=\lceil4d/E\rceil$.
If $S$ is irrational there are unbounded $d$ with
$$
             \min_{1\le u\le Q}\|u2^d S\|\ge1/(16Q).         \tag{4}
$$
Otherwise at successive scales the strict violations $u,p$
and $u',p'$ would give $|2pu'-p'u|<(2Q'/Q+Q/Q')/16<1$,
locking $p/(2^d u)$ to a fixed rational converging to $S$.

For (2) choose $J=\lfloor(\eta/2)\log_2 d\rfloor$,
$G=(2\ln(2d))^{1+\delta}$ and
$M=\lfloor\log_2(d/G)\rfloor$. Apply (1) with
$z=d+M+2-J$ and a sufficiently large fixed $C=C_\eta$.
At some $n=d+M+2-j$, $0\le j\le J$, we have
$\operatorname{odd}(\varphi(n))>2G$. Thus $2^M\nmid a_n$, since otherwise
$\operatorname{odd}(\varphi(n))\le n/2^{M+1}\le 2G$. Also $d/2\le n\le2d$
gives the asserted precision cap for $M$.

Write $x=s_{n-1}$, $a=a_n$, $C_0=A_M(n-1)$. With $u=2v-w$,
the real error is $D_0=ux-va$ and the weighted label is
$uC_0+va\bmod 2^M$. A zero label forces
$\|u2^{d-j}S\|\le |D_0|/2^M$ by the tail identity.
Use Dirichlet approximation at $T=\lceil128QG2^J\rceil$
on $\min(x,a)/\max(x,a)$ to obtain primitive positive
$u,v\le T$ with $|D_0|\le2d/T$. Indeed $x,a,s_n\gg\sqrt d$
by $\varphi(t)\ge\sqrt{t/2}$, so neither coordinate can vanish,
and $w=2v-u>0$ since $v s_n-wx=D_0$.

If $u\le Q$, a zero label would give
$\|u2^d S\|\le2^J(2d/T)/2^M<1/(16Q)$, impossible.
If $u>Q$, take $uv'-u'v=1$ with $|u'|\le u/2$.
Then $|v'|\le v/2+1/u\le T$ and
$$
                   |u'x-v'a|\le |D_0|/2+a/u\le E .
$$
After a common sign change the corresponding $u',v',w'=2v'-u'$
are positive by the same size bounds. The two labels cannot
both vanish, since their coefficient determinant is one before
the sign change and $2^M\nmid a$. Any nonzero label gives the
midpoint at its first nonzero bit $m\le M$. Coprimality is
preserved under $(u,v)\mapsto(v,2v-u)$, and the height is
at most $2T\le n^{1+\eta}$ eventually. The
[common-depth argument](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase)
supplies the odd current pairing. Conversely, rationality with
odd denominator part $q$ forces $q|D_0|\ge2^{m-1}$ at any
such midpoint eventually, contradicting the error in (2).

More generally the same transfer uses $G\to\infty$,
$G^{1/(1+\delta)}=o(\sqrt d)$,
$J=\lceil G^{1/(1+\delta)}\rceil$ and the same $M,T$.
Then (1) applies with $C=2$ and the height costs
$O_b(d(\ln d)^b\exp(O(G^{75/76})))$.
