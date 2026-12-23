# Integer interpolation on a short interval

For $n\ge3$, write $a_n=\varphi(n)/2$. The following finite result concerns the **actual** coefficients of Erdős #249. Its application to irrationality still has a quantitative gap, detailed below.

The [integer span theorem](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/integer_interpolation) gives integer interpolation with arbitrarily large lower cutoff. The [quantitative version, Proposition 4](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/integer_interpolation/geometry) gives an $\exp(O(k^2\log k))$ cost for a particular interpolation problem. Here we use dilation identities and a finite recurrence argument to bound the support and improve this cost. No priority claim is intended.

**Updated support bound.** [Section 5](#5-linear-support-and-uniform-cost) gives full integer span already through $\max(2B+5k,32k)$ and cost $(C k)^k$ for bounded linear targets when $B=O(k)$. The original proof below uses fewer prime identities.

## 1. Statement

For integers $B\ge3$ and $k\ge1$, put
$$
 s=\lceil\log_2 k\rceil,\qquad
 P=\text{the }(s+1)\text{-st odd prime},\qquad
 R=P\big(B+(P+2)k\big).
$$
Then the columns
$$
 v(n)=(a_n,a_{n+1},\ldots,a_{n+k-1})^{\mathsf T},
 \qquad B\le n\le R,
 \tag{1}
$$
generate $\mathbb Z^k$ over $\mathbb Z$. In particular the matrix has row rank $k$ modulo **every** prime. For $B=O(k)$ we have $R=k^{1+o(1)}$. The same result for any subset of these shifts follows by projecting onto the chosen coordinates.

The asymptotic uses just $P=O((s+1)\log(s+2))$ by the [prime number theorem](https://dlmf.nist.gov/27.12). Even a central binomial coefficient gives this order of growth. The displayed finite bound needs no estimate on prime distribution.

For the odd pairing, full rank modulo two alone suffices. A [separate argument](binary-rank.md) proves this on exactly the $3K$ consecutive columns of the experiments at length $k=K+1$, $B=K+3$, for every $K\ge1$.

## 2. From a finite relation to an everywhere valid one

Work in $\mathbb F_\ell$ for an arbitrary prime $\ell$. Suppose (1) has a nonzero left relation. Write $i,j$ for the least and greatest shift indices with nonzero coefficients, numbered from zero, and $d=j-i<k$. This gives a recurrence of order $d$ with both end coefficients nonzero, valid for the starting indices $B+i,\ldots,R+i$.

The interval $[B+i,R+j]$ contains a nonzero term. For odd $\ell$ use the first power of two at least $B+i$, and for $\ell=2$ the first power of three at least $B+i$. Their normalized totients are respectively a power of two and a power of three. Both indices are at most $3(B+i)\le R$. This rules out $d=0$.

Extend the segment uniquely, both ways, by the recurrence to $u:\mathbb Z\to\mathbb F_\ell$. It is periodic, because the update on its finite set of length-$d$ states is invertible. Its translates span a space of dimension at most $d$.

For every odd prime $p\le P$, set
$$
 h_p(n)=p-1+\mathbf1_{p\mid n}.
$$
The totient formula gives $a_{pn}=h_p(n)a_n$. Thus
$$
 w(n)=u(pn)-h_p(n)u(n)
$$
vanishes from $B+i$ through $\lfloor (R+j)/p\rfloor$. This gives at least $(p+1)d$ consecutive zeros by the choice of $R$.

The translates of $u(pn)$ span a space of dimension at most $d$, since we can restrict the translates of $u$ to multiples of $p$. The translates of $h_p(n)u(n)$ lie in the sum of at most $p$ spaces of dimension at most $d$, one for each translate of $h_p$. Consequently the translates of $w$ span a space of dimension at most $(p+1)d$. A bi-infinite sequence of translate dimension at most $D$ that has $D$ consecutive zeros vanishes everywhere. Indeed a dependence of its first $D+1$ translates, trimmed at both ends, propagates the zeros in both directions. We have proved
$$
 u(pn)=h_p(n)u(n)\qquad(n\in\mathbb Z,\ p\le P\text{ an odd prime}).
 \tag{2}
$$

## 3. Many prime identities require many independent translates

Select any $s$ of these primes different from $\ell$, which is possible by the spare prime in the definition of $P$. Write $T$ for a positive period of $u$.

* If $p\equiv1\pmod\ell$, equation (2) gives $u(n)=0$ for $p\mid n$. For nonzero $n$ this follows by stripping off powers of $p$, and at zero it follows by periodicity. Hence $p\mid T$, as otherwise every residue modulo $T$ has a representative divisible by $p$.
* For every other selected prime, both values of $h_p$ are nonzero. If $p\nmid T$, comparing (2) at $n$ and $n+tT$ with different divisibility by $p$ forces $u(n)=0$ for all $n$. Thus again $p\mid T$. Put $e=v_p(T)$. Iterating (2) gives
  $$
    u(p^e n)=p^{e-1}h_p(n)u(n).
  $$
  The left side has period $T/p^e$ in $n$. Holding $n\bmod T/p^e$ fixed, the value of $u(n)$ therefore depends on the $p$-component only via $1/h_p(n)$. Moving from a unit to a multiple of $p$ multiplies it by $\rho_p=(p-1)/p\ne1$ in the field.

Choose $n_0$ with $u(n_0)\ne0$, coprime to every selected prime. Such a choice follows from the two cases by changing one prime-power component at a time via the Chinese remainder theorem. For each selected $p$, choose row and column offsets $r_p,c_p$ that vanish modulo $T/p^e$, where $e=v_p(T)$. Specify their residues modulo $p^e$ as follows.

1. For $p\equiv1\pmod\ell$ take $r_p=-n_0$ and $c_p=n_0$ modulo $p^e$.
2. For the other primes take $r_p=c_p=-n_0/2$ modulo $p^e$. Division by two here is modulo an odd prime power.

Form the $2^s$-square matrix with entries
$$
 M_{I,J}=u\left(n_0+\sum_{p\in I}r_p+\sum_{p\in J}c_p\right)
$$
indexed by subsets of the selected primes. For the first group of primes, the row subset must be contained in the column subset on that group, or the entry vanishes. Order the row and column subsets on this group by size, breaking ties the same way, to obtain a block upper triangular matrix. In every diagonal block these offsets cancel modulo $T$. The remaining primes act independently by the second case above. Thus each diagonal block is $u(n_0)$ times the Kronecker product, over the second group, of
$$
 \begin{pmatrix}1&1\\1&\rho_p\end{pmatrix}.
$$
Every factor is invertible. An empty product gives the one-by-one identity. This proves $\operatorname{rank}M=2^s$, although each row is an evaluation of a translate of $u$ and their span has dimension at most $d<k\le2^s$. The contradiction proves full rank modulo $\ell$.

The integer column span has finite index by rational full rank. A prime dividing its index would divide every maximal minor, contrary to the result modulo that prime. This finishes the proof of (1).

## 4. Cost and the missing step for the binary series

First, any integer target $t$ of maximum norm at most $H=R+k$ can be reached with coefficient sum in absolute value at most
$$
 (1+2k)(\sqrt k H)^k.
 \tag{3}
$$
Choose any nonsingular $k$-column matrix $C$, with $D=|\det C|$. In the group $\mathbb Z^k/C\mathbb Z^k$ of size $D$, the signed original columns generate. A shortest path from zero to the class of $t$ uses at most $D-1$ steps, since it never repeats a vertex. Subtract those columns from $t$. The remaining vector belongs to $C\mathbb Z^k$ and has maximum norm at most $DH$. Cramer's rule and Hadamard's inequality bound every remaining coefficient by $(\sqrt k H)^k$, and $D\le(\sqrt k H)^k$. This proves (3), even with $1+k$ in place of $1+2k$.

For (binary) irrationality there is a cheaper target. Define
$$
 S=\sum_{m\ge1}\frac{\varphi(m)}{2^m},\quad
 T_n=\sum_{j\ge1}\frac{\varphi(n+j)}{2^j}
 =2^n S-\sum_{m=1}^n 2^{n-m}\varphi(m).
$$
Take $k=K+1$, $B=K+3$. Seek integers $y_n$, supported on $[B,R]$, satisfying
$$
 \sum_n y_n a_n\text{ odd},\qquad
 \sum_n y_n a_{n+j}=0\quad(1\le j\le K).
 \tag{4}
$$
A nonsingular minor modulo two from (1) already suffices. Take the signed cofactors along the first row, setting the other coefficients to zero. Their pairing with the first row is the odd determinant and the others vanish. Put
$$
 C_K(y)=\sum_n |y_n|(n+K+2).
$$
If $S=A/b$ in lowest terms and $B\ge v_2(b)+2$, then
$$
 \boxed{b C_K(y)\ge 2^K.} \tag{5}
$$
Indeed, write $b=2^v q$ with $q$ odd. Then $qT_n$ is an integer congruent to $-q\varphi(n)$ modulo four on the support, because the earlier even totients contribute multiples of four and $n\ge4$. Therefore $q\sum y_nT_n\equiv2\pmod4$, so its absolute value is at least two. On the other hand the future cancellations give
$$
 \left|q\sum_n y_nT_n\right|
 =2^{-K}q\left|\sum_n y_nT_{n+K}\right|
 \le 2^{-K}q C_K(y),
$$
using $0<T_m\le m+2$. In fact $q C_K(y)\ge 2^{K+1}$.

**What remains.** The cofactor construction proves $C_K(y)\le K^{(3/2+o(1))K}$ by Hadamard, improved to $(C K)^K$ using [binary rank](binary-rank.md) and [the determinant estimate](determinants.md). For the original two-sided interpolation system in the linked literature, (1) and (3) give $\exp(O(K\log K))$ cost by taking $2K$ consecutive shifts and the prescribed target. None of these estimates gives the $o(2^K)$ along an unbounded sequence required to contradict (5). The existence of many small homogeneous solutions by itself gives no control over the odd pairing in (4).

## 5. Linear support and uniform cost

For the actual totients one can take
$$
 R_*=\max\{2B+5k,32k\}
$$
in (1), for all $B\ge3$ and $k\ge1$. Indeed [the odd-characteristic proof](odd-interpolation.md) gives full rank at every odd prime on these columns. For two apply [the binary rank bound](binary-rank.md) with starting point $\max(B,5)$ and $D=k-1$. Both thresholds there are at most $R_*$. Thus no prime divides the index of the column span. The proof in Sections 1–3 remains useful for comparison sequences satisfying only a prescribed finite list of prime identities.

For $B\le C_0 k$ every integer target with $\|t\|_\infty\le R_*+k$ is now reachable with
$$
 \sum_n |y_n|\le (C k)^k
$$
where $C$ depends only on $C_0$. To see this, choose a nonsingular minor $M$ of determinant of magnitude $D$. As in Section 4 write $t$ modulo $M\mathbb Z^k$ as a sum of at most $D-1$ signed columns. By [the determinant bound](determinants.md), we have $D\le(C_1 k)^k$, and the same bound for each determinant with a column replaced by any other available column. A determinant with one column replaced by $t$ is at most $(C_2 k)^k$ as well, by expansion along that column and the same estimate on the remaining $k-1$ shifts, with $k=1$ immediate. Cramer's rule for the remainder divides the sum of at most $D$ such determinants by $D$. This bounds each of the last $k$ coefficients by $(C_3 k)^k$, as desired after changing the constant.
