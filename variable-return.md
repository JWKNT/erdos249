# A variable gap with three prime forms and small relative errors

The [first three-form family](three-prime-return.md) has a
middle increment comparable to the center. Here we can make the
gap and **all three** real differences sublinear with the same
hypothesis, Dickson's conjecture for three forms. A fourth form
would give full visibility at any prescribed starting level
$s\ge3$. All infinitude claims in this note are conditional.

## 1. Two successive prime problems

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$ and write
$\Delta f_j=f_{n+j}-f_{v+j}$, $M_j=1+v_2(\Delta P_j)$.
First take primes
$$
                        r,\qquad u=16r-9
$$
with $r\ge5$. This two-form system is admissible. At two and
three take $r=1$ locally, and larger primes exclude at most
two residues. For each such fixed $r$ use the three prime
candidates
$$
       q,\qquad p=(32rq+1)/27,\qquad p'=(2uq+1)/9 .
$$
Take $q$ large compared to $r$. The two centers are
$$
             n=32rq,\qquad v=2uq=n-18q.
$$
Multiplicativity gives
$$
 \begin{aligned}
   \varphi(n)-\varphi(v)
       &=\big(16(r-1)-(u-1)\big)(q-1)=-6(q-1),\\
   \varphi(n+1)-\varphi(v+1)
       &=18(p-1)-6(p'-1)=12(q-1).
 \end{aligned}                                                   \tag{1}
$$
Thus $2\Delta a_0+\Delta a_1=0$, $\Delta P_1=4\Delta P_{-1}$
and $\Delta s_1=4\Delta s_{-1}$. In particular
$$
           (n-v)/n=9/(16r),\qquad |\Delta a_0|/n<3/(32r).
$$

Choose $q\equiv3\bmod4$ and $32rq+1\equiv27\bmod81$.
These make all three forms integral and units at two and
three, since $p'=3p-2q$ and $3\nmid q$. The forms are
pairwise nonproportional. Larger primes exclude at most three
classes, since a vanishing slope on either quotient leaves a
unit constant. The conjecture for three forms also implies the
two-form case here. For instance add $30r+1$ to the first
system, still admissible at every prime.

## 2. Prescribing the drop and the relative accuracy

Fix $s\ge3$ and $0<\epsilon<1/10$. Impose $2^s\mid a_{n-j},a_{v-j}$
for $1\le j\le s$ by forcing a fresh prime $1\bmod 2^{s+1}$
to divide each argument. Use Dirichlet's theorem and the Chinese
remainder theorem. Choose the primes larger than the previous
moduli, the slopes and all absolute nonzero determinants with
the prime candidates after clearing denominators. Each backward
argument has a nonzero slope and its root as a function of $q$
is positive. The prime candidates have nonpositive roots.
Thus we keep units on the candidates. This gives
$2^s\mid \Delta P_{-1}$. By (1) and $q\equiv3\bmod4$ we obtain
$$
         M_{-1}\ge s+1,\qquad M_0=2,\qquad M_1=M_{-1}+2.
$$
The starting level is finite by monotonicity of the prefixes.
This argument under three-form Dickson alone gives no upper
bound placing that level within a legal depth.

Choose $J$ with $2^{-J}<\epsilon/20$. For each $w=n,v$ and
$2\le j\le J+1$ require
$$
                      \varphi(w+j)/(w+j)<\epsilon/10 .
$$
Use fresh finite sets of primes whose factors $1-1/p$ have a
product below $\epsilon/10$. They exist by divergence of the
prime reciprocal sum. As before, exclude the prime factors of
nonzero determinants with the candidates. No root coincides.
The only possible cross equalities would require $j=32r/(2u)$
or its reciprocal, both strictly between $1/2$ and $2$.
This preserves admissibility. Applying the conjecture to the
resulting fixed progression gives arbitrarily large $q$.
By summing the first $J$ terms and bounding the geometric remainder,
$s_{n+1},s_{v+1}<\epsilon n$ for large $q$. Therefore
$$
  |\Delta s_1|<\epsilon n,\quad
  |\Delta s_{-1}|<\epsilon n/4,\quad
  |\Delta s_0|<\epsilon n/2+3q .
$$
Taking $r,s\to\infty$, $\epsilon\to0$ and choosing successively
larger $q$ proves the claim about all three differences.
The use of the conjecture is sequential. At each stage of the
second construction $r$ and every congruence are fixed.

### Exact visibility with a fourth form

Instead omit $n-1$ from the backward divisibility list. Before
choosing the other auxiliary primes, take a large prime
$Q\equiv 1+2^{s-1}\bmod 2^s$ avoiding the slopes, denominators
and determinants between $n-1$ and the three candidates.
Impose $n-1\equiv Q\bmod Q^2$ and add the prime candidate
$$
                              p''=(n-1)/Q.
$$
It is a unit at $Q$, two and three. In fact $n\equiv-1\bmod3$
and $p''\equiv3\bmod4$. Its root is distinct from the other
backward arguments because $2u/(32r)<1$. It also avoids
the forward roots. At all unassigned primes at least five
there are at most four forbidden residues. The same argument
now using four-form Dickson gives $v_2(\varphi(n-1))=s$,
hence
$$
                     (M_{-1},M_0,M_1)=(s,2,s+2).
$$
In both versions the [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg n/\ln n$ choices $.38v\le K\le.40v$ with odd
pairing on $n-1-K,v-1-K$, legal throughout with signs $+1,-1$.
In the four-form version we take $q$ large enough that $s+2<K$.
The ability to prescribe $s$ before choosing the primes gives
no quantitative upper bound on $q$ in terms of $s$.
In particular these results fall short of vanishing normalized error.

## 3. Finite checks

The [checker](experiments/adjacent/returns/check.py) verifies
the following pairs without hypotheses. They use the three-form
identities. The specific congruence modulo 81 in Section 1 is
only a sufficient way to arrange units.

| $r$ | $q$ | $n$ | $v$ | $K$ | Levels |
|---:|---:|---:|---:|---:|---|
| 17 | 14303 | 7780832 | 7523378 | 3009353 | $10,2,12$ |
| 131 | 23 | 96416 | 96002 | 38424 | $5,2,7$ |
