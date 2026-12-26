# A comparison modulo three on two short lists

The two [joint detections](paired-profiles.md#4-a-finite-test-where-two-trials-detect-more-than-either-alone) both involve a nonzero quotient when the centered residue is shifted. This gives a more direct test. We can detect the quotient with just two residues modulo three after centering, using proper-divisor lists of $m+O(1)$ terms. The new slots can be chosen so that their contribution vanishes modulo three by multiplicativity. One mismatch forces a [forbidden reading](five-weights.md#1-test-on-the-same-two-positions) within five steps.

## 1. The lists

Use integer $X$, $m=\lfloor\log_2 X\rfloor+1$ and the [strict pairs](paired-one.md#1-the-test). Write $G=3g$, $D=2^{v_2(G)}$, $S=\sum_{a\ge1}2^{-a}\varphi(a)$ and
$$
                    t_n=2^{3n-3}(2^G-1)S.
$$
Keep the two original positions, the two signs and the original odd pairing. Take $4\mid n$ with $n,\ldots,n+5$ in the scan. For $a=2^v r$ with $r$ odd use
$$
 U(a)=\varphi(2^v)\sum_{f\mid r,\ 1<f<r}\varphi(f),
 \qquad u(a)=U(a+G)-U(a).
$$
Use the [extra unit rule](paired-one.md#5-including-all-starts-with-at-most-one-extra-offset) in both terms of $u(a)$ if $D\mid a$. One may instead skip every comparison involving such an offset for a sufficient test. Define
$$
 R_L(A)=\operatorname{center}_{2^L}\sum_{k=0}^{L-1}2^k u(A-k),
$$
where the centered interval is $[-2^{L-1},2^{L-1})$. The order matters. Reduce modulo three **after** taking the centered representative modulo $2^L$.

For each $j=0,2,4,6,8,10$ take any $m+5\le L\le m+67$ and set $A=3n-3+j+L$. A mismatch is
$$
        R_L(A+2)\ne R_L(A)+2u(A+1)+u(A+2)\pmod 3.               \tag{1}
$$
The six lengths can be chosen separately. With the same $L$ throughout, seven consecutive labels spaced two apart suffice.

**Two labels alone.** For all large scales $63\mid G$ by the prescribed divisor in the gap. Choose $L$ so that
$$
                        9\mid A+1,\qquad 7\mid A+2 .
$$
The 63 possible lengths contain exactly one solution. Both divisibilities also hold after adding $G$. Multiplicativity gives $3\mid\varphi(t)$ at all four arguments. The [affine identity](paired-one.md#2-why-the-affine-terms-disappear) gives $u(a)=c_a-\varphi(a+G)+\varphi(a)$ for $c_a=G$ at odd $a$, $G/2$ otherwise. As $3\mid c_a$, (1) now just compares $R_L(A+2)$ and $R_L(A)$ modulo three. Any other length with the same vanishing property works.

**Claims.** Any one mismatch forces an output $3,4$ or $5$ during $n,\ldots,n+5$. With the extra unit rule, $S$ is irrational if and only if mismatches occur at unbounded integer scales. In the forward direction at such scales every allowed gap has a mismatch, whatever the choices of lengths. We do not know how to prove that these mismatches persist.

## 2. Why the modulus suffices

Write $M=2^L$, $r=R_L(A)$, $s=R_L(A+2)$ and $d=2u(A+1)+u(A+2)$. The shift gives the exact integer
$$
                       k=(4r+d-s)/M.
$$
All arguments needed in $d$ are below $3X$, with $|u(a)|\le a+G$. Hence $|d|<9X$ and $|k|\le 5/2+9X/M<3$ since $M\ge32X$. Thus $k$ vanishes if and only if (1) is an equality, since $4\equiv1\bmod 3$ and $3\nmid M$.

For the relation to the actual phase put
$$
  T_A=\sum_{h\ge1}2^{-h}
       \big(\varphi(A+G+h)-\varphi(A+h)-c_{A+h}\big).
$$
Then $|T_A|,|T_{A+2}|<3X$ and $T_{A+2}=4T_A+d$. The [affine cancellation](paired-one.md#2-why-the-affine-terms-disappear) gives
$$
          (r-T_A)/M\equiv -2^j t_n \pmod 1,
          \qquad(s-T_{A+2})/M\equiv -2^{j+2}t_n \pmod 1.        \tag{2}
$$
Indeed the omitted terms up to $A-L$ in $2^{A-L}(2^G-1)S$ are integers, and the weighted alternating constants from the next slot on sum to $2G/3$ or $5G/6$, both integers.

Under avoidance at the six times, the [three-time bound](five-weights.md#2-the-local-implication) at $n$ through $n+3$ gives $\|t_n\|\le(14/1024)8^{-3}$. Here and below $\|\cdot\|$ denotes distance to an integer. This uses the exclusion of the half-integer alternative at $4\mid n,g$ as in [the one-start proof](paired-one.md#2-why-the-affine-terms-disappear). Therefore even $2^{j+2}\|t_n\|\le 7/64$. Adding $3X/M$ still gives less than $1/2$. The centered values in (2) then satisfy $s-T_{A+2}=4(r-T_A)$ exactly. This proves $k=0$.

Conversely if $k=0$, then
$$
 \|2^j t_n\|\le\frac{|s-T_{A+2}|}{4M}
                       \le \frac{1/2+3/32}{4}=\frac{19}{128}.
$$
If all six comparisons agree, the nearest integers at successive even $j$ multiply by four, since $5\cdot19/128<1$. Hence $\|t_n\|\le19/(128\cdot4^5)$. The nearest integers at successive tested $n$ multiply by $4096$ if all comparisons agree on the scan, since $4097\cdot19/(128\cdot4^5)<1$. Choosing any such gap at every sufficiently large integer scale would now give rationality by the [adjacent-scale comparison](paired-one.md#5-including-all-starts-with-at-most-one-extra-offset). Rationality itself gives eventual avoidance, proving the claims.

## 3. Checking the previous finite detections

For the same two trials as in [the finite joint test](paired-profiles.md#4-a-finite-test-where-two-trials-detect-more-than-either-alone), $J=18$, $L=J+3=21$, $A=3n+J$. Use the twelve-step quotient
$$
 k_{12}=\frac{4096 R_L(A)+
                  \sum_{h=1}^{12}2^{12-h}u(A+h)-R_L(A+12)}{2^L}.
$$
Here avoidance through $n+4+J+2$ implies $k_{12}=0$ since both centered residues are within one of their respective $T$ values and $4097<2^L$. All 980 eligible blocks have $k_{12}\ne0$. At the larger asymptotic lengths $L\ge 2m$ the twelve-step quotient is automatically zero when both absolute residues are at most $4X$, since the numerator is then $O(X)$. This limits the value of the finite joint gain as evidence for a long-list argument.

The [short-list verifier](experiments/paired_mod_three.py) uses the same 980 blocks at $m=19$, $G=18624$. It omits every comparison needing a unit correction. At $L=m+5$ it detects 978 blocks by (1), including all 858 for which all six shifts are usable. For the two-label version $63\nmid G$ here. For each shift take the first usable length in the indicated range where all four totients are multiples of three, if any. This detects 953 blocks. The five blocks passing all four individual inequalities of the previous test are shown below. The two labels are residues in $\{0,1,2\}$.

| $n$ | $k_{12}$ | $j$ | $L$ | First label | Second label | Delay | Weight | Output |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 223240 | −32 | 4 | 24 | 2 | 0 | 1 | −2 | 5 |
| 223432 | −263 | 2 | 24 | 0 | 1 | 0 | −8 | 4 |
| 225348 | −166 | 2 | 29 | 0 | 2 | 0 | −8 | 5 |
| 226592 | −164 | 2 | 24 | 0 | 1 | 1 | −8 | 5 |
| 228296 | −132 | 2 | 26 | 2 | 0 | 1 | −2 | 4 |

The direct output check uses the original weights and full totients. The extra shifts $j$ and lengths $L$ only specify the comparison of proper-divisor lists. They do not change either physical position or introduce new weights.
