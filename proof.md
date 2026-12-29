# Two dimension bounds for PPT phase estimation

## 1. Statement

Use the generator $H$ and PPT bipartition from [PC-91335](https://github.com/OpenRSI-Foundation/physics-commons/issues/10817). Both ancillas have dimension $d\ge2$. Let
$$
 s=\sqrt d,\qquad h=1+s,\qquad a=F_Q(\rho,H)/16,\qquad
 w_0=(h+\sqrt{h^2-s})^{-2}.
$$
The conjecture of [Pál, Tóth, Bene and Vértesi](https://arxiv.org/abs/2002.12409) is $a\le s/h$. That value is attained. [Huai-Ming Yu, Theorem 2](https://github.com/hmyuuu/OP/blob/3c973c9331b546a817bc00a9f99c5f87e40a71b4/problems/pc-091335-ppt-maximal-qfi/proof.md) gives $a\le(s+w_0)/h$ after rationalization. We retain the coherence and population parameters of that work.

**Theorem.** Put $b=1/12$. The equation
$$
 2\sqrt{b+h^2w}=1+b(1+1/h)+s w
 \tag{1}
$$
has a unique root $w$ in $(0,w_0)$. For every allowed state,
$$
 a\le (s+w)/h .
$$
In addition,
$$
 \limsup_{d\to\infty}\ d^{3/2}
 \left(\sup_{\rho\ {\rm PPT}} F_Q(\rho,H)-\frac{16\sqrt d}{1+\sqrt d}\right)\le 2 .
 \tag{2}
$$
Thus the upper coefficient from the previous bound, $4$, is halved. This is an upper bound on the possible excess. It does not assert a positive excess or determine its order. We also obtain the exact conjectured inequality whenever the PPT coherence estimate $2c\le s q$ below is saturated, even allowing coherences between the even and odd sectors. Section 6 extends this to the region $4C_s\delta\le\nu$, with an explicit constant. The general conjecture remains open here.

The equal dimensions are used twice. Two differently transposed odd blocks control the low singular values of the even coherence. Their marginals also control the largest eigenvalues of the odd sector. A test on a purification uses these two controls together.

## 2. Two spectra

Denote the diagonal blocks on qubit sectors $01,10$ by $N,M$, their traces by $n,m$, and put $q=n+m$, $p=1-q$. Write $C=\rho_{00,11}$, $P=(CC^\dagger)^{1/2}$, $c=\operatorname{Tr}P$. Let
$$
 \nu=p-2c,\qquad \delta=s q-2c,\qquad
 L=(\operatorname{Tr}_{B'}N)\otimes I,\qquad B=I\otimes(\operatorname{Tr}_{A'} M).
$$
Here and below the adjoint uses the complex inner product. Positivity gives $2c\le p$ by applying Cauchy–Schwarz to a factorization of the even principal block. If $q=0$, the odd diagonal blocks vanish and PPT forces $C=0$. Positivity then gives $[\rho,H]=0$, so take $q>0$ and set $t=q/(2ds)$.

Let $\lambda_i$ be the eigenvalues of $P$ and $o_i$ those of the **whole** odd principal block, including its off-diagonal entries. We will prove
$$
 \delta\ge0,\qquad
 \sum_i (t-\lambda_i)_+^2/t\le2\delta,\qquad
 \sum_i(\sqrt{o_i}-\sqrt{q/d})_+^2\le2\delta/s .
 \tag{3}
$$
We write $x_+=\max(x,0)$ and use generalized inverses on supports.

### 2.1. Two weighted square bounds

For a PPT matrix $D$ one has $D\le(\operatorname{Tr}_2 D)\otimes I$. Indeed the map $X\mapsto (\operatorname{Tr}X)I-X^T$ is the sum of $X\mapsto K X K^\dagger$ over $K=|i\rangle\langle j|-|j\rangle\langle i|$ with $i<j$. Apply it to the partial transpose. The same holds with the two factors exchanged.

Write $\Gamma$ for transposition on Bob's ancilla. The odd principal block of the full partial transpose has diagonal blocks $N^\Gamma,M^\Gamma$ and upper off-diagonal $C^\Gamma$. Its positivity yields, for every matrix $W$,
$$
 |\operatorname{Tr} C^\dagger W|^2
 \le m\operatorname{Tr} (W^\Gamma)^\dagger N^\Gamma W^\Gamma
 \le m\operatorname{Tr} W^\dagger L W .
$$
For the first step use Hilbert–Schmidt Cauchy–Schwarz on the two block rows of a square root and invariance of the Hilbert–Schmidt pairing under partial transpose. For the second, $N^\Gamma$ is PPT, bounded by $L$, and left multiplication by $L$ commutes with $\Gamma$. Transposing Alice instead exchanges $N,M$ in the upper diagonal position, yielding the same inequality with $m,L$ replaced by $n,B$. By duality, or testing with $W=L^+C$ and $B^+C$, respectively,
$$
 \operatorname{Tr} L^+P^2\le m,\qquad
 \operatorname{Tr} B^+P^2\le n .
 \tag{4}
$$
The range of $P$ is contained in both supports, by testing with matrices having range in either kernel. Cauchy–Schwarz gives $c\le\sqrt{d n m}\le s q/2$.

### 2.2. Small eigenvalues of the coherence magnitude

In the product eigenbasis of $L,B$, their eigenvalues at $(i,j)$ are $\ell_i,b_j$. Choose $i,j$ independently and uniformly and then an eigenvector $k$ of $P$ with probability equal to its squared overlap with $(i,j)$. Set $X=\lambda_k/t$. Its marginal law is uniform over the spectral list, and
$$
 \mathbb EX=1-\delta/(s q),\qquad
 \mathbb E_i\sqrt{\mathbb E[X^2\mid i]}\le 1,\qquad
 \mathbb E_j\sqrt{\mathbb E[X^2\mid j]}\le 1 .
$$
Indeed $\mathbb E[X^2\mid i]=\sum_j(P^2)_{ij,ij}/(dt^2)$. Apply Cauchy–Schwarz with weights $\ell_i$ when averaging its square root, then apply (4). The bound before simplification is $\sqrt{nm}/(dt\sqrt d)=2\sqrt{nm}/q$. The column calculation uses $B$.

Write $r_i=\sqrt{\mathbb E[X^2\mid i]}$, $m_i=\mathbb E[X\mid i]$. If $r_i\le1$, the conditional mean of $(1-X)_+^2$ is at most $2(r_i-m_i)+(1-r_i)^2$, by expanding the untruncated square. If $r_i\ge1$, use $(1-X)_+^2\le (X-r_i)^2/r_i$. In either case it is at most $2(r_i-m_i)+(1-m_i)^2$. By the triangle inequality in the normalized Euclidean norm over $i$,
$$
 (\mathbb E_i m_i^2)^{1/2}
 \le \mathbb E_j(\mathbb E_i(\mathbb E[X\mid i,j])^2)^{1/2}
 \le \mathbb E_j\sqrt{\mathbb E[X^2\mid j]}\le1 .
$$
Consequently $\mathbb E(1-X)_+^2\le4(1-\mathbb E X)$. Multiplication by $d^2 t$ gives the first spectral bound in (3).

### 2.3. Large eigenvalues in the odd sector

By expanding the squares in (4),
$$
 \operatorname{Tr} L^+(sP-L)^2\le s\delta,\qquad
 \operatorname{Tr} B^+(sP-B)^2\le s\delta .
$$
Keep the diagonal contributions in the product basis. Minimizing $(x-\ell)^2/\ell+(x-b')^2/b'$ over $x$ gives $(\ell-b')^2/(\ell+b')$. At a zero denominator in an individual term the support condition forces $x=0$, and we take $0/0=0$ here. Hence
$$
 \sum_{ij}(\sqrt{\ell_i}-\sqrt{b_j})^2
 \le\sum_{ij}\frac{(\ell_i-b_j)^2}{\ell_i+b_j}\le 2s\delta .
 \tag{5}
$$

Arrange both marginal lists in decreasing order and pad with zeros. The eigenvalues of $N$ are majorized by $(\ell_i)$. Here is a proof. Write $D=(L^+)^{1/2} N (L^+)^{1/2}$, so $0\le D\le I$ and $\operatorname{Tr}_{B'}D\le I$. The eigenvalues of $N$ equal those of $D^{1/2} L D^{1/2}$. Its trace against a rank-$k$ projection $U$ is $\sum_i\ell_i w_i$, where $w_i$ are diagonal entries of $\operatorname{Tr}_{B'}(D^{1/2} U D^{1/2})$. These lie in $[0,1]$ and sum to at most $k$. Maximizing over $U$ proves the assertion. The same applies to $M$ and $(b_i)$.

Factor the odd block as a matrix times its adjoint. The reverse product is a sum of two matrices with spectra those of $N,M$ up to zeros. Maximizing the trace against a projection therefore gives $(o_i)\prec(\ell_i+b_i)$, with equal totals. The function $(\sqrt{x}-\sqrt{y})_+^2$ is jointly convex on nonnegative arguments, by the perspective of $(\sqrt{x}-1)_+^2$ and continuity. Using majorization, then the Euclidean triangle inequality on the two positive component excesses, we obtain
$$
 \begin{aligned}
 \sum_i(\sqrt{o_i}-\sqrt{q/d})_+^2
 &\le\sum_i(\sqrt{\ell_i+b_i}-\sqrt{q/d})_+^2\\
 &\le\sum_{i=1}^d
 \left[(\sqrt{\ell_i}-\sqrt{m/d})_+^2+
       (\sqrt{b_i}-\sqrt{n/d})_+^2\right]\\
 &\le d^{-1}\sum_{ij}(\sqrt{\ell_i}-\sqrt{b_j})^2 .
 \end{aligned}
$$
In the last line average over the opposite marginal. The two positive parts together give one full square. This proves (3) by (5).

## 3. A variational test for the information loss

Factor $\rho=UU^\dagger$, allowing zero columns. The block rows for $00$ and $11$ are denoted by $A$ and $A_-$, respectively. If $C=P V$ with unitary polar extension $V$, write $Y=V A_-$. Then $A Y^\dagger=P$. Let $O$ be the sum of the two odd row Gram matrices on the column space, so its nonzero eigenvalues are the nonzero $o_i$. With
$$
 T=A+Y,\quad R=A-Y,\quad
 G=TT^\dagger=RR^\dagger+4P,\quad
 \Delta=A^\dagger A-Y^\dagger Y=(T^\dagger R+R^\dagger T)/2,
 \quad \sigma=U^\dagger U=(T^\dagger T+R^\dagger R)/2+O ,
$$
we have $\|R\|_F^2=\nu$ and $RT^\dagger$ Hermitian. For the loss $\mathcal L=p-a$,
$$
 \mathcal L=\max_{Z=Z^\dagger}
 \{2\operatorname{Tr}\Delta Z-\operatorname{Tr}\sigma Z^2\}.
 \tag{6}
$$
Indeed in a singular vector basis $\Delta_{ij}=\sqrt{\rho_i\rho_j}(H/2)_{ij}$ for eigenvalues $\rho_i$ of the state. Completing squares gives the sum of $2|\Delta_{ij}|^2/(\rho_i+\rho_j)$ over ordered pairs with positive denominator. Subtracting the ordered QFI formula from $p=\operatorname{Tr}\rho (H/2)^2$ gives exactly this sum. Extra null rows and columns contribute zero.

In suitable row and column bases take
$$
 T=G^{1/2}[I,0],\qquad R=G^{1/2}[D,E],\qquad
 D=D^\dagger,\quad K=D^2+EE^\dagger\le I .
$$
Diagonalize $G$ and use the normalized nonzero rows of $T$ to choose the corresponding column coordinates. Match each zero row to its own extra zero column, appending $d^2$ zero columns to $U$ beforehand if necessary. Those columns lie in both kernels. On the support of $G$, divide the rows of $R$ by the corresponding square roots. The remaining rows can be set to zero since $RR^\dagger\le G$. This gives $K\le I$. Hermiticity of $RT^\dagger$ gives that of $D$ on the support, and our choice of zero columns makes the extension Hermitian. There is a Hermitian contraction $J$ with
$$
 TJ=R,\qquad \operatorname{Tr}J^2\le2\operatorname{Tr}K .
$$
To see this, set $S=\sqrt{I-D^2}$ and $E=SV$ with $V=S^+E$ a contraction since $EE^\dagger\le S^2$. Here $V$ is a new rectangular matrix. Use
$$
 J=\begin{pmatrix}D&E\\E^\dagger&-V^\dagger D V\end{pmatrix}
  =\operatorname{diag}(I,V)^\dagger
 \begin{pmatrix}D&S\\S&-D\end{pmatrix}\operatorname{diag}(I,V).
$$
The middle matrix squares to the identity and $\|V^\dagger D V\|_F\le\|D\|_F$. Thus $\operatorname{Tr}\Delta J=\nu$, and writing $z=\operatorname{Tr}O J^2$,
$$
 \operatorname{Tr}\sigma J^2
 =(\nu+\|RJ\|_F^2)/2+z\le\nu+z,\qquad z\le q.
$$
Testing scalar multiples of $J$ gives
$$
 \mathcal L\ge \nu^2/(\nu+z)\ge \nu^2/(\nu+q),
 \tag{7}
$$
with zero numerator interpreted as zero. In particular we recover the coherence-only estimate of Yu without its ensemble construction.

## 4. Strict improvement in every dimension

The two estimates needed in addition to $z\le q$ are
$$
 4t\operatorname{Tr} K\le\nu+8\delta,\qquad
 z\le\left(\sqrt{4s t\operatorname{Tr}K}+\sqrt{2\delta/s}\right)^2
 \le h(\nu+10\delta).
 \tag{8}
$$
To prove the first, $P'=(I-K)^{1/2}G(I-K)^{1/2}/4$ is isospectral to $P$ by reversing a product with its adjoint. In an eigenbasis of $K$ with eigenvalues $k_i$, put $x_i=P'_{ii}=(1-k_i)G_{ii}/4$. For $k_i<1$,
$$
 t k_i-G_{ii}k_i/4
 =t k_i-x_i k_i/(1-k_i)\le(\sqrt t-\sqrt{x_i})_+^2
 \le (t-x_i)_+^2/t .
$$
The first inequality is scalar maximization over $k_i$. The outer bound still holds for $k_i=1$ because $x_i=0$. Sum and apply convexity to the diagonal of $P'$, then use (3) and $\operatorname{Tr}GK=\nu$.

For the next inequality, cap the square roots of the eigenvalues of $O$ at $\sqrt{q/d}$ and use the triangle inequality for $\|O^{1/2}J\|_F$. The capped part is at most $\sqrt{(q/d)2\operatorname{Tr}K}$, the remainder at most $\sqrt{2\delta/s}$ by (3) and contractivity. The last bound in (8) uses $(u+v)^2\le(1+1/s)u^2+h v^2$ and $2/s\le2$. At $\delta=0$, (8) gives $z\le s\nu$. Then (7) gives $\mathcal L\ge\nu/h$, proving the conjectured inequality since
$$
 W:=ha-s=\nu-\delta-h\mathcal L,\qquad hq+\nu=1+\delta .
 \tag{9}
$$

For (1), $2h\sqrt{w_0}=1+s w_0$ and $h^2w_0\le 1/3$ since $s/h^2\le1/4$. The left side minus the right side is strictly concave, negative at zero and positive at $w_0$. For the last sign, subtract the identity at $b=0$ and use
$$
 \frac{2}{\sqrt{b+h^2w_0}+\sqrt{h^2w_0}}>3/2\ge 1+1/h ,
$$
where the denominator is at most $\sqrt{5/12}+\sqrt{1/3}<4/3$. Thus there is exactly one crossing in the stated interval.

Let $r=\sqrt{b+h^2w}$. In (6) use $Z=r J/h$. By (8) on the portion $b$ and $z\le q$ on the other portion,
$$
 \begin{aligned}
 W&\le (1-2r+r^2/h)\nu+r^2z/h-\delta\\
 &\le w\nu+h w q+(10b-1)\delta\\
 &= w+(w+10b-1)\delta\le w .
 \end{aligned}
$$
The second line uses (1) and the last uses $w<w_0\le1/(3h^2)$. This proves the first assertion.

## 5. Halving the asymptotic upper coefficient

A single scalar multiple of $J$ charges every row equally. We now weight a matrix entry by the larger of the two row weights at its endpoints. This permits small eigenvalues of $P$ to enter with a **squared** deficit.

Work in the basis where $G$ is diagonal. Pad its diagonal $g_i$ by zeros to the column dimension. Write $u_i=g_i K_{ii}$ on the original rows and zero elsewhere. Thus $u_i=(RR^\dagger)_{ii}$ on the original rows and $\sum u_i=\nu$. Define
$$
 f_i=\min(1,g_i/(4t)),\qquad Z_{ij}=\max(f_i,f_j)J_{ij}.
$$
The following estimates hold with no invertibility requirement:
$$
 \operatorname{Tr}\Delta Z\ge\sum_i u_i f_i,\qquad
 \|TZ\|_F^2\le\nu,\qquad
 \|Z\|_F^2\le 2\sum_{g_i>0}u_i f_i^2/g_i,\qquad
 \|Z\|_{\rm op}\le2 .
$$
Indeed $\Delta=(T^\dagger T J+J T^\dagger T)/2$, hence the first expression is $\sum_{ij}g_i\max(f_i,f_j)|J_{ij}|^2$. The next follows by dropping the weights, and the third uses $\max(f_i,f_j)^2\le f_i^2+f_j^2$. For the last, $Z$ is the integral from zero to one of $J-\Pi_v J\Pi_v$ where $\Pi_v$ projects onto indices with $f_i<v$. In particular $\|RZ\|_F^2\le4\nu$.

Set $\beta=(1+1/s)q/d=2h t$. By (3) and the same weighted square inequality as in (8),
$$
 \operatorname{Tr}(O-\beta I)_+\le 2h\delta/s .
$$
It follows that
$$
 \frac1h \operatorname{Tr}O Z^2
 \le 4t\sum_{g_i>0}u_i f_i^2/g_i+8\delta/s
 \le\sum_i u_i f_i+8\delta/s .
$$
Test $Z/h$ in (6) to obtain
$$
 h\mathcal L\ge\sum_i u_i f_i-\frac{5\nu}{2h}-\frac{8\delta}{s}.
$$
Since $g_i=u_i+4P_{ii}$ on the original rows in this basis,
$$
 u_i(1-f_i)=u_i(1-P_{ii}/t-u_i/(4t))_+
 \le (t-P_{ii})_+^2/t .
$$
This is the maximum of a scalar parabola with its negative part removed. By (3) and convexity the sum is at most $2\delta$. With $A_0=1+8/s$ and $B_0=5/(2h)$ we conclude
$$
 W\le A_0\delta+B_0\nu .
$$
Add $A_0$ times (9) with (7). For $W>0$, (9) implies $q<1/h$ and (7) implies $s\nu<q$, so $\nu+q<1/s$. Hence
$$
 (1+A_0)W\le(A_0+B_0)\nu-A_0 h s\nu^2
 \le \frac{(A_0+B_0)^2}{4 A_0 h s}.
$$
This last upper bound holds also if $W\le0$. Thus an explicit second cap on the normalized excess is
$$
 a-\frac{s}{h}\le
 \frac{(A_0+B_0)^2}{4 A_0(1+A_0)h^2s} .
 \tag{10}
$$
Multiplying by $16s^3$ and taking the upper limit proves (2). The bound is uniform over the allowed states and the proof uses no ansatz for their rank, phases, symmetries or readout.

## 6. An explicit region of exact validity

There is a quantitative extension of the saturation result. Put
$$
 \eta=2s+\tfrac12,\qquad
 \alpha=(1-5/(4\eta))/\eta,\qquad
 C_s=4/\alpha+32+8/s .
$$
**Proposition.** The conjectured bound holds if $\delta\le\nu/(4C_s)$. More generally,
$$
 \mathcal L\ \ge\
 \frac{\nu^2}{(s+3/4)\nu+C_s\delta}.
 \tag{11}
$$
This has the same zero-numerator convention as (7). For $q=0$ we have $a=0$, $\mathcal L=\nu=1$ and $\delta=0$, so (11) also holds. No lower bound on the smallest singular value of $C$ is assumed.

**Proof.** Set the bottom-right block of $J$ in Section 3 to zero, calling the result $J_0$. Still $TJ_0=R$ and $\operatorname{Tr}\Delta J_0=\nu$. We have $\|J_0\|_{\rm op}\le2$ by subtraction and $\operatorname{Tr}J_0^2\le2\operatorname{Tr}K$. As in (8), using the weighted square inequality now with parameter $1/(4s)$,
$$
 \operatorname{Tr}O J_0^2\le
 \big(\sqrt{4s t\operatorname{Tr}K}+2\sqrt{2\delta/s}\big)^2
 \le 2\eta t\operatorname{Tr}K+(32+8/s)\delta .
$$

Write $Q=K^2+D(K-D^2)D$. Direct multiplication gives $\|RJ_0\|_F^2=\operatorname{Tr}GQ$. We have $0\le Q\le2K$ because $0\le K-D^2\le I$ and $D^2\le K$. For every nonnegative increasing function $f$ on $[0,1]$,
$$
 \operatorname{Tr} f(K)Q\le \tfrac54\operatorname{Tr} f(K)K^2 .
 \tag{12}
$$
Indeed in a basis diagonalizing $K$,
$\operatorname{Tr}f(K)(KD^2-DKD)$ is the sum over unordered pairs of
$(f(k_i)-f(k_j))(k_i-k_j)|D_{ij}|^2\ge0$. Next take the trace of $f(K)(D^2-K/2)^2$, which is nonnegative. Expanding it bounds $\operatorname{Tr}f(K)(KD^2-D^4)$ by $\operatorname{Tr} f(K)K^2/4$, proving (12).

Put $A_1=\eta K-Q\ge0$, $S_\epsilon=I-K+\epsilon I$ for $\epsilon>0$,
$Y_\epsilon=S_\epsilon^{-1/2} A_1 S_\epsilon^{-1/2}$ and
$P_\epsilon=S_\epsilon^{1/2}G S_\epsilon^{1/2}/4$. By cyclicity
$$
 \begin{aligned}
 \operatorname{Tr}Y_\epsilon(I+\alpha Y_\epsilon)^{-1}
 &=\operatorname{Tr} A_1 (S_\epsilon+\alpha A_1)^{-1}\\
 &\ge\operatorname{Tr} A_1((1+\epsilon)I-(1-\alpha\eta)K)^{-1}\\
 &\ge\sum_i \frac{\eta k_i-5k_i^2/4}{1+\epsilon-(1-\alpha\eta)k_i}.
 \end{aligned}
$$
The first inequality uses order reversal for inverse matrices and $A_1\le\eta K$. The second uses (12). The sum tends to $\eta\operatorname{Tr}K$ by the choice of $\alpha$.

For $x,y\ge0$, completing a square gives
$$
 xy+(\sqrt t-\sqrt x)^2/\alpha\ \ge\ t y/(1+\alpha y).
$$
Apply this to eigenvalues of $P_\epsilon,Y_\epsilon$ with weights given by squared eigenbasis overlaps. We may replace $(\sqrt t-\sqrt x)^2$ by $(\sqrt t-\sqrt x)_+^2$ since $x\ge t$ already implies the desired inequality. The trace of the product is $\operatorname{Tr}GA_1/4$. The spectrum of $P_\epsilon$ tends to that of $P'$ from Section 4. The correction uses $(\sqrt t-\sqrt x)_+^2\le(t-x)_+^2/t$ as there. Thus (3) and continuity give
$$
 \eta\nu-\operatorname{Tr}GQ
 =\operatorname{Tr}GA_1\ge4\eta t\operatorname{Tr}K-8\delta/\alpha .
$$
Combining with the odd-sector estimate yields
$\operatorname{Tr}\sigma J_0^2=(\nu+\operatorname{Tr}GQ)/2+\operatorname{Tr}O J_0^2
\le(s+3/4)\nu+C_s\delta$.
Optimizing scalar multiples of $J_0$ in (6) proves (11). If $4C_s\delta\le\nu$ then $\mathcal L\ge\nu/h$, sufficient by (9).
