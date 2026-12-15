# 固定和上的费马商、进位与矩阵秩

2026 年 12 月 14 日 · 早期推导，保留理论部分和反例

**问题。** 固定整数 $N$，能否选取既尊重乘法、又能处理反射 $x\mapsto N-x$ 的坐标？这里在模 $p^2$ 上给出一个有限模型。在有界权重的余数与费马商矩阵都具有小秩时，固定和与逐行平均模型之间有幂次节省。证明只需要有限 Fourier 分析与一条已有的加性能量估计。它不提供真实素数权的小秩，也没有证明整数版哥德巴赫猜想。下文是独立推导，未经同行评议或 Lean 形式化，未判断文献优先权。

## 1. 固定和如何进入乘法坐标

设 $p$ 为奇素数，记 $e_p(t)=\exp(2\pi i t/p)$。对 $a\in\mathbb F_p$，定义 $\tau(a)=\tilde a^p\bmod p^2$，其中 $\tilde a$ 为任意整数提升。二项式展开表明定义不依赖提升，且 $\tau(ab)=\tau(a)\tau(b)$。令

```math
\Gamma=\tau(\mathbb F_p^\times)\subset(\mathbb Z/p^2)^\times,\qquad
 Q_p(x)=\frac{x^{p-1}-1}{p}\pmod p\quad(p\nmid x).
```

后者是费马商。它满足 $Q_p(xy)=Q_p(x)+Q_p(y)$，故是平凡作用下的一维群上闭链（1-cocycle）。更精确地，单位群有坐标

```math
x=X(a,u)=\tau(a)-pa u,\qquad a=x\bmod p,\quad u=Q_p(x).
```

这是因为 $\tau(a)-x=x^p-x=pxQ_p(x)\bmod p^2$。每个 $a\ne0$ 下，$u$ 恰好枚举全部 $p$ 个提升。乘法在这两个坐标上分别成为乘法和加法。

**进位。** 定义

```math
c(a,b)=\frac{\tau(a)+\tau(b)-\tau(a+b)}p\pmod p .
```

它满足 $c(a,b)+c(a+b,d)=c(b,d)+c(a,b+d)$，且 $c(ta,tb)=t c(a,b)$。它在加法群的 $H^2(\mathbb F_p,\mathbb F_p)$ 中非零。若 $c=\delta h$，则 $\tau-ph$ 是模 $p^2$ 到模 $p$ 约化的加法截面，但模 $p^2$ 中任一提升 1 的元素都有阶 $p^2$。另一方面

```math
e_p(c(a,b))=\frac{e_{p^2}(\tau(a))\,e_{p^2}(\tau(b))}{e_{p^2}(\tau(a+b))}
```

在圆群系数下成为余边界。因此仅凭上同调类非零，推不出复数相位的消去。这里的群上同调也没有自动给出 étale 上同调中的迹公式和权重界。

设 $p\nmid N,\ n=N\bmod p,\ w=Q_p(N)$。只对 $x,N-x$ 均为单位的项求和。若 $x=X(a,u),\ N-x=X(b,v)$，则

```math
a+b=n,\qquad au+bv=c(a,b)+nw . \tag{1}
```

其中第一式在 $\mathbb F_p$ 中成立，第二式将固定和提升至模 $p^2$。在固定 $a,b$ 下，$u-v=(nu-c(a,b)-nw)/b$ 是置换。对该坐标的每个非零加性频率，完整纤维上的无权和为零。若 $p\mid N$，上述置换性失效。整除目标的素数需要另行处理。

可比较 [Buium 的算术微分](https://math.unm.edu/~buium/resdes1.pdf) 与 [Lichtman 预印本第 4–5 节](https://hexagonmath.org/pdf/2612.01398v1#page=4)。Buium 取的算子是 $(x-x^p)/p$，在单位上模 $p$ 等于 $-xQ_p(x)$。这里的 $Q_p$ 不是通常的加法导数。在多项式环中，固定导数还能把 Möbius 函数变成二次特征的乘积。这里尚没有这个步骤。

## 2. 低秩情形的固定和估计

取模 $p^2$ 上的两个复权 $f,g$，模长至多 1。在单位群上写成 $(p-1)\times p$ 矩阵

```math
F_{a,u}=f(X(a,u)),\qquad G_{b,v}=g(X(b,v)).
```

记逐行均值为 $m_F(a),m_G(b)$，逐行减去均值所得矩阵为 $F^\circ,G^\circ$，其复秩分别为 $r_F,r_G$。设

```math
\begin{split}
 D={}&\sum_{\substack{x\bmod p^2\\ p\nmid x(N-x)}}f(x)g(N-x)
 -p\!\!\sum_{a\in\mathbb F_p\setminus\{0,n\}}\!m_F(a)m_G(n-a),\\
 E={}&\#\{(x,y,z,t)\in\Gamma^4:x+y=z+t\bmod p^2\}.
 \end{split}
```

由于式 (1) 对每行是一一对应，$D$ 正是两张去均值表的反射相关。下述估计对每个 $p\nmid N$ 成立：

```math
\boxed{\quad |D|\le p\sqrt{r_Fr_G}\,(p^3+pE)^{1/4}
       \ll p^{15/8}\sqrt{r_Fr_G}.\quad} \tag{2}
```

最后一步用 [Shkredov，Corollary 7](https://arxiv.org/pdf/1208.6124#page=5) 的 $E\ll p^{5/2}$。同文 Theorem 10 还可将 $p^{15/8}$ 换成 $p^{1+59/68}(\log p)^{5/34}$。这里的基准是 $p^2$。若 $r_Fr_G\le p^{1/4-\eta}$，第一条粗界给 $O(p^{2-\eta/2})$。单个乘法特征在此坐标下是秩至多一的外积，估计也容许更一般的逐行线性组合。

### 证明

在第二坐标作酉 Fourier 变换

```math
\widehat F_a(k)=p^{-1/2}\sum_u F^\circ_{a,u}e_p(-ku)
```

并同样定义 $\widehat G_b(l)$。零频消失。将逆变换代入式 (1) 并对 $u$ 求和，留下 $k/a=l/b$。对 $k,l\ne0$ 令 $s=k+l$。因 $n\ne0$，有 $s\ne0$，且

```math
a=nk/s,\qquad b=nl/s,\qquad
 D=\sum_{\substack{k,l\ne0\\s\ne0}}\widehat F_a(k)\widehat G_b(l)
                 e_p\big(c(k,l)+s w\big). \tag{3}
```

这一步用到了 $c(ta,tb)=tc(a,b)$。每对频率恰好确定一对低位余数。

给两个 Fourier 表的行空间分别取标准正交基，写成

```math
\widehat F_a(k)=\sqrt p\,A_a^{\mathsf T}U_k,\qquad
 \widehat G_b(l)=\sqrt p\,B_b^{\mathsf T}V_l .
```

这里 $A_a,B_b$ 是归一化行系数向量，模长至多 1，因为逐行去均值是正交投影。$U_k,V_l$ 收集基向量在各频率的值，所以 $\sum_k\|U_k\|^2=r_F,\ \sum_l\|V_l\|^2=r_G$。若某一秩为零，结论直接成立。

在行列 $k,l\ne0$ 上组成分块矩阵

```math
M_{k,l}=e_p(c(k,l)+(k+l)w)\,H(l/k),\qquad
 H(t)= A_{n/(1+t)} B_{nt/(1+t)}^{\mathsf T},\quad H(-1)=0.
```

每块的 Frobenius 范数至多 1。由式 (3) 得 $|D|\le p\sqrt{r_Fr_G}\|M\|_{\mathrm{op}}$。为控制算子范数，考察

```math
\|M\|_{\mathrm{op}}^4\le \|MM^*\|_F^2
   =\sum_{\rho\ne0}\sum_{k\ne0}\|(MM^*)_{k,\rho k}\|_F^2.
```

对角项 $\rho=1$ 总计不超过 $p^3$。当 $\rho\ne1$，令 $l=kt$，并去掉与 $t$ 无关的单位相位。剩下

```math
\sum_{t\ne 0,-1,-\rho} e_p(k\,d_\rho(t))H(t)H(t/\rho)^*,
 \qquad d_\rho(t)=c(1,t)-c(\rho,t).
```

此处 $t$ 的取值域只排除 $0,-1,-\rho$。关键是矩阵系数与 $k$ 无关。记 $m_\rho(y)$ 为 $d_\rho(t)=y$ 的解数。补入 $k=0$，对每个矩阵元使用正交性，再用每个系数的 Frobenius 范数至多 1，得上界 $p\sum_y m_\rho(y)^2$。

若 $d_\rho(t)=d_\rho(t')$，则

```math
\tau(1+t)-\tau(\rho+t)=\tau(1+t')-\tau(\rho+t')\pmod {p^2}.
```

左右的两个元素均在 $\Gamma$ 中，且差模 $p$ 固定为 $1-\rho\ne0$。映射到这类相等差四元组是单射。所有非零差余数的四元组数相同，因为可将四个元素同时乘 $\tau(z), z\ne0$。这样
$\sum_y m_\rho(y)^2\le E/(p-1)$。求和至多 $p-2$ 个非对角比例即得 $\|M\|_{\mathrm{op}}^4\le p^3+pE$。证毕。

## 3. 多素数与算术张量几何能介入的位置

**可以直接相乘的部分。** 取奇平方自由数 $Q$，$(Q,N)=1$。中国剩余定理把模 $Q^2$ 的单位表写成行指标 $(a_p)_{p\mid Q}$、列指标 $(u_p)_{p\mid Q}$ 的表。令 $P_p$ 为对第 $p$ 个提升坐标 $u_p$ 平均的算子，取

```math
F_*=\prod_{p\mid Q}(I-P_p)F,\qquad G_*=\prod_{p\mid Q}(I-P_p)G.
```

令 $D_*$ 为两个投影后权重在 $x+y=N\bmod Q^2$、两数均为单位下的相关和。$r_F,r_G$ 在本段指投影后两表的秩。则

```math
|D_*|\le Q\sqrt{r_Fr_G}\prod_{p\mid Q}(p^3+pE_p)^{1/4}
 \le C^{\omega(Q)}Q^{15/8}\sqrt{r_Fr_G}. \tag{4}
```

理由是所有局部频率均非零，式 (3) 的指标换元逐分量成立，原权重无需按素数分解。行的平方范数至多 $Q$，因为投影不扩张。分块矩阵的系数现在可以依赖整个比例向量 $t$。固定行比向量 $\rho$，把 $k$ 补到完整加法群后，同值对计数按分量相乘。对 $\rho_p=1$ 该因子至多 $p^2$，其他比例至多 $E_p/(p-1)$。再乘正交性代价 $Q$ 并对比例求和，就得到式 (4) 的四次方估计。

**限制。** 式 (4) 仅处理每个局部频率都非零的部分。原和还含部分坐标取零频的项。须按频率支撑分开处理，在未激活的坐标上先取均值。不能把所有局部节省直接乘到完整相关上。

**子式检验。** [算术张量几何 §2](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518) 的一个基本想法是在同一非零子式上同时比较绝对值和整除性。上面的消去估计没有调用整篇手稿。下面给一个可用初等方法证明的连接。

设一张未去均值的有理表 $A$ 满足 $|A_{ij}|\le1$，$DA$ 为整数表，$D$ 为正整数。若对若干不同的辅助素数 $\ell$，$DA\bmod\ell^{e_\ell}$ 能分解为内维数至多 $R_\ell$ 的两矩阵之积，则对真实秩 $s\ge1$ 有

```math
\sum_\ell e_\ell(s-R_\ell)_+\log\ell\le s\log(D\sqrt{s}). \tag{5}
```

取同一个非零 $s$ 阶子式，把模分解两因子提升到整数。按行展开，至少 $s-R_\ell$ 行来自误差。相乘整除性，再用 Hadamard 不等式即证。此处不能凭模 $\ell$ 的秩直接计入 $e_\ell>1$。

例如表的列数为 $Q$，所有 $R_\ell\le R$，且 $\prod_\ell\ell^{e_\ell}>(D\sqrt Q)^2$，则 $s\le2R$。去均值或施加式 (4) 的投影不增秩。于是这类**有具体低秩同余证书**的权重能用式 (2) 或 (4)。这里只给了充分条件，乘法性不会自动给出这些同余。若只在平均平方意义下近似两表，还应支付反射配对的 Cauchy–Schwarz 误差

```math
\|F-\widetilde F\|_F\|G\|_F+
 \|\widetilde F\|_F\|G-\widetilde G\|_F.
```

它对去均值的相关也成立，因为反射在有效单元格上是双射，去均值是正交投影。

## 4. 完全乘性仍然允许强相关

取 $p>3,\ N=p^2-1$，把模 $p^2$ 的代表元取在 $[0,p^2-1]$。此时单位对的模和就是整数和。取整数上的非主 Dirichlet 特征 $\chi_3\bmod 3$ 作为两边相同的权重。因 $3\mid N$，有 $\chi_3(N-x)=-\chi_3(x)$。每一行对应 $a,a+p,\ldots,a+(p-1)p$ 的一个重排，行和绝对值不超过 1。然而

```math
\sum_{p\nmid x(N-x)}\chi_3(x)\chi_3(N-x)
 =-\frac23 p(p-2)+O(p)
```

（遍历上述代表元），逐行平均模型只有 $O(1)$。所以只消灭单边的行均值，哪怕完全乘性也不够。这个例子是模 3 的局部障碍，可以单独剥离，不能据此断言真实 Möbius 权一定失败。
