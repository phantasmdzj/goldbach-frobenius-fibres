# 二次特征的迹究竟看到了什么

[研究首页](README.md) · [投影算子与逐组估计](persistence.zh.md) · [筛权的推导](sieve.zh.md) · [后篇的约化零次上同调与跨行矩阵](cohomology.zh.md)

## 结果与限制

沿用逐组笔记的记号。固定 $N,S,\sigma,\tau$，令 $\mathcal C$ 为经过粗筛和两个向量条件的候选对集合。记 $P$ 为其中的有序素数对数，$A$ 为前篇式 (12) 的对角算子。令

```math
 L=\log(2N),\qquad W=\log L,\qquad
 M=\frac{\mathfrak S(N)N}{K^2L^2}.
```

$M$ 是每一组的参考尺度，未假定每组实际有这么多素数对。用 $\omega(n)$ 表示不同素因子个数。

**第一条结论。** 对所有整数 $s\ge1$，同一个例外集给出

```math
 \boxed{\operatorname{tr}(A^s)=
 \sum_{(x,y)\in\mathcal C}
 2^{-s(\omega(x)+\omega(y)-2)}
 +O\left(\frac{NL}{K^3}\right).}
 \tag{1}
```

也就是说，在这项误差以内，二次特征只通过候选集合的选取进入右端。行上的权重已经可以完全用素因子个数表达。继续对同一个 $A$ 取幂，所能看到的算术信息有明确限制。

**第二条结论。** 利用这些权重的实际分布，可以不用逐点逼近。对 $2^{-s} W\le 1/2$ 有

```math
 0\le \operatorname{tr}(A^s)-P
 \ll M\left(2^{-s} W+\frac{L^3}{K}\right).
 \tag{2}
```

特别地，$K\ge L^4$。只取**一个**阶数 $s_*=\lceil2\log_2 W\rceil=O(\log\log\log N)$ 就有

```math
 0\le\operatorname{tr}(A^{s_*})-P\ll M/W=o(M).
 \tag{3}
```

这里把精度放宽到了参考尺度的 $1/W$。前篇用前 $O(\sqrt{\log\log N})$ 阶迹的线性组合达到更小的绝对误差 $O(N/(K^2L^3))$。这两个结论的误差目标不同。

## 1　额外的线性关系会产生一个真因子

先删去 $x$ 或 $y$ 不是平方自由数的行。粗筛保证若 $p^2\mid x$ 或 $p^2\mid y$，则 $p>Z$。删去的行数至多

```math
 2N\sum_{n>Z}n^{-2}\ll N/Z\ll NL/K^3 .
```

现在写 $x=p_1\cdots p_r$ 为不同素数之积。考察线性映射

```math
 \mathbb F_2^r\longrightarrow V,\qquad
 (c_i)_i\longmapsto\sum_i c_i v(p_i).
```

每个非空真子集给出一个真因子 $1<d<x$。若相应向量在核中，则 $v(d)=0$。暂且排除存在这种因子的行。

* 若 $\sigma\ne0$，全体相加为 $\sigma$，所以核为零，$\dim U_x=r$，$\dim H_\sigma=1$。
* 若 $\sigma=0$，全 1 向量是唯一的非零核向量，$\dim U_x=r-1$，$\dim H_\sigma=0$。

两种情形都给出 $j_x=\omega(x)-1$。另一端完全相同。这里允许 $x,y$ 有共同素因子，因为两个维数分别计算。

还需控制排除的行。由于 $x$ 和 $y$ 经过粗筛，任何这样的真因子都满足 $Z<d<N/Z$，并且 $(d,Q)=1$。由前篇式 (6) 的剩余类计数与中国剩余定理，固定 $d$ 后，组内满足 $d\mid x$ 的行数至多为

```math
 \rho_{\sigma,\tau}(Q)\left(\frac{N}{dQ}+1\right)
 \ll\frac{N}{dK^2}.
```

这里用到了 $dQ\le N$。在长度 $U\ge Z\ge Q$ 的区间内，$v(d)=0$ 的整数至多 $O(U/K)$ 个。因为每个周期有 $\varphi(Q)/K$ 个这样的类，在二倍区间上求和得到

```math
 \sum_{\substack{Z<d<N/Z\\v(d)=0}}\frac1d\ll\frac{L}{K}.
```

因此，两端所有例外合计 $O(NL/K^3)$ 行。其余每一行都满足

```math
 j_x+j_y=\omega(x)+\omega(y)-2.
 \tag{4}
```

两种权重始终介于 0 与 1 之间，(1) 成立。更一般地，若对两个指数施加任意同一个取值在 $[0,1]$ 内的函数，总和之差仍然是 $O(NL/K^3)$。这给出整个指数分布的比较。


## 2　按素因子个数分层的上界

为估计 (2)，再暂时删去 $\min(x,y)\le\sqrt N$ 的行，这至多损失 $2\sqrt N$ 行。记 $C_e$ 为 $\mathcal C$ 中两端均平方自由、均大于 $\sqrt N$ 且满足 $\omega(x)+\omega(y)-2=e$ 的行数。此处不要求 (4)。我们将证明，对每个整数 $e\ge0$ 一致有

```math
 C_e\ll M(e+1)^2 W^e .
 \tag{5}
```

### 任意部分素数的上界筛

沿用[筛估计第 1、3 节](sieve.zh.md)的 $X,\mathcal A,g,h$ 和 $D=\lfloor N^{1/20}\rfloor$。其中 $\mathcal A$ 只要求两端的向量条件。给定 $2\le t\le D^{1/8}$，任取 $\mathcal J\subseteq\{p\le t:p\nmid Q\}$，则

```math
 \#\{x\in\mathcal A:p\nmid x(N-x)\ \text{对所有 }p\in\mathcal J\}
 \le 2X\prod_{p\in\mathcal J}(1-g(p))+O(QD^6).
 \tag{6}
```

为看清一致性，将筛权限制在由 $\mathcal J$ 中素数组成的平方自由数 $d\le D$ 上。这个集合对取因子封闭，原来的反演和余项估计不变。每个通过筛选的整数都使平方权等于 1，无需另加小素数端点项。按各自的概率 $g(p)$ 独立选取 $\mathcal J$ 中的素数，则所选乘积的对数期望至多 $2\log t+O(1)\le\tfrac12\log D$。因此筛权分母至少是 $\tfrac12\prod_{p\in\mathcal J}(1-g(p))^{-1}$，得到 (6)。

### 每一端至少留一个大素因子

固定 $e$，取

```math
 t=t_e=\max(2,D^{1/(8(e+1))}),\qquad a=1/W .
```

$C_e$ 中每端最多有 $e+1$ 个不同素因子。若 $t>2$ 且一端所有素因子都不超过 $t$，由平方自由性，这一端最多为 $t^{e+1}=D^{1/8}<\sqrt N$，矛盾。若 $t=2$，粗筛已保证每端都含更大的素因子。因此 $x(N-x)$ 中不超过 $t$ 的不同素因子至多有 $e$ 个。若两端共享一个大素因子，在各端按出现次数各留出一个后，仍然至多余下 $e$ 个小素因子。

将每个 $p\le t,\ p\nmid Q$ 独立地以概率 $1-a$ 放入 $\mathcal J$。任一上述行通过 (6) 左侧筛选的概率至少为 $a^e$。对 (6) 作这个有限平均，得到

```math
 \begin{aligned}
 a^e C_e
 &\le 2X\prod_{\substack{p\le t\\p\nmid Q}}
       \big(1-(1-a)g(p)\big)+O(QD^6)\\
 &=2X V(t)\prod_{\substack{p\le t\\p\nmid Q}}(1+a h(p))
   +O(QD^6).
 \end{aligned}
 \tag{7}
```

这里的随机选取只用于证明确定性筛界，(1)–(3) 仍对每个给定的组成立。

对 $p\ge3$ 有 $h(p)\le2/(p-2)$，$h(2)=1$。由 Mertens 估计，

```math
 \sum_{\substack{p\le t\\p\nmid Q}}h(p)\le 2\log\log t+O(1)\le 2W+O(1).
```

故 (7) 中的第二个乘积有绝对常数上界。即使 $t<Z$，仍有单侧估计

```math
 V(t)\ll\frac{\mathfrak S(N)}{(\log t)^2}.
```

事实上，补上 $p\mid Q$ 的因子只改变有界倍数。截断奇异级数与完整乘积比较时，略去的 $p\mid N$ 因子均大于 1，其余略去因子的乘积有绝对正常数下界。结合 Mertens 乘积公式即可。最后 $\log t\ge(\log D)/(8(e+1))$，$X\asymp N/K^2$ 且 $QD^6=o(M)$。代回 (7) 并除以 $a^e$ 得到 (5)。

## 3　单个迹的误差

每个候选中的素数对在 $T_s=\operatorname{tr}(A^s)$ 中贡献 1，故 $T_s\ge P$。在两端均平方自由的行上，$e=0$ 恰好对应素数对。由 (1) 和 (5)，写 $u=2^{-s}$，则

```math
 \begin{aligned}
 0\le T_s-P
 &\ll \frac{NL}{K^3}+\frac{N}{Z}+\sqrt N+
             \sum_{e\ge1}C_e u^e\\
 &\ll \frac{NL}{K^3}+M\sum_{e\ge1}(e+1)^2(uW)^e .
 \end{aligned}
```

当 $uW\le1/2$ 时，该级数是 $O(uW)$。由于 $\mathfrak S(N)\gg1$，有 $NL/K^3\ll M L^3/K$，所以 (2) 成立。取 $s=s_*$ 即得 (3)。

## 4　这对算术张量路线意味着什么

设 $N$ 没有素数对。由 (3)，每个允许的组都满足 $T_{s_*}\ll M/W$。反过来，只要对某一组有独立的估计 $T_{s_*}\ge cM$，其中 $c>0$ 固定，则这一组在充分大时必有素数对。对所有组求和，也得到

```math
 r_{\mathbb P}(N)=\sum_{\sigma,\tau}T_{s_*}(\sigma,\tau)
   +O\left(\frac{\mathfrak S(N)N}{L^2W}+Z\right).
```

式 (1) 说明了用这条路线做下界的难点。对每行单独计算局部二次特征的秩，再对这些秩作有界变换，几乎总可还原为按素因子个数加权的固定和问题。式 (5) 只提供各层的上界，即使把 $C_0$ 换成零也不会违反它。

为此我们再比较**不同行之间**的量。设 $I_{\alpha,\beta}(r)$ 表示候选行 $r$ 通过前篇一次检验的指示函数，让两行使用同一个检验。若 $r=(x,y)$、$r'=(x',y')$ 同属一组，则

```math
 \begin{aligned}
 G_{r,r'}&=\mathbb E_{\alpha,\beta}
                  I_{\alpha,\beta}(r) I_{\alpha,\beta}(r')\\
 &=2^{-\dim(U_x+U_{x'})+\dim H_\sigma
       -\dim(U_y+U_{y'})+\dim H_\tau}.
 \end{aligned}
 \tag{8}
```

这是一个半正定的 Gram 矩阵。等式来自同时通过两行的向量恰好落在两个正交补的交里。它的对角线给出 $A$ 的对角元，非对角元还取决于两组素因子向量张成空间的交。式 (4) 对单行维数的控制没有自动给出这些交的分布。要用 (8) 推进下界，需要证明某个额外算术约束，并说明该约束为什么排除 $B=0$。半正定性本身做不到这一点。

## 5　共用检验产生的相关有多大

事实上，(8) 的行间相关也能定量控制。对每次检验，所有行共用同一个 $(\alpha,\beta)$。独立重复 $s$ 次，令 $J_s(r)$ 为行 $r$ 每次都通过的指示函数。写

```math
 q_r=2^{-j_x-j_y},\qquad
 m_s=(q_r^s)_{r\in\mathcal C},\qquad
 G_s=\mathbb E[J_s J_s^{\mathsf T}]=(G_{r,r'}^s)_{r,r'} .
```

这里 $J_s$ 按行组成列向量。$G_s$ 是逐项取幂，通常不等于矩阵乘幂 $G^s$。令 $C_s=G_s-m_s m_s^{\mathsf T}$ 为协方差矩阵。对每个 $s\ge1$，有

```math
 \boxed{\|C_s\|_{\mathrm{op}}\ll NL/K^3\ll M/L .}
 \tag{9}
```

**证明。** 由维数公式，若

```math
 h_x=\dim(U_x\cap U_{x'})-\dim H_\sigma,\qquad
 h_y=\dim(U_y\cap U_{y'})-\dim H_\tau ,
```

则 $h_x,h_y\ge0$ 且 $G_{r,r'}=q_r q_{r'}2^{h_x+h_y}$。所以 $C_s$ 逐项非负，在 $h_x=h_y=0$ 时该项恰为零。另一方面，同时通过不能比单行通过的概率更大，所以每项至多 $q_r^s$。

固定 $r$。若 $h_x>0$，存在 $w\in U_x\setminus H_\sigma$ 同时属于 $U_{x'}$。从 $x'$ 的不同素因子中取一个子集，使其乘积 $d$ 满足 $v(d)=w$。因为 $w\notin\{0,\sigma\}$，这个 $d$ 既不等于 1，也不等于 $x'$。这一步不要求 $x'$ 平方自由。于是 $Z<d<N/Z$。将第 1 节真因子计数里的 $v(d)=0$ 换成 $v(d)=w$，每个固定 $w$ 仍至多贡献 $O(NL/K^3)$ 个 $r'$。另一端同理。因此

```math
 \sum_{r'}(C_s)_{r,r'}
 \ll \frac{NL}{K^3}\,q_r^s\big(|U_x|+|U_y|\big)
 \ll \frac{NL}{K^3}\,q_r^{s-1}.
```

最后使用 $|U_x|\le 2^{j_x+1}$ 以及 $|U_y|\le 2^{j_y+1}$。对称矩阵的算子范数至多是最大绝对行和，(9) 得证。

**两个推论。** 按降序记 $G_s$ 的特征值。因 $C_s$ 半正定且 $\|m_s\|_2^2=T_{2s}$，由 Rayleigh 商以及限制到 $m_s^\perp$ 可得

```math
 T_{2s}\le\lambda_1(G_s)\le T_{2s}+O(NL/K^3),
 \qquad 0\le\lambda_i(G_s)\ll NL/K^3\quad(i\ge2).
 \tag{10}
```

特别地，取 $s=\lceil s_*/2\rceil$，则 $0\le\lambda_1(G_s)-P\ll M/W$。这给出了对行间矩阵最大特征值的解释。若 $P=0$，整个矩阵的算子范数必须很小。要排除这一情形，仍需独立的最大特征值下界。

另外，若 $Y_s=\sum_r J_s(r)$ 计共用检验后的通过行数，则 $\mathbb E Y_s=T_s$。由证明中的逐行估计，

```math
 \operatorname{Var}(Y_s)=\sum_{r,r'}(C_s)_{r,r'}
 \ll\frac{NL}{K^3}\,T_{s-1}
 \ll \frac{M^2}{L}\qquad(s\ge s_*+1).
 \tag{11}
```

最后一步由 (2) 和每组的素数对上界 $P\ll M$。这份方差界在均值很小时也成立，无法单独迫使均值大。它表明对当前的共用检验矩阵，若只控制主特征值以外的谱，就会再次留下与单行计数相同的主项问题。
