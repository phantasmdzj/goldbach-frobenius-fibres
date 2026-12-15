# 整数导数的平方类、局部 Frobenius 与固定和

2026 年 12 月 15 日 · 研究笔记　｜　[扩域迹与算术张量的证明](poles.zh.md)

## 结论与界限

在整数上可以构造一个满足二次 Leibniz 公式的映射 $\Delta$，使 Jacobi 符号 $(\Delta(n)/n)$ 读出奇数的 Möbius 函数。固定 $\Delta(n)$ 的局部平方类后，同一批整数可以使用同一个小模数的二次特征。本文证明这些相互重叠的集合对整个区间的平均覆盖足够好，对每个固定的加法目标都能代入此前的长除数和。

更精确地，取 $Y=\lceil(\log N)^{32}\rceil$。把长除数中的 $\mu$ 换成下面 (5) 所定义的 $Y$ 个带权二次特征的平均，只产生 $o(N)$ 的误差，无需对 $N$ 取平均。这个结论只控制**替换误差**。第 6 节证明，先平均平方类参数会把原来的 $\mu$ 精确保留在零频中，因而不能靠此步证明哥德巴赫下界。

由此还可得到一条直接针对素数对的非负公式。[二次方程笔记](quadrics.zh.md)把素数对数以 $O(N/\log^3 N)$ 的绝对误差写成整数二次方程可解性计数的加权平均，并给出投影秩的局部比较。其第 5 节式 (12) 解释了将 Frobenius 直接作用于整批加数时，谱半径与总重数还遗漏了什么。

**三件事应当分开。**

| 环节 | 这里做到的事 | 仍缺的事 |
|---|---|---|
| 固定导数 | 固定一个整数 $D$ 所代表的局部平方类，平均覆盖误差有界 | 直接在纤维内沿加法变量做无偏求和 |
| Frobenius 与张量 | 在每个 $p\mid n$ 的二次覆盖上使用真实的局部 Frobenius。张量行列式的整除下界达到实数上界 | 对不同 $n$ 的对象给出统一的、保持整数加法关系的作用 |
| 极点比较 | 对同一参数 $s$ 的扩域和，用两种表示分别控制增长与重数 | 对未被控制的固定和零频取得额外的算术消去 |

[Lichtman 的原文第 2 节](https://hexagonmath.org/pdf/2612.01398v1#page=2)通过两套迹公式比较短除数。[第 4、5 节](https://hexagonmath.org/pdf/2612.01398v1#page=5)另用固定导数和二次特征处理长除数。本文尝试把这两类手段接在同一个整数模型上。数域中的符号表示可对照 [Afshar 的 Proto-Pellet 公式](https://arxiv.org/abs/2001.05641)，按素数指定导数值的思路可对照 [Pasten 的算术导数](https://arxiv.org/abs/2106.16165)。下文给出自己的推导，不将其归于上述文献，也没有核定优先权。

## 1　为什么在 Leibniz 公式里用平方

给每个奇素数 $p$ 任选一个二次非剩余 $c_p\bmod p$，取整数代表。对正奇数令

```math
\Delta(n)=\sum_{p\mid n} v_p(n)c_p\left(\frac np\right)^2,\qquad \Delta(1)=0.
```

由于 $\Delta(n)/n^2=\sum_{p\mid n}v_p(n)c_p/p^2$ 完全可加，有

```math
\boxed{\Delta(ab)=a^2\Delta(b)+b^2\Delta(a).}
 \tag{1}
```

这里的“完全可加”只指在乘法下变为加法。没有假设 $\Delta(a+b)=\Delta(a)+\Delta(b)$。

若 $p\parallel n$，则 $\Delta(n)\equiv c_p(n/p)^2\bmod p$。若 $p^2\mid n$，则 $p\mid\Delta(n)$。所以对所有正奇数，

```math
\boxed{\mu(n)=\left(\frac{\Delta(n)}{n}\right).}
 \tag{2}
```

平方恰好使随余因子 $n/p$ 变化的单位在二次特征中消失。约定分母为 1 的 Jacobi 符号为 1。

该公式把每个素数应贡献负号的信息放进了 $c_p$ 的选择中。直接计算它需要知道 $n$ 的素因子。它没有给出免分解计算 $\mu$ 的算法。下一步的用处在于能把所有 $c_p$ 从最终的纤维权公式中去掉。

## 2　固定平方类与真正的局部 Frobenius

对整数 $D\ge1$，定义 $\chi_D(n)=(D/n)$（$n$ 为奇数），以及非负权

```math
W_D(n)=\frac{n}{\varphi(n)}\,1_{(n,D)=1}
 \#\{u\in(\mathbb Z/n)^\times:\ Du^2\equiv\Delta(n)\pmod n\}.
 \tag{3}
```

约定 $W_D(1)=1$。称 $W_D(n)>0$ 的整数集合为参数 $D$ 对应的纤维。它是带重数的平方类条件。一个整数可以落在多个纤维中。

若 $p^2\mid n$，在 $(n,D)=1$ 时同余模 $p$ 已无解。若 $n$ 平方自由，对每个 $p\mid n$ 方程有 $1-(D/p)$ 个解。由中国剩余定理，

```math
\boxed{ W_D(n)=\mu^2(n)\frac{n}{\varphi(n)}
    1_{(n,D)=1}\prod_{p\mid n}\bigl(1-(D/p)\bigr). }
 \tag{4}
```

在支撑内，每个 $p\mid n$ 都在 $X^2-D$ 中无根，因而 $\chi_D(n)=\mu(n)$。二次互反律使 $n\mapsto\chi_D(n)$ 在奇数上只依赖 $n\bmod 4D$。这就是整条纤维能共用同一特征的原因。

还可以不用逐一列出 $p\mid n$ 来陈述支撑条件。对于奇平方自由的 $n$，要求 $X^2-D$ 在模 $n$ 的每个输入处都取单位值，等价于 $\gcd(n,\prod_{x\bmod n}(x^2-D))=1$。这一表述的计算代价可能很高。

**局部作用。** 对 $p\nmid 2D$，在二次代数 $\mathbb F_p[X]/(X^2-D)$ 中，$X^p=(D/p)X$。因此在两个几何根的置换表示中，Frobenius $F_{p,D}$ 在反对称直线上作用为 $(D/p)$。对奇平方自由的 $n$ 且 $(n,D)=1$，取这些直线的直和 $V$ 和作用 $F=\bigoplus_{p\mid n}F_{p,D}$，则

```math
\det F=\chi_D(n),\qquad
 \det(I-F)=\frac{\varphi(n)}n W_D(n)
 =\sum_j(-1)^j\operatorname{Tr}(\wedge^j F).
```

这给出了同一对象的符号与计数。若直接把 $F$ 换成 $F^s$，所有特征值只在 $\pm1$ 中，无法产生有用的大小界。[配套证明](poles.zh.md)把参数 $D$ 也放进扩域，并作加性 Fourier 变换。

## 3　短参数范围的覆盖定理

取整数 $X,Y\ge2$，记 $L_X=\log(2X)$，$L_Y=\log(2Y)$。定义

```math
A_Y(n)=\frac1Y\sum_{D=1}^Y\chi_D(n)W_D(n),\qquad
 T_Y(n)=\frac1Y\sum_{D=1}^Y W_D(n).
 \tag{5}
```

$A_Y(n)=\mu(n)T_Y(n)$。当 $D$ 走完一个模 $n$ 的完整周期时，平方自由 $n$ 上 $T_n(n)=1$。有意义的是 $Y$ 远小于 $n$ 的情形。

**定理。** 一致地有

```math
\boxed{
 \sum_{\substack{n\le X\\ n\ {\rm odd}}}|A_Y(n)-\mu(n)|
 =\sum_{\substack{n\le X\\ n\ {\rm odd}}}|T_Y(n)-\mu^2(n)|
 \ll X L_X^2 L_Y\,Y^{-1/4}.}
 \tag{6}
```

这个界在 $Y$ 太小时可以是平凡的。若 $Y=\lceil(\log X)^{12}\rceil$，则对除 $o(X)$ 个例外以外的奇平方自由数 $n\le X$，

```math
\#\{D\le Y:(D/p)=-1\ \text{对每个 }p\mid n\}
 =(1+o(1))\frac{Y\varphi(n)}{2^{\omega(n)}n}.
 \tag{7}
```

这里 $\omega(n)$ 为不同素因子个数。式 (7) 是相对误差结论，直接由 (4)、(6) 和 Markov 不等式得到。它不保证对每个单独的 $n$ 都存在这样小的 $D$。

### 3.1　交换求和方向

对奇平方自由数 $q>1$，记

```math
S_q(U)=\sum_{a=1}^U (a/q),\qquad U\in\mathbb N,\quad U\ge1 .
```

先证

```math
\sum_{\substack{1<q\le X\\q\ {\rm odd,\ squarefree}}}
 \frac{|S_q(U)|}{qU}\ll L_X\log(2U)U^{-1/4}.
 \tag{8}
```

所需的两个经典特征和界为

```math
|S_q(U)|\ll\sqrt q\log(2q),\qquad
 \left|\sum_{\substack{v\in I\\v\ {\rm odd}}}(b/v)\right|
 \ll\sqrt b\log(2b)\quad(b\ge1\text{ 非平方数}),
 \tag{9}
```

其中 $I$ 是正整数区间。可直接用 [Pólya–Vinogradov 不等式](https://ford126.web.illinois.edu/sieve_notes_large_sieve.pdf#page=13)。[配套证明第 4 节](poles.zh.md)从同一扩域的极点估计导出 (9)，也处理了非本原特征。

分成 $Q\le q<2Q$ 的二倍区间，边界处截断。若 $Q\le U^{3/2}$，由第一个界，每个区间对 (8) 的贡献为 $O(U^{-1/4}\log(2U))$。

若 $Q>U^{3/2}$，在平方和中放宽到区间里的全部奇数，再交换求和，

```math
\sum_{\substack{q\in I\\ q\ {\rm odd}}}|S_q(U)|^2
 =\sum_{a,b\le U}\ \sum_{\substack{q\in I\\q\ {\rm odd}}}(ab/q)
 \ll Q U\log(2U)+U^3\log(2U).
 \tag{10}
```

此处 $S_q$ 的定义对奇合数照常使用 Jacobi 符号。若 $ab$ 是平方数，写 $a=du^2,\ b=dv^2$，其中 $d$ 平方自由，这样的对数至多 $\sum_{d\le U}U/d$。其余对使用 (9) 的第二个界。再用 Cauchy–Schwarz，每个区间对 (8) 的贡献至多

```math
\ll \left(\frac{\log(2U)}U+\frac{U\log(2U)}Q\right)^{1/2}
 \ll U^{-1/4}\log(2U).
```

求和得 (8)。

### 3.2　展开纤维权并计入全部除数

只需考虑奇平方自由的 $n$。逐素数展开 (4)，对任意 $D$ 有

```math
\chi_D(n)W_D(n)=
 \frac{n}{\varphi(n)}
 \sum_{dq=n}\mu(d)\,1_{(D,d)=1}(D/q).
 \tag{11}
```

若 $p\mid D$ 且 $p\mid n$，在每个分解中要么互素指标消失，要么 Jacobi 符号为零，所以 (11) 也包括这种情况。

在 $q=1$ 项对 $D$ 平均，由容斥

```math
\frac1Y\#\{D\le Y:(D,n)=1\}=\frac{\varphi(n)}n+O(\tau(n)/Y).
```

这里 $\tau(n)$ 计正除数个数。对 $q>1$，再将互素指标按 $r\mid d$ 展开，得到

```math
\left|\frac1Y\sum_{\substack{D\le Y\\ (D,d)=1}}(D/q)\right|
 \le \frac1Y\sum_{\substack{r\mid d\\r\le Y}}|S_q(\lfloor Y/r\rfloor)|.
```

对 $dq\le X$ 求和，由 $r\mid d$ 可选的 $d$ 至多 $X/(qr)$ 个。写 $U_r=\lfloor Y/r\rfloor$，得到不计 $n/\varphi(n)$ 因子时所有 $q>1$ 项绝对值之和至多

```math
\begin{aligned}
 &X\sum_{r\le Y}\frac1{r^2}
 \sum_{\substack{1<q\le X\\q\ {\rm odd,\ squarefree}}}
 \frac{|S_q(U_r)|}{qU_r}\\
 &\quad\ll X L_X L_Y\,Y^{-1/4}\sum_{r\ge1}r^{-7/4},
 \end{aligned}
```

因为 $Y/(2r)\le U_r\le Y/r$。最后用 $\sum_{n\le X}\tau(n)\ll XL_X$，以及
$n/\varphi(n)\le\zeta(2)\sum_{d\mid n}1/d\ll L_X$，得到 (6)。

注意证明实际得到更强的控制。在所有 $q>1$ 项中，先对 $D$ 求和，再对各 $n,d$ 分别取绝对值，仍然满足同一上界。这点将在第 6 节使用。

## 4　进入整数上的固定和

为同时包括偶数，令

```math
g_D(n)=
 \begin{cases}
 \chi_D(n)W_D(n),&n\ \text{奇},\\
 -\chi_D(n/2)W_D(n/2),&n\equiv2\pmod4,\\
 0,&4\mid n,
 \end{cases}
 \qquad \widetilde\mu_Y(n)=Y^{-1}\sum_{D\le Y}g_D(n).
```

这使用了 $\mu(2u)=-\mu(u)$ 对奇数 $u$ 的恒等式。由 (6) 有

```math
\sum_{n\le X}|\widetilde\mu_Y(n)-\mu(n)|\ll X L_X^2 L_Y Y^{-1/4}.
 \tag{12}
```

这允许对任意 $|b(n)|\le1$ 使用同一上界控制带权和的替换误差。$b$ 可以依赖 $N$ 和 $n$，但不应在平均时依赖标签 $D$。例如仅替换第一端就给出

```math
\sum_{0<n<N}\mu(n)\mu(N-n)
 =\frac1Y\sum_{D\le Y}\sum_{0<n<N}g_D(n)\mu(N-n)
 +O(NL_N^2L_Y Y^{-1/4}).
```

若想同时替换两端，须处理两个权重相乘后的大小，不能由 (12) 直接认定具有相同误差。

### 4.1　固定目标的长除数和

沿用 [长除数分解](background/long-divisors.md)。令 $\Lambda$ 为 von Mangoldt 函数，对 $1\le R<N$ 定义

```math
V_R(N)=\sum_{\substack{r>R,\ m\ge1\\mr<N}}
 \mu(r)\Lambda(N-mr)\log(r/R).
```

令 $V_R(D;N)$ 将上式的 $\mu(r)$ 换成 $g_D(r)$。则对每个 $N$ 一致有

```math
\boxed{\left|V_R(N)-\frac1Y\sum_{D\le Y}V_R(D;N)\right|
 \ll N L_N^5 L_Y Y^{-1/4}.}
 \tag{13}
```

事实上每个 $r$ 可选的 $m$ 不超过 $N/r$，两项对数权的乘积不超过 $L_N^2$。对 (12) 分部求和给出
$\sum_{r<N}|\widetilde\mu_Y(r)-\mu(r)|/r\ll L_N^3L_Y Y^{-1/4}$，即得 (13)。

取 $Y=\lceil L_N^{32}\rceil$，误差为 $O(NL_N^{-3}\log L_N)=o(N)$。没有对 $N$ 或位移取平均。对奇 $r$，内层只需处理 $r\mapsto(D/r)$ 这个模数至多 $4D$ 的特征，**同时必须保留 $W_D(r)$**。偶数部分有相应的尺度变换。

若取原笔记中 $R=\lfloor\sqrt N/(\log N)^B\rfloor$ 且 $B$ 足够大，它所需的单侧上界因而可以写成

```math
\frac1Y\sum_{D\le Y} V_R(D;N)
 \ \le (1-\eta)\mathfrak S(N)N
 \tag{14}
```

对每个充分大的偶数成立，其中 $\eta>0$ 固定，$\mathfrak S(N)$ 是原笔记的素数对奇异级数。与原来的目标相比可以稍调 $\eta$。本文没有证明 (14)。

## 5　怎样把两种迹放在同一个序列上

对固定奇平方自由的 $n>1$，以 $s\ge1$ 为共同扩域次数。在每个 $p\mid n$ 上，把标签 $D$ 换为 $t\in\mathbb F_{p^s}^\times$，并把 $Du^2=\Delta(n)$ 换成 $t u^2=\Delta(n)$ 的扩域方程。记二次特征为 $\eta_{p,s}$，加性特征为 $\psi_{p,s}(v)=e^{2\pi i\operatorname{Tr}(v)/p}$。对频率向量 $\boldsymbol h=(h_p)_{p\mid n}$，定义

```math
Z_{n,\boldsymbol h}(s)=
 \prod_{p\mid n}\
 \sum_{t\in\mathbb F_{p^s}^\times}
 \eta_{p,s}(t)
 \#\{u\in\mathbb F_{p^s}^{\times}:tu^2=\Delta(n)\}
 \,\psi_{p,s}(h_pt).
 \tag{15}
```

在 $s=1$ 时，$Z_{n,\boldsymbol h}(1)$ 是整数函数 $D\mapsto\chi_D(n)W_D(n)$ 在模 $n$ 完整周期上未归一化的 Fourier 和再乘 $\varphi(n)/n$。这里用中国剩余定理逐分量标记加性特征，约定正号。

令 $c=\prod_{p\mid n,\ h_p\ne0}p$。[扩域证明](poles.zh.md)证明

```math
Z_{n,\boldsymbol h}(s)=\sum_\alpha m_\alpha\alpha^s,\qquad
 \sum_\alpha |m_\alpha|\le2^{\omega(n)},\qquad
 m_\alpha\ne0\ \Longrightarrow\ |\alpha|\le\frac n{\sqrt c}.
 \tag{16}
```

第一套表示用多素数张量行列式、实数范数和有限域迹二次型控制增长。第二套表示用首一多项式的 Euler 乘积控制重数。对同一生成函数比较极点即可结合二者。所有分量都为非零频率时，$s=1$ 得 $2^{\omega(n)}\sqrt n$ 的界。这是关于**标签 $D$** 的完全和，不能换成对 $n$ 的同样结论。

## 6　零频为何精确保留了原问题

在 (15) 中令所有 $h_p=0$。对每个 $u\ne0$，恰有一个 $t=\Delta(n)/u^2$。其二次特征为 $(-1)^s$。于是

```math
\boxed{Z_{n,\mathbf{0}}(s)=\mu(n)^s\prod_{p\mid n}(p^s-1).}
 \tag{17}
```

展开最右边的乘积，绝对值最大的底数是 $\mu(n)n$，系数为 1。这是真实的极点。除去各地单位数之后，

```math
\sum_{s\ge1}\frac{Z_{n,\mathbf{0}}(s)}{\prod_{p\mid n}(p^s-1)}z^s
 =\frac{\mu(n)z}{1-\mu(n)z}.
```

这一次，极点比较也告诉我们哪些信息仍然无法从单个纤维消除。对任意有限支撑、与 $s$ 无关的权 $b_n$，只取奇数 $s$ 后，

```math
\sum_{\substack{s\ge1\\s\ {\rm odd}}}z^s
 \sum_{\substack{n\ {\rm odd}\\ n\ {\rm squarefree}}}
 b_n\frac{Z_{n,\mathbf{0}}(s)}{\prod_{p\mid n}(p^s-1)}
 =\frac z{1-z^2}\sum_{n\ {\rm odd}} b_n\mu(n).
 \tag{18}
```

故直接对这一序列宣称两个单位圆极点的留数很小，会循环使用目标结论。

(11) 给出同一个现象的整数版本。$d=n,\ q=1$ 是唯一在每个 $p\mid n$ 都没有非平凡二次特征的项，它在完整 $D$ 周期上的平均恰好为 $\mu(n)$。其他项在短参数平均下的总误差已由 (8)–(12) 控制。若删去 $d=n$ 项后证明剩余部分很小，说明删掉的恰好是全部主要信号。

## 7　下一步值得研究的具体问题

能否在把 $D$ 求平均之前，先对同一个 $D$ 上满足 $mr+p=N$ 的不同 $r$ 建立一种独立的比较？(14) 需要的是在非负支撑权 $W_D(r)$ 与反射素数权 $\Lambda(N-mr)$ 同时存在时，控制 $g_D(r)$ 的带符号总和。固定 $D$ 后，$r$ 的所有奇素因子都必须在二次代数中不分裂。这个条件耦合了符号和支撑。

一个具体检查是把 $r$ 限在奇平方自由数中，对形如

```math
\sum_{\substack{a\le r\le b\\ (r,2D)=1}}
 \frac{2^{\omega(r)}r}{\varphi(r)}
 \mu^2(r)\,1_{\forall p\mid r,\ (D/p)=-1}
 \left(\frac D r\right)\Lambda(N-mr)
```

的和，寻找能利用不同 $r$ 之间的关系的估计。单独控制最后那个二次特征的无权和不够。也不必从一开始就对每个 $m,D$ 逐项取绝对值，(14) 允许保留总和中的抵消。

本文已得到短参数覆盖定理及其逐点替换推论。尚缺对加法变量本身的消去。这里既没有构造出整数的 Weil 上同调，也没有把整数区间实现为一个固定有限域上的几何族。没有进行数值实验、Lean 形式化或论文原创性鉴定。
