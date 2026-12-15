# 新的算术张量比较能否检验固定和

[研究首页](README.md) · [同时表示所有反射项](joint-frequencies.zh.md) · [频率代价](frequency-cost.zh.md) · [谱侧的差额](spectral-gap.zh.md)

本文核对 OpenAI 数学仓库 [PR #9](https://github.com/openai/math/pull/9) 合入时的[固定版本](https://github.com/openai/math/tree/d8a83e95f2784780115951f4e26343f0de305676)。下文区分原稿陈述、对已有整数算子的计算、依赖原稿定理的推论。没有重跑 Lean、Comparator 或论文中的数值搜索，也没有逐行复核全部证明。

## 1　四篇稿件各自给出了什么

| 原稿 | 与这里有关的精确范围 |
| --- | --- |
| [Beal 猜想与三阶素数](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L98-L121) | [Lean 入口](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/OAI/NumberTheory/Beal/Main.lean#L30-L44)陈述了三个指数均至少为 3 时存在公共素因子。[形式化范围说明](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md#L10-L15)明确区分了 Lean 与论文的证明，也说明其他三篇的主结果未包括在这份形式化中。 |
| [强数等差数列](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L233-L274) | 对整数 $n>d>0$，若 $n-d,n,n+d$ 的每个素因子重数都至少为 2，则原稿给出 $d\ge3$ 且 $d>n^{1-3/\sqrt{10}}/52$。还给出只出现一次的素因子之积的下界。 |
| [同时的阿代尔比较，定理 1.3](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L239) | 同一个几何泛函 $H$，每个素数各一套概率律，适用于所有非零整张量及所有正尺度。它控制各处非负损失的期望之和。 |
| [射影直线上的绝对谱高度](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L792-L859) | 同一列输入在不同 Frobenius 位置被读取。扣去标量接触量的一半后，局部贡献 $G_v$ 可以有任一符号。无穷处还要计入两个显式二次型。 |

第三篇的共同概率律使不同对象可以在相同的局部选择下比较。两个总损失各有上界时，不能直接相减得到损失之差的同向上界。第四篇给出了直接产生符号的具体办法。下面先检查两条最直接的移植。

## 2　把我们的对角算子代入张量比较

沿用[算术输入主文](arithmetic-input.zh.md)中的奇素数集 $\mathcal P$、$m=|\mathcal P|$ 和

```math
 F_N=\operatorname{diag}_{x,y\in\mathcal P}(b_{xy}),\qquad
 b_{xy}=(x+y-N)/2,\qquad q=m^2-r_{\mathbb P}(N)>0 .
```

这里 $r_{\mathbb P}(N)$ 数有序素数对，$q$ 是有理秩。原稿[矩阵特例](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L93-L111)只对非零 Smith 因子取平均。局部化到 $\mathbb Z_\ell$ 后，可把非零对角元的赋值排序、用单位消掉单位部分。这就是局部 Smith 赋值表。因此矩阵左端为

```math
 \mathcal D(s)=-\sum_\ell\log\mathbb E_{b\ne0} e^{-s X_\ell(b)},
 \qquad X_\ell(b)=\operatorname{ord}_\ell(b)\log\ell ,
 \qquad s>0.
```

平均对所有非零位置等权计算，重复值保留重数。只涉及有限多个素数。以 $\mathbb E_{s,\ell}$ 表示再按 $e^{-sX_\ell}$ 加权并归一化后的平均，则

```math
 \begin{aligned}
 \mathcal D'(0+)
 &=\frac{H_N}{q}
 =\frac1q\sum_{\ell^a\le Y}(\log\ell)
       \bigl(R_{\ell^a}-r_{\mathbb P}(N)\bigr),\\
 \mathcal D''(s)
 &=-\sum_\ell\operatorname{Var}_{s,\ell}(X_\ell)\le0.
 \end{aligned}
```

这里 $Y=N/2-3$，$H_N=\sum_{x,y}\log\max(1,|b_{xy}|)$，$R_{\ell^a}$ 计被 $\ell^a$ 整除的位置，含零元。由凹性及几何平均不超过均方根，

```math
 \boxed{\mathcal D(s)\le sH_N/q
 \le s\bigl(\log\|F_N\|_{\mathrm F}-\tfrac12\log q\bigr).}
```

即使假设 $r_{\mathbb P}(N)=0$，这个更强的界也自动成立。对角线上添任意多个零，$\mathcal D$ 和 Frobenius 范数都不变。相比之下，[原来的截断恒等式 (7)](arithmetic-input.zh.md)恰靠每个零元在每一层都被计入。**直接应用矩阵特例无法从矛盾推出有零元。** 这一计算没有涉及高阶张量的其他放置方式。

## 3　一阶提升在粗筛后的确切读数

第四篇[引言的定义和非分歧公式](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L284-L332)在 $A_{\mathrm{inf}}[1/p]/(\xi^2)$ 里比较代数提升与乘性提升，

```math
 \partial t=\theta\bigl((\widetilde t-\langle t\rangle)/\xi\bigr),
 \qquad \xi=p-\langle p\rangle .
```

截断后的 $d_p=\min(c_p,\nu_p(\partial t))$ 与选择无关，$\nu_p(p)=\log p$。这与通常的加性导子有区别。例如按这个规范 $\partial p=1$，而 $\partial 1=0$。以下只在有理整数上算局部量。引言中的两层全局定理要求点非有理，不能直接把整数代进去。

设 $t=n>1$，$e=\operatorname{ord}_p(n)$，则 $c_p=e\log p$。若 $e>0$，写 $n=p^e u$，可取相容提升使 $\partial n=e p^{e-1}u+p^e\partial u$。因此

```math
 d_p/\log p=
 \begin{cases}
 0 & e=0,\\
 e-1 & e>0,\ p\nmid e,\\
 e & e>0,\ p\mid e.
 \end{cases}
```

若 $n<N$ 且其每个素因子均大于 $B>\log_2 N$，则各非零 $e$ 都小于 $p$，从而

```math
 \boxed{\sum_p \frac{c_p-d_p}{\log p}=\omega(n),
 \qquad \sum_p \frac{d_p}{\log p}=\Omega(n)-\omega(n).}
```

第一项减一就是[约化零次上同调的维数](cohomology.zh.md)。两项相加后取 $(-1)$ 的相应次幂，恢复[合作研究](degree-observations.zh.md)中的 Liouville 符号。这里**逐处除以 $\log p$** 很重要。若保留原来的对数权，$\sum c_p=\log n$，而 $\sum(c_p-d_p)$ 是不同素因子之积的对数。

对每个一重素因子，$c_p=\log p$、$d_p=0$。故[孤立位置的二阶读数](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L362-L376) $\min(x,d_p,2c_p-x)$ 没有正收益。一阶读数 $\min(x/2,c_p-x/2)$ 在 $0<x<2c_p$ 仍为正。素数和平方自由合数在各自的每一处一重因子上都遵循同一个规则。要区分二者，需要把不同素数处的出现次数合起来。

第二篇用[十二次覆盖](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L426-L434) $z^6-z^{-6}=2ix$、$\eta^2=1-x^2$，其中 $x=n/d$。覆盖在 $\pm1$ 分歧。原稿以 $d=1$ 为例，[一重因子会使一阶系数的普通 $p$ 进赋值降至 $-1/2$](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L491-L505)，这里 $p>3$。这说明换点可以改变重数成本。但就算知道 $n-d$ 和 $n+d$ 都有一重素因子，仍允许每一端含许多不同素因子。

## 4　直接读出加法关系的两个位置

**有限处。** 用第四篇的[双频率例子](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1068-L1095)，在 $I\subset[1,p)$ 与 $pI$ 放置一阶有理标记 $[1:x]$ 和 $[1:N-y]$。沿用原例在 $p$ 处的零权重。对两行同时作整可逆列变换，第一行变为 $[1:0]$，第二行变为 $[1:N-y-x]$，局部输入格不变。于是

```math
 G_p=\frac{R(I)\log p}{2p}
 \bigl(2\mathbf1_{p\mid x+y-N}-1\bigr).
```

这是单个素数处的计算。直接用正号计数，谱高度给的是通过数的上界。为得到缺少的反射差的上界，需要翻转符号并减掉均匀基准。[联合构造](joint-frequencies.zh.md)同时完成这两件事，并把标记高度降到零。

**无穷处。** 也可选 $E=\mathbb Q(i)$，令 $P_x=[1:i(2x-N)]$，其中 $x$ 取 $\mathcal P$。则 $\overline{P_x}=P_{N-x}$。各处旗标权重为零，倒频率区间选 $[T+x,T+x+b]$，$T>N$、$0<b<1$，阶数均为一。每条共轭轨道上分摊质量后单线质量至多为 $b$，总质量为 $mb$，故 $m\ge2$ 时稳定。

由[原文的反射核](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L814-L842)，$\eta=-1$ 当且仅当 $x+y=N$。若 $D_+$ 表示把所有符号改成正号后的值，则精确有

```math
 D_P=D_+-\frac{r_{\mathbb P}(N)}2
        \int_0^b\int_0^b\frac{ds\,dt}{2T+N+s+t}.
```

这里包括 $x=y=N/2$ 可能贡献的一项。真实表示越多，右端的 $D_P$ 越小。若其他项有独立估计，按此方向解出的是表示数上界。单靠共轭标记无法推出存在性。下文因此优先研究[有限处的联合编码](joint-frequencies.zh.md)及其[剩余代价](spectral-gap.zh.md)。
