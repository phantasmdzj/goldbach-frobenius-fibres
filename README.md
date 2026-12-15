# 整数导数、Frobenius 与固定和投影

**研究问题**　如何从一族整数二次方程的解，估计有多少个不同的加数对 $(x,y)$ 满足 $x+y=N$？同一对加数可能产生许多组平方根。直接数解会系统性地高估有多个不同素因子的整数。

这是一组中文研究手稿，包含投影公式、短参数覆盖、筛估计、极点比较和一个固定和矩阵的秩恒等式。**目前仍无法独立证明每个充分大的偶数都使该矩阵奇异。本文没有证明二元 Goldbach 猜想。** 证明尚未形式化，未做论文优先权鉴定。

## 从这里读起

| 读者想先看什么 | 笔记与位置 |
| --- | --- |
| 约化上同调怎样给出一个跨行矩阵 | [从约化零次上同调到固定和矩阵的核](cohomology.zh.md)，先读式 (1)–(2)，再看第 4 节的三角子矩阵和第 5 节的反例 |
| 多少个特征才能复现这个矩阵 | [生成局部符号所需的参数](colours.zh.md)，区分两轮的最优数量级和固定小空间的障碍 |
| 确定性构造和 RH 类比 | [固定和投影的逐组估计与持续亏损](persistence.zh.md)，先读开头的结论，再看第 4–6 节的极点和有限阶迹 |
| 单个迹估计与行间相关 | [二次特征的迹究竟看到了什么](omega.zh.md)，第 1 节的真因子计数和第 5 节的协方差界 |
| 粗筛后各组还剩多少候选 | [每组的候选数与素数对上界](sieve.zh.md)，包括两侧容斥和 Selberg 上界筛的推导 |
| 直接数平方根为什么会误判 | [整数二次方程的可解性](quadrics.zh.md)，先看式 (1)–(2)，再看第 4、5 节的重数与极点 |
| 为什么一小批二次特征就够用 | [整数导数的平方类与覆盖定理](derivative.zh.md)，第 2、3 节给出纤维和平均误差 |
| 算术张量几何与极点比较怎样配合 | [张量行列式与扩域和](poles.zh.md)，式 (2) 的行列式等号和式 (7) 的频率界 |

## 最新推导　两轮检验与精确核维数

从 $X_n=\operatorname{Spec}(\mathbb Z/n\mathbb Z)$ 出发。对 $n>1$，令 $e(n)=\dim\widetilde H^0(X_n,\mathbb F_2)=\omega(n)-1$，另设 $e(1)=0$。对偶数 $N\ge6$，取全部满足 $x+y=N$ 且两端都是大于 1 的奇平方自由数的有序对 $r=(x,y)$。定义

```math
 B_4(r,r')=4^{e(\gcd(x,x'))+e(\gcd(y,y'))}-1.
```

[主文第 4 节](cohomology.zh.md)证明，$B_4$ 的实核由全部素数对的坐标向量构成一组基。证明关键在于所有至少一端为合数的行线性无关。把 4 换成 2 时，$N=118$ 的四行已经构成反例。**精确识别核之后，仍待证明核非零。**

## 固定一批二次特征

令 $L=\log(2N)$。先粗筛掉含不超过 $Z=\exp(O((\log L)^2))$ 的素因子的加数，至多损失 $2Z$ 个有序素数对。再按两端的二次特征把候选对分到 $K^2$ 组，其中 $K=2^k$、$\lceil4\log_2 L\rceil\le k\le\lceil5\log_2 L\rceil$。每组只需在每端检验至多 $k$ 条二次同余，标签至多 $4L^4$。

对每一组，记 $R$ 为候选数，$B$ 为满足这组同余的不同加数对数，$P$ 为候选中的素数对数。[逐组推导](persistence.zh.md)给出

```math
 0\le B-P\ll\frac{N}{K^2 L^3}.
```

同一篇的第 4、5 节把 $B$ 写成算子 $A$ 在特征值 1 上的重数。只用前 $O(\sqrt{\log\log N})$ 阶迹就能以同样的绝对精度逼近 $P$。第 6 节对照 RH 手稿，说明反例如何导致持续亏损，以及为什么仍需要一个独立的算术下界。**目前能证明 $R$ 足够大，仍不能推出 $B$ 足够大。**

### 再往前一步

[后续推导](omega.zh.md)表明，除去 $O(NL/K^3)$ 个例外行，$A$ 的对角元等于 $2^{2-\omega(x)-\omega(y)}$，其中 $\omega$ 数不同素因子。依此对各层作上界筛，写 $W=\log L$、$M=\mathfrak S(N)N/(K^2L^2)$，得到

```math
 0\le\operatorname{tr}(A^{\lceil2\log_2 W\rceil})-P\ll M/W .
```

这只用一个迹，误差为参考尺度的 $O(1/\log\log N)$。若让不同的行共用同一次检验，对应的协方差矩阵算子范数只有 $O(M/L)$。剩下的问题可以具体写成共用检验的 Gram 矩阵最大特征值下界。现有估计仍允许这个特征值很小。

## 早期推导　独立标签的平均公式

令 $r_{\mathbb P}(N)$ 计有序素数对。取 $L=\log(2N)$、$k=\lceil3\log_2 L\rceil$、$K=2^k$、$Y=\lceil L^{48}\rceil$。从 $1,\ldots,Y$ 独立均匀选取两列标签 $\mathbf D,\mathbf E$，每列 $k$ 个。

对奇数 $x,y>1$ 且 $x+y=N$，只问下面的同余是否同时有单位解，

```math
u_i^2\equiv D_i\pmod{x},\qquad v_i^2\equiv E_i\pmod{y},
\qquad 1\le i\le k.
```

记 $B_N$ 为可解的不同有序加数对数。对每个充分大的偶数，手稿得到

```math
r_{\mathbb P}(N)=K^2\,\mathbb E_{\mathbf D,\mathbf E} B_N
+O\!\left(\frac{N}{\log^3 N}\right).
```

这里始终固定 $N$，取平均的是辅助标签。误差小于预测主项的量级，却远大于单个表示。

**为什么要投影？** 记 $\omega(n)$ 为不同素因子的个数。可解时，选取标准剩余类代表得到的平方根组数为 $K^{\omega(x)+\omega(y)}$。若两端都是素数，就有 $K^2$ 组。若一端换成两个不同素数的乘积，就有 $K^3$ 组。对固定的一行，投影只记 1。

**还缺哪一步？** 要从这里得到 $r_{\mathbb P}(N)\gg N/\log^2 N$，仍需独立证明 $\mathbb E B_N\gg N/(K^2\log^2 N)$。对辅助参数的平方根消去没有给出这个下界。

## 背景与早期路线

* [长除数分解](background/long-divisors.md)给出 von Mangoldt 固定和的单侧目标。
* [费马商、进位与矩阵秩](background/fermat-carry.md)给出模素数平方的局部模型及完全乘性反例。
* [结式引理](background/resultant.md)说明如何把多素数的反交换条件转成实数迹界。
* [反交换算子的构造与限制](background/dyadic-operators.zh.md)给出一个正面构造和两个尺度间的障碍。
* [只用有限个奇次系数](background/finite-traces.zh.md)弱化完整谱配对条件，并说明已有的 2 进整除性为何不足。

## 文献与适用范围

[Lichtman 的有限域论文](https://hexagonmath.org/pdf/2612.01398v1)中，短除数的极点比较和长除数的固定导数分属两个论证。[算术张量几何手稿第 2 节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518)提供了比较同一子式的整除性与实数大小的思路。[Dedekind ζ 函数 ERH 手稿](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L291-L349)中有关持续盈余与消失阶的论述启发了逐组估计。这些笔记均不以 RH 或 ERH 为前提。
