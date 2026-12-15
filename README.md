# 整数导数、Frobenius 与固定和投影

**研究问题**　如何从一族整数二次方程的解，估计有多少个不同的加数对 $(x,y)$ 满足 $x+y=N$？同一对加数可能产生许多组平方根。直接数解会系统性地高估有多个不同素因子的整数。

这是一组中文研究手稿。已推导出短参数覆盖、投影近似式与平均秩差的上界。**对每个大偶数的投影秩下界仍待证，本文没有证明二元 Goldbach 猜想。** 证明尚未形式化，未做论文优先权鉴定。

## 从这里读起

| 读者想先看什么 | 笔记与位置 |
| --- | --- |
| 最接近 Goldbach 的一步 | [整数二次方程的可解性](quadrics.zh.md)，先看式 (1)–(2)，再看第 4、5 节的重数与极点 |
| 为什么一小批二次特征就够用 | [整数导数的平方类与覆盖定理](derivative.zh.md)，第 2、3 节给出纤维和平均误差 |
| 算术张量几何与极点比较怎样配合 | [张量行列式与扩域和](poles.zh.md)，式 (2) 的行列式等号和式 (7) 的频率界 |

## 一页看懂投影公式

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

[Lichtman 的有限域论文](https://hexagonmath.org/pdf/2612.01398v1)中，短除数的极点比较和长除数的固定导数分属两个论证。[算术张量几何手稿第 2 节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518)提供了比较同一子式的整除性与实数大小的思路。上述三篇主笔记使用局部有限域和整数矩阵，不以 RH 或 ERH 为前提。
