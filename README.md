# 整数导数、Frobenius 与固定和投影

**研究问题**　如何从一族整数二次方程的解，估计有多少个不同的加数对 $(x,y)$ 满足 $x+y=N$？同一对加数可能产生许多组平方根。直接数解会系统性地高估有多个不同素因子的整数。

这是一组中文研究手稿，包含投影公式、短参数覆盖、筛估计、极点比较和一个固定和矩阵的秩恒等式。**目前仍无法独立证明每个充分大的偶数都使该矩阵奇异。本文没有证明二元 Goldbach 猜想。** 证明尚未形式化，未做论文优先权鉴定。

## 从这里读起

| 读者想先看什么 | 笔记与位置 |
| --- | --- |
| 怎样用几个坐标控制整张表 | [张量乘法与投影判据](projection-rule.zh.md)、[逐点七点界](affine-boxes.zh.md)、[均方转移](mean-boxes.zh.md)及[重合的反射](reflection-test.zh.md) |
| 固定统计与移动平移能相差多远 | [公共中心与任意比特序列](common-centres.zh.md)、[完全乘性符号](moving-signs.zh.md)及[拼接证明](moving-construction.zh.md) |
| 哪个小配置能检验整族移动相关 | [两素数标签模型的四点判据](affine-rectangle.zh.md)，第 3 节给出定量转移，第 5 节比较两个例子 |
| 新的谱高度不等式能读到什么 | [原稿与局部读数](spectral.zh.md)、[联合编码](joint-frequencies.zh.md)、[频率代价](frequency-cost.zh.md)与[零点和](spectral-gap.zh.md) |
| 合作研究的主文 | [从 Liouville 符号到素数对的筛选误差](degree-observations.zh.md)，第 1 节给出误差，第 3、4 节讨论代数与四项关系 |
| 哪些观测可以识别最低次数 | [辨识门槛与替代模型](degree-switch.zh.md)，第 4 节区分单端替换数量与双端通过数量 |
| 怎样使连续的高次层出现 | [固定和矩形的独立推导](degree-grid.zh.md)及[控制剩余次数的筛引理](grid-sieve.zh.md) |
| 还缺哪一条算术信息 | [算术信息究竟从哪里进入](arithmetic-input.zh.md)，第 2 节的两个理想和第 4 节的整数余核 |
| 局部秩如何与实数高度比较 | [大素数模数上的反射](height.zh.md)，式 (C) 的带符号平方和与第 5 节的循环性核对 |
| 局部均匀性为什么还不够 | [局部统计与筛后质量](marginals.zh.md)，两个具有相同边缘分布的非负测度 |
| 约化上同调怎样给出一个跨行矩阵 | [从约化零次上同调到固定和矩阵的核](cohomology.zh.md)，先读式 (1)–(2)，再看第 4 节的三角子矩阵和第 5 节的反例 |
| 多少个特征才能复现这个矩阵 | [生成局部符号所需的参数](colours.zh.md)，区分两轮的最优数量级和固定小空间的障碍 |
| 确定性构造和 RH 类比 | [固定和投影的逐组估计与持续亏损](persistence.zh.md)，先读开头的结论，再看第 4–6 节的极点和有限阶迹 |
| 单个迹估计与行间相关 | [二次特征的迹究竟看到了什么](omega.zh.md)，第 1 节的真因子计数和第 5 节的协方差界 |
| 粗筛后各组还剩多少候选 | [每组的候选数与素数对上界](sieve.zh.md)，包括两侧容斥和 Selberg 上界筛的推导 |
| 直接数平方根为什么会误判 | [整数二次方程的可解性](quadrics.zh.md)，先看式 (1)–(2)，再看第 4、5 节的重数与极点 |
| 为什么一小批二次特征就够用 | [整数导数的平方类与覆盖定理](derivative.zh.md)，第 2、3 节给出纤维和平均误差 |
| 算术张量几何与极点比较怎样配合 | [张量行列式与扩域和](poles.zh.md)，式 (2) 的行列式等号和式 (7) 的频率界 |

## 从四点检验到多点平移

把每个仿射式 $a n+b$ 写成一行，按不同素数记录 $b/a$ 的剩余类，假设斜率可逆。**若选定的两列能把某一行单独挑出来，便可以用这两列方向的四点检验控制整个相关。** 这是[投影判据](projection-rule.zh.md)在两个坐标上的形式。该篇也给出逆向构造，说明仅凭哪些检验能作统一保证。

* [整数上的逐点转移](affine-boxes.zh.md)需要选中坐标上的乘性标签表示。所有坐标对的四点检验都小时，任意至多七个互异归一化位置的相关都小。三个素数处的八点立方体给出了精确的门槛。
* [任意有界权的均方转移](mean-boxes.zh.md)把条件换成四点相关对步长的均方，控制同一重合模式下例外位置的比例。
* [重合的反射](reflection-test.zh.md)给出固定和中心特殊时的额外检验。即使全部奇异值相同，特殊中心的反射相关仍可在 $[-1,1]$ 内任意指定极限。

[选列工具](checks/affine_transfer.py)使用 Python 3.10 或更高版本。下面分别检查七个位置、补回第八个位置、两行完全重合的反射。程序只判断坐标关系，权函数条件和检验值仍需独立估计。

```sh
python checks/affine_transfer.py --primes 5 7 11 --shifts 0 77 55 35 132 112 90
python checks/affine_transfer.py --primes 5 7 11 --shifts 0 77 55 35 132 112 90 167
python checks/affine_transfer.py --primes 5 7 11 --form 1 0 --form -1 385
python checks/box_checks.py
```

[有限核验](checks/box_checks.py)枚举二至四列的所有非空二进制行集，并检查若干盒平均、反射和差分恒等式。一般性与渐近结论的依据是文中的证明。

## 移动平移、反射与多点配置

如果知道一个集合在每组固定平移下的全部有限阶统计，能否判断它在移动中心上的表示数？[公共中心构造](common-centres.zh.md)给出一个反例族。预先选好一列稀疏偶数 $N_j$，然后任给一串比特 $b_j$，都能找到一个奇数集合 $A$，使

```math
 \liminf_{j\to\infty}
 \frac{\#\{x+y=N_j:x,y\in A\}}{N_j}
 =\operatorname{dens}(A)\liminf_{j\to\infty} b_j .
```

零比特处精确没有表示。一比特处渐近达到单端密度上限。所有集合都由完全乘性函数的负值集给出。这些函数在同一批素数上取零，各集合的固定非比例仿射统计也相同。[单个符号函数](moving-signs.zh.md)与[逐阶段的拼接证明](moving-construction.zh.md)解释为何能在所有截断位置保持固定相关消去。构造是存在性的，未覆盖所有偶数，也没有给出素数对的新下界。

正面方向的[四点判据](affine-rectangle.zh.md)在两素数标签模型中证明，只要一个随模数移动的四点平均趋于零，就能一致控制任意固定阶、归一化位置互异的移动仿射相关。判据用到的标签结构是独立假设。另附[有限恒等式核验程序](checks/affine_rectangle.py)，可用 Python 3.10 及以上版本运行。

## 把带符号的反射项放进谱高度公式

对偶数 $N$，记 $L=\log N$，取每个满足 $N/L^6<\ell\le N/2-3$ 的素数 $\ell$。令 $v_\ell(a)$ 为小于 $N$ 的奇素数落在模 $\ell$ 的类 $a$ 中的比例减去 $1/\ell$。我们要控制的量为

```math
 \mathcal A_N=-\sum_\ell(\log\ell)\sum_{a\bmod\ell}
                    v_\ell(a)v_\ell(N-a).
```

[原文核对](spectral.zh.md)解释一阶提升怎样记录素因子重数，以及矩阵比较为何遗漏零对角元。[联合构造](joint-frequencies.zh.md)用同一组频率、两条坐标线和整数阶数，精确地把 $\mathcal A_N$ 写成所有有限处贡献之和乘一个已知正因子。固定和 $N$ 由标记中的反射 $a\mapsto N-a$ 引入。

[代价估计](frequency-cost.zh.md)表明，为单独分离这些素数而选择的窄频段使直接上界达到 $(\log N)^{3/2}$ 量级，尚达不到所需的常数尺度。[零点和与进位函数](spectral-gap.zh.md)给出两项必须同时控制的误差。这里引用的是 OpenAI [12 月 14 日预印本](https://github.com/openai/math/pull/9)中的谱高度不等式，适用范围与形式化状态见[核对稿](spectral.zh.md)。

## 合作研究　次数观测与临界筛选

**代数结构来自同行合作。** 同行提出二元次数生成函数、四项关系、矩形构造、辨识门槛和整除观测代数。这里给出独立证明、参数核对与进一步的误差估计。详细分工见[合作主文](degree-observations.zh.md)。

令 $L=\log N$、$B=N^{1/3}e^{-\sqrt L}$，$\lambda(n)=(-1)^{\Omega(n)}$。对每个充分大的偶数，

```math
 r_{\mathbb P}(N)
 =\#\{x+y=N:\ x,y>1,\ P^-(xy)>B,\ \lambda(x)=\lambda(y)=-1\}
 +O\left(\mathfrak S(N)N/L^3\right).
```

这条公式控制了双端检验中混入的合数对。仍需给出通过检验的行数下界。[矩形构造](degree-grid.zh.md)能迫使任意指定长度的一段高次层出现，但该构造给出的加数含有预先指定的固定因子，无法直接抵达素数对所在的最低层。

## 乘法理想与加法方程

在所有奇平方自由加数上，乘法理想删去含两个不同素因子的坐标，加法理想要求 $x+y=N$。两个条件的共同商空间维数等于有序素数对数。先处理乘法条件后，可以在剩下的整数格上研究对角算子 $(p+q-N)/2$。

[主文式 (7)](arithmetic-input.zh.md)把局部整除贡献与截断实数高度之差精确写成素数对数乘一个已知因子。[配套证明](height.zh.md)把还缺的估计写成大素数模数下、关于 $a\mapsto N-a$ 的反对称与对称平方和之差。这个差仍包含目标素数对。**独立的单侧估计尚未获得。**

## 两轮检验与精确核维数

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
