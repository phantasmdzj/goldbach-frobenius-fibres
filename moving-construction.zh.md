# 在完全乘性符号中拼接指定的二次特征

[研究首页](README.md) · [定理与移动配置](moving-signs.zh.md) · [四点判据](affine-rectangle.zh.md)

本文证明[主文](moving-signs.zh.md)所需的存在性引理。构造中最需要检查的是两次选取的模数之间。仅在所选模数尺度证明固定相关很小，不能推出所有截断位置的极限。

## 1　目标与概率空间

设 $f:\mathbb N\to\{-1,1\}$ 完全乘性。给定有限个素数上的符号后，把其余素数上的符号独立等概率选取。称这个条件概率律为 $\mathbb P_0$，并把已指定的素数扩充到某个初段 $p\le B_0$，记其符号为 $\epsilon_p$。取 $B_0\ge2$。

测试由一个固定多项式给出

```math
 F(n)=\prod_{i=1}^k(a_i n+b_i),\qquad
 k\ge1,\quad a_i\in\mathbb N_{>0},\quad b_i\in\mathbb Z,\quad
 a_i b_j-a_j b_i\ne0\ \ (i\ne j).
```

只取所有因子均为正的 $n$，定义

```math
 A_X(f,F)=X^{-1}\sum_{1\le n\le X} f(F(n)).
```

分母始终取 $X$，省略的有限项等价于在这些位置填零。只考虑正整数 $X$ 即可。

**引理。** 可取一个固定的 $f$ 延续已指定符号，使每个上述测试满足 $A_X(f,F)\to0$。同时，对任意预先指定的符号序列 $\delta_j$，可取不同奇素数对 $r_j,s_j$，令 $q_j=r_js_j$，满足

```math
 \begin{gathered}
 \min(r_j,s_j)\longrightarrow\infty,\qquad
 \chi_{q_j}(-1)=\delta_j,\qquad
 \chi_{q_j}(n)=\left(\frac n{r_j}\right)\left(\frac n{s_j}\right),\\
 f(n)=\chi_{q_j}(n)
 \quad(1\le n\le q_j^{j+1},\ (n,q_j)=1).
 \end{gathered}
 \tag{7}
```

允许每一步要求 $q_j$ 超过一个依赖已选数据的有限下界。不要求在 $q_j$ 的两个素因子上拟合零值。

## 2　一个平方类计数

设 $D$ 是所有 $|a_1 b_i-a_i b_1|$（$i>1$）之积，空积为 1。固定 $m\le X$。若每个 $p>B$ 在 $F(n)F(m)$ 中的重数均为偶数，则

```math
 a_1n+b_1=u v w^2,\qquad
 u\mid |D F(m)|,\quad
 v\text{ 的素因子都不超过 }B .
 \tag{8}
```

事实上，第一因子中奇重数的素数若大于 $B$，则它要么整除 $F(m)$，要么整除同一 $n$ 下的另一因子。后一种情形使它整除相应行列式。把第一因子平方自由核中的这些大素数都放进 $u$，小素数放进 $v$ 即得。

固定 $B=B_0$，取 $v$ 平方自由，则 $v$ 只有常数种选择。每个 $u,v$ 至多允许 $O_F(\sqrt X)$ 个 $w$，且每个三元组至多给一个 $n$。用标准的 $\tau(t)\ll_\varepsilon t^\varepsilon$，每个 $m$ 的可能 $n$ 至多为 $O_{F,B_0}(X^{3/4})$。这里 $F(m)\ll_F X^k$，可取 $\varepsilon=1/(4k)$。除数界也可直接将 $\tau(t)=\prod_{p^e\parallel t}(e+1)$ 中满足 $p^\varepsilon\ge2$ 的因子用 $p^{e\varepsilon}$ 控制，其余有限个素数各付一个常数。

在 $\mathbb P_0$ 下展开平方，若某个新素数总重数为奇数，期望为零。因此

```math
 \mathbb E_0 |A_X(f,F)|^2\ll_{F,B_0} X^{-1/4}.
 \tag{9}
```

下文反复使用同一个从单点到所有截断的步骤。对任意固定 $\epsilon>0$，在 $X\ge T$ 上用比例 $1+\theta$ 的几何网格并取整数部分，取 $0<\theta<\epsilon/16$，端点可以补入。对 $X'\ge X$，平均之差至多 $2(X'-X)/X'$。故当 $T$ 足够大时，超过 $\epsilon$ 的情形必使某个网格平均超过 $\epsilon/2$。网格上用二阶矩和并集界，(9) 给出

```math
 \mathbb P_0\{\sup_{X\ge T}|A_X(f,F)|>\epsilon\}
 \longrightarrow0\qquad(T\to\infty).
 \tag{10}
```

## 3　一次延拓怎样取样

固定有限个测试，最大次数为 $K$，固定本次要求的符号 $\delta$ 和整数 $j\ge1$。在本节到第 7 节，以上数据及旧素数初段均固定，让整数 $Y\to\infty$。取

```math
 a=10(K+1),\quad Z=Y^a,\qquad
 B=\left\lceil(5Y^{a+1})^{j+1}\right\rceil .
```

独立均匀选素数 $r\in[Y,2Y]$ 和 $s\in[Z,2Z]$，各自在一个固定可逆剩余类中。设 $M=8\prod_{2<p\le B_0}p$，用模 $M$ 的剩余类保证

```math
 r\equiv1\bmod 8,\qquad
 (p/r)=1,\quad(p/s)=\epsilon_p\quad(p\le B_0),\qquad
 (-1/s)=\delta .
 \tag{11}
```

这里括号表示 Legendre 符号。先令 $r\equiv1\bmod M$。对 $s$，模 8 的四个奇剩余类实现 $((-1/s),(2/s))$ 的全部四种组合，再由二次互反律为每个旧奇素数选取一个可逆类，最后用中国剩余定理。每个候选集的大小分别为 $\asymp_M Y/\log Y$ 和 $\asymp_M Z/\log Z$。

令 $q=rs$。对 $p\le B$ 且 $p\notin\{r,s\}$ 取 $f(p)=\chi_q(p)$，在 $r,s$ 上取 1。对 $p>B$ 重新独立等概率选符号。这给出概率律 $\mathbb P_Y$。旧符号逐点保留。由于 $q\le4Y^{a+1}$，新初段保证 (7) 的本次要求。

**有限个坐标上的收敛。** 对每一组固定的新素数，条件于 $r$，在 $s$ 的剩余类之外加上这组素数的各个模条件。每个素数处两类符号各占一半。由固定模数的算术级数素数定理及二次互反律，$s$ 给出的符号向量趋于独立均匀。乘以 $r$ 给定的向量不改变这个极限。因此 $\mathbb P_Y$ 在任意有限个素数上趋于 $\mathbb P_0$。

还要证明对每个本次测试和固定 $\epsilon>0$ 有

```math
 \boxed{
 \lim_{T\to\infty}\limsup_{Y\to\infty}
 \mathbb P_Y\{\sup_{X\ge T}|A_X(f,F)|>\epsilon\}=0 .
 }
 \tag{12}
```

若只检查有限个素数的分布，无法保证 (12)。下面把所有 $X$ 分为三个范围。隐含常数可依赖本次固定数据。

## 4　短范围，用大素数 $s$ 平均

先取 $X\le Y^3$。各个线性因子的大小均小于 $B$。与 $q$ 不互素的位置比例为 $O_F(1/Y+1/X)$，因为每个因子在每个新素数处至多有一个根。因此可以用 $\chi_r(F(n))\chi_s(F(n))$ 替代 $f(F(n))$，误差可在整个 $T\le X\le Y^3$ 上一致控制。以下二阶矩指这个替代后的平均，固定 $r$。

令 $V=F(n)F(m)>0$。当 $X\le(\log Z)^{12}$ 时，$8MV$ 至多是 $\log Z$ 的固定次幂乘固定常数。在 $s$ 的指定类中，若有一个 $p>B_0$ 在 $V$ 中出现奇数次，则 $(V/s)$ 在模 $8MV$ 的相容可逆类上均值为零。固定 $s\bmod 8$ 后，该素数处留下一个非平凡二次特征。由 [Siegel–Walfisz 定理，推论 19](https://personal.science.psu.edu/rcv4/568s20/568chapter11.pdf#page=38)，

```math
 \big|\mathbb E_s (V/s)\big|\ll (\log Z)^{-4}.
```

从逐剩余类的误差到上式，只需对至多 $(\log Z)^{O_K(1)}$ 个类求和，再除以候选素数个数。指数型误差足够。其余的 $n,m$ 用 (8) 的固定 $B_0$ 计数。故二阶矩为 $O(X^{-1/4}+(\log Z)^{-4})$。

在 $(\log Z)^{12}<X\le Y^3$，将非负的平方和从候选素数 $s$ 放宽到 $[Z,2Z]$ 内所有奇整数 $t$，把 $(F(n)/s)$ 换成 Jacobi 符号 $(F(n)/t)$。展开平方后，若 $V$ 不是完全平方，则 $(V/t)$ 在奇数上有周期 $8V$，整周期之和为零。若奇重数只来自 2，则使用模 8 的非平凡特征。若有奇素数出现奇数次，则固定模 8 的类后在那个奇素数处求和。其余不互素位置给零。未满周期的余项为 $O(V)=O_F(X^{2k})$。完全平方的对数仍由 (8) 控制。除以候选素数数目及 $X^2$，二阶矩至多为

```math
 O\left((\log Z)(X^{-1/4}+X^{2k}/Z)\right).
```

在第 2 节的几何网格上，第一个范围的二阶矩之和为 $O_\epsilon(T^{-1/4})+o(1)$，第二个范围的和为

```math
 O_\epsilon\big((\log Z)^{-2}
       +(\log Z) Y^{6k}/Z\big)=o(1).
```

这里 $a>6K$。替代误差在 $Y,T$ 充分大时小于 $\epsilon/4$，不必对每个网格点重复支付。

## 5　中间范围，用小素数 $r$ 做近似正交

令 $Y^3\le X\le\exp(Y^{1/3})$。现在测试值可能含有超出新初段的素因子。取独立的完全乘性随机符号 $g$，令 $g(p)=1$ 对所有 $p\le B$，其余独立等概率。对 $p>B$ 可以写

```math
 f(p)=\chi_r(p)\chi_s(p)g(p).
```

这不改变 $\mathbb P_Y$，因为乘以固定符号保持独立均匀。条件于 $s,g$，除去 $r,s$ 整除 $F(n)$ 的位置，求和项成为

```math
 w(n)\chi_r(F(n)),\qquad w(n)=\chi_s(F(n))g(F(n)).
```

关键是 $B$ 在选择 $r$ 前已经固定。权 $w$ 与 $r$ 无关，模至多 1。例外比例仍为 $O_F(1/Y+1/X)$。

用 $X^{-1}\sum_{n\le X}$ 作内积，在省略的位置填零。对每个候选 $r$ 令 $v_r(n)=\chi_r(F(n))$，按相同规则填零。不同 $r,r'$ 满足

```math
 |\langle v_r,v_{r'}\rangle|
 \ll_F \frac1Y+\frac{Y^2}{X}.
```

对于足够大的素数，$F$ 模该素数有 $k$ 个不同的简单根。故 [Weil 界](https://math.ucr.edu/~mcc/paper/Char060113.pdf#page=6)给出单个完整周期的平均为 $O_F(r^{-1/2})$。模 $rr'$ 的完整平均按中国剩余定理分解为两者之积。末尾不足一个周期及开头有限个省略项产生上述余项。

记候选数为 $J\asymp_M Y/\log Y$。Gram 矩阵的算子范数不超过绝对行和的最大值。作用在 $w$ 上并除以 $J$，有

```math
 \mathbb E_r|\langle w,v_r\rangle|^2
 \le \frac{\|w\|_2^2}{J}
       \max_r\sum_{r'}|\langle v_r,v_{r'}\rangle|
 \ll_F \frac1J+\frac1Y+\frac{Y^2}X .
```

这个界对 $s,g$ 一致。网格点只有 $O_\epsilon(Y^{1/3})$ 个，所以总二阶矩是 $O_\epsilon(Y^{1/3}(\log Y)/Y)=o(1)$。

## 6　长范围，让新初段以外的随机符号接手

令 $X\ge\exp(Y^{1/3})$。条件于已确定的整个初段 $p\le B$。展开二阶矩后，只需处理 (8) 中所有 $p>B$ 的总重数均为偶数的对。现在 $B$ 也在增长，不能再把 $2^{\pi(B)}$ 当成固定常数。

取固定 $C$ 使本次 $B\le Y^C$，选 $0<\beta<\min(1/4,1/(4C))$。固定 $m$，用 $u v w^2\ll_F X$，把满足 (8) 的三元组总数上界为

```math
 \begin{aligned}
 &O_F\left(X^{1-\beta}
 \sum_{u\mid |D F(m)|} u^{-1+\beta}
 \sum_{P^+(v)\le B} v^{-1+\beta}
 \sum_{w\ge1}w^{-2+2\beta}\right)\\
 &\hspace{15mm}\ll X^{1-\beta}\,
      \tau(|D F(m)|)\,\exp(O_\beta(B^\beta)).
 \end{aligned}
```

这里 $P^+(v)$ 为最大素因子，允许 $v=1$。第二个和是有限 Euler 乘积，取对数后用 $\sum_{n\le B} n^{-1+\beta}\ll_\beta B^\beta$ 即可。因 $B^\beta\le Y^{1/4}=o(\log X)$，指数因子至多 $X^{\beta/4}$。除数函数也至多 $O_F(X^{\beta/4})$。于是二阶矩为 $O_F(X^{-\beta/2})$，在此范围的无限几何网格上求和趋于零。此处 $\beta$ 可以随阶段变化，每次取极限时阶段固定。

三段合并证明了 (12)。

## 7　从有限阶段得到一个函数

枚举所有允许的测试 $F_1,F_2,\ldots$。保持如下归纳条件。在当前固定的素数初段之后独立随机延拓，已有的有限组要求同时成立的概率严格为正。每一条要求的形式是

```math
 |A_X(f,F_i)|\le1/h\quad\text{对每个整数 }X\ge T_{i,h}.
```

初始没有要求。第 $j$ 步对 $i\le j$ 加上精度 $1/j$ 的要求。由 (10) 可选足够大的新门槛，使加入这些要求后，在旧初段下的概率仍为某个 $\alpha>0$。旧门槛一律不动。

令 $E$ 为现在这组有限要求的事件，$E_{\le T}$ 只检查 $X\le T$。先由 (12) 及有限并集界，选定 $T$ 使 $\limsup_Y\mathbb P_Y(E_{\le T}\setminus E)<\alpha/3$。再由有限坐标收敛，

```math
 \lim_{Y\to\infty}\mathbb P_Y(E_{\le T})
 =\mathbb P_0(E_{\le T})\ge\alpha .
```

所以对充分大的 $Y$，$\mathbb P_Y(E)>0$。从有限多组 $r,s$ 中至少能选取一组，使得固定新初段后，独立随机尾部满足 $E$ 的概率仍为正。选取这一组，并要求 $Y$ 大于旧初段的终点。由此得到嵌套的初段，保证 (7) 及下一轮的归纳条件。

取所有初段的并，得到单个完全乘性函数。若某一条保留的要求在某个有限 $X$ 失败，这件事只依赖有限个素数。以后某个初段将锁定这次失败，与归纳中的正概率矛盾。因此所有要求都成立。每个 $F_i$ 获得任意小的精度，故确有全截断极限。

这里没有取无穷多个正概率事件概率的乘积，也没有断言这个极限函数在原始概率空间中以正概率出现。证明是存在性的，没有给出有效的阶段搜索算法。
