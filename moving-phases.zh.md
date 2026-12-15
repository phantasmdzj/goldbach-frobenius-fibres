# 移动反射中的二次与三次相位

[研究首页](README.md) · [素数伸缩分解](dilation-split.zh.md) · [检验阶数](local-order.zh.md)

这里用一族可以独立计算的权，检验“有限素数坐标加可控余项”到底能得到什么。记 $e(t)=\exp(2\pi it)$，

```math
 c_d(x)=\cos(2\pi\sqrt2\,x^d),\qquad
 f_d(x)=\mu^2(x)\frac{1+c_d(x)}2 .
```

**现象。** 单独一个 $c_2$ 和一个 $c_3$ 都能通过全部有界乘性端的移动检验。但存在一列偶数 $N\to\infty$，使 $c_2$ 在固定和 $N$ 上的二点相关趋于一个大于 $0.47$ 的常数。$c_3$ 在所有整数中心的反射相关都趋于零。同样的区分可以带上平方自由条件。以下给出一般次数的充分条件与定量证明。

## 1　一个直接写出的分解

固定正整数 $d,k$。取 $l\le k$ 个式子 $T_i(n)=\sigma_i(n+h_i)$，$\sigma_i=\pm1$，$h_i\in\mathbb Z$ 两两不同。取区间 $I\subset[X]$，$T_i(I)\subset[X]$。固定和的两个位置是 $h_1=0$ 和 $h_2=-N$。若

```math
 \boxed{d>2\lfloor k/2\rfloor,}
 \tag{1}
```

则对 $2\le z\le\log\log X$，定义

```math
 P_z(x)=\prod_{p\le z}(1-\mathbf1_{p^2\mid x}),\qquad
 s_z(x)=\tfrac12 P_z(x),\qquad u(x)=f_d(x)-s_z(x).
```

任取 $g_i\in\{f_d,s_z,u\}$，只要至少一个位置选了 $u$，便有

```math
 \boxed{
 \sup_{m}\left|\frac1X\sum_{n\in I}m(n)\prod_{i=1}^l g_i(T_i(n))\right|
 \ll_{d,k}\frac1z+\frac1{\sqrt{\log\log X}} .}
 \tag{2}
```

这里 $m$ 遍历模至多 1 的复值乘性函数，包含常数 1。界对区间、位置及方向一致。故可以把所有 $f_d$ 同时换成 $s_z$。给定精度，可先选固定的 $z$，再让 $X$ 足够大。只读取原整数在有限个模 $p^2$ 的坐标即可。

例如对 $d=3$、所有充分大的 $N$，取 $X=N-1,\ z=\log\log X$，有

```math
 \frac1{N-1}\sum_{n=1}^{N-1} f_3(n)f_3(N-n)
 =\frac14\prod_p\left(1-\frac{2-\mathbf1_{p^2\mid N}}{p^2}\right)
 +O\!\left(\frac1{\sqrt{\log\log N}}\right).
 \tag{3}
```

这是 (2) 与[平方自由的逐点计数](local-order.zh.md)的直接推论。两个应剔除的类是 $0,N\bmod p^2$。所有局部因子至少为 $1-2/p^2$，故乘积有一致正下界。这里的权是稠密的，不能据此推断素数对。

## 2　代数步骤决定剩下的次数

把式 (2) 中每处 $\mu^2$ 换成 $P_z$，总误差至多 $k\sum_{p>z}p^{-2}\ll k/z$。每个 $u$ 变成 $P_z c_d/2$。展开余弦，剩下有限个和，每个被测函数都有形式

```math
 U(n)=\mathbf1_I(n) w(n)e(\sqrt2\,P(n)),\qquad
 P(n)=\sum_{i\in S}\epsilon_i(n+h_i)^d,
 \quad \varnothing\ne S\subset[ l ],\quad \epsilon_i=\pm1 .
 \tag{4}
```

方向符号已经吸收进 $\epsilon_i$。$w$ 模至多 1，周期 $B=\prod_{p\le z}p^2\le\exp(2z\log z)=X^{o(1)}$。以下也允许任意这样的周期权。

记 $j$ 为使 $\sum_{i\in S}\epsilon_i h_i^j\ne0$ 的最小非负整数，零次幂按 1 计。若正负号不等量，$j=0$。若各有 $a$ 个，则 $j\le a$。否则正负两组的前 $a$ 个幂和全部相同，由 Newton 恒等式得到相同的首一根多项式，与 $h_i$ 两两不同矛盾。

因此 $j\le\lfloor k/2\rfloor$。式 (4) 中 $P$ 的次数和首项系数分别满足

```math
 r=d-j>j,\qquad
 D=\binom dj\sum_{i\in S}\epsilon_i h_i^j\in\mathbb Z\setminus\{0\},
 \qquad |D|\ll_{d,k}X^j .
 \tag{5}
```

最后一条只用了 $|h_i|\le2X$。这就是 (1) 的用途。相位次数 $r$ 必须在下面的估计中压过移动系数可能增长的幂次 $j$。没有声称 (1) 对一般 $k$ 最优。

## 3　不同素数伸缩的统一估计

取 $Z=X^{1/(8d)}$。对不同素数 $p,q\le Z$，写 $M=\max(p,q)$。我们证明存在 $\kappa_d>0$ 使

```math
 \left|\sum_{t\ge1} U(pt)\overline{U(qt)}\right|
 \ll_{d,k} (X/M) X^{-\kappa_d}.
 \tag{6}
```

求和支撑在一个长度 $Y\le X/M$ 的区间。若 $Y<X^{1-1/(4d)}$，绝对值估计已够。否则按 $t\bmod B$ 拆开，每段在新变量上的长度 $L$ 满足 $L\asymp Y/B$。相位来自 $P(pt)-P(qt)$，首项系数为 $\sqrt2\,A$，其中

```math
 0\ne A=B^r D(p^r-q^r)\in\mathbb Z,\qquad
 |A|\ll_{d,k} X^{j+1/8+o(1)} .
```

这里 $B$ 很小的具体含义是 $B\le\exp(2(\log\log X)\log\log\log X)$，对于一般的 $B=X^{o(1)}$ 则起始尺度可依赖其增长速度。

对非零整数 $v$ 有 $\|v\sqrt2\|_{\mathbb R/\mathbb Z}\gg1/|v|$，将最近的整数平方后用 $|2v^2-a^2|\ge1$ 即知。若 $r=1$，则 $j=0$，每段用几何级数求和得 $O(|A|)$，相对于 $L$ 有幂次节省。

当 $r\ge2$，以 $T=\lfloor X^{r-1/2}\rfloor$ 作 Dirichlet 逼近，取既约 $a/b$ 满足
$b\le T$ 及 $|b\sqrt2 A-a|\le1/T$。于是

```math
 b\gg T/|A|\gg_{d,k} X^{3/8-o(1)},\qquad
 b/L^r\ll X^{-1/4+o(1)} .
```

前式用了 $j\le r-1$，后式用了 $r\le d$。由[经典 Weyl 不等式，Wooley 定理 7.1](https://arxiv.org/pdf/1404.3508#page=15)，每段和除以 $L$ 的绝对值至多

```math
 C_{r,\gamma}L^\gamma
 (b^{-1}+L^{-1}+b/L^r)^{1/2^{r-1}} .
```

取足够小的固定 $\gamma>0$ 得幂次节省。低次系数在此没有限制。对各剩余类求和即得 (6)。在不带 $m$ 的情形，直接用 $A=B^rD$ 对 (4) 同样估计，可省去下一节。

## 4　保留一个任意乘性检验端

使用[素数伸缩证明第 2 节](dilation-split.zh.md)的二次矩步骤，允许复值 $U$，展开绝对平方时第二项取共轭。这里需要随 $X$ 增大的素数组，因此把估计写出。

把所有 $p\le Z$ 的素数按 $[R_j,2R_j)$ 分组，$R_j=2^j$，略去空组。记组大小为 $M_j$，$H=\sum_{p\le Z}1/p$。有限 Euler 乘积支配 $\sum_{n\le Z}1/n$，取对数得 $H\ge\log\log Z-O(1)$。定义

```math
 Q=\frac1X\sum_j\frac1{M_j}
 \sum_{1\le t\le X/R_j}
 \left|\sum_{p\in\mathcal P_j}m(p)U(pt)\right|^2 .
```

对角线贡献至多 $\sum_j1/R_j\le1$。同组的非对角线由 (6) 估计，总贡献至多
$O_{d,k}(X^{-\kappa_d}\sum_j M_j/R_j)=o(1)$。故 $Q\ll_{d,k}1$。

在 $\sum_{n\le X}m(n)U(n)$ 中插入所选素因子个数除以 $H$，均方误差给出归一化损失至多 $\sqrt{2/H}$。把 $m(pt)$ 换成 $m(p)m(t)$ 损失至多 $2/H$。分组后使用 Cauchy–Schwarz，得到

```math
 \left|\frac1X\sum_{n\le X}m(n)U(n)\right|
 \le \sqrt{2/H}+2/H+\sqrt{2Q/H}
 \ll_{d,k}(\log\log X)^{-1/2}.
```

这就证明了 (2)。同一推导直接适用于含一至 $k$ 个 $c_d$ 的乘积。特别地，令 $k=1$，每个正次数 $d$ 都满足条件。这个单端结论在下一节的反例里仍然成立。

## 5　二次恰好有一个移动反射障碍

取

```math
 a_j+\sqrt8 N_j=(3+\sqrt8)^{2j}.
```

则 $a_j,N_j$ 为正整数，$N_j$ 为偶数，$a_j^2-8N_j^2=1$。记 $N=N_j$，$\Delta=2\sqrt2 N-a_j$，则

```math
 \Delta=-\frac1{a_j+\sqrt8N},\qquad
 N\Delta\longrightarrow-\frac1{4\sqrt2}.
```

考察 $c_2(n)c_2(N-n)$。积化和差后，和相位的二次项系数是 $2\sqrt2$，故由 Weyl 不等式其平均为 $o(1)$，线性项随 $N$ 移动无妨。差相位满足

```math
 \sqrt2\big(n^2-(N-n)^2\big)
 = (a_j+\Delta)(n-N/2)\equiv \Delta(n-N/2)\pmod1 .
```

因为 $N$ 为偶数，整数部分完全消失。剩下一个 Riemann 和，所以

```math
 \boxed{
 \begin{aligned}
 \lim_{j\to\infty}\frac1{N_j-1}
 \sum_{n=1}^{N_j-1}c_2(n)c_2(N_j-n)
 &=\frac12\int_0^1
       \cos\left(\frac{2\pi}{4\sqrt2}(t-\tfrac12)\right)\,dt\\
 &=\frac12\,\frac{\sin(\pi/(4\sqrt2))}{\pi/(4\sqrt2)}=:c_*>0.47 .
 \end{aligned}}
 \tag{7}
```

最后的不等式也可直接用 $\sin x\ge x-x^3/6$ 验证。

把平方自由指示乘回去，先固定 $z$，按 $n\bmod\prod_{p\le z}p^2$ 拆开。每个保留的类上，差相位给出相同的积分，和相位以及两个单独的余弦都由固定无理二次首项消去。类数有限，误差对 $N$ 的剩余类一致。再用 $O(1/z)$ 控制平方因子尾部并让 $z\to\infty$，得沿上述偶数序列

```math
 \frac1{N-1}\sum_{n=1}^{N-1} f_2(n)f_2(N-n)
 =\frac{1+c_*}{4}
  \prod_p\left(1-\frac{2-\mathbf1_{p^2\mid N}}{p^2}\right)+o(1).
 \tag{8}
```

所以同一张局部表 $s_z$ 对两个函数有不同的预测力。二次时，即使单端检验都小，两个余项仍能在移动中心上相互加强。三次时，差分后留下的次数足以克服系数随中心增长的影响，式 (3) 成立。这里给出了一个可直接算出的算术输入，即非零整数系数的大小上界与无理数的有理逼近下界。没有把它假设为一般算术权的性质。
