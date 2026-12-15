# 用一组 Frobenius 频率同时表示所有大素数模数的反射项

[研究首页](README.md) · [原文核对和局部计算](spectral.zh.md) · [代价的上下界](frequency-cost.zh.md)

固定一个充分大的偶数 $N$。在[反射公式 (C)](height.zh.md)中，大素数模数给出的量有正有负。下文将整个和写成绝对谱高度不等式**同一组数据**的有限处贡献。构造只用一端的素数表。它有一个可精确计算的局限，优化后直接得到的上界仍为 $(\log N)^{3/2}$ 量级。

以下把 OpenAI 的[绝对谱高度主定理](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L844-L853)作为引用的预印本命题。局部恒等式、频率构造与代价估计在这里单独推导。**只有从有限处贡献推出无穷处上界这一步调用主定理。**

## 1　用两条直线记录带符号的阶数

取 $E=\mathbb Q$、实度量为单位阵、各处旗标为标准基，所有权重为零。沿用

```math
 dR(u)=du/u^2,\qquad R(f)=\int f\,dR,\qquad
 C_p^0(f)=(\log p)\sum_{k\ge1}\int f(z)f(z/p^k)\,dR(z).
 \tag{1}
```

给定紧支撑于 $(0,\infty)$ 的整数值阶梯函数 $f$，只用有限个子区间。阶数取 $a=|f|$。在 $f>0$ 的地方标记 $[1:0]$，在 $f<0$ 的地方标记 $[0:1]$。若 $R(f)=0$，则两条线各承担总质量的一半，恰好满足[稳定性条件](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L693-L712)。两条线的高度都为零。

**命题 1**　写 $f=f_+-f_-$，其中 $f_\pm$ 都非负。对每一个素数 $p$ 都有

```math
 D_p^0=C_p^0(f_+)+C_p^0(f_-),\qquad
 \boxed{2G_p=C_p^0(f).}
 \tag{2}
```

证明见[读取各层的定义](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L758-L804)和[单列计算](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1054-L1066)。权重为零时初始格为两个独立的列坐标。读第一条线上的层只改变第一个坐标的核，第二条线同理。在单个坐标上，先前同一位置的因子由当前层的除法消去，不同位置的每一对层贡献一次接触量。分别积分得到第一式。再从 $D_p^0$ 减掉 $C_p^0(f_++f_-)/2$，展开即得第二式。这里允许任意正整数阶数。

原文[无穷处的两个符号](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L806-L842)也可以合在一起。设 $s=1/u$，把支撑分成倒频率区间 $J_i=[l_i,h_i]$，长度 $b_i=h_i-l_i$，$f(1/s)=f_i$。记 $\Gamma_0=\gamma+\log(2\pi)$，$\mathcal H(T)=(T\log T-(T-1)\log(T-1))/(T-1)$。于是

```math
 \begin{aligned}
 A(f)={}&\tfrac12\sum_i f_i^2 b_i
     \bigl(\mathcal H(h_i/l_i)-\Gamma_0\bigr)\\
 &-\tfrac12\sum_{i<j}f_if_j
     \int_{J_i\times J_j}\frac{ds\,dt}{|s-t|}\\
 &-\tfrac14\sum_{i,j} f_if_j
     \int_{J_i\times J_j}\frac{ds\,dt}{s+t}.
 \end{aligned}
 \tag{3}
```

确实，同线给出 $\epsilon=1,\eta=-1$，异线给出相反的两个符号。第一重交叉求和对无序对只计一次，第二重求和含对角并计次序。这正是原文的[实阶梯函数二次型](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L870-L890)。主定理现在给出

```math
 \boxed{\sum_p C_p^0(f)\le A(f)\qquad (R(f)=0).}
 \tag{4}
```

有理阶梯函数先清分母，最后除以公分母的平方。实数版本可在固定分割上用极限得到，下文成对使用相反值以保持稳定性。这里的实数版本仅指二次型公式。原文的几何阶数仍取非负整数。

## 2　只保留我们需要的素数比值

记 $L=\log N$，$Y=N/2-3$，

```math
 \mathcal L=\{\ell\ \text{素数}:N/L^6<\ell\le Y\},
 \quad I=[1,1+\delta),\quad \delta=1/(2N),
 \quad r_I=R(I)=\delta/(1+\delta).
```

取 $f$ 的支撑包含于 $I$ 和所有 $\ell I$ 的并。对 $u\in I$ 写 $F(u)=f(u)$、$H_\ell(u)=f(\ell u)$。以 $dR/r_I$ 为 $I$ 上的概率测度，用 $\mathbb E$ 表示平均。

**命题 2**　只有 $p=\ell\in\mathcal L$ 的一次幂有贡献，且

```math
 C_\ell^0(f)=r_I\frac{\log\ell}{\ell}\,
               \mathbb E(F H_\ell).
 \tag{5}
```

事实上，若 $z\in jI$、$z/p^k\in iI$，其中 $i,j\in\{1\}\cup\mathcal L$，则 $j/(1+\delta)<p^ki<j(1+\delta)$。区间中唯一的整数是 $j$，因为 $j\delta\le1/4$。于是 $p^ki=j$，强制 $i=1$、$k=1$、$p=j$。最后用 $dR(\ell u)=dR(u)/\ell$。这一步同时排除了不同大素数频段之间的接触。

## 3　把固定和放进第二个函数

令 $M=N-1$，取 $1\le x\le M$ 上的实权重 $w(x)$，满足 $\sum_x w(x)=1$。记

```math
 \mu_\ell(a)=\sum_{x\equiv a\bmod\ell}w(x),\qquad
 v_\ell(a)=\mu_\ell(a)-1/\ell,\qquad
 (\rho_{N,\ell}v)(a)=v(N-a).
```

将 $I$ 划成 $2M$ 个等 $dR$ 质量的小区间，依次标以 $(x,\sigma)$，其中 $1\le x\le M$、$\sigma=\pm1$。等分倒频率就能做到。选一个共同的正有理数 $\tau$，在同一标签处置

```math
 \boxed{F(x,\sigma)=\sigma w(x),\qquad
 H_\ell(x,\sigma)=-\sigma\tau\ell\,v_\ell(N-x).}
 \tag{6}
```

每一段的有符号积分分别为零。$\sigma$ 只用来平衡质量，计算乘积时 $\sigma^2=1$。整个分割是确定的。

由 $\sum_a v_\ell(a)=0$，

```math
 \begin{aligned}
 \mathbb E(F H_\ell)
  &=-\frac{\tau\ell}{M}\sum_x w(x)v_\ell(N-x)\\
  &=-\frac{\tau\ell}{M}\langle v_\ell,\rho_{N,\ell}v_\ell\rangle\\
  &=\frac{\tau\ell}{M}
     \left(\frac1\ell-\sum_{x+y\equiv N\bmod\ell}w(x)w(y)\right).
 \end{aligned}
```

内积取全体剩余类上的计数测度。因此有

```math
 \boxed{\begin{aligned}
 \mathcal A_N(w)
 &:=\sum_{\ell\in\mathcal L}\log\ell
     \left(\frac1\ell-\sum_{x+y\equiv N\bmod\ell}w(x)w(y)\right)\\
 &=\frac{M}{\tau r_I}\sum_p C_p^0(f)
 \ \le\ \frac{M}{\tau r_I} A(f).
 \end{aligned}}
 \tag{7}
```

对有理 $w$，设 $d$ 为 $f$ 的公分母。按原文定义实际送入的整数阶数是 $|df|$，故等号右侧也就是 $2M\sum_p G_p/(\tau r_I d^2)$。对实 $w$ 用有理权重逼近，保持总和一，式 (7) 的各项对权重连续。

## 4　两种具体权重

* **奇素数表。** 取 $\mathcal P=\{p:3\le p<N,\ p\text{ 为素数}\}$、$m=|\mathcal P|$、$w=\mathbf1_{\mathcal P}/m$。因为模数为奇素数，$x+y\equiv N\bmod\ell$ 对奇素数对等价于 $2\ell\mid x+y-N$。所以 $\mathcal A_N(w)$ 恰好是[算术输入主文式 (8)](arithmetic-input.zh.md)的 $\mathcal A_N$，没有去掉任何真实表示。
* **von Mangoldt 权重。** 取 $w(x)=\Lambda(x)/\sum_{n<N}\Lambda(n)$。式 (7) 给出相应的带权同余相关，包含素数幂。它仍混合了 $x+y=N$ 与 $x+y=N+k\ell$ 的各层。不能把一个模数处的相关直接当作整数等式的相关。

### 一个同时出现两种符号的小例子

只为检查 (6)–(7) 的常数和符号，取 $N=24$ 并把模数集限定为 $\{5,7\}$，不使用渐近估计。八个奇素数为 $3,5,7,11,13,17,19,23$。从零类开始的计数如下。

| $\ell$ | 剩余类计数 | $x+y\equiv24\bmod\ell$ 的有序对数 | $1/\ell-R_\ell/64$ |
| --- | --- | --- | --- |
| 5 | $(1,1,2,3,1)$ | 12 | $1/80$ |
| 7 | $(1,0,1,2,1,2,1)$ | 10 | $-3/224$ |

例如，模 5 时把计数向量与按 $a\mapsto4-a$ 排列后的向量点乘得到 12。取 $\tau=1$，则 $8f$ 已经是整数值函数。由 (2) 及 (5) 读得

```math
 \frac{2\cdot23}{64r_I}\bigl(G_5(8f)+G_7(8f)\bigr)
 =\frac{\log 5}{80}-\frac{3\log 7}{224}.
```

两处的共同输入是同一份素数表。真实等式 $x+y=24$ 的六个有序对在两处都被计入，另外的同余解则不同。

## 5　加法信息的位置

固定和的信息究竟来自哪里？在 (6) 中，第二个函数按 $N-x$ 读取一个剩余类。Frobenius 提供的是 $u\mapsto\ell u$ 的配对，带符号乘积由两条直线给出。**加法反射由我们写入标记。** 对任何置换都能做类似的代数运算，因此还需专门利用素数表与反射之间的关系。

[下一篇](frequency-cost.zh.md)证明，即使联合使用所有这些素数并优化 $\tau$，(7) 最右端对奇素数表仍与 $L^{3/2}$ 同阶。这个上界甚至弱于仅用同余计数非负得到的 $O(\log L)$。这给出了判断后续构造是否有实质进展的基准。
