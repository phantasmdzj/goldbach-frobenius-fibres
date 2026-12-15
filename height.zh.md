# 从局部秩到大素数模数上的反射

[返回算术输入主文](arithmetic-input.zh.md) · [研究首页](README.md)

本篇证明主文式 (8)。所有对数均为自然对数。沿用 $Y=N/2-3$、$L=\log N$、$D_0=N/L^6$，另记 $U=L^6$。$m$ 是小于 $N$ 的奇素数个数。以下误差在 $N$ 沿偶数趋于无穷时成立。

主要外部输入为[算术级数素数定理的 Siegel–Walfisz 形式，定理 1.4](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf#page=2)以及[加性大筛不等式，Harcos 笔记定理 1](https://www.renyi.hu/~gharcos/large_sieve.pdf#page=1)。前者的常数不必有效。下文每个局部秩均从整数算子 $F_N$ 计算。

## 1　实数高度的常数

有

```math
 \frac{H_N}{m^2}=\log(N/2)-\frac32+o(1).
 \tag{A}
```

证明如下。独立均匀选 $p,q\in\mathcal P$，令 $Z=|p/N+q/N-1|$，则左端减去 $\log(N/2)$ 后恰为 $\mathbb E\log\max(2/N,Z)$。由素数定理，$p/N,q/N$ 的联合分布弱收敛于单位正方形上的均匀分布。

还需控制对数奇点。在 $[0,N]$ 中任意长度至多 $2uN$ 的区间内，素数个数为

```math
 O(uN/L+N/L^4).
```

事实上，$\sqrt N$ 以下的整数可直接计入余项。其余部分在两个端点用带 $O(N/L^4)$ 误差的素数定理，主项由 $1/\log t\le 2/L$ 积分得到。因此固定 $p$ 再数 $q$，有 $\Pr(Z\le u)\ll u+L^{-3}$。将截断点从 $2/N$ 抬高至固定的 $\varepsilon\in(0,1)$，改变量至多

```math
 \int_{2/N}^\varepsilon \Pr(Z\le u)\frac{du}{u}
 \ll\varepsilon+L^{-2}.
```

先让 $N$ 趋于无穷，再令 $\varepsilon$ 趋于零，即可取极限。代换 $v\mapsto1-v$ 得到

```math
 \int_0^1\int_0^1\log|u+v-1|\,du\,dv
 =2\int_0^1(1-t)\log t\,dt=-\frac32 .
```

这一步没有使用素数对的渐近分布。

## 2　局部单位类给出的基准

对素数幂 $d=\ell^a$ 记 $R_d=\#\{(p,q)\in\mathcal P^2:2d\mid p+q-N\}$。定义

```math
 c_\ell=\begin{cases}
 1,&\ell=2,\\
 \ell/(\ell-1),&\ell>2,\ \ell\mid N,\\
 1-1/(\ell-1)^2,&\ell>2,\ \ell\nmid N,
 \end{cases}
 \qquad b_d=\frac{c_\ell}{d}.
```

这正是两个均匀单位类通过相应同余的概率。奇素数处，由于 $p,q$ 为奇数，条件只需模 $d$。取 $a_0$ 与 $N-a_0$ 都可逆的类，模 $\ell$ 要排除 $0,N$，二者可能重合。允许类数为 $\ell^{a-1}(\ell-\nu_\ell)$，其中 $\nu_\ell=\#\{0,N\bmod\ell\}$。除以 $\varphi(d)^2$ 即得 $b_d$。在 2 处要用模 $2^{a+1}$ 的奇数类，每个第一坐标恰好对应一个第二坐标，概率为 $2^{-a}$。

对 $d\le U$，用 Siegel–Walfisz 定理把素数剩余类分布换成单位类上的均匀分布。模数至多 $2U$，每个互素类上的归一化误差可以取 $O(L^{-30})$。非互素类只可能含模数的素因子，删除素数 2 或处理端点也只带来 $O(1/m)$ 量级的总误差。对每个 $d$，联合事件的误差至多是单边分布的 $\ell^1$ 误差的两倍。因而

```math
 \sum_{\ell^a\le U}(\log\ell)
       \left|R_{\ell^a}/m^2-b_{\ell^a}\right|=o(1).
 \tag{B}
```

对 $U<d\le Y$ 且 $a\ge2$，固定 $p$，把另一端放宽成所有整数，有 $R_d/m^2\ll (N/d+1)/m\ll L/d$。又

```math
 \sum_{\substack{\ell^a>U\\a\ge2}}\frac{\log\ell}{\ell^a}
 \ll\frac{\log U}{\sqrt U}.
```

分 $\ell>\sqrt U$ 和 $\ell\le\sqrt U$ 即得。前者从平方项起求几何级数，再放宽到所有整数。后者从第一个超过 $U$ 的幂起求和，每个底数的无权和至多 $2/U$。乘以 $L$ 后仍为 $o(1)$。因此所有高次素数幂的误差均已处理。

## 3　加性大筛恰好控制了哪一段

对奇素数 $\ell>U$，令 $v_\ell(a)$ 为主文定义的分布误差。这里用全体剩余类的均匀分布 $1/\ell$ 作比较，含零类。因为 $\sum_a v_\ell(a)=0$，有精确恒等式

```math
 \frac{R_\ell}{m^2}-\frac1\ell
 =\sum_{a\bmod\ell}v_\ell(a)v_\ell(N-a)
 =\|v_\ell^+\|_2^2-\|v_\ell^-\|_2^2.
 \tag{C}
```

第二个等号来自反射是自伴对合。对所有 $\ell>U$，将 $1/\ell$ 换为 $b_\ell$ 的总成本为 $O(\sum_{n>U}(\log n)/n^2)=o(1)$，因为 $|b_\ell-1/\ell|\ll\ell^{-2}$。

记 $S(\theta)=\sum_{p\in\mathcal P}\exp(2\pi i p\theta)$。由有限 Fourier 变换的 Parseval 恒等式，

```math
 \|v_\ell\|_2^2=\frac1{\ell m^2}
     \sum_{a=1}^{\ell-1}|S(a/\ell)|^2 .
```

当 $Q<\ell\le2Q$ 时，各非零既约分数在圆周上两两距离至少 $1/(4Q^2)$。用加性大筛，系数取奇素数的指示函数，系数平方和为 $m$，得到

```math
 \sum_{Q<\ell\le2Q}\|v_\ell\|_2^2
 \ll \frac{N+Q^2}{Qm}.
```

在 $U<\ell\le D_0$ 上分二倍区间，两端按几何级数求和便有

```math
 \sum_{U<\ell\le D_0}(\log\ell)
 |\langle v_\ell,\rho_{N,\ell}v_\ell\rangle|
 \ll \frac Lm\left(\frac NU+D_0\right)
 \ll L^2\left(\frac1U+\frac{D_0}N\right)=o(1).
 \tag{D}
```

若直接把 $D_0$ 推至 $Y$，这个上界就失去所需精度。此处的 $L^6$ 是方便的截断选择。由 (B)–(D) 及高次幂估计，

```math
 \frac{\mathcal L_N}{m^2}
 =\sum_{\ell^a\le Y}\frac{c_\ell\log\ell}{\ell^a}
   -\mathcal A_N+o(1).
 \tag{E}
```

这里保留了最后一段两项的差，未对它们分别取绝对值。

## 4　核对常数与符号

对 von Mangoldt 函数 $\Lambda$，有

```math
 \sum_{d\le Y}\frac{\Lambda(d)}{d}=\log Y-\gamma+o(1).
```

一个只用素数定理的验证如下。把 $\log(Y!)=\sum_{d\le Y}\Lambda(d)\lfloor Y/d\rfloor$ 除以 $Y$。由 $\psi(t)\sim t$，加权小数部分 $Y^{-1}\sum_{d\le Y}\Lambda(d)\{Y/d\}$ 趋于 $\int_0^1\{1/t\}\,dt=1-\gamma$。这里 $\{u\}$ 表示小数部分。先截掉 $0<t<\varepsilon$，代价为 $O(\varepsilon)$，其余区间上只有有限个跳点。积分值由分段积分 $\sum_{n\ge1}(\log(1+1/n)-1/(n+1))$ 得到。再用 Stirling 公式即证。

对剩余的 $c_\ell-1$ 部分，完整级数由 $\sum_{\ell>2}\log\ell/(\ell-1)^2$ 绝对控制，故可对所有 $N$ 一致地延长到无穷。利用 $\sum_{a\ge1}\ell^{-a}=1/(\ell-1)$ 得

```math
 \frac{\mathcal L_N}{m^2}
 =\log Y-\gamma+
 \sum_{\substack{\ell\mid N\\\ell>2}}\frac{\log\ell}{(\ell-1)^2}
 -\sum_{\substack{\ell\nmid N\\\ell>2}}\frac{\log\ell}{(\ell-1)^3}
 -\mathcal A_N+o(1).
```

与 (A) 相减，因 $\log Y=\log(N/2)+o(1)$，主文式 (7) 给出

```math
 \boxed{\frac{\psi(Y)}{m^2}r_{\mathbb P}(N)
 =\kappa_N-\mathcal A_N+o(1).}
```

这里的常数确实为正。由 $\log\ell\le\ell-1$ 且奇素数减 1 是正偶数，

```math
 \kappa_N\ge \frac32-\gamma-\sum_{n\ge1}\frac1{(2n)^2}
 =\frac32-\gamma-\frac{\pi^2}{24}>\frac12 .
```

最后一步可用 $\gamma\le\sum_{j=1}^{200}1/j-\log 200<0.58$ 和 $\pi^2<10$。因此一个便于讨论、比主文式 (9) 更强的统一充分条件是

```math
 \mathcal A_N\le\tfrac12
 \qquad\text{对每个充分大的偶数 }N.
```

**这条不等式未证明。** 不等式 (D) 只覆盖较小的模数。式 (C) 中的同余仍包括真实的素数对，任何尝试直接用目标主项估算这份同余和都会造成循环论证。

## 5　防止循环论证的两种核对

**用一端的 Fourier 和表示。** 由加性特征正交性，式 (C) 也等于

```math
 \frac{1}{\ell m^2}
 \sum_{a=1}^{\ell-1}
     \exp(-2\pi i aN/\ell)\, S(a/\ell)^2 .
 \tag{F}
```

相反，向量范数使用的是 $|S(a/\ell)|^2$。式 (F) 里的平方保留了复相位，整个和因共轭配对为实数。这给出了精确的算术输入位置。可尝试直接估计带指定加法相位的平方和，不能把只适用于绝对值平方的结论直接代入。

**把精确等式单独拿掉。** 记 $r_{\mathcal P}(u)$ 为从同一个有限集合 $\mathcal P$ 中取两端、和为 $u$ 的有序对数。对 $\ell>D_0$ 的奇素数，

```math
 R_\ell=r_{\mathbb P}(N)+
 \sum_{0<|j|\le Y/\ell} r_{\mathcal P}(N+2j\ell).
```

若只保留非零移位，定义

```math
 \mathcal A_N^{\ne}=
 \sum_{D_0<\ell\le Y}\log\ell
 \left(\frac1\ell-
  \frac1{m^2}\sum_{0<|j|\le Y/\ell} r_{\mathcal P}(N+2j\ell)\right).
```

设 $\vartheta(t)=\sum_{\ell\le t}\log\ell$。由 (C)，
$\mathcal A_N^{\ne}-\mathcal A_N=(\vartheta(Y)-\vartheta(D_0))r_{\mathbb P}(N)/m^2$。
用平凡上界 $r_{\mathbb P}(N)\le m$，以及
$\psi(Y)-\vartheta(Y)+\vartheta(D_0)\ll\sqrt N\log N+D_0$，结合主文式 (8) 得到无条件的

```math
 \mathcal A_N^{\ne}=\kappa_N+o(1).
 \tag{G}
```

所以，只对非零移位求得这个精度的渐近式，仍然无法给出所需的正间隙。若把所有 $R_\ell$ 展开并保留其中的目标项，主项两边的 $r_{\mathbb P}(N)$ 会抵消。这也说明式 (8) 的用途是定位缺失的输入，单靠这次重排没有降低目标下界的难度。
