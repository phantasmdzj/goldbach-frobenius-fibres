# 固定和投影的逐组估计与持续亏损

[研究首页](README.md) · [前篇的独立标签平均](quadrics.zh.md) · [筛估计的证明](sieve.zh.md) · [后篇的单个迹与行间相关](omega.zh.md)

## 结果

前篇从很多组独立的二次方程取平均。这里另选一族方程，先排除小素因子，再复用一批辅助素数。**一旦选好这批素数，下面的误差界对每一组都成立，不需要随机选择标签。** 代价是增加了一个粗筛条件及已知的剩余类条件。这个推导没有给出前篇对任意单组独立标签的估计。

设 $N$ 为充分大的偶数，$L=\log(2N)$，$k$ 取整数，范围为

```math
\lceil4\log_2 L\rceil\le k\le k_*:=\lceil5\log_2 L\rceil,
\qquad K=2^k.
```

以下构造把允许的加数对分到 $K^2$ 组。对第 $(\sigma,\tau)$ 组，记

* $R_{\sigma,\tau}$ 为只应用粗筛和剩余类条件时的候选对数。
* $B_{\sigma,\tau}$ 为再加入二次同余可解性后的投影大小。每一对加数只计一次。
* $P_{\sigma,\tau}$ 为候选中两端均为素数的有序对数。

对任意允许的辅助素数集合、任意允许的 $k$ 和每一组，同时有

```math
\boxed{0\le B_{\sigma,\tau}-P_{\sigma,\tau}
 \ll \frac{NL}{K^3}\le\frac{N}{K^2L^3}.}
\tag{1}
```

取 $\mathfrak S(N)$ 为[通常的素数对奇异级数](background/long-divisors.md)，记 $H_N=\mathfrak S(N)N/L^2$。另外可得

```math
 R_{\sigma,\tau}\asymp
 \frac{\mathfrak S(N)N}{K^2(\log Z)^2},
 \qquad P_{\sigma,\tau}\ll H_N/K^2 .
 \tag{2}
```

其中 $Z$ 在第 1 节定义，$\log Z\asymp(\log L)^2$。式 (2) 的第一项是真正的候选数下界，尚未加上所有二次同余。第二项给出素数对在单组内的上界。[附篇](sieve.zh.md)给出证明。

**结论的方向。** 若 $N$ 没有素数对，那么每一组都只剩 $O(N/(K^2L^3))$ 个可解加数对。若 $r_{\mathbb P}(N)\ge cH_N$，那么有正比例的组保留了至少 $cH_N/(4K^2)$ 个可解加数对。两种结论都对一整段 $k$ 和所有允许的辅助素数组合成立。第 4 节还把这段亏损延伸到一族正算子的所有充分高次迹。

## 1　一个固定的辅助素数集合

在 $[L^2,2L^2]$ 里任选 $k_*$ 个互异素数 $\ell\equiv1\pmod4$，要求 $\ell\nmid N$，记为 $\mathcal L$，令

```math
 Z=\prod_{\ell\in\mathcal L}\ell .
```

由[固定模数的算术级数素数定理](https://personal.science.psu.edu/rcv4/568s20/568chapter11.pdf#page=1)，区间中可选的素数数量为 $\asymp L^2/\log L$。其中至多 $\log N/(2\log L)$ 个整除 $N$，所以选取得到。若要完全指定这个选择，可按大小取最小的 $k_*$ 个。整个论证中 $Z=\exp(O((\log L)^2))=N^{o(1)}$。

对任意 $k$ 元子集 $S\subseteq\mathcal L$，写 $Q=\prod_{\ell\in S}\ell$。向量空间 $V=\mathbb F_2^S$ 有 $K$ 个元素。对 $(a,Q)=1$，定义 $v(a)\in V$ 为

```math
 (-1)^{v_\ell(a)}=\left(\frac{a}{\ell}\right).
```

下标 $\ell$ 在这里表示特征坐标。$v(ab)=v(a)+v(b)$。对给定 $\sigma,\tau\in V$，候选条件为

```math
 x+y=N,\quad x,y>1,\quad P^-(xy)>Z,\quad
 v(x)=\sigma,\quad v(y)=\tau .
 \tag{3}
```

这里 $P^-$ 表示最小素因子。粗筛已经排除偶数和所有辅助素因子。删去的真素数对至多 $2Z$ 个，因为至少有一端不超过 $Z$。这个估计只在合并所有组时用一次。

### 组内的二次方程

令 $H_\sigma=\langle\sigma\rangle\subset V$，其大小为 1 或 2。要求每个素因子 $p\mid x$ 满足 $v(p)\in H_\sigma$。对 $y$ 同样使用 $H_\tau$。这个定义看起来需要分解 $x,y$，但可等价改写成完全指定的平方根同余。

给 $\sigma^\perp$ 取一组基 $\mathcal B_\sigma$。对 $\alpha\in V$ 令 $D_\alpha=\prod_{\ell\in S:\,\alpha_\ell=1}\ell$。对每个基向量要求

```math
 u_\alpha^2\equiv D_\alpha\pmod x\quad(\alpha\in\mathcal B_\sigma),
 \qquad
 w_\beta^2\equiv D_\beta\pmod y\quad(\beta\in\mathcal B_\tau).
 \tag{4}
```

因为 $\ell\equiv1\pmod4$，二次互反律给出 $(D_\alpha/p)=(-1)^{\alpha\cdot v(p)}$。条件 (3) 保证所有局部根都是单位，因而从奇素数模数唯一提升到任意素数幂。由中国剩余定理及 $(\sigma^\perp)^\perp=H_\sigma$，(4) 等价于所要求的全部素因子条件。

事实上每个标签至多需要两个素数。若 $\sigma=0$，取标准基。否则选 $i$ 使 $\sigma_i=1$，对 $j\ne i$ 取 $e_j+\sigma_j e_i$。因此每端至多 $k$ 条二次方程，每个标签至多 $4L^4$。两端允许共用同一标签。式 (4) 可改写成 $u_\alpha^2-D_\alpha=a_\alpha x$ 等整数方程，要求存在解。

## 2　逐组排除合数混入

若 $x,y$ 均为素数，$v(x)=\sigma$ 和 $v(y)=\tau$ 自动满足素因子条件。所以 $B_{\sigma,\tau}\ge P_{\sigma,\tau}$。

先算模 $Q$ 的允许剩余类数 $\rho_{\sigma,\tau}(Q)$，只施加两端的向量条件。固定 $\ell\in S$，写 $a=(-1)^{\sigma_\ell}$、$b=(-1)^{\tau_\ell}$、$\chi=(\cdot/\ell)$。排除 $t=0,N$ 后将 $(1+a\chi(t))(1+b\chi(N-t))/4$ 求和，得到

```math
 \rho_\ell=\frac{\ell-2-(a+b)\chi(N)-ab}{4}.
 \tag{5}
```

这里 $\sum_t\chi(t)\chi(N-t)=-1$，因为 $N\ne0\bmod\ell$ 且 $\chi(-1)=1$。也可以在 $t\ne N$ 上以 $t/(N-t)$ 换元，新的变量恰好漏掉 $-1$。各地相乘得

```math
 \rho_{\sigma,\tau}(Q)=\frac{Q}{K^2}\bigl(1+O(k/L^2)\bigr).
 \tag{6}
```

设某个可解行的 $x$ 是合数。取其最小素因子 $p$，则 $Z<p\le\sqrt N$ 且 $v(p)\in H_\sigma$。对固定 $p$，由 $(p,Q)=1$，在每个模 $Q$ 的允许剩余类中，$p\mid x$ 的项至多 $N/(pQ)+1$ 个。因为 $pQ\le\sqrt N Z<N$，由 (6) 得

```math
 \#\{x\text{ 满足两端向量条件且 }p\mid x\}
 \ll \frac{N}{pK^2}.
 \tag{7}
```

还需一份 $K^{-1}$ 的节省。这来自对 $p$ 自身的向量限制。模 $Q$ 的每个向量有 $\varphi(Q)/K$ 个单位剩余类，$H_\sigma$ 至多含两个向量。对任意 $A\ge Z\ge Q$，长度 $A$ 的区间中至多 $O(A/K)$ 个整数落在这些类里。把素数放宽为全部这样的整数，在二倍区间上求和得到

```math
 \sum_{\substack{Z<p\le\sqrt N\\ v(p)\in H_\sigma}}\frac1p
 \ll \frac{L}{K}.
 \tag{8}
```

结合 (7)、(8)，含合数 $x$ 的可解行数为 $O(NL/K^3)$。交换两端再做一次即证 (1)。这里没有使用随 $Q$ 增长的素数等分布定理。

一个直接推论是，对每个允许的 $S$ 都有

```math
 r_{\mathbb P}(N)=\sum_{\sigma,\tau\in V} B_{\sigma,\tau}
       +O(NL/K+Z).
 \tag{9}
```

与[独立平均公式](quadrics.zh.md)相比，(9) 不再平均大量任意的标签元组。至多 $K^2=O(L^{10})$ 组确定的短标签系统已经足够。代价是 (3) 中的粗筛及两端的向量限制。

## 3　一个反例会在哪些组中持续出现

所有隐常数都与 $S,\sigma,\tau$ 无关。下文用 $H_N$ 作尺度。对偶数有 $\mathfrak S(N)\gg1$，所以 $Z=o(H_N)$。

**若 $r_{\mathbb P}(N)=0$。** 由 (1)、(2) 对每个允许的 $S$ 以及每个组有

```math
 \frac{B_{\sigma,\tau}}{R_{\sigma,\tau}}
 \ll\frac{(\log Z)^2}{L^3}.
 \tag{10}
```

这里陈述的是“没有表示”这一强假设。若只知沿某列偶数有 $r_{\mathbb P}(N)=o(H_N)$，则 (9) 和 Markov 不等式只保证达到任意固定正倍数 $H_N/K^2$ 的组占比趋于零，不能据此断言每一组都小。

**若 $r_{\mathbb P}(N)\ge cH_N$，其中 $c>0$ 固定。** 由 (2) 取常数 $C$ 使任意组的 $P_{\sigma,\tau}\le C H_N/K^2$。对充分大的 $N$，所有组的 $P_{\sigma,\tau}$ 之和至少为 $cH_N/2$。贡献小于 $cH_N/(4K^2)$ 的那部分组总计至多 $cH_N/4$，剩下至少 $cK^2/(4C)$ 个组。对这些组，

```math
 \frac{B_{\sigma,\tau}}{R_{\sigma,\tau}}
 \gg_c\frac{(\log Z)^2}{L^2}.
 \tag{11}
```

反过来，若对每个大偶数都能在某一套 $S$ 下，证明正比例的组满足 (11)，由 (2)、(9) 得 $r_{\mathbb P}(N)\gg H_N$。这说明这个正比例命题与强下界同量级。若只追求存在一对素数，则只要某一组的投影数严格超过该组实际混入的合数上界就够了。

## 4　把投影重数写进一个极点

固定一组，简记 $R,B,P$。向量空间以 $R$ 个候选对 $(x,y)$ 为基，每一对只占一行。定义

```math
 U_x=\langle v(p):p\mid x,\ p\text{ 为素数}\rangle,\qquad
 j_x=\dim U_x-\dim H_\sigma,
```

对 $y$ 用 $\tau$ 同样定义 $U_y,j_y$。因为 $v(x)$ 是素因子向量按指数加权之和，$H_\sigma\subseteq U_x$，即使 $x$ 含平方因子也成立。可解条件 (4) 等价于 $j_x=j_y=0$。

从 $\sigma^\perp$ 中取一个均匀向量 $\alpha$。由二次互反律，$D_\alpha$ 是模 $x$ 的单位平方当且仅当 $\alpha\in U_x^\perp$。这在 $\sigma^\perp$ 中的比例恰为 $2^{-j_x}$。对另一端独立取 $\beta\in\tau^\perp$。令 $E_{\alpha,\beta}$ 为对角投影，它保留同时通过这两次检验的行。于是

```math
 A=\frac{\sum_{\alpha\in\sigma^\perp,\ \beta\in\tau^\perp}
           E_{\alpha,\beta}}{|\sigma^\perp|\,|\tau^\perp|}
  =\operatorname{diag}_{(x,y)}2^{-(j_x+j_y)}.
 \tag{12}
```

这里的平均是已固定的两个有限空间上的精确求和。任意向量的标签可达 $Q$，第 1 节的 $4L^4$ 上界只针对决定整个投影所需的稀疏基。构造 $A$ 时，从一开始计的就是通过检验的行数。若以所有平方根的个数替代 $E_{\alpha,\beta}$ 的对角元，(12) 就不成立。

令 $b_j$ 为 $j_x+j_y=j$ 的行数，因此 $b_0=B$。$A$ 是正半定压缩算子，特征值 1 的重数为 $B$。记 $T_s=\operatorname{tr}(A^s)$，其中 $T_0=R$。则

```math
 \begin{aligned}
 T_s &= B+\sum_{j=1}^{2k} b_j\,2^{-js},\\
 \sum_{s\ge1}T_s z^s
   &= B\frac{z}{1-z}+\sum_{j=1}^{2k} b_j\frac{z}{2^j-z}.
 \end{aligned}
 \tag{13}
```

右边给出有理延拓。在 $|z|<2$ 里唯一可能的极点是 $1$，它存在当且仅当 $B>0$，留数为 $-B$。迭代次数 $s$ 表示在同一行上做 $s$ 轮独立检验。与[前篇式 (12)](quadrics.zh.md)中反复作用同一个局部 Frobenius 的奇偶周期不同，这里每轮都重新取向量。

由 $0\le T_s-B\le 2^{-s}(R-B)$，结合 (1) 及从 (6) 得到的粗界 $R\ll N/K^2$，有

```math
 0\le T_s-P\ll\frac{N}{K^2L^3}
 \qquad(s\ge\lceil3\log_2 L\rceil).
 \tag{14}
```

因此若 $N$ 没有素数表示，所有这些高次迹在每一组中同时很小。仅知道其余极点远离单位圆，仍然容许 $b_0=0$。

## 5　只看前几阶迹，精度能到哪里

**有限阶下界。** 取任意正偶数 $d$，令

```math
 f_d(t)=t\prod_{i=1}^{d-1}\frac{t-2^{-i}}{1-2^{-i}},
 \qquad F_d=\operatorname{tr} f_d(A).
 \tag{15}
```

例如 $F_2=2T_2-T_1$。一般地，$f_d(1)=1$，它在前 $d-1$ 个非主谱点上精确为零。在 $t=2^{-j}$、$j\ge d$ 时，分子中有奇数个负因子。因此

```math
 0\le -f_d(2^{-j})\le
 C_0\,2^{-j-d(d-1)/2},\qquad
 C_0=\prod_{i=1}^\infty(1-2^{-i})^{-1}<\infty .
```

按行求和便得

```math
 \boxed{0\le B-F_d\le C_0 R\,2^{-d(d+1)/2}.}
 \tag{16}
```

若 $f_d(t)=\sum_{s=1}^d a_s t^s$，则

```math
 \sum_{s=1}^d |a_s|\le
 \prod_{i=1}^\infty\frac{1+2^{-i}}{1-2^{-i}}<\infty .
```

因而 $F_d=\sum_{s=1}^d a_s T_s$。若每个迹都有绝对误差至多 $\eta$，合并后的绝对误差只增加一个绝对常数因子。这不保证相对误差很小。

取满足 $d(d+1)/2\ge 3\log_2 L$ 的最小正偶数，由 (1)、(16) 得

```math
 d=O(\sqrt{\log\log N}),\qquad
 \left|F_d-P\right|\ll\frac{N}{K^2 L^3}.
 \tag{17}
```

**这个阶数对逐点多项式逼近已达正确量级。** 这一句只涉及已知谱点上的一致误差。对任意次数至多 $d$、满足 $f(1)=1$ 的多项式，若要求它在全部 $2^{-1},\ldots,2^{-(d+1)}$ 上都小，则必有

```math
 \max_{1\le i\le d+1}|f(2^{-i})|\ge c_1\,2^{-d(d+1)/2}
 \tag{18}
```

其中 $c_1>0$ 是绝对常数。事实上，对节点 $t_i=2^{-i}$ 作 Lagrange 插值。在 1 处，第 $i$ 个基多项式的绝对值至多为

```math
 \prod_{h\ne i}\frac{1}{|t_i-t_h|}
 \le C_0^2\,2^{i(i-1)/2+i(d+1-i)}
 = C_0^2\,2^{d(d+1)/2-(d+1-i)(d-i)/2}.
```

取出 $2^{d(d+1)/2}$ 后，对 $i$ 求和的剩余因子有绝对常数上界，因为 $\sum_{r\ge0}2^{-r(r-1)/2}$ 收敛。代入 $f(1)=1$ 即得 (18)。所以单靠对可能谱点作一致多项式逼近，要把逐行误差降至 $L^{-3}$，次数至少是 $\sqrt{\log L}$ 的量级。这不排除利用实际 $b_j$ 的分布得到更好的总迹误差。

## 6　怎样和 RH 手稿作比较

[Dedekind ζ 函数 ERH 手稿的 RH 论证提纲](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L291-L349)从偏离临界线的零点引出素数权重盈余。在[一段共同伸缩范围内](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L639-L657)，盈余持续存在。手稿用可控的消失阶放大这份盈余，同时控制高度成本，并另行保证所用行列式非零。

这里需要区分三种重数。平方根见证的重数会随素因子数增长，(12) 在定义投影时就将它去掉。特征值 1 的重数 $B$ 是想估计的量。手稿里的消失阶则是证明者可调的参数。式 (15) 可以指定在哪些谱点消失，这一点提供了可调参数，但它只削弱其他项，不会放大 $B$。

当前得到的持续性发生在固定 $N$ 的辅助素数组合、组别和检验次数上。不同组合重复使用同一批整数。把许多次亏损直接相加，并不能当作独立算术信息。要作真正的比较，还需要一个独立约束，把这些行联系起来。

**一个可检验的下一步。** 例如固定 (17) 的 $d$，若能对每个充分大的偶数，在某套 $S$ 的某一组中以独立方法证明

```math
 \sum_{s=1}^d a_s T_s\ \ge\ c\,\frac{N}{K^2 L^2}
 \quad(c>0\text{ 固定}),
 \tag{19}
```

则 (1) 和 $B\ge F_d$ 立即给出这一组的 $P>0$。此处只要求一组，结论也是存在性。要得到预期量级的总下界，可用第 3 节的正比例条件。式 (19) 是一个充分条件，尚无证明。即使只有 $A=\tfrac12 I_R$，候选数、谱隙和 (13) 都允许 $B=0$。这个抽象例子说明，任何有效下界都必须利用具体的整数结构。它不是对实际算术组的反例。

目前尚未构造出计算同一列 $T_s$ 的独立上同调或算术张量公式。前篇的局部极点比较也没有给出 (19)。以上推导不依赖 RH 或 ERH。
