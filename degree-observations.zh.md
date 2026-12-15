# 从 Liouville 符号到素数对的筛选误差

[研究首页](README.md) · [次数的可辨识性](degree-switch.zh.md) · [矩形与连续次数层](degree-grid.zh.md) · [原来的两个理想](arithmetic-input.zh.md)

**合作说明。** 本组笔记的代数结构来自与另一位研究者的合作讨论。同行提出了二元次数生成函数、四项关系、矩形构造、临界指数及整除观测代数。这篇笔记给出具体的代数表示，复核四项关系，并补充门槛以下真实整数的定量误差。配套两篇分别给出替代模型和矩形结论的独立证明。以下只对文中明确列出的假设和结论负责，尚未形式化。

## 1　先说与素数对直接有关的结论

令 $\Omega(n)=\sum_p v_p(n)$，计入素因子重数，$\Omega(1)=0$。令 $\lambda(n)=(-1)^{\Omega(n)}$。对偶数 $N$ 记 $r_{\mathbb P}(N)$ 为有序素数对数，$\mathfrak S(N)$ 为[素数对奇异级数](background/long-divisors.md)。所有无下标对数取自然对数。

固定 $T\ge2$ 和 $0<\varepsilon<1/(T+1)$，设

```math
 L=\log N,\quad B=N^{1/(T+1)}e^{-\Delta},\quad
 \Delta\ge0,\quad B\ge N^\varepsilon .
```

在 $x+y=N,\ x,y>1$ 的有序行上，令 $G_{B,T}(N)$ 计同时满足下列条件的行数

```math
 P^-(xy)>B,\qquad \Omega(x)\equiv\Omega(y)\equiv1\pmod T .
```

这里 $P^-$ 是最小素因子。两端不要求平方自由。记 $r_{>B}$ 为两端均大于 $B$ 的素数对数。对每个充分大的偶数有

```math
 \boxed{
 0\le G_{B,T}(N)-r_{>B}
 \ll_{T,\varepsilon}
 \frac{\mathfrak S(N)N}{L^2}
 \left(\frac{1+\Delta}{L}\right)^T .}
 \tag{1}
```

$\Delta=0$ 时左端恰为零。任意 $\Delta$ 下都有 $0\le r_{\mathbb P}(N)-r_{>B}\le2B$。

特别地，取 $T=2$、$B=N^{1/3}\exp(-\sqrt{\log N})$，则

```math
 \boxed{
 r_{\mathbb P}(N)
 =\#\{x+y=N:\ x,y>1,\ P^-(xy)>B,\
               \lambda(x)=\lambda(y)=-1\}
 +O\left(\frac{\mathfrak S(N)N}{L^3}\right).}
 \tag{2}
```

更一般地，$\Delta\ll_T L^{1-1/T}$ 都能达到同样的误差量级。此处固定 $N$，没有对偶数取平均。误差仍远大于单个表示。已知的无粗筛符号存在性不保证 (2) 右端的集合足够大。

## 2　证明门槛以下的误差界

若某个通过检验的 $x$ 为合数，则 $\Omega(x)\ge T+1$，每个素因子都大于 $B$。所以 $B^{T+1}\ge N$ 时不可能有这样的 $x$。一般地，它的任一素因子都满足

```math
 B<p\le U=N/B^T,\qquad
 \log(U/B)=(T+1)\Delta.
```

取其中 $T$ 个素因子，允许按重数重复，记乘积为 $d$。则 $x=dm$，$m>B$，$X=N/d>B$。固定 $d$，计数放宽为

```math
 1\le m<X,\qquad P^-\big(m(N-dm)\big)>B,
```

其中涉及 1 时可约定 $P^-(1)=\infty$。一致的上界为

```math
 \ll_\varepsilon \mathfrak S(N)\frac{N}{dL^2}.
 \tag{3}
```

这里给出筛参数，说明为什么不需另付一个与 $d$ 有关的乘子。令 $D=\lfloor X^{1/20}\rfloor$，$z=\min(B,D^{1/8})$。对每个 $p\le z$ 有 $p\nmid d$，所以 $m(N-dm)$ 在模 $p$ 下恰有 $\nu_p=\#\{0,N\bmod p\}$ 个根。这在 $d$ 与 $N$ 有共同大素因子时同样成立。对由这些素数组成的平方自由数 $a$，根计数为 $X\nu(a)/a+O(\nu(a))$。使用[平方权上界筛的推导](sieve.zh.md)第 3 节，把权的支撑限于由 $p\le z$ 组成的 $a\le D$，得到

```math
 2X\prod_{p\le z}(1-\nu_p/p)+O(D^6).
```

确实，筛权分母的概率论证只需 $2\log z+O(1)\le\tfrac12\log D$。通过筛选的行上平方权等于 1。由 $\log z\gg_\varepsilon L$ 和 Mertens 乘积公式，乘积为 $O_\varepsilon(\mathfrak S(N)/L^2)$，余项可吸收，得到 (3)。

按所有可能的 $T$ 元组求和，只会重复计数。由 [Mertens 素数倒数和公式](https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html)，

```math
 \sum_{B<p\le U}\frac1p
 \le \log\frac{\log U}{\log B}+O(1/\log B)
 \ll_{T,\varepsilon}\frac{1+\Delta}{L}.
```

故 $x$ 为合数的贡献至多是 (3) 中去掉 $1/d$ 的量乘以上式的 $T$ 次幂。交换两端即证 (1)。证明用到了**真实的整数因子分解**。仅知道某个替代函数的值模 $T$ 为 1，不能把它等于 1 的位置认作素数。

## 3　把观测代数写成可直接检查的商

在 $X_N=\{(x,y):x,y>1,\ x+y=N\}$ 上，记 $X_p=\mathbf1_{p\mid x}$、$Y_p=\mathbf1_{p\mid y}$。它们是幂等元。若 $p\nmid N$ 则 $X_pY_p=0$，若 $p\mid N$ 则 $X_p=Y_p$。

这里有两层限制。首先，这些相同素数处的关系只描述局部相容性。其次，即使使用真实行上的全部素数整除指示函数，它们通常也只读出两端的根基 $\operatorname{rad}(x),\operatorname{rad}(y)$。例如 $N=12$ 的 $(4,8)$ 与 $(8,4)$ 在所有这些观测上相同，但有序次数分别为 $(2,3)$ 和 $(3,2)$。

有一个无需预先列出真实消失理想的表示。加入 $X_{p^a},Y_{p^a}$，其中 $p^a\le N$。两端分别施加幂等性和嵌套关系，例如

```math
 X_{p^a}^2=X_{p^a},\qquad
 X_{p^{a+1}}(1-X_{p^a})=0.
```

令

```math
 R_X=\prod_{p\le N}\left(1+\sum_{a\ge1:\,p^a\le N}
       (p^a-p^{a-1})X_{p^a}\right),
 \qquad K_X=\sum_{p^a\le N}X_{p^a}
```

并同样定义 $R_Y,K_Y$。再加三个方程

```math
 \prod_{p\le N}(1-X_p)=\prod_{p\le N}(1-Y_p)=0,
 \qquad R_X+R_Y=N .
 \tag{4}
```

所得有理系数商代数同构于 $\mathbb Q^{X_N}$。证明是先用幂等关系把代数分成各个零一赋值的坐标，嵌套性使每个素数的赋值成为一段初始的 1。望远镜求和给出 $R_X=x$、$R_Y=y$，(4) 恰好留下全部合法整数对。反向由唯一分解得到唯一赋值。若坚持只用 $X_p,Y_p$，把这些方程的理想与其多项式子环取交，就给出所求的消失理想。这个显式表示没有保证消元容易。

此时 $K_X=\Omega(x)$。原来的二元生成函数为乘法算子的迹

```math
 F_N(u,v)=\operatorname{Tr}\big(M_{u^{K_X-1}v^{K_Y-1}}\big)
 =\sum_{(x,y)\in X_N} u^{\Omega(x)-1}v^{\Omega(y)-1}.
```

这里幂按各坐标的非负整数指数定义。取 $\zeta=e^{2\pi i/T}$，筛选投影在复化代数中为

```math
 \Pi_{B,T}=\prod_{p\le B}(1-X_p)(1-Y_p)
 \left(\frac1T\sum_{j=0}^{T-1}\zeta^{j(K_X-1)}\right)
 \left(\frac1T\sum_{j=0}^{T-1}\zeta^{j(K_Y-1)}\right).
 \tag{5}
```

这其实是一个有理幂等元，其乘法算子秩为 $G_{B,T}(N)$。它只需知道 $p\le B$ 的整除信息和两端次数模 $T$ 的值。增大 $B$ 或将 $T$ 换成其倍数，观测子代数都只会增大。这给出一种明确的双重过滤约定。

## 4　四项关系的复核与加强

取整数 $N/4<h<N/3$，写 $b=4h-N,\ c=N-2h,\ d=N-3h$，只保留 $b,d>1$ 的参数。令 $V_1,\ldots,V_4$ 依次为 $(3h,d),(2h,c),(b,2c),(3b,4d)$ 的生成单项式。由 $\Omega(kn)=\Omega(k)+\Omega(n)$，

```math
 V_2 V_4=uv V_1 V_3.
 \tag{6}
```

这是多项式恒等式，无需除以 $u,v$。当 $|u|=|v|=1$，取单位复数 $w$ 使 $\operatorname{Re}(\overline w F_N)=|F_N|$。对每个保留的 $h$，

```math
 |1-uv|^2=|V_2 V_4-V_1 V_3|^2
 \le4\sum_{i=1}^4 |V_i-w|^2 .
```

前三种左端 $3h,2h,b$ 分别位于 $(3N/4,N),(N/2,2N/3),(0,N/3)$，各自单射且区间互不相交。第四种 $3b$ 也单射。所以同一行在全部四元组中至多出现两次。设保留的整数参数数目为 $H=N/12+O(1)$，对 $h$ 求和得到

```math
 \boxed{|F_N(u,v)|\le N-3-\frac H{16}|1-uv|^2.}
 \tag{7}
```

这一重数核对将合作讨论中的分母 32 改进到 16。在 $uv=1$ 时右端没有节省，尤其包括 $(-1,-1)$。

**一个更一般的限制。** 设 $x_i(H)$ 是非常数有理系数多项式，$y_i(H)=N-x_i(H)$。若对若干整数 $m_i$ 存在有理函数恒等式

```math
 \prod_i\left(\frac{x_i(H)}{y_i(H)}\right)^{m_i}=C
 \qquad(C\text{ 为非零常数}),
```

则在无穷远处取极限得 $C=(-1)^{\sum_i m_i}$。只要有一次取值使所有加数都为正，必有 $C=1$。故这类由乘积恒等式直接导出的关系在 $v=u^{-1}$ 上不产生非平凡的常数相位。这里没有排除利用符号次序、支撑区间、非恒定右端或其他算术条件的论证。

## 5　从符号定理迁移时还差什么

[Liouville 固定和手稿](https://github.com/CaptainSude/Liouville-Goldbach)的交换步骤可参看[第 3 节命题 3.4](https://ggeta.com/papers/liouville-goldbach-gpt6-astra.pdf#page=4)。交换算子给出差分相容式，随后还用到了符号次序、支撑区间和互不相交的区间。[$N\ge11$ 时四种符号的公开形式化项目](https://github.com/lsmeng/liouville-sign-patterns)也没有额外要求两端避开所有小素因子。这里引用公开陈述，未重新编译形式化项目。

式 (6) 中每一行至少一端含 2 或 3。因此 $B\ge3$ 时，乘以 (5) 的粗筛因子就把四行全部删掉。在实际算术代数中，这是交换关系与筛后支撑之间可以逐行验证的障碍。

记 $\mathcal R_B$ 为粗筛后的行集，$R_B=|\mathcal R_B|$，$S_B=\sum_{\mathcal R_B}\lambda(x)$，$C_B=\sum_{\mathcal R_B}\lambda(x)\lambda(y)$。由左右对称性，

```math
 4G_{B,2}(N)=R_B-2S_B+C_B .
```

要由 (2) 得到预期量级的素数对下界，足以对同一个 $B=N^{1/3}e^{-\sqrt{\log N}}$ 独立证明这个组合 $\gg\mathfrak S(N)N/L^2$。反向也成立，所以这是与强下界同量级的目标。只控制未经筛选的 $F_N(-1,-1)$ 无法给出这个组合的下界。
