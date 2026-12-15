# 一组带正负系数的素数线性方程的例外估计

[研究首页](README.md) · [有限素数子集](thin-primes.zh.md) · [整矩阵的分类与构造](thin-systems.zh.md)

这页给出构造所需的平均估计。方法是经典圆法。证明保留系数大小、符号、区间端点和局部强制条件，方便检查从平均结论到全像保留的每一步。

## 1. 引理

固定整数 $t\ge2$ 和常数 $C\ge0$、$E>0$。写 $L=\log X$，$P=P_X$ 为不超过 $X$ 的奇素数集。设整数 $a_i$ 满足

```math
1\le |a_i|\le L^C,\qquad \gcd(|a_1|,\dots,|a_t|)=1.
```

令 $r(n)$ 为 $\sum_i a_i p_i=n$ 在 $P^t$ 中的有序表示数。称下列 $n$ 为普通目标。

* $n\equiv\sum_i a_i\pmod2$。
* 对每个奇素数 $\ell$，若恰有一个 $a_i$ 不被 $\ell$ 整除，则 $\ell\nmid n$。

每张系数表至多有 $O_{t,C,E}(X/L^E)$ 个普通目标满足

```math
0<r(n)<c_{t,C,E}\frac{X^{t-1}}{L^{(t-1)E+tC+t}}
\tag{2}
```

其中 $c_{t,C,E}>0$ 与系数表无关。证明还会控制实区间内部完全没有表示的普通目标。但对单个指定的二元目标，估计并不排除其无解。

## 2. 平均误差

令 $e(x)=\exp(2\pi i x)$，$\mathbb T=\mathbb R/\mathbb Z$，并设

```math
T(\alpha)=\sum_{p\in P}(\log p)e(p\alpha),\qquad
U(\beta)=\int_0^X e(\beta u)\,du,\qquad
R(n)=\int_{\mathbb T}\prod_i T(a_i\alpha)e(-n\alpha)\,d\alpha .
```

由正交性，$R$ 给每个表示权 $\prod_i\log p_i$，故 $R(n)\le L^t r(n)$。记 $c_q(b)=\sum_{h\bmod q,\ (h,q)=1}e(hb/q)$，写

```math
\begin{aligned}
C_q&=\prod_i\frac{c_q(a_i)}{\varphi(q)},&
\mathfrak S(n)&=\sum_{q\ge1} C_q c_q(n),\\
J(n)&=\int_{\mathbb R}\prod_i U(a_i\beta)e(-n\beta)\,d\beta,&
Y&=tXL^C .
\end{aligned}
```

对任意固定 $H>0$，将证明

```math
\sum_{1\le |n|\le Y}|R(n)-\mathfrak S(n)J(n)|
\ll_{t,C,H}X^t L^{-H}.
\tag{3}
```

这里暂时排除 $n=0$，因为二元奇异级数在该点可能发散。构造时把这个位置单列即可。

### 2.1 小弧

取 $Q=L^D$。大弧是既约分数 $h/q$ 周围半径 $Q/X$ 的圆弧之并，$q\le Q$。因 $2Q^3<X$，充分大时彼此不交。补集记为 $\mathfrak m$。

用 [Tao 的圆法讲义，命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)。对固定 $F>0$，若 $|T(a_1\alpha)|\ge X/L^F$，则把权改成 von Mangoldt 函数后，和的绝对值仍至少为 $X/(2L^F)$。去掉 2 与高次素数幂的代价为 $O(\sqrt X L^2)$。命题给出某个正整数 $q\le L^{O_F(1)}$，满足

```math
\|qa_1\alpha\|_{\mathbb R/\mathbb Z}\le L^{O_F(1)}/X .
```

命题中 $X$ 至多为 $L$ 的固定幂的另一种可能性，在此已由充分大的 $X$ 排除。用分母 $q|a_1|$ 再约分，取 $D$ 依赖于 $F,C$ 充分大，便知 $\alpha$ 在大弧内。

故在小弧中第一个因子至多 $XL^{-F}$。第二个因子的平方积分至多 $XL^2$，因为整数倍映射保持圆周上的均匀测度。其余 $t-2$ 个各用 $XL$。由 Parseval 公式，小弧贡献的 Fourier 系数平方和至多

```math
X^{2t-1}L^{2t-2-2F}.
```

再对 $|n|\le Y$ 用 Cauchy–Schwarz，绝对值和为 $O_t(X^t L^{t-1+C/2-F})$。

### 2.2 大弧

在 $\alpha=h/q+\beta$，$|\beta|\le Q/X$ 上，对任意固定 $G$ 有

```math
T(a_i\alpha)=\frac{c_q(a_i)}{\varphi(q)}U(a_i\beta)
              +O_{G,D,C}(XL^{-G}).
```

具体地，用 [Siegel–Walfisz 定理，Tao 讲义习题 64](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 对每个既约剩余类估计到 $0\le u\le X$ 为止的加权素数数目。$u\le\sqrt X$ 时用平凡界，余下区间 $\log u\asymp L$。高次素数幂及素数 2 可以去掉，整除 $q$ 的素数单独计入误差。对 $e(a_i\beta u)$ 分部求和并合并至多 $q$ 个类，至多损失 $O(Q(1+L^C Q))$ 的因子，由预先提高对数节省吸收。所用常数可能无效。

大弧总测度为 $O(Q^3/X)$。将 $t$ 个因子依次替换后，每个系数的误差为 $O_{t,G,D,C}(X^{t-1} Q^3 L^{t-1-G})$。所有弧的宽度相同，且 $c_q(-n)=c_q(n)$。主项恰好是

```math
\mathfrak S_Q(n)J_Q(n)
=\left(\sum_{q\le Q} C_q c_q(n)\right)
  \int_{-Q/X}^{Q/X}\prod_i U(a_i\beta)e(-n\beta)\,d\beta .
```

### 2.3 两个截断的尾部

对任一素数 $\ell$，至少有一个 $a_i$ 不被 $\ell$ 整除，故 $\ell^2\mid q$ 时 $C_q=0$。这可直接由 Ramanujan 和的乘性及 $c_{\ell^j}(a)=0$ 在 $j\ge2,\ell\nmid a$ 时成立看出。对平方自由的 $q$，$|c_q(b)|\le(q,|b|)$，故任取 $\eta>0$，

```math
|C_q|\le\frac{\prod_i(q,|a_i|)}{\varphi(q)^t}
\ll_{t,\eta} L^{tC}q^{-t+\eta}.
```

这里与下文仅需 $\tau(q)\ll_\eta q^\eta$ 和 $q/\varphi(q)\ll_\eta q^\eta$。前者可对每个素数幂用 $j+1\le 2^j$，对有限个小素数另取常数。后者由 $q/\varphi(q)\le 2^{\omega(q)}\le\tau(q)$ 得出。每个 $n\ne0$ 的级数绝对收敛。又有

```math
\sum_{1\le |n|\le Y}(q,|n|)
\le 2\sum_{d\mid q} d\lfloor Y/d\rfloor
\le 2Y\tau(q).
```

两次各取 $\eta=1/4$，利用 $t\ge2$ 即得

```math
\sum_{1\le |n|\le Y}|\mathfrak S_Q(n)|\ll_t XL^{(t+1)C},\qquad
\sum_{1\le |n|\le Y}|\mathfrak S(n)-\mathfrak S_Q(n)|
\ll_t XL^{(t+1)C}Q^{-1/2}.
```

由 $|U(\beta)|\ll\min(X,|\beta|^{-1})$ 及 $|a_i|\ge1$，有 $|J|\ll_t X^{t-1}$，$|J-J_Q|\ll_t X^{t-1}Q^{1-t}$。故恢复两处尾部的总误差至多 $O_t(X^t L^{(t+1)C} Q^{-1/2})$。

先取 $F>H+t+C$，再取 $D$ 满足小弧要求和 $D>2(H+(t+1)C+1)$，最后取 $G>H+3D+t+C$。合并即得 (3)。

## 3. 实区间和每个素数处的下界

令 $k_\ell=\#\{i:\ell\nmid a_i\}\ge1$。因 $c_\ell(a)$ 在 $\ell\mid a$ 时为 $\ell-1$，否则为 $-1$，故 $n\ne0$ 时有

```math
\mathfrak S(n)=\prod_{\ell\ {\rm prime}}
\left(1+\frac{(-1)^{k_\ell}c_\ell(n)}{(\ell-1)^{k_\ell}}\right).
```

普通目标在 2 处的因子为 2。在奇素数处，$k_\ell=1$ 时因子为 $\ell/(\ell-1)$，$k_\ell\ge2$ 时至少为 $1-1/(\ell-1)^2$。因此统一有 $\mathfrak S(n)\ge 2\prod_{\ell>2,\ \ell\ {\rm prime}}(1-1/(\ell-1)^2)>0$。这里也能看出为何要单列强制变量。若 $k_\ell=1$ 且 $\ell\mid n$，单位剩余类模型的因子为零，真素数却还可能取到 $\ell$ 自身。

记 $A_i=|a_i|X$，$W=\sum_i A_i$，$n'=n-X\sum_i\min(a_i,0)$。按变量分别平移，实 Fourier 反演给出

```math
J(n)=\frac{(1_{[0,A_1]}*\cdots*1_{[0,A_t]})(n')}{\prod_i |a_i|}.
```

因为 $t\ge2$，此卷积连续且 Fourier 变换可积。所有有解的位置都满足 $0\le n'\le W$。设 $h=X/L^E$。把 $n'$ 距端点不足 $h$ 的位置列为例外，共 $O(h+1)$ 个整数。其余位置取 $\delta=h/(2t)$。可以令 $y_i\in[\delta,A_i-\delta]$ 且 $\sum_i y_i=n'$，因为这些区间的和覆盖 $[h,W-h]$。前 $t-1$ 个坐标各自改动至多 $\delta/t$，最后一个依然能补齐。因此

```math
J(n)\gg_t \frac{h^{t-1}}{\prod_i |a_i|}
\ge X^{t-1} L^{-(t-1)E-tC}
\quad\text{（首个不等式含常数）}.
```

最后取 $H>tE+tC+1$。在区间内部，除 $O_{t,C,E}(X/L^E)$ 个非零普通目标外，式 (3) 保证误差不超过上述主项的一半。再由 $R(n)\le L^t r(n)$，加上端点与 $n=0$，得到 (2) 所称的例外上界。

这条证明只需要经典平均估计。关于以随机抽取构造稀疏加法基的相关方向，可参见 [Christian Táfula 关于 Waring 与 Waring–Goldbach 子基的工作](https://arxiv.org/abs/2501.08371)。本文用到的是有限截断下原像集的逐点保留，稀有位置单独处理。
