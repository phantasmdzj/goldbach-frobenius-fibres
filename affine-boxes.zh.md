# 移动仿射相关的局部转移与七点界

[研究首页](README.md) · [原来的两素数判据](affine-rectangle.zh.md) · [投影判据](projection-rule.zh.md) · [重合的反射](reflection-test.zh.md) · [无标签的均方版本](mean-boxes.zh.md)

有三个推广。只要一项能在所选坐标上被区分，就可以固定其余模数，不要求其余部分有低复杂度。对所有坐标对做四点检验，能逐个控制至多七个互异位置。三个或更多坐标时，八点存在明确反例。

## 1　一次只用选中的素数

取

```math
 q=R\prod_{i\in S}p_i=RQ,\qquad
 (R,Q)=1,\quad t=|S|\ge1,\quad P=\min_{i\in S}p_i .
```

其中 $p_i$ 是不同奇素数，$R$ 是任意正整数，可含其他素数的高次幂。对每个选中素数，令 $\ell_i:\mathbb F_{p_i}^\times\to D=\mathbb Z/d\mathbb Z$ 为一个满的乘法群同态，目标群用加法。要求 $d\ge2$ 整除各 $p_i-1$，约定 $\ell_i(0)=0$。设

```math
 f(n)=W_{n\bmod R}\big((\ell_i(n))_{i\in S}\big),
 \qquad W_z:D^S\longrightarrow[-1,1].
 \tag{1}
```

$W_z$ 可以随 $z$ 任意变化，甚至不必用同样的表达式计算。代价是我们要检验它们的平均盒范数。

取 $k$ 个仿射式 $L_e(n)=a_e n+b_e$，$(a_e,q)=1$，令

```math
 u_{e,i}=b_e/a_e\bmod p_i,\qquad
 v=\sum_{i\in S}\#\{u_{e,i}:1\le e\le k\}.
```

固定 $0<\eta\le1$，在连续整数区间 $I$ 上取平均，$\eta q\le |I|\le q$。设

```math
 C_I=\mathbb E_{n\in I}\prod_{e=1}^k f(L_e(n)),\qquad
 h_i=q/p_i,\qquad
 \mathcal R_S(f)=\mathbb E_{n\bmod q}
      \prod_{\omega\in\{0,1\}^{S}}
         f\left(n+\sum_{i\in S}\omega_i h_i\right).
 \tag{2}
```

每个 $h_i$ 只改变第 $i$ 个选中坐标。四点情形只用一个固定的步长对，并没有对步长求平均。

**局部转移定理。** 如果存在一个 $e_*$，使向量 $(u_{e_*,i})_{i\in S}$ 没有在其他行出现，则

```math
 \boxed{
 |C_I|\le
 \Bigl[|\mathcal R_S(f)|+O_t(d^{t+1}P^{-1/2})\Bigr]^{1/2^t}
 +O_{k,t,\eta}\big(d^{(v+1)/2}P^{-1/4}\big).
 }
 \tag{3}
```

括号内的误差取非负上界。完整周期时，最后一项可改成 $O_{k,t}(d^{v/2+1}P^{-1/2})$。常数与 $R$、矩阵族、区间起点及仿射系数无关。$k,t$ 固定，$P$ 足够大。其他行可以彼此重合。

## 2　从剩余类到独立顶点

先固定 $n\equiv z\bmod R$，写 $n=z+Rx$。变量 $x$ 跑过一段长度为 $|I|/R+O(1)$ 的连续整数区间，长度在 $\eta Q/2$ 和 $Q$ 之间。对每个选中素数，

```math
 \ell_i(L_e(n))=\ell_i(a_e R)+
 \ell_i\bigl(x+(z+u_{e,i})/R\bigr),
```

除去相应零点。这些例外比例总共为 $O_{k,t,\eta}(1/P)$，因为每个一次式在每个素数处只有一个根。上式中位置的相等关系完全由 $u_{e,i}$ 决定。

我们需要比较这 $v$ 个不同的标签与独立均匀标签。下面给出对任意模至多 1 的联合测试函数都适用的证明，沿用[两素数证明](affine-rectangle.zh.md)的估计。

取 $D^v$ 的一个非平凡 Fourier 模式，选一个至少含有非零系数的素数 $p=p_i$。模 $p$ 的因子在零点以外为

```math
 \chi\left(\prod_u (x+u)^{c_u}\right),\qquad
 \chi(y)=\exp(2\pi i\ell_i(y)/d),\qquad
 0\le c_u<d,
```

其中所用位置在本列不同，指数不全为零。多项式次数至多 $kd$，有一个根的重数不被 $d$ 整除。由 [Weil 特征和界](https://math.ucr.edu/~mcc/paper/Char060113.pdf#page=6)，这一因子的完整平均为 $O_k(d/\sqrt p)$。其他列的完整平均模至多为 1，由中国剩余定理即可控制模 $Q$ 的完整平均。

对不完整区间记整个模式为 $Z(x)$。当 $0<|h|<p$ 时，$Z(x+h)\overline{Z(x)}$ 在该列的指数变成原来的重数函数的平移差，系数按模 $d$ 取代表。若差恒为零，重数函数便在素域加法群上恒定，与其支撑非空、大小至多 $k<p$ 矛盾。因此差分的完整平均也为 $O_k(d/\sqrt p)$，已包含零点影响。先把 $Z$ 在 $H=\lfloor\sqrt p\rfloor$ 个相邻整数上平均，区间端点代价至多 $2H/|I_z|$，这里 $I_z$ 是 $x$ 的区间。再用 Cauchy–Schwarz 并把非负平方和扩展到整个周期，得

```math
 \left|\mathbb E_{x\in I_z}Z(x)\right|
 \le \frac{2H}{|I_z|}+
 \left[\frac{Q}{|I_z|}
       \left(\frac1H+O_k(d/\sqrt p)\right)\right]^{1/2}
 \ll_{k,\eta}\sqrt d\,P^{-1/4}.
```

归一化 Fourier 系数的绝对值和至多为 $d^{v/2}$，这是 Parseval 和 Cauchy–Schwarz 的直接结果。故可以把所有顶点换成独立变量，误差至多为 (3) 最后一项。完整周期直接用完整平均。全程只在选中的 $t$ 个素数上展开。

## 3　为什么其余模数不收费

换成独立变量后，第 $e$ 行使用 $W_{a_e z+b_e\bmod R}$，各轴另有一个平移置换。由[投影判据 (5)](projection-rule.zh.md)，条件平均的主项绝对值至多为

```math
 B_S(W_{a_{e_*}z+b_{e_*}})^{1/2^t}.
```

原区间在 $R$ 个类上的权与均匀权的 $\ell^1$ 距离至多 $R/|I|=O_\eta(1/Q)$。因 $a_{e_*}$ 可逆，$z\mapsto a_{e_*}z+b_{e_*}$ 是置换。由 Jensen 不等式，主项总计至多为

```math
 \left(\frac1R\sum_{z\bmod R} B_S(W_z)\right)^{1/2^t}
 +O_\eta(1/Q).
```

对 (2) 的检验本身，所有位置在模 $R$ 下都与 $n$ 相同。每个选中坐标恰好出现两个不同的位置，故其 $v=2t$。上节的完整周期比较给出

```math
 \mathcal R_S(f)=\frac1R\sum_{z\bmod R}B_S(W_z)
      +O_t(d^{t+1}P^{-1/2}).
 \tag{4}
```

在条件于 $z$ 的计算中，同一列两个标签都平移了 $\ell_i(R)$，这不改变盒平均。由此得到 (3)。

还有一个稳定性结论。若 $q$ 周期实权 $g$ 满足 $|g|\le1$、$\mathbb E_{n\bmod q}|f(n)-g(n)|\le\epsilon$，那么把 $f$ 改为 $g$，$C_I$ 改变至多 $k\epsilon/\eta$，$\mathcal R_S$ 改变至多 $2^t\epsilon$。这是逐因子相减再用置换性得到的。若研究的主项本身很小，还需比较这两个误差与主项的实际尺度。

## 4　四点到七点，八点为何不同

现在取 $q=\prod_{i=1}^m p_i$，$m\ge2$ 固定，所有素数的最小值 $P$ 趋于无穷。设每次选任意两列都能用 (1) 表示，标签大小至多 $d$。例如可用一个全局张量 $W(\ell_1(n),\ldots,\ell_m(n))$。每个坐标对 $(i,j)$ 测量

```math
 \mathcal R_{ij}=\mathbb E_{n\bmod q}
   f(n)f(n+h_i)f(n+h_j)f(n+h_i+h_j).
```

若全部 $\mathcal R_{ij}=o(1)$，则对任意固定 $1\le k\le7$ 和模 $q$ 下两两互异的归一化位置 $b_e/a_e$，有一致估计

```math
 \boxed{
 |C_I|\le
 \left(\max_{i<j}|\mathcal R_{ij}|+O(d^3P^{-1/2})\right)^{1/4}
      +O_{k,\eta}(d^{k+1/2}P^{-1/4}).
 }
 \tag{5}
```

确实，七行中第一次选列可以把候选行数缩到至多三行，再选一列便能缩到一行。选定这两列后应用 (3)，$v\le2k$。例如 $d=o(P^{1/30})$ 就足够覆盖全部七阶和这些区间。完整周期上，$d=o(P^{1/16})$ 就足够。两列已经是全部坐标时，任意固定阶数都可以用这两列，需按实际 $k$ 检查误差。

**八点反例。** 取三个素数，令 $d=2^b\to\infty$，取 $p_i\equiv1\bmod d$ 且充分大，使 $d=P^{o(1)}$。将标签写成 $b$ 位二进制向量，取

```math
 W(x,y,z)=(-1)^{x\cdot y+y\cdot z+z\cdot x}.
```

三个坐标对的四点检验均为 $1/d+o(1)$，见[切片计算](projection-rule.zh.md)及 (4)。故所有至多七个互异归一化位置的相关都趋于零。可是

```math
 \prod_{\omega\in\{0,1\}^3}
 f(n+\omega_1 h_1+\omega_2 h_2+\omega_3 h_3)=1
 \qquad\text{对每个 }n .
```

每个二元因子都不依赖第三个方向，因而平方为 1。这里无需剔除零点。八个位置模 $q$ 互异，检验的失效来自三列同时参与的重合结构。若要控制更高阶，可以测所有三列的八点平均，固定三列后能控制到十五点。

## 5　怎样实际选列

在输入端只需检查整除关系。两行 $e,l$ 的第 $i$ 列相同恰好意味着

```math
 p_i\mid a_e b_l-a_l b_e .
```

因此即使预先只做了某几个矩形，也可以先检查是否有一行 $e$ 和一个已测的坐标对 $(i,j)$，使每个 $l\ne e$ 都满足 $p_ip_j\nmid a_e b_l-a_l b_e$。有则可用该矩形，不受总行数的七点限制。

在 $m$ 固定、各列有共同阶数 $d\to\infty$、$d=P^{o(1)}$ 的全局模型里，[投影判据的逆向](projection-rule.zh.md)也可实现为整数反例。给每列的不同顶点指定不同剩余类，用中国剩余定理逐行选平移，令全部斜率为 1。固定表和有限组检验的主项正是各自的张量平均，比较误差趋于零。因此，缺少可区分的行时，单凭已测的那些盒平均一般推不出该表的相关消去。这个逆向针对统一保证，未断言每个具体权或每种带斜率的配置都会失败。
