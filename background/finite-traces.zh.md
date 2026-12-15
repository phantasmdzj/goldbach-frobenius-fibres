# 从有限个奇次系数控制一次迹

2026 年 12 月 15 日 · 研究笔记二　｜　[笔记一 · 固定和上的反交换算子](dyadic-operators.zh.md)

**目标。** [结式引理](resultant.md)通过控制整张谱上无法配对的特征值个数，推出 $|\operatorname{tr}A|\le2rR$。本文只追求最后这个迹界。在相同的迹界下，可以只要求有限阶的局部恒等式，并显著降低所需辅助素数的对数总量。第 7 节对真实素数权证明了一个具体的 2 进同余，但它提供的整除性还不够。

本推导结合了两个思路。[Lichtman 的有限域论文，第 1–3 页](https://hexagonmath.org/pdf/2612.01398v1) 对同一生成函数分别取得谱大小和总重数的信息。[算术张量几何手稿，第 2 节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518) 在同一个子式上比较整除性与绝对值。下面给出自足的矩阵论证，没有使用这些手稿的深层定理。没有建立 Weil 上同调，也未核定文献优先权或进行形式化验证。

## 1　有限阶判据

设 $A\in M_d(\mathbb Z)$，每个复特征值的模都至多 $R\ge1$。记

```math
P(z)=\det(I-zA)=\sum_{j=0}^d a_j z^j,\qquad
 M=\prod_{\ell\in\mathcal P}\ell ,
```

其中 $\mathcal P$ 是一组有限的、互不相同的奇素数。令 $1\le r\le d$ 为整数，取

```math
b=\lfloor 3r/2\rfloor,\qquad h=\lfloor r/4\rfloor+1,
 \qquad
 L=\left\lceil\frac{b\log(32e)+\log(32d/r)}{\log(8/7)}\right\rceil,
 \qquad K=L+\lfloor b/2\rfloor .
```

这些常数旨在让证明透明。对数为自然对数。

**定理。** 假定每个 $\ell\in\mathcal P$ 都有一个 $C_\ell\in\mathbb F_\ell[z]$，常数项为 1，次数至多 $r$，使

```math
\boxed{P(z)C_\ell(-z)\equiv P(-z)C_\ell(z)\pmod{z^{2K}}
 \quad\text{在 }\mathbb F_\ell[z]\text{ 中}.}
 \tag{1}
```

若

```math
\boxed{M^h>(b+1)!\,(dR)^{(2K-1)(b+1)},}
 \tag{2}
```

则

```math
\boxed{|\operatorname{tr}A|\le(\sqrt3+1/4)rR<2rR.}
 \tag{3}
```

当 $r=0$ 时单独处理。此时 (1) 的一次项迫使所有 $\ell$ 都整除 $\operatorname{tr}A$，故 $M>dR$ 即得迹为零。

**怎样读条件。** 模 $z^{2K}$ 即只比较次数小于 $2K$ 的系数。式 (1) 表示用一个低次多项式修正后，前 $K$ 个奇次系数都消失。修正可以随素数改变。若 $\ell>2K-1$，在代数闭包写 $C_\ell(z)=\prod_{\nu=1}^{s_\ell}(1-\alpha_\nu z)$，则 (1) 等价于

```math
\operatorname{tr}(A^{2j+1})=\sum_{\nu=1}^{s_\ell}\alpha_\nu^{2j+1}
 \quad(0\le j<K),\qquad s_\ell\le r
 \tag{4}
```

在该域中成立。对较小的素数直接使用 (1)，避免对不可逆整数做除法。式 (4) 中每个根按重数计入，不能给它任意系数。只控制递推阶数会丢失这部分信息，反例见第 4 节。

**与原引理的关系。** 若在 $\mathbb F_\ell$ 上存在 $DA=-AD$ 且 $\operatorname{rank}D\ge d-r$，则 $D$ 给出从 $A$ 在 $V/\ker D$ 上的作用到 $-A$ 在 $\operatorname{im}D$ 上的作用的同构。因而 $\det(tI-A)$ 与 $\det(tI+A)$ 有一个次数至少 $d-r$ 的相同因子。等价地，$P(z)$ 与 $P(-z)$ 消去公因子后剩余次数至多 $r$，即使有零特征值也成立。具体地，可以直接用商空间和像空间的行列式因子分解，去掉共同的 $\det(I-zA_{V/\ker D})$ 后两边次数都至多为 $r$。把最大公因子规范为常数项 1，它在 $z\mapsto-z$ 下不变。取 $C_\ell=P/\gcd(P(z),P(-z))$ 即可得到所有阶的 (1)。

原来的充分条件用到 $\log M\ge 2d\log(2R)$。现在 $K=O(r+\log(2d/r))$，$(b+1)/h=O(1)$，因而只需

```math
\log M>C\bigl(r+\log(2d/r)\bigr)\log(2dR)
 \tag{5}
```

就足以保证 (2)，其中 $C$ 为足够大的绝对常数。对 $R=\sqrt d$ 和固定正整数 $r$，所需量级从 $d\log d$ 降至 $(\log d)^2$。这是充分门槛的比较。原结式证明还控制整张谱，式 (3) 只控制迹。

## 2　同一组子式把局部条件送到有理数域

约定 $a_j=0$ 当 $j<0$ 或 $j>d$。定义 $K$ 行、$b+1$ 列的整数矩阵

```math
T_{ij}=(-1)^j a_{2i+1-j},\qquad 0\le i<K,\quad 0\le j\le b .
```

它把多项式 $C$ 的系数向量送到 $P(z)C(-z)$ 的前 $K$ 个奇次系数。

由 (1)，下列多项式对应的向量都在模 $\ell$ 的核中，

```math
C_\ell(z),\ z^2C_\ell(z),\ldots,z^{2(h-1)}C_\ell(z).
```

次数不超过 $b$，因为 $h-1=\lfloor(b-r)/2\rfloor$。它们的最低次不同，故线性无关。于是任意 $b+1$ 阶子式都被 $\ell^h$ 整除。具体地，在模 $\ell$ 下可逆地变换列，使最后 $h$ 列为零。把变换矩阵提升到整数，其行列式与 $\ell$ 互素，按最后 $h$ 列提取 $\ell$ 即证。

所有这些子式因此都被 $M^h$ 整除。另一方面

```math
|a_j|\le\binom dj R^j\le(dR)^j\qquad(0\le j\le d).
```

行列式展开给出绝对值上界 $(b+1)!(dR)^{(2K-1)(b+1)}$。由 (2)，全部子式在整数中为零。

取有理核中的一个非零多项式 $C$。它未必有非零常数项。因为 $P(0)=1$，而 $b<2K$，$C$ 的最低次必为偶数 $2u$，否则最低项本身就是一个未消失的奇次项。除去 $z^{2u}$ 并规范常数项为 1，得到 $C_0$ 满足

```math
P(z)C_0(-z)=P(-z)C_0(z)\pmod {z^{2J_0}},
 \qquad J_0=K-u\ge L,\qquad s=\deg C_0\le b .
 \tag{6}
```

这一步解释了 $K$ 中额外的 $\lfloor b/2\rfloor$。

在复数上写 $C_0(z)=\prod_{\nu=1}^s(1-\gamma_\nu z)$。对 (6) 取形式对数并比较奇次项，利用
$\log P(z)=-\sum_{a\ge1}\operatorname{tr}(A^a)z^a/a$，得到

```math
S_j:=\frac{\operatorname{tr}(A^{2j+1})}{R^{2j+1}}
   =\sum_{\nu=1}^s\beta_\nu^{\,2j+1},
 \qquad \beta_\nu=\gamma_\nu/R,\qquad 0\le j<J_0 .
 \tag{7}
```

每个 $|S_j|\le d$。若 $s=0$，一次迹为零，以下设 $s\ge1$。

## 3　圆周平均只留下受控的根

**关键困难。** (7) 只有有限项。无法由此断言 $\gamma_\nu$ 是 $A$ 的特征值，更不能直接假设 $|\beta_\nu|\le1$。下面控制它们对一次迹的合计贡献。

定义多项式与有理函数

```math
F(w)=\sum_{j=0}^{J_0-1} S_jw^j,\qquad
 G(w)=\sum_{\nu=1}^s\frac{\beta_\nu}{1-\beta_\nu^2 w},\qquad
 q(w)=\prod_{\nu=1}^s
 \frac{1-\beta_\nu^2 w}{\max(1,|\beta_\nu|^2)} .
```

在原点处 $F-G$ 的前 $J_0$ 个系数为零。$qG$ 为次数至多 $s-1$ 的多项式，且 $s\le b<L\le J_0$。$q$ 的系数绝对值之和至多 $2^s$。因此 $q(F-G)$ 从 $J_0$ 次开始，每个系数的模至多 $d\,2^s$。在 $|w|=t<1$ 上，

```math
|q(w)(F(w)-G(w))|\le d\,2^s\, t^{J_0}/(1-t).
 \tag{8}
```

可以在区间 $I=[3/4,7/8]$ 中选到一个 $t$，使整条 $|w|=t$ 上都有

```math
|q(w)|\ge (16e)^{-s}.
 \tag{9}
```

事实上，令 $u_\nu=\min(1,|\beta_\nu|^{-2})$，每个归一化因子的模至少为 $|t-u_\nu|$。任意实数 $u$ 满足

```math
\frac1{|I|}\int_I\log|t-u|\,dt
 \ \ge\ \log(|I|/2)-1=-\log(16e).
```

可直接积分，最小值在 $u$ 为区间中点时取得。对 $\nu$ 求和再选不低于平均值的一点，得到 (9)。

由 (8)、(9) 和 $L$ 的选取，这条圆上有

```math
|F-G|\le 8d(32e)^s(7/8)^{J_0}\le r/4 .
 \tag{10}
```

现在对 $w=t e^{i\theta}$ 作角平均。$F$ 的平均为 $S_0=\operatorname{tr} A/R$。$G$ 的每一项满足

```math
\frac{1}{2\pi}\int_0^{2\pi}
 \frac{\beta}{1-\beta^2t e^{i\theta}}\,d\theta
 =\begin{cases}
 \beta,&|\beta|^2t<1,\\
 0,&|\beta|^2t>1 .
 \end{cases}
```

第一种情形展开为非负频率级数，第二种展开为严格负频率级数。式 (9) 排除了等号。每个留下的根的模小于 $1/\sqrt t\le 2/\sqrt3$，所以

```math
|S_0|\le\frac{2s}{\sqrt3}+\frac r4
 \le(\sqrt3+1/4)r .
```

这就证明了 (3)。圆周平均允许很大的拟合根存在，同时把它们从保留下来的常数项中消去。

## 4　两个边界检验

**有限阶条件确实更弱。** 令 $A=I_r\oplus U_q$，其中 $U_q$ 是长度为奇数 $q$ 的循环置换矩阵。取 $r$ 固定，$q$ 充分大使 $q\ge2K$，这可行因为 $d=r+q,\ K=O_r(\log d)$。有

```math
P(z)=(1-z)^r(1-z^q).
```

每个奇素数处取 $C_\ell=(1-z)^r$ 都满足 (1)。然而 $A^q=I$。若 $DA=-AD$，则 $D=DA^q=-A^qD=-D$，故 $D=0$。这里没有任何非零的完整反交换算子，而有限阶条件有效，实际迹为 $r$。

**仅要求普通递推的阶数小还不够。** 取 $A=I_d$，所有奇次迹都是 $d$，组成的 Hankel 矩阵秩为 1，但 $\operatorname{tr}A=d$。若把 (7) 放宽成 $\sum c_\nu\beta_\nu^{2j+1}$ 并允许任意 $c_\nu$，圆周平均要付出 $\sum |c_\nu|$ 的代价。行列式条件保留了总重数信息。

## 5　怎样用于每个偶数的素数对下界

原始素数指示函数的固定和本来就需要有正主项。若直接对它应用上界 (3)，得不到表示数的正下界。下面给出一个整数矩阵，把小素数产生的主项分离出来，且不使用关于真实素数分布的猜想。

取充分大的偶数 $N$，不要求它是二次幂。令 $n$ 为不小于 $N$ 的最小二次幂，$z_0$ 为不大于 $(\log N)/8$ 的最大二次幂。记

```math
W=\prod_{p\le z_0}p,\quad V=\frac{\varphi(W)}W,\quad
 a=\lceil\log N\rceil\varphi(W),\quad w=W.
```

由 $\prod_{u<p\le2u}p\mid\binom{2u}{u}\le4^u$，对二次幂区间相乘得 $W\le4^{z_0}<N^{1/4}$。由望远镜乘积 $V\ge\prod_{j=2}^{z_0}(1-1/j)=1/z_0$，故 $a\ge w$。

令 $p_0(x)=1_{\{x\text{ 为素数}\}}$，$v(x)=1_{(x,W)=1}$。两权在 $[1,N-1]$ 外补零，按 $0,\ldots,n-1$ 编号。对任一权 $u$ 记

```math
B_N(u)=\operatorname{diag}(u(x))\,H_n\,\operatorname{diag}(u(N-x)),
 \qquad H_n=\begin{pmatrix}1&1\\-1&1\end{pmatrix}^{\otimes\log_2 n}.
```

取整数矩阵

```math
A=a^2 B_N(p_0)\ \oplus\ (-w^2 B_N(v)),\qquad d=2n,\quad R=a^2\sqrt n.
 \tag{11}
```

由 $H_n H_n^\top=n I$，该 $R$ 是算子范数上界。若 $r_{\mathbb P}(N)$ 为有序素数对数，$U_N=\sum_{1\le x<N}v(x)v(N-x)$，则

```math
\operatorname{tr} A/a^2=r_{\mathbb P}(N)-(w/a)^2U_N.
 \tag{12}
```

### 模型主项的逐点估计

对每个素数 $p$，令 $\nu_p=\#\{0,N\bmod p\}$ 为被排除的不同剩余类数。中国剩余定理及最后一个不完整周期给出

```math
U_N=N\prod_{p\le z_0}(1-\nu_p/p)+O(W).
```

因此

```math
(w/a)^2 U_N
 =\frac{N}{\lceil\log N\rceil^2}
 \prod_{p\le z_0}\frac{1-\nu_p/p}{(1-1/p)^2}+O(W).
```

补全乘积时，$p>z_0$ 且 $p\nmid N$ 的对数误差为 $O(\sum_{j>z_0}j^{-2})$。整除 $N$ 的大素数至多有 $\log N/\log z_0$ 个，故其对数误差为 $O(\log N/(z_0\log z_0))=o(1)$。于是对偶数一致地有

```math
(w/a)^2 U_N=(1+o(1))\mathcal H_N,\qquad
 \mathcal H_N=\mathfrak S(N)\frac{N}{\log^2 N},\quad
 \mathfrak S(N)=\prod_p\frac{1-\nu_p/p}{(1-1/p)^2}.
```

这里 $\mathfrak S(N)\ge1$，因为 $p=2$ 的因子为 2，其余因子的积至少为
$\prod_{j=2}^\infty(1-j^{-2})=1/2$。故 $O(W)$ 足够小。

### 尚未证明的算术条件

若对每个充分大的偶数，矩阵 (11) 都满足第 1 节的 (1)、(2)，则由 (3)、(12) 有

```math
\boxed{
 |r_{\mathbb P}(N)-(w/a)^2 U_N|\le 2r\sqrt n.}
 \tag{13}
```

* 若 $r\le\sqrt N/(4\sqrt2\log^2 N)$，由 $n<2N$ 得 $r_{\mathbb P}(N)\ge(1/2-o(1))\mathcal H_N$。
* 若 $r=o(\sqrt N/\log^2N)$，则 $r_{\mathbb P}(N)\sim\mathcal H_N$。

**尚缺 (1) 在矩阵 (11) 上的证明。** 上述推导只是把所需精度与具体的主项、分母和量词对齐。式 (13) 同时限制正负误差，比证明正下界所需的单侧条件更强。这里没有证明固定和上的任何新的素数消去估计。

## 6　最先应检查的算术约束

当 $r=1$ 时，一次项已迫使 $C_\ell(z)=1-\operatorname{tr}(A)z$。若 $K\ge2$ 且 $\ell>3$，三次项进一步要求

```math
\operatorname{tr}(A^3)\equiv(\operatorname{tr}A)^3\pmod\ell .
 \tag{14}
```

所以不能把满足 (1) 当作随机矩阵的典型行为。事实上若这些大于 3 的素数的乘积超过 $(d+d^3)R^3$，(14) 就会在整数中严格成立。

对单个固定和块 $A=\operatorname{diag}(f)H_n\operatorname{diag}(g(N-\cdot))$，记 $h_x=f(x)g(N-x)$。令 $\delta(x,y,z)$ 为三个二进制串中三位不全相同的位数。直接展开得到

```math
\operatorname{tr}(A^3)=
 \sum_{x,y,z}(-1)^{\delta(x,y,z)}h_xh_yh_z.
 \tag{15}
```

记 $B=H_2$。每一位都贡献 $B_{ij}B_{jk}B_{ki}$，三个比特全相同时为 1，否则为 $-1$。再把每位的符号写成 $2\,1_{i=j=k}-1$ 并展开，得到

```math
\operatorname{tr}(A^3)
 =\sum_{S\subseteq\{1,\ldots,\log_2 n\}}
 (-1)^{\log_2 n-|S|}2^{|S|}
 \sum_{\epsilon\in\{0,1\}^S}
 \left(\sum_{x: \ x|_S=\epsilon}h_x\right)^3 .
 \tag{16}
```

这里 $x|_S$ 表示取下标属于 $S$ 的二进制位。对 (11) 的两个块可分别使用 (15)、(16)，再依次乘 $a^6,-w^6$ 相加。

(14)–(16) 给出一个能证伪具体低次构造的必要检验。对一般 $r$ 不能套用 $r=1$ 的三次式。即使检验通过，仍需要更多奇次项。Frobenius 同余 $\operatorname{tr}(A^\ell)\equiv\operatorname{tr}(A)^\ell\bmod\ell$ 对任何矩阵都自动成立，并不提供 (14) 在许多不同素数下的约束。

关于 (11) 上实际能验证的局部同余，见下一节。

## 7　对真实权重无条件成立的一处同余

第 1 节的证明实际上允许在素数幂上工作。这使我们可以直接验证 (11) 在 2 处的一部分条件。

### 7.1　素数幂版本与特征 2 的区别

取两两互素的整数模数 $q\ge2$，将 $M$ 改为它们的乘积。令 $C_q\in(\mathbb Z/q\mathbb Z)[z]$，要求常数项为 1、次数至多 $r$，且

```math
[z^{2i+1}]\,P(z)C_q(-z)\equiv0\pmod q,\qquad 0\le i<K.
 \tag{17}
```

奇模数下这与 (1) 的写法相同。偶模数下必须直接要求奇次系数消失，因为 $P(z)C_q(-z)-P(-z)C_q(z)$ 的奇次系数多了一个因子 2。

**此时 (2) 仍推出 (3)。** 在第 2 节中，把 $C_q,z^2C_q,\ldots,z^{2(h-1)}C_q$ 的系数列提升到整数，各自最低次的系数取为 1。把它们放在编号 $0,2,\ldots,2(h-1)$ 的列上，其余位置放相应的单位列。得到一个对角线全为 1 的下三角整数矩阵。用它右乘 $T$ 后，指定的 $h$ 列全被 $q$ 整除，且每个最大阶子式不变。因此有 $q^h$ 的整除性。后续证明无需修改。这里不允许只验证模素数一次就把模数换成它的高次幂。

### 7.2　张量积矩阵的整数分解

设 $n=2^k$。逐位使用

```math
\begin{pmatrix}1&1\\-1&1\end{pmatrix}
 =
 \begin{pmatrix}1&0\\-1&1\end{pmatrix}
 \begin{pmatrix}1&0\\0&2\end{pmatrix}
 \begin{pmatrix}1&1\\0&1\end{pmatrix},
```

可得 $H_n=L\,\operatorname{diag}(2^{|i|})_{0\le i<n}U$，其中 $L,U$ 为整数矩阵，$|i|$ 是 $i$ 二进制展开中 1 的个数。

考虑形如 $A=L'\operatorname{diag}(2^{\rho_i})U'$ 的任意 $d$ 阶矩阵，$L',U'$ 为整数矩阵，$\rho_i$ 是非负整数。令 $\sigma_j$ 为最小的 $j$ 个 $\rho_i$ 之和。由 Cauchy–Binet 公式，每个 $j$ 阶子式均被 $2^{\sigma_j}$ 整除，因为展开的每项须选出 $j$ 个不同的对角因子。特别地，行列式系数是主子式的带符号和，故

```math
2^{\sigma_j}\mid a_j,\qquad
 P(z)\equiv\sum_{j=0}^r a_jz^j\pmod{2^{\sigma_{r+1}}}
 \qquad(1\le r<d).
 \tag{18}
```

取右侧截断多项式为 $C_q$，则 $P(z)C_q(-z)\equiv C_q(z)C_q(-z)$，右边的所有奇次系数都为零。可直接使用 (17)，且不受 $K$ 限制。若 $\sigma_{r+1}=0$，这处同余不提供信息。

式 (18) 对左右任意整数对角权都适用，包含 Möbius、Liouville 和素数指示函数。在 (11) 的两块上，把对角权和标量的奇数部分吸收到 $L',U'$ 中，便得到下面这组含重数的指数，

```math
\boxed{\{\rho_i\}=
 \{\,|i|+2v_2(a):0\le i<n\,\}
 \ \sqcup\ \{\,|i|+2v_2(w):0\le i<n\,\}.}
 \tag{19}
```

这里 $v_2(w)=1$。因此 (11) 在模 $2^{\sigma_{r+1}}$ 下的局部条件已经无条件成立。可以将这一个模数与其他互素的奇模数共同计入 (2)。若其余模数的乘积为 $M_{\rm odd}$，还需它们满足 (17)，且

```math
h\log M_{\rm odd}>
 \log((b+1)!)+(2K-1)(b+1)\log(dR)
 -h\sigma_{r+1}\log 2 .
 \tag{20}
```

### 7.3　这项整除性有多大，缺少什么？

在 $r\asymp\sqrt N/\log^2 N$ 的下界门槛上，有

```math
\sigma_{r+1}\log 2\asymp r\log n .
 \tag{21}
```

上界只需从第二块选 $r+1$ 个指数，每个至多 $k+2$。下界来自二项式估计

```math
\#\{i:0\le i<n,\ |i|\le k/16\}
 \le 8^{k/16}(1+1/8)^k\le n^{7/16},
```

最后使用 $9/8<2^{1/4}$。两块合计至多 $2n^{7/16}=o(r)$ 个指数低于 $k/16$。这就证明了 (21)。

(21) 与式 (5) 在这个范围内具有相同的增长阶，但常数远未达到 (2) 的要求。更重要的是，**这部分整除性完全没有使用素数的特殊性。** 在 (11) 中把第一个权换成整个区间的常数 1，(18)、(19) 仍然逐字成立，而 (12) 的右端变为 $N-1-(w/a)^2 U_N$。因 $a/w\ge8$ 且 $U_N\le N-1$，它至少为 $63(N-1)/64$。这与下界门槛处的 (13) 不相容。

因此，单独依靠 (18) 不可能补上缺口。值得追求的额外信息须能区分真实权与这个常数权，例如由素数结构给出的更高精度的 2 进同余，或在奇模数处产生的独立消去。目前两者都未建立。
