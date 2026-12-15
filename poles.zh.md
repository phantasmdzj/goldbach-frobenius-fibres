# 算术张量的行列式与扩域和的极点

2026 年 12 月 15 日 · [返回《整数导数的平方类、局部 Frobenius 与固定和》](derivative.zh.md)

这里给出一条自足的证明链。目标是控制主笔记中的参数 $D$ 在各个局部剩余类上的 Fourier 变换。先让 $D$ 在每个扩域里跑遍，再比较同一序列的两种表示。最后说明这条证明如何给出短区间覆盖所用的特征和界。

工具有经典来源。矩阵来自 [Paley 的构造，可对照 Sin 的说明](https://people.clas.ufl.edu/sin/files/paley-hadamard.pdf#page=2)。在同一个行列式上比较各素数整除性与实数大小的做法参考[算术张量几何第 2 节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518)。扩域 Euler 乘积是经典的 [Hasse–Davenport 提升关系](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=10)。对同一个生成函数分开处理大小与重数的思路来自 [Lichtman 第 2 节](https://hexagonmath.org/pdf/2612.01398v1#page=3)。

## 1　每个素数贡献一半的秩亏损

设 $p$ 为奇素数，$\eta_p$ 是二次特征，零点取 0。对 $x\in\mathbb P^1(\mathbb F_p)$ 取代表 $v_x=(x,1)$，$v_\infty=(1,0)$，定义整数矩阵

```math
C_p(x,y)=\eta_p(\det(v_x,v_y)).
```

有限坐标上的块为 $\eta_p(x-y)$，无穷行在有限列上全为 1，无穷列在有限行上全为 $\eta_p(-1)$。每行平方长度是 $p$。

**模 $p$ 的秩。** 由 Euler 判别法，令 $a=(p-1)/2$，则

```math
C_p(x,y)\equiv (v_{x,1}v_{y,2}-v_{x,2}v_{y,1})^a\pmod p .
```

按二项式展开为 $a+1$ 个列向量与行向量的外积，故

```math
\operatorname{rank}_{\mathbb F_p}C_p\le(p+1)/2.
 \tag{1}
```

选用射影坐标使无穷行和列也包含在这个估计里。

**整数行列式非零。** 在有限坐标上的非零加性频率向量 $x\mapsto e_p(hx)$ 处补无穷坐标 0，其中 $e_p(t)=\exp(2\pi i t/p)$。它是 $C_p$ 的特征向量，特征值为
$\sum_x\eta_p(x)e_p(-hx)$。这个和非零。若它为零，多项式 $\sum_{j=0}^{p-1}\eta_p(j)T^j$ 就在一个本原 $p$ 次单位根处消失，只能是 $1+T+\cdots+T^{p-1}$ 的常数倍，和系数不恒定矛盾。其余二维空间由有限坐标上的常向量和无穷坐标向量张成，两者分别被送到对方的非零倍数。故 $C_p$ 可逆。这里没有预先引用 Gauss 和的大小。

**把所有素数的整除性放到同一个行列式上。** 对任意奇平方自由 $m>1$，令

```math
C=\bigotimes_{p\mid m} C_p,\qquad d=\prod_{p\mid m}(p+1).
```

对每个 $p\mid m$，由 (1) 及其余因子的维数上界，$C\bmod p$ 的秩至多 $d/2$。在模 $p$ 下作可逆列变换，再把变换提升为行列式与 $p$ 互素的整数矩阵，得到 $p^{d/2}\mid\det C$。另一方面每行的长度是 $\sqrt m$。由非零性及 Hadamard 不等式，

```math
\boxed{m^{d/2}\ \le\ |\det C|\ \le\ m^{d/2}.}
 \tag{2}
```

等号强迫所有行两两正交，$CC^\top=mI$。特别取 $m=p$ 得

```math
\left|\sum_{x\in\mathbb F_p}\eta_p(x)e_p(hx)\right|=\sqrt p
 \qquad(h\ne0).
 \tag{3}
```

在此例中，多素数的等号也能由各单素数的等号直接张量化。这里展示的是确实有效的算术行列式比较，并未宣称得到超出经典 Gauss 界的新估计。

## 2　第一种表示控制所有扩域上的增长

对 $p\mid n$，记 $\Delta_p=\Delta(n)\bmod p$，它是非零二次非剩余。令 $\eta_s$ 为 $\mathbb F_{p^s}$ 上的二次特征，$\psi_s(t)=e_p(\operatorname{Tr}_{\mathbb F_{p^s}/\mathbb F_p}t)$。下标 $p$ 在本节暂省略。设 $h\in\mathbb F_p$，写

```math
Z_{p,h}(s)=\sum_{t\ne0}\eta_s(t)
 \#\{u\ne0:tu^2=\Delta_p\}\,\psi_s(ht).
```

因为 $\eta_s(\Delta_p)=(-1)^s$，解数为 $1+(-1)^s\eta_s(t)$，故

```math
Z_{p,h}(s)=
 \begin{cases}
 (-1)^s(p^s-1),&h=0,\\
 G_{p,h}(s)-(-1)^s,&h\ne0,
 \end{cases}
 \qquad
 G_{p,h}(s)=\sum_t\eta_s(t)\psi_s(ht).
 \tag{4}
```

对 $h\ne0$，按平方映射的纤维计数，有

```math
G_{p,h}(s)=\sum_{y\in\mathbb F_{p^s}}\psi_s(hy^2).
```

取 $\mathbb F_p$ 基底。二次型 $y\mapsto\operatorname{Tr}(hy^2)$ 非退化，因为其双线性型为 $\operatorname{Tr}(2hyz)$，而有限域扩张可分，迹配对非退化。也可直接看出迹多项式 $z+z^p+\cdots+z^{p^{s-1}}$ 次数小于 $p^s$，不恒为零，且每个 $y\ne0$ 都使 $z\mapsto 2hyz$ 为双射。奇特征下将二次型对角化，得到 $s$ 个非零系数的一维二次和之积。由 (3)，

```math
|G_{p,h}(s)|=p^{s/2}.
```

把 (4) 按 $p\mid n$ 相乘，令 $c=\prod_{p\mid n,\ h_p\ne0}p$，可得

```math
|Z_{n,\boldsymbol h}(s)|\le
 \prod_{h_p=0}p^s\prod_{h_p\ne0}(p^{s/2}+1)
 \le C_{n,\boldsymbol h}\left(\frac n{\sqrt c}\right)^s.
 \tag{5}
```

右端常数可以取为 $\prod_{h_p\ne0}(1+p^{-1/2})$。本步只为确定收敛半径，允许常数依赖 $n,\boldsymbol h$，不能依赖 $s$。

## 3　第二种表示控制极点的个数与重数

现在单独推导 $G_{p,h}(s)$ 的幂和形式，暂时不使用 (3) 或 (5)。固定 $h\ne0$。对首一多项式 $f=T^j+a_1T^{j-1}+\cdots+a_j\in\mathbb F_p[T]$，$j\ge1$，令

```math
\rho(f)=\eta_p((-1)^j a_j)\,e_p(-h a_1),\qquad \rho(1)=1 .
```

这两个参数是根的乘积和根的和，所以 $\rho$ 乘性。由唯一分解，

```math
\mathcal L(z)=\sum_{f\ {\rm monic}}\rho(f)z^{\deg f}
 =\prod_{P\ {\rm monic\ irreducible}}(1-\rho(P)z^{\deg P})^{-1}.
```

$j\ge2$ 时 $a_1,a_j$ 独立变化，该次系数为零。一次项是 $G_{p,h}(1)$，故 $\mathcal L(z)=1+G_{p,h}(1)z$。

取形式对数导数，

```math
z\mathcal L'(z)/\mathcal L(z)=\sum_{s\ge1}G_{p,h}(s)z^s.
```

理由是不可约多项式 $P$ 的次数 $j$ 整除 $s$ 时，它的 $j$ 个根都在 $\mathbb F_{p^s}$ 中。每个根的迹变为原迹的 $s/j$ 倍，范数变为原范数的 $s/j$ 次幂，且二次特征可由范数拉回。故这些根共贡献 $j\rho(P)^{s/j}$，正好是 Euler 乘积的对应项。于是

```math
G_{p,h}(s)=-(-G_{p,h}(1))^s.
```

代回 (4)。当 $h=0$ 时局部和为 $(-p)^s-(-1)^s$，其余情形为 $-(-G_{p,h}(1))^s-(-1)^s$。每处至多两个带符号的幂。相乘并合并相等的底数，

```math
Z_{n,\boldsymbol h}(s)=\sum_\alpha m_\alpha\alpha^s,\qquad
 \sum_\alpha |m_\alpha|\le 2^{\omega(n)}.
 \tag{6}
```

**比较。** 由 (5)，$\sum_{s\ge1}Z_{n,\boldsymbol h}(s)z^s$ 在 $|z|<\sqrt c/n$ 内全纯。由 (6)，同一生成函数等于

```math
\sum_{\alpha}m_\alpha\frac{\alpha z}{1-\alpha z}.
```

合并后每个非零 $\alpha$ 且 $m_\alpha\ne0$ 都给出一个真实极点 $1/\alpha$。因此 $|\alpha|\le n/\sqrt c$，从而

```math
\boxed{|Z_{n,\boldsymbol h}(1)|\le2^{\omega(n)}\,n/\sqrt c.}
 \tag{7}
```

若 $h_p$ 全非零，就得到 $2^{\omega(n)}\sqrt n$。全零时则允许绝对值为 $n$ 的底数，主笔记式 (17) 说明它确实出现。

**这个模型与原论文的差别。** 本例在 $s=1$ 直接使用 (4) 与 (3) 可得更好的常数。两种表示与极点比较在这里完整成立，但并非证明经典 Gauss 界所必需。要产生新的消去，需要第一种表示在高次扩域上提供第二种表示本身看不出的增长限制。

## 4　回到普通整数区间

下面说明主笔记式 (9) 中两条估计如何只用上述基本块得到。对奇平方自由 $q>1$，非零素数频率的纯特征和 $G_{p,h}(1)$ 具有大小 $\sqrt p$，而零频时为零。前一个结论可直接由 (3) 取得，也可由第 3 节中 $G_{p,h}(s)$ 的单极点和第 2 节的增长界取得。按中国剩余定理，$\chi(x)=(x/q)$ 的所有完全 Fourier 和的模都至多 $\sqrt q$，常数项为零。

对整数区间 $I$ 作 Fourier 反演，删去完整周期，得

```math
\left|\sum_{x\in I}\chi(x)\right|
 \le\frac{\sqrt q}q\sum_{h=1}^{q-1}
 \min\left(q,\frac{q}{2\min(h,q-h)}\right)
 \ll\sqrt q\log(2q).
```

这里用了有限等比和的上界。若另乘一个模 4 或 8 的特征，按奇偶模数的中国剩余定理，只多一个绝对常数，前提是总特征非主。

再令 $b\ge1$ 为非平方数，写 $b=u^2 b_0$，其中 $b_0>1$ 平方自由。对奇数 $v$，

```math
(b/v)=1_{(v,u)=1}(b_0/v).
```

二次互反律给出 $(b_0/v)$ 为一个奇平方自由部分的 Jacobi 特征乘一个模 8 的因子，偶数处延拓为零。若 $b_0$ 有奇素因子，奇部已经是非主特征。若 $b_0=2$，模 8 的特征非主。故前段给出区间上界 $O(\sqrt{b_0}\log(2b_0))$。再对 $(v,u)=1$ 容斥，取 $v=dw$，每个奇数 $d\mid u$ 付出同样上界，偶数 $d$ 不贡献。利用 $\tau(u)\le u$，得到

```math
\left|\sum_{\substack{v\in I\\v\ {\rm odd}}}(b/v)\right|
 \ll\sqrt b\log(2b).
```

至此主笔记的覆盖定理可以不依赖额外的解析数论猜想。所有这些 Fourier 操作仍然是对平方类标签及其对偶变量所作，尚未把反射素数权放入同一个扩域迹中。
