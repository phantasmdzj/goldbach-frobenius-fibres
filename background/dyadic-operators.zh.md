# 固定和上的反交换算子能由哪些伸缩构造？

2026 年 12 月 15 日 · 研究笔记一　｜　[笔记二 · 只用有限个奇次迹](finite-traces.zh.md)

沿用[结式引理](resultant.md)的张量积矩阵。以下结论均为纸笔推导，尚未形式化或核对优先权。

**问题。** 对给定的固定和矩阵 $A_N$，希望在奇素数 $\ell$ 上找到一个余秩小的 $D$，使 $DA_N+A_ND=0$。哪些来自算术的操作可以做到？

* 在 $N=2^k$ 上，奇数伸缩、固定和反射、对角乘子及其线性组合与复合，都无法在 Liouville 矩阵的有效坐标上产生非零反交换算子。证明允许每个 $v_2$ 层内的任意线性变换。
* 改为跨层操作后，可以给出一个余秩至多 16 的构造。它适用于一对具体的乘性函数。
* 对两边相同的完全乘性符号函数，特别是 Liouville 函数，在所有大二次幂上，不能用连续小块内的任意操作加低秩修正得到高秩反交换。每个区块都可以单独选择矩阵，辅助素数也可随目标改变。证明比较 $N$ 和 $N/b$ 两个尺度。

这些结论适用于下文规定的核矩阵、坐标顺序和算子类别。它们不给出新的 Liouville 相关和上界，也没有排除其他矩阵或笔记二的有限阶条件。

## 1　记号与行列式保留的信息

令 $N=2^k$，下标按自然二进制顺序从 0 开始，最低位放在张量积最右侧。写

```math
B=\begin{pmatrix}1&1\\-1&1\end{pmatrix},\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 H_N=B^{\otimes k},\qquad H_1=(1).
```

有 $B=I+J$，$H_NH_N^\top=NI$，对角元全为 1。记 $S_N=\{1,\ldots,N-1\}$，$E=I-e_0e_0^\top$。在 $S_N$ 上令 $f(x),g(N-x)\in\{\pm1\}$，在 0 处两边都补零。原来的矩阵为

```math
A_N=\operatorname{diag}(f(x))H_N\operatorname{diag}(g(N-x)),\qquad
 h_N(x)=f(x)g(N-x),\quad h_N(0)=0.
```

取可逆对角阵 $F$，在 $S_N$ 上用 $f(x)$，在 0 处用 1，则

```math
T_N:=F^{-1}A_NF=E H_N\operatorname{diag}(h_N).
 \tag{1}
```

所以 $\operatorname{tr} A_N=\sum_{x\in S_N} h_N(x)$，且 $\|A_N\|_{\rm op}\le\sqrt N$。在奇特征下，相似变换保留秩和反交换关系。下文涉及与某个给定矩阵的秩距离时，一律在 (1) 的坐标中计算。

更一般地，即使 $f,g$ 有零点，利用 $\det(I-UV)=\det(I-VU)$ 仍有

```math
\det(I-zA_N)=\det(I-zH_N\operatorname{diag}(h_N)).
 \tag{2}
```

**单看这个行列式，两个权重只能以逐点乘积出现。** 若想分别使用两端的乘法性，就要在得到行列式恒等式以前使用它们，或改用别的矩阵。

以下反复用到一个事实。删去 $H_m$ 的第 0 行、第 0 列得到 $H_m^*$。当 $m\ge2$ 为二次幂时，

```math
\det H_m^*=\det H_m\,(H_m^{-1})_{00}=\det H_m/m.
```

所以 $H_m^*$ 在每个奇特征下都可逆。由此 (1) 在 $S_N$ 上的主块可逆，0 坐标是单独的零块。任何反交换算子的两个交叉块都为零。

## 2　保留 $v_2$ 的算子必须消失

这里 $v_2(x)$ 是满足 $2^j\mid x$ 的最大整数 $j$。称算子保留各层，是指它只在 $v_2(x)=v_2(y)$ 时允许有非零矩阵元，0 坐标另列。

**命题 1。** 在任意奇特征域上，若 $D$ 保留各层且 $DT_N+T_ND=0$，则 $D|_{S_N}=0$，因而 $\operatorname{rank}D\le1$。结论允许 $S_N$ 上任意非零的 $h_N(x)$。

**证明。** 对 $k$ 归纳。$k=1$ 时有效矩阵是一个非零标量，结论来自特征不为 2。

设 $N=2m$，$m\ge2$。把有效坐标按非零偶数 $2i$ 和奇数 $2i+1$ 排列。算子分成 $D_e,D_o$ 两块。偶偶块为 $H_m^*\operatorname{diag}(h_N(2i))$，故归纳假设给出 $D_e=0$。令

```math
C=H_m\operatorname{diag}(h_N(2i+1))_{0\le i<m},
 \qquad L: \mathbb F^m\longrightarrow\mathbb F^{m-1}
```

中的 $L$ 删去第 0 个坐标。由 $H_{2m}=H_m\otimes B$，奇奇块为 $C$，偶行奇列块为 $LC$。反交换关系给出

```math
LCD_o=0,\qquad CD_o=-D_oC.
```

令 $U=\operatorname{im}D_o$。第二式及 $C$ 可逆给出 $CU=U$，第一式给出 $CU\subseteq\ker L=\langle e_0\rangle$。然而 $Ce_0$ 每个坐标均非零，$m\ge2$，所以这条直线不可能是 $C$ 的不变子空间。于是 $U=0$，归纳完成。

**算术含义。** 当 $N=2^k$ 时，$v_2(N-x)=v_2(x)$。乘奇数后模 $N$ 约化、乘奇数并在区间外截断，以及这些操作的转置，均保留各层。对角乘子也保留各层。它们生成的整个矩阵代数都受命题 1 限制，换辅助素数无济于事。在 $\mathbb F_\ell$ 上对系数取 $\ell$ 次幂也没有变化。乘 2、非对角的跨层变换、另选核矩阵，以及有大量零点的 Möbius 或素数权，均须另作分析。

**允许跨层的单个带权部分置换。** 考虑在每一行、每一列都至多有一个非零元的 $D$，暂不限制其是否保留各层。这涵盖单次截断的乘 2 操作。限制到 $S_N$ 后，若 $D$ 有零列又有非零列，$\ker D$ 就是非空真坐标子空间。反交换要求它在有效矩阵下不变，但有效矩阵的每个元素都非零，矛盾。若没有零列，$D$ 就可逆，迫使有效矩阵与其相反数相似。它的维数 $N-1$ 为奇数且行列式非零，取行列式即矛盾。故这类算子也只能在 0 坐标上非零。此论证不适用于若干跨层部分置换之和。

## 3　一个能跨层的乘性例子

写 $u(n)=n/2^{v_2(n)}$，奇数上的实特征 $\chi_4(u)=(-1)^{(u-1)/2}$。取

```math
f(n)=\chi_4(u(n)),\qquad g(n)=(-1)^{n-1}\chi_4(u(n)).
```

前者完全乘性。因互素的两个整数至多一个为偶数，后者乘性。取 $k\ge2$。若 $x\ne N/2$，设 $v=v_2(x)=v_2(N-x)$，则

```math
u(x)+u(N-x)=2^{k-v}\equiv0\pmod4.
```

因此这两个奇数的 $\chi_4$ 值相反，得到

```math
h_N(x)=(-1)^x\quad(x\in S_N,\ x\ne N/2),\qquad h_N(N/2)=-1.
```

直接求和为 $-3$。这个值给出了独立核对，下面要构造的是矩阵层面的反交换关系。

**命题 2。** 对每个这样的 $N$，在有理数域以及除有限个例外外的奇素数上，存在 $\operatorname{rank}D\ge N-16$ 且 $DT_N+T_ND=0$ 的算子。例外素数集合可以依赖 $N$。

**构造。** 令 $m=N/2$，先去掉补零与中点的两处修正，得到

```math
T^\circ=H_m\otimes K,\qquad
 K=B\operatorname{diag}(1,-1)=\begin{pmatrix}1&-1\\-1&-1\end{pmatrix}.
```

直接相乘可见 $JK+KJ=0$。因此 $I_m\otimes J$ 在相邻的偶、奇坐标间交换并改变一个符号，可以反交换。现在需要使算子同时避开 0 和 $N/2$，且仍然满足等式。

由 $B^4=-4I$ 有 $H_m^4=(-1)^{k-1}m^2I$。取

```math
W=\operatorname{span}_{\mathbb Q}
 \{H_m^j e_i:\ i=0,m/2,\ 0\le j\le3\}.
```

维数至多 8，且 $H_m W=W$。因 $H_m^\top=mH_m^{-1}$，正交补也不变。到 $W^\perp$ 的正交投影 $Q$ 有有理系数，且 $QH_m=H_mQ$。于是

```math
\boxed{D=Q\otimes J,\qquad DT^\circ+T^\circ D=0,\quad
 \operatorname{rank}D\ge N-16.}
```

$D$ 在第 0 和 $N/2$ 个坐标的行与列都为零。实际的 $T_N$ 由 $T^\circ$ 左乘 $E$，右乘一个在 0 处取 0、在 $N/2$ 处取 $-1$、其余处取 1 的对角阵得到。二者都和 $D$ 交换，故结论成立。把 $D$ 用 $F$ 共轭回去即得原坐标的解。避开分母和某个满秩子式分子的素因子即可约化。

这里可利用的结构是相邻坐标具有统一的符号模式，且少数例外坐标在 $H_m$ 下只生成有界维数的空间。对一般乘性函数，两项性质需要分别证明。

## 4　两个尺度排除重复的小块

现在改用同一个完全乘性函数 $f=g: \mathbb N\to\{\pm1\}$，例如 $\lambda(n)=(-1)^{\Omega(n)}$，其中 $\Omega$ 按重数计素因子。写 $h_n(x)=f(x)f(n-x)$。对 $N=bm$ 有

```math
h_N(N-x)=h_N(x),\qquad h_N(bj)=f(b)^2 h_m(j)=h_m(j).
 \tag{3}
```

整个证明仅用这两条关系和非零符号值。

**命题 3。** 设 $N,b,m,c$ 为二次幂，$N=bm$，$b,c\ge2$，$c\mid m$。在目标 $N,m$ 处分别取任意奇特征域，允许不同。令 $D_N,D_m$ 分别与 $T_N,T_m$ 反交换。对任意可逆的 $b$ 阶矩阵 $C_N$ 及可逆的 $c$ 阶矩阵 $C_m$，记

```math
t_N=\operatorname{rank}(D_N-I_m\otimes C_N),\qquad
 t_m=\operatorname{rank}(D_m-I_{m/c}\otimes C_m).
```

则

```math
\boxed{4t_N+2t_m\ \ge\ \frac{N}{bc}-1.}
 \tag{4}
```

这里 $t_n$ 是到指定重复矩阵的秩距离，和 $D_n$ 自己的余秩是两个不同的量。

**第一步，算子等式强迫许多局部和为零。** 令

```math
L_j=H_b\operatorname{diag}(h_N(bj+i))_{0\le i<b},\qquad
 s_j=\sum_{i=0}^{b-1}h_N(bj+i),\qquad 1\le j<m .
```

跳过含补零点的首块。设 $e_N$ 是这些 $s_j$ 在目标 $N$ 的域中非零的个数。把 $U=I_m\otimes C_N$ 与 $T_N$ 的反交换子限制到行列块 $1,\ldots,m-1$，恰得

```math
(H_m^*\otimes I_b)\,
 \operatorname{blockdiag}_{1\le j<m}(C_N L_j+L_j C_N).
```

左因子可逆。若某块为零，由 $C_N$ 可逆可知 $L_j$ 与 $-L_j$ 相似，故 $s_j=\operatorname{tr}L_j=0$。于是

```math
e_N\le\operatorname{rank}(UT_N+T_NU)
 \le 2\operatorname{rank}(U-D_N)=2t_N.
 \tag{5}
```

同理有 $e_m\le2t_m$，按长度 $c$ 分块并在另一个域中计算。

**第二步，反射把块和变成相邻差。** 对 $1\le j\le m-2$，把第 $m-1-j$ 块反射过来，恰得到第 $j$ 块右移一格。因此在整数中有

```math
\boxed{s_j-s_{m-1-j}=h_N(bj)-h_N(b(j+1))=h_m(j)-h_m(j+1).}
 \tag{6}
```

右端只能为 $0,\pm2$。若两块的和在目标 $N$ 的域中均为零，两个符号在整数中就必相等。故 $h_m(1),\ldots,h_m(m-1)$ 的相邻变号次数至多 $2e_N$。

**第三步，小尺度需要足够多的变号。** 在目标 $m$ 上，除首块以外的 $m/c-1$ 块中，有 $m/c-1-e_m$ 块的和为零。每个这样的块内部至少有一次变号，因为常值块的和为 $\pm c$，任何奇特征都无法把它变为零。这些内部相邻对互不重叠。合并即得

```math
m/c-1-e_m\le2e_N,\qquad m/c-1\le4t_N+2t_m.
```

这也解释了为什么两处不必使用同一个辅助素数。

**一个直接推论。** 若 $b=c$ 固定，则两尺度中至少一个秩距离不小于 $(N/b^2-1)/6$。若把小矩阵换成奇异矩阵，重复矩阵的余秩至少为块数 $N/b$，与余秩为 $r_N$ 的矩阵之间的秩距离至少是 $N/b-r_N$。所以固定块长时，允许奇异小矩阵也无法同时做到 $r_N=o(N)$ 和 $t_N=o(N)$ 并覆盖全部大二次幂。

### 对第 3 节换位算子的加强

若两处都取 $b=c=2,\ C_N=C_m=J$，可把 (4) 加强为

```math
\boxed{t_N+t_{N/2}\ge N/4-1.}
 \tag{7}
```

事实上每个非零和的完整二元块有两个相同符号，此时 $L_j=\pm B$，反交换子为 $\pm2BJ$，秩为 2。于是 (5) 加强成 $e_N\le t_N$，小尺度同理。小尺度每个零和二元块都在 $j=2i$ 处发生变号。式 (6) 要求大尺度编号 $2i$ 或 $m-1-2i$ 中至少一个为异常块。前者为偶数，后者为奇数，不同 $i$ 对应的这批二元集合两两不交。故 $m/2-1-e_m\le e_N$，得证。

这排除了将第 3 节中 $I_m\otimes J$ 加有界秩修正的办法统一推广到 $\lambda$ 自相关。第 3 节用的是两种不同的乘性函数，不满足 (3) 的整套假设。

## 5　即使每个小块都能独立选择

第 4 节假定每个连续区块都用同一个 $C_N$。这节去掉这个限制。为避免混淆，仍用 $r_N=N-\operatorname{rank}D_N$ 表示余秩，另设

```math
U_N=\operatorname{blockdiag}(C_0,\ldots,C_{m-1}),\qquad
 u_N=\operatorname{rank}(D_N-U_N),
```

其中每块长 $b$，各 $C_i$ 任意，可以奇异。$U_N$ 在本节只是一个比较矩阵，不要求反交换。小尺度 $m=N/b$ 处同样取块长 $c$ 和任意的 $U_m$。

**命题 4。** 在命题 3 的算术假设下，

```math
\boxed{
 4(r_N+6u_N)+2(r_m+6u_m)\ \ge\ \frac{N}{bc}-49 .
 }
 \tag{8}
```

因为对角共轭仍将任意分块对角阵送到同一分块下的分块对角阵，这个结论在 $A_N$ 和 $T_N$ 坐标中都成立。

**证明。** 先在一个尺度上工作，省略下标 $N$。将 $h(0)$ 暂改为 1，得 $\widetilde h$。补全矩阵

```math
X=H_N\operatorname{diag}(\widetilde h)
  =(H_m\otimes I_b)\Delta,\qquad
 \Delta=(I_m\otimes H_b)\operatorname{diag}(\widetilde h)
```

可逆，$\Delta$ 是分块对角阵。由于 $T_N=EXE$，矩阵 $X-T_N$ 只改动一行与一列，秩至多 2。利用 $DT_N+T_ND=0$ 得

```math
Z=(UX+XU)X^{-1}=U+XUX^{-1},\qquad
 \operatorname{rank}Z\le 2u+4.
```

这里 $\operatorname{rank}(UT_N+T_NU)\le2u$，另外两项各至多付出 2。

把 $0,\ldots,m-1$ 看成二进制向量。对每个向量 $a$，令 $P_a$ 将区块 $i$ 平移到 $i\oplus a$，其中 $\oplus$ 为按位异或，块内坐标不变。按位展开可见

```math
(H_m)_{ij}=(-1)^{|i|+i\cdot j},\qquad
 P_a(H_m\otimes I_b)
 =(H_m\otimes I_b)
 \bigl(\operatorname{diag}_j((-1)^{|a|+a\cdot j})\otimes I_b\bigr),
```

其中 $|i|$ 计 1 的个数，内积按模 2 计算。右端最后一个因子在每个区块上都是标量，故与 $\Delta U\Delta^{-1}$ 交换。因此 $XUX^{-1}$ 在所有 $P_a$ 共轭下不变。相减给出

```math
\sum_i\operatorname{rank}(C_i-C_{i\oplus a})
 =\operatorname{rank}(U-P_aUP_a^{-1})
 =\operatorname{rank}(Z-P_aZP_a^{-1})\le4u+8.
```

对所有 $a$ 取平均，并用 $\operatorname{corank}U\le r+u$，得到

```math
\frac1m\sum_j\left(
 \sum_i\operatorname{rank}(C_i-C_j)+
 m\operatorname{corank}C_j\right)
 \le 4u+8+\operatorname{corank}U\le r+5u+8 .
```

选取括号中不超过平均值的一项。通过行列等价变换把 $C_j$ 化到 $\operatorname{diag}(I,0)$，把零块改为单位阵后再变回去，可得到一个可逆 $C$，使 $\operatorname{rank}(C-C_j)=\operatorname{corank}C_j$。于是

```math
\operatorname{rank}(D-I_m\otimes C)
 \le u+\sum_i\operatorname{rank}(C_i-C_j)+m\operatorname{corank}C_j
 \le r+6u+8.
 \tag{9}
```

在两处尺度使用 (9) 再代入 (4)，即得 (8)。

**含义。** 固定 $b=c$，若对所有大二次幂都能找到余秩 $o(N)$ 的反交换算子，便不可能同时使它们与这些任意分块对角阵的秩距离为 $o(N)$。这要求算子在不同区块间传递足够多的线性独立方向。即使区块内部完全自由，或者各个辅助素数上分别构造算子，结论仍然成立。

这个限制也适用于增长的块长。举例来说，假定每个大二次幂 $N$ 都选一个二次幂 $2\le b_N\le N^{1/4}$，且 $r_N+u_N=o(\sqrt N)$。令 $b=b_N,\ m=N/b,\ c=b_m$。则 $bc\le N^{1/2}$，式 (8) 的右边至少为 $\sqrt N-49$，左边却是 $o(\sqrt N)$，矛盾。这个推论仍未排除跨区块的算子。

## 6　研究判断

命题 1、3、4 排除了具体构造，命题 2 验证了跨层反交换可以真实发生。这些结果没有推出哥德巴赫下界，亦未断言所有高秩反交换算子都不存在。尤其是式 (8) 联合限制余秩与分块近似的秩误差，不能读成仅对余秩的下界。

若继续研究完整反交换方程，值得考虑能同时混合不同 $v_2$ 层和不同连续区块的变换。更低的要求见[笔记二](finite-traces.zh.md)，其中用少量特征多项式系数和一个复圆周积分代替完整反交换。那里也列出了逐点素数对下界所需的精度。
