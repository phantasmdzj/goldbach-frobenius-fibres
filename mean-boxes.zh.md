# 不假设乘性标签时，怎样控制多数移动配置

[研究首页](README.md) · [投影判据](projection-rule.zh.md) · [乘性标签下的逐点定理](affine-boxes.zh.md) · [反射与逐点反例](reflection-test.zh.md)

这里允许任意有界权。付出的代价是对位置的具体选择取平均。配置中哪些坐标必须相同仍然可以事先固定。一次矩形平均控制有符号均值，矩形相关的均方则控制例外位置的比例。两者的误差含义不同。

## 1　输入只是一张表

设 $G=\prod_{i=1}^m G_i$ 为有限阿贝尔群的积，$f:G\to[-1,1]$ 任意。固定[配置表](projection-rule.zh.md) $E$。对每个顶点 $(i,v)$ 独立均匀地抽取 $U_{i,v}\in G_i$，令

```math
 u_e=(U_{i,e_i})_{i=1}^m,\qquad
 C_w(U)=\mathbb E_{x\in G}w(x)\prod_{e\in E}
                      f(A_e(x+u_e)).
```

$|w|\le1$ 是事先给定的实权，$A_e$ 为逐坐标群自同构。对整数模 $q=\prod p_i$，可取 $G_i=\mathbb F_{p_i}$，$A_e$ 是乘以单位 $a_e$。此时 $b_e=a_e u_e$ 给出仿射式的截距。随机性在各个顶点上。若同一列的两个位置被指定相同，就始终用同一个变量。

记 $\iota_i:G_i\to G$ 为坐标嵌入。对非空坐标集 $S$，令 $t=|S|$，定义

```math
 \begin{aligned}
 R_S(h;f)&=\mathbb E_{x\in G}
   \prod_{\omega\in\{0,1\}^S}
      f\left(x+\sum_{i\in S}\omega_i\iota_i(h_i)\right),\\
 B_S(f)&=\mathbb E_{h} R_S(h;f),\\
 D_S(f)&=\mathbb E_{h}|R_S(h;f)|^2.
 \end{aligned}
 \tag{1}
```

这里的 $h_i$ 独立均匀，允许为零。映射 $(x_i,h_i)\mapsto(x_i,x_i+h_i)$ 是双射，故 $B_S$ 正是[投影判据 (3)](projection-rule.zh.md)的盒平均。两个坐标时 $R_S$ 是四点相关，$D_S$ 是它的均方，展开需要八个因子。

## 2　一次乘积差分就能控制例外比例

**定理。** 若 $S$ 能区分配置表中的一行 $e_*$，即没有别的行与它在 $S$ 上完全相同，那么

```math
 \boxed{
 \begin{aligned}
 |\mathbb E_U C_w(U)|&\le B_S(f)^{1/2^t},\\
 \mathbb E_U|C_w(U)|^2&\le D_S(f)^{1/2^t},\\
 \Pr_U(|C_w(U)|>\epsilon)&\le\epsilon^{-2}D_S(f)^{1/2^t}.
 \end{aligned}}
 \tag{2}
```

第一式只需将 $x$ 吸收到所有顶点变量。给定 $x$，把每列的每个 $U_{i,v}$ 都平移 $x_i$，联合分布不变。然后用投影判据，$A_e$ 只引入坐标置换。

第二式的关键是对任意实权 $f$ 都成立的恒等式。令 $\Delta_z f(y)=f(y)f(y+z)$，则

```math
 \boxed{\mathbb E_{z\in G} B_S(\Delta_z f)=D_S(f).}
 \tag{3}
```

将左侧写成对 $x,h,z$ 的平均。给定步长 $h$，两组角的起点 $x,x+z$ 独立均匀，而步长完全相同。这恰好给出右侧的平方。

现在展开 $C_w(U)^2$，两个起点写成 $x,x+z$。同样将 $x$ 吸收到顶点变量，得到

```math
 \mathbb E_U C_w(U)^2=
 \mathbb E_{z\in G}
 \left[(\mathbb E_x w(x)w(x+z))\,
 t_E\big(( (\Delta_{A_e z}f)\circ A_e )_e\big)\right].
```

第一因子模至多 1。对第二因子只需控制 $e_*$。由[投影判据 (5)](projection-rule.zh.md)、坐标置换不变性和 Jensen 不等式，

```math
 \mathbb E_U C_w(U)^2
 \le \big(\mathbb E_z B_S(\Delta_{A_{e_*} z} f)\big)^{1/2^t}.
```

因 $A_{e_*}$ 是自同构，(3) 给出第二式。第三式是 Markov 不等式。这个证明甚至允许各行使用不同的有界实函数，这时右侧只涉及被区分行的函数。

## 3　同一批好位置控制所有长区间

在整数模 $q$ 上，把每个剩余类按 $0,\ldots,q-1$ 排列。固定斜率、表和 $S$。对 $0<\eta,\epsilon\le1$ 有

```math
 \Pr_U\left(
 \sup_{\eta q\le |I|\le q}
 \left|\mathbb E_{x\in I}\prod_e f(A_e(x+u_e))\right|>\epsilon
 \right)
 \ll (\eta\epsilon)^{-3} D_S(f)^{1/2^t}.
 \tag{4}
```

证明。把每个前缀和除以 $q$，记为 $P_j$，$0\le j\le q$。相邻项的差至多 $1/q$。若某个循环区间违例，则某个前缀的模大于 $\eta\epsilon/3$，因为循环区间和至多由三个前缀和带符号相加。取间距 $\max(1,\lfloor q\eta\epsilon/8\rfloor)$ 的网格并补上终点。某个网格点的模超过 $\eta\epsilon/6$。网格点数为 $O((\eta\epsilon)^{-1})$，对每个前缀取 $w$ 为其指示函数，代入 (2) 后用并集界即得。

如果希望同一列的不同顶点严格取不同值，可条件于这个事件。其概率至少为

```math
 1-\sum_i \binom{v_i}{2}/|G_i|,
```

其中 $v_i$ 是本列的不同顶点数。原概率界除以条件事件的概率即可。对固定配置和所有群大小趋于无穷，这个因子为 $1+o(1)$。

例如在两个坐标上，若 $D_{\{1,2\}}=o(1)$，那么任取固定大小的无重行配置表，绝大多数符合指定重合关系的位置同时对所有长区间表现出消去。在更多坐标上，所有两列检验的均方为 $o(1)$ 就足以覆盖至多七行的任一无重行表。这里的“绝大多数”允许少数预先关心的位置全落入例外集。

## 4　平均四点值趋零为何仍可能误判

取 $G=\mathbb F_p^2$，$p$ 为趋于无穷的奇素数，定义

```math
 f(x,y)=\cos(2\pi xy/p).
```

这是一般乘积群的例子，不把两个相同素数处的坐标当成整数模 $p^2$ 的中国剩余分解。对非零 $a,b$，矩形平均满足

```math
 R(a,b)=\frac18\cos(2\pi ab/p)+O(1/p)
 \tag{5}
```

且误差一致。事实上，在固定 $y$ 后，对 $x$ 的乘积是频率 $y$ 和 $y+b$ 各自的两个余弦相乘。除去 $y=0,-b,-b/2$，两个频率非零且互不为正负，先对 $x$ 平均只留下

```math
 \tfrac14\cos(2\pi ay/p)\cos(2\pi a(y+b)/p).
```

再对 $y$ 平均即得 (5)。轴上退化步长的比例为 $O(1/p)$。所以

```math
 B_{\{1,2\}}(f)\to0,\qquad D_{\{1,2\}}(f)\to1/128.
```

不同步长可以有相反的符号。平均后看不到的相关，在多数位置的判断里不能忽略。

## 5　这个均方条件自身也能被检测

对给定 $S$，取配置表为 $S$ 上的完整立方体，其他列各有一个顶点，所有 $A_e$ 取恒等，$w=1$。吸收每一列的第一个顶点后，第二个顶点与第一个顶点的差恰好是均匀步长 $h_i$。所以该配置的 $\mathbb E_U C_1(U)^2$ **正好等于** $D_S(f)$。因此，要让所有可用 $S$ 区分出某一行的配置在均方意义消去，这个条件也是必要的。

(2) 的关键在于先对具体位置取平均。若要对任意移动位置作结论，须有独立理由把实际整数平均换成共享的独立输入。[乘性标签](affine-boxes.zh.md)提供一个这样的理由。[六点反例](reflection-test.zh.md)说明，直接去掉它会有何后果。
