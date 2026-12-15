# 把素数对计数转到整数二次方程的可解性

2026 年 12 月 15 日 · [导数与覆盖定理](derivative.zh.md) · [张量与极点证明](poles.zh.md)

## 1　为什么要改用非负条件

主笔记第 6 节说明，先对参数 $D$ 平均，带符号的纤维会在零频中完整保留 $\mu(n)$。这里用另一个性质。对一个奇素数，让它在一组二次扩张中全部分裂，每个独立的局部条件平均付出约一半的代价。对有两个不同素因子的整数，代价约为四分之一。把条件重复 $k$ 次，两个数量级之间的差距成为 $2^k$ 倍。

这里的重复指选取 $k$ 个独立标签，区别于对同一个 Frobenius 取 $k$ 次幂。所有误差都在原整数区间上证明，不假设不同素数的随机独立性。

**定理。** 对每个充分大的偶数 $N$，令

```math
L=\log(2N),\quad k=\lceil3\log_2 L\rceil,\quad K=2^k,\quad
 Y=\lceil L^{48}\rceil .
```

给定 $\mathbf D,\mathbf E\in\{1,\ldots,Y\}^k$，定义 $B_N(\mathbf D,\mathbf E)$ 为满足下列条件的有序整数对 $(x,y)$ 的个数，

```math
\begin{gathered}
 x+y=N,\qquad x,y>1\ \text{均为奇数},\\
 u_i^2-D_i=a_i x,\qquad v_i^2-E_i=b_i y
 \qquad (1\le i\le k),\\
 0\le u_i<x,\quad 0\le v_i<y,\qquad
 (u_i,x)=(v_i,y)=1
 \end{gathered}
 \tag{1}
```

其中只要求整数 $u_i,v_i,a_i,b_i$ **存在**。无论有多少解，每一对 $(x,y)$ 只计一次。记 $\mathcal I$ 为全部 $2k$ 个标签的平方类在 $\mathbb Q^\times/\mathbb Q^{\times 2}$ 中线性无关的元组集合，即任意非空子集的乘积都不是平方数。若 $r_{\mathbb P}(N)$ 计有序素数对，则

```math
\boxed{
 r_{\mathbb P}(N)=
 \frac{K^2}{Y^{2k}}\sum_{(\mathbf D,\mathbf E)\in\mathcal I}
 B_N(\mathbf D,\mathbf E)+O\!\left(\frac{N}{L^3}\right).
 }
 \tag{2}
```

把 $\mathcal I$ 换成全部元组同样成立。保留 $\mathcal I$ 时分母仍为 $Y^{2k}$。参数总数至多

```math
Y^{2k}=\exp\big(O((\log\log N)^2)\big)=N^{o(1)}.
```

(1) 没有在 $x,y$ 上预设素性、平方自由性或素因子个数。要保留单位条件和可解性投影。误差小于标准素数对主项的量级 $N/\log^2 N$，但大于单个表示。因此不能把 (2) 理解成与“至少存在一对”完全等价。

## 2　从非分裂纤维到分裂纤维

取奇数 $n>1$。定义

```math
I_D^+(n)=1_{\exists\,u\in(\mathbb Z/n)^\times,\ u^2=D},\qquad
 I_D^-(n)=1_{\forall p\mid n,\ (D/p)=-1}.
```

每个奇素数幂上，非零平方根在模数从 $p^a$ 升到 $p^{a+1}$ 时唯一提升，因为导数 $2u$ 可逆。于是正号等价于每个 $p\mid n$ 上均分裂，负号则与主笔记中平方自由数上的 $W_D(n)>0$ 一致。负号在有重素因子的整数上按上式定义，未沿用 $W_D(n)>0$。由中国剩余定理，对 $\epsilon=\pm1$，

```math
2^{\omega(n)} I_D^\epsilon(n)
 =1_{(D,n)=1}\prod_{p\mid n}\bigl(1+\epsilon(D/p)\bigr).
 \tag{3}
```

这两个选择分别来自二次覆盖上 Frobenius 的两个投影 $(1\pm F_{p,D})/2$。正号便于将条件写成整数二次方程。负号直接保留主笔记的局部方向。

令

```math
b_\epsilon(n)=\frac2Y\sum_{D\le Y} I_D^\epsilon(n),\qquad
 c(n)=2^{1-\omega(n)}\frac{\varphi(n)}n .
```

要用的估计为

```math
\boxed{\sum_{\substack{1<n\le X\\ n\ {\rm odd}}}
 |b_\epsilon(n)-c(n)|\ll X\log(2X)\log(2Y)Y^{-1/4}.}
 \tag{4}
```

它包括所有奇数。证明如下。将 (3) 展开为

```math
2^{\omega(n)}I_D^\epsilon(n)
 =\sum_{q\mid\operatorname{rad}n}
 \epsilon^{\omega(q)}(D/q)
 1_{(D,\,\operatorname{rad} n/q)=1}.
```

其中 $\operatorname{rad}n=\prod_{p\mid n}p$。$q=1$ 项平均为 $\varphi(n)/n+O(\tau(n)/Y)$。其余项对最后的互素指标容斥，若 $r\mid\operatorname{rad} n/q$，则 $qr\mid n$，故这样的 $n\le X$ 至多有 $X/(qr)$ 个。令 $U_r=\lfloor Y/r\rfloor$，利用主笔记式 (8) 得全部非平凡项在先对 $D$ 平均后的绝对值和至多

```math
X\sum_{r\le Y}\frac1{r^2}
 \sum_{\substack{1<q\le X\\q\ {\rm odd,\ squarefree}}}
 \frac{|S_q(U_r)|}{qU_r}
 \ll X\log(2X)\log(2Y)\,Y^{-1/4}.
```

因 $2^{1-\omega(n)}\le1$，这就证明了 (4)。这里没有假设 $n$ 本身平方自由。

## 3　两端同时取张量幂的代价

记 $\sum'$ 对 $x+y=N$ 且 $x,y>1$ 为奇数求和。无论两端选择哪一种符号，记相应的 $b$ 为 $b_1,b_2$。有 $0\le b_i\le2,\ 0\le c\le1$。由 $u^k$ 在 $[0,2]$ 上导数至多 $k2^{k-1}$ 及 (4)，

```math
\begin{aligned}
 &\left|\sum' b_1(x)^k b_2(y)^k-\sum' c(x)^k c(y)^k\right|\\
 &\qquad\ll kK^2 N L\log(2Y)Y^{-1/4}
 \ll N/L^3.
 \end{aligned}
 \tag{5}
```

最后一步使用 $L^3\le K<2L^3$，$Y\ge L^{48}$，故中间量实际为 $O(N(\log L)^2/L^5)$。这一步计入了异常点在另一端至多为 $K$ 的放大，未将两个单边平均误差直接相乘。

对 $c$ 分三种情况。

* 若有一端含两个不同的素因子，则该端 $c(n)^k\le2^{-k}=1/K$。总贡献至多 $N/K$。
* 至少一端是指数不小于 2 的素数幂，总贡献 $O(\sqrt N\log N)$，直接对指数求和即可。
* 两端均为奇素数时 $c(p)^k=(1-1/p)^k$，与 1 相差至多 $k/p$。合计误差 $O(k\log N)$。对偶数 $N>4$，素数对不含 2。

因此

```math
\sum' c(x)^kc(y)^k=r_{\mathbb P}(N)+O(N/L^3).
 \tag{6}
```

两端取正号，展开 (5) 中的幂，得到 (2) 的全元组版本。两端取负号或异号，改用相应的局部条件，结论仍成立。

**去掉相关的标签。** 固定一个非空的标签下标集合。固定除该集合中某一标签以外的所有整数后，要使该集合的乘积为平方数，最后一个标签的平方自由部分已被指定，至多有 $\sqrt Y$ 个选择。并集界表明相关元组占比至多 $2^{2k}/\sqrt Y=K^2/\sqrt Y$。由 $B_N\le N$，删去这些元组对 (2) 的影响至多 $NK^4/\sqrt Y=O(N/L^{12})$。证毕。

## 4　代数对象与极点所测量的量

限定 $(\mathbf D,\mathbf E)\in\mathcal I$。可把 (1) 的投影计数写为一个**无除法的矩阵秩**。令矩阵 $M$ 的行标为允许的 $(x,y)$，列标为可能的整数见证 $(u_i,v_i,a_i,b_i)_{1\le i\le k}$。可把根变量限制在 $[0,N)$，商变量的绝对值限制为 $N^2+Y$，故矩阵有限。在满足 (1) 的位置填 1，其他位置填 0。

每个 $D_i$ 都不是平方数，故 $a_i\ne0$。一个非零列由 $x=(u_i^2-D_i)/a_i$ 唯一确定所在行。于是非空行的支撑两两不交，对任意域 $\mathbb K$ 都有

```math
\boxed{\operatorname{rank}_{\mathbb K}M=B_N(\mathbf D,\mathbf E).}
 \tag{7}
```

这给出投影的准确线性代数表示。同时也说明，直接把 $M$ 模素数约化不会产生秩下降。

记 $G=K^{-2}MM^\top$。每个可解的单位平方根同余模奇数 $x$ 恰有 $2^{\omega(x)}$ 个根，每个根又唯一确定商变量。故 $G$ 是整数对角矩阵，且

```math
G_{(x,y),(x,y)}=
 \begin{cases}
 K^{\omega(x)+\omega(y)-2},&(x,y)\text{ 满足 (1)},\\
 0,&\text{否则}.
 \end{cases}
 \tag{8}
```

这也给出把所有见证一起计数时会产生的确切偏差。$x,y$ 的不同素因子越多，可解时产生的见证数越大。若让每个标签分别跑完模其对应加数的完整周期，见证的重数恰好抵消局部分裂比例中的因子 $2^{-k(\omega(x)+\omega(y))}$。对短标签区间，不能把 (4) 的平均误差直接乘以这样大的重数。

**2 进信息与极点。** 令 $B_j$ 计满足 (1) 且 $\omega(x)+\omega(y)-2=j$ 的行。因为 $K$ 为 2 的幂，

```math
\operatorname{rank}_{\mathbb F_2}(G\bmod2)=B_0,\qquad
 \operatorname{rank}_{\mathbb Q}G=\sum_j B_j.
```

此处先在整数上除以 $K^2$，再作模 2 约化。不能对已约化的 $MM^\top$ 做这次除法。进一步有形式恒等式

```math
\sum_{s\ge1}\operatorname{tr}(G^s)z^s
 =\sum_{j\ge0}B_j\,\frac{K^j z}{1-K^jz}.
 \tag{9}
```

极点 $z=1$ 的系数 $B_0$ 正好计两端都是素数幂的可解行，通常意义的留数为 $-B_0$。真正需要的素数对在这里，其他极点的底数更大。仅靠控制谱半径得不到这个极点的重数下界。

### 一个可以无条件得到的平均秩比较

将 (5) 的误差估计限制在 $\omega(x)+\omega(y)\ge3$ 的行上仍然成立，因为用的是逐项绝对值界。这些行在 (6) 中贡献至多 $N/K$。由此

```math
0\le \frac1{Y^{2k}}\sum_{\mathcal I}
 \bigl(\operatorname{rank}_{\mathbb Q}G-
       \operatorname{rank}_{\mathbb F_2}(G\bmod2)\bigr)
 \ll \frac{N}{K^3}.
 \tag{10}
```

这里 $K\asymp L^3$。它控制了两种秩的差，仍然允许两者都为零。它对大秩的证明有用的前提，是有一条独立的有理秩下界。

## 5　这给原题留下的具体问题

若能证明存在绝对常数 $c_0>0$，使每个充分大的偶数满足

```math
\boxed{\frac{1}{Y^{2k}}\sum_{\mathcal I}
 \operatorname{rank}_{\mathbb Q} M\ \ge\
 c_0 \frac{N}{K^2\log^2 N},}
 \tag{11}
```

则 (2) 推出 $r_{\mathbb P}(N)\gg N/\log^2 N$。反过来这样的素数对下界也推出 (11)，所以这仍是同强度的目标。

### 直接在加数上作扩域，会看见哪些极点？

还有一种更接近 Frobenius 的操作。对固定的 $\mathbf D,\mathbf E$，先限制到每个 $D_i$ 与 $x$ 互素、每个 $E_i$ 与 $y$ 互素的行，记这样的行数为 $U$。在每个 $p\mid x$ 上令 $F$ 作用于所有 $X^2-D_i$ 的根集，在每个 $p\mid y$ 上也对 $X^2-E_i$ 这样做。即使有共同的素数，两边的根集也分别取。令 $\mathcal R_{x,y}$ 为这些二元素集合的笛卡尔积。定义归一化的固定点计数

```math
T(s)=\sum_{\text{上述行}}\frac{\#\operatorname{Fix}(F^s\mid\mathcal R_{x,y})}
 {|\mathcal R_{x,y}|}.
```

每个因子上的置换只有恒等和对换两种。因此当 $s$ 为奇数，$T(s)=B_N(\mathbf D,\mathbf E)=:B$，当 $s$ 为偶数，$T(s)=U$。它的生成函数精确为

```math
\sum_{s\ge1} T(s)z^s
 =\frac{U+B}{2}\frac{z}{1-z}
  +\frac{U-B}{2}\frac{-z}{1+z}.
 \tag{12}
```

这是真实的局部 Frobenius 在同一批整数上的迭代。若只知道增长率和两项重数之和，就只知道极点位于单位圆上、两项系数之和为 $U$。需要的 $B$ 恰好是两项系数之差。极端的 $B=0$ 也满足这些信息。这说明同样的极点论证从局部频率转回加数时，具体丢失的是哪一个量。式 (9) 的幂次计数和这里的扩域固定点计数使用不同的迭代，不能直接比较它们的极点。

**值得继续的环节是投影。** 需要估计有多少个不同的 $x$ 使得整组二次方程有整数解。若只能控制不区分 $x$ 的解总数，式 (8) 说明损失出现在哪里。若直接估计 $B_0$，又把素数幂层作为待证输入。理想的第二种表示应在不同 $x$ 之间建立关系，并在计入每行全部见证之前控制投影大小。[主笔记中的局部扩域比较](poles.zh.md)尚未提供这种全局表示。

本笔记给出的新推导是短范围内的非负投影公式及其误差与秩比较。它使用了主笔记的特征和估计，未使用哥德巴赫猜想，也未证明 (11)。公式中的投影秩和局部扩域迹是不同的对象。没有声称二者已经组成控制同一个整数固定和的两套全局迹公式。
