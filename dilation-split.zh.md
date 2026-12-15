# 移动平移与反射的分解，乘性检验端与仿射坐标

[研究首页](README.md) · [检验阶数与素数坐标的范围](local-order.zh.md) · [此前的四点转移](affine-boxes.zh.md)

给定一段有界数据 $f(1),\ldots,f(X)$，能否同时预测它和所有有界乘性函数在所有移动平移与反射下的相关？这里给出一个有限分解。允许用原函数在其他位置的值作坐标。我们还可以预先指定一批位置，禁止读任何以它们为零点的仿射式。

证明将 [Kátai–Bourgain–Sarnak–Ziegler 正交性判据](https://terrytao.wordpress.com/2011/11/21/the-bourgain-sarnak-ziegler-orthogonality-criterion/)中的素数伸缩与[条件期望的能量增量法](https://arxiv.org/abs/0707.4269)结合。下文完整推导所用的定量形式与坐标限制。未做优先权判断。

## 1　分解定理

固定 $0<\varepsilon<1$ 和整数 $r\ge1$。记 $[X]=\{1,\ldots,X\}$，定义在 $[X]$ 上的 $f,s,u$ 在这个区间以外补零。乘性函数定义在全部正整数上。在下式中用 $X$ 归一化，包括短区间。令

```math
 \mathcal D_X(u)=
 \sup_{\substack{b\in\mathbb Z\setminus\{0\},\ \sigma=\pm1\\
                   J\subset[X]\ \text{为区间}\\
                   m\ \text{乘性},\ |m|\le1}}
 \left|\frac1X\sum_{n\in J}m(n)u(b+\sigma n)\right| .
 \tag{1}
```

允许复值 $m$，只要求互素时乘性。固定和 $x+n=N$ 取 $b=N,\sigma=-1$。平移 $x=n+h$ 取 $b=h,\sigma=1$。排除 $b=0$ 的实质是排除原位自检。

**定理。** 存在只依赖 $\varepsilon,r$ 的有限常数 $C,X_0$。对每个 $X\ge X_0$、每个实函数 $f:[X]\to[-1,1]$、每个含 $0$ 且至多有 $r$ 个元素的集合 $F\subset\mathbb Q$，可以构造

```math
 s(x)=W(c_1(x),\ldots,c_D(x))=\mathbb E[f\mid c_1,\ldots,c_D](x),
 \qquad u=f-s,\qquad \boxed{\mathcal D_X(u)\le\varepsilon}.
 \tag{2}
```

这里 $D\le C$，每个坐标至多取 $C$ 个值，$|s|\le1$。**同一个 $s$ 适用于式 (1) 的所有检验**，包括预先放入 $F$ 的非零中心。$W$ 是标号相同的一组整数上 $f$ 的平均值。坐标限于两类。

* 区间指示和同余条件。模数至多为 $C$。
* 在一个由第一类坐标指定的定义域内（所用条件全部计入 $D$），读一次 $f(L(x))$ 并量化到误差 $\delta=\varepsilon^2/1024$，域外记缺值。映射 $L(x)=a x+c$ 的系数有理，$a>0$，$a\ne1$，$a$ 的既约分子分母均至多为 $C$，且对所有 $z\in F$ 都有 $L(z)\ne0$。定义域保证 $L(x)$ 是 $[X]$ 中的整数。

斜率和坐标数量有一致界。截距和区间端点允许随尺度移动。构造最多做 $\lceil128\varepsilon^{-2}\rceil$ 轮细化，每轮可能加入很多坐标。这里没有给出实用的张量尺寸。

取 $F=\{0,N\}$。每条读取式既不能是 $c x$，也不能是 $c(N-x)$。斜率还排除了平移和反射本身。两条不同的式子仍可能在孤立整数处取同一个值。坐标可以依赖 $f$，表中也要用 $f$ 计算平均值。若把“局部”限定为 $x$ 自己在有限个素数处的剩余类，这个结论就不适用。

## 2　大相关迫使许多素数对同时出现

下面的估计也可独立使用。给定正整数 $D_0$，在有限多个二进区间 $[R_j,2R_j)$，$R_j=2^j$，各选一组素数 $\mathcal P_j$。记

```math
 \begin{gathered}
 M_j=|\mathcal P_j|\ge 1024D_0/\varepsilon^2,\qquad
 \mathcal P=\bigcup_j\mathcal P_j,\qquad
 H=\sum_{p\in\mathcal P}\frac1p\ge1024/\varepsilon^2,\\
 \omega(n)=\sum_{p\in\mathcal P}\mathbf1_{p\mid n},
 \qquad X\ge2|\mathcal P|.
 \end{gathered}
```

这些组可以预先选定。素数倒数和发散，而每组素数不足给定常数的那些二进区间总共只贡献一个收敛的几何级数。下文 $\omega$ 只统计所选素数。

令 $U:[X]\to[-2,2]$，域外补零。设某个有界乘性函数 $m$ 满足 $|m|\le1$ 和 $|\sum_{n\le X}m(n)U(n)|>\varepsilon X$。定义

```math
 B_j(t)=\sum_{p\in\mathcal P_j}m(p)U(pt),\qquad
 Q=\frac1X\sum_j\frac1{M_j}\sum_{1\le t\le X/R_j}|B_j(t)|^2.
```

则

```math
 \boxed{ Q\ge\varepsilon^2 H/8 .}
 \tag{3}
```

确实，展开平方并对整除事件计数，得

```math
 \mathbb E\omega\ge H-|\mathcal P|/X,\quad
 \mathbb E\omega^2\le H^2+H,\quad
 \mathbb E(\omega-H)^2\le2H ,
```

其中平均在 $[X]$ 上。把 $H\sum mU$ 中的常量 $H$ 换成 $\omega(n)$，误差至多 $2X\sqrt{2H}$。再写 $n=pt$，用 $m(p)m(t)$ 代替 $m(pt)$，只有 $p\mid t$ 时可能不同。误差至多 $4X\sum_p p^{-2}\le4X$。所以

```math
 \left|\sum_j\sum_{t\le X/R_j} m(t)B_j(t)\right|
 \ge \varepsilon HX/2.
```

Cauchy–Schwarz 给出的平方上界为
$(\sum_j M_j X/R_j)XQ\le 2HX^2 Q$。这证明了 (3)。

**可以删除指定的素数对。** 对每个 $p$，在同组中任意删去至多 $D_0$ 个 $q$，要求其中包括 $q=p$。记留下的集合为 $A_p$。展开 $Q$，被删项绝对值之和至多为
$4\sum_j (D_0/M_j)\sum_{p\in\mathcal P_j}1/p\le\varepsilon^2 H/256$，因为 $U(pt)$ 支撑在 $t\le X/p$。故

```math
 \boxed{
 \frac1{HX}\sum_j\frac1{M_j}
 \sum_{p\in\mathcal P_j}\sum_{q\in A_p}
 \left|\sum_{t\ge1} U(pt)U(qt)\right|
 \ \ge\ \frac{\varepsilon^2}{16}.}
 \tag{4}
```

这个归一化有直接解释。把内部绝对值除以 $X/p$，再以权 $1/(HpM_j)$ 求和，删除前总权正好为 1。取 $U(n)=\mathbf1_J(n)u(b+\sigma n)$，一次移动相关过大，就迫使同一中心的一批不同斜率的两点相关有正的加权总量。对中心没有取平均。

## 3　只从其他位置读出增量

设 $\mathcal B$ 是当前坐标生成的有限代数，$s=\mathbb E[f\mid\mathcal B]$，$u=f-s$。从常数代数开始。若式 (1) 超过 $\varepsilon$，取一组见证 $b,\sigma,J,m$ 并设

```math
 U(n)=\mathbf1_J(n)u(b+\sigma n),\qquad
 T_{p,q}(x)=b+\frac qp(x-b).
 \tag{5}
```

当 $x=b+\sigma n$ 且 $p\mid n$ 时，有 $T_{p,q}(x)=b+\sigma qn/p$。这说明素数对在原变量上的作用是**绕着待检中心伸缩**。

### 3.1　如何排除指定的读数

设已有 $d$ 条读 $f$ 的仿射式。把恒等式临时加进这张清单，得到 $\mathcal L$，大小至多 $d+1$。恒等式只用于生成新式子，不直接作为新坐标。对每个 $p$，删除会使某个 $L\circ T_{p,q}$ 斜率为 1 或在某个 $z\in F$ 处为零的 $q$。

写 $L(x)=a x+c$。斜率条件只排除 $aq/p=1$。零点条件是

```math
 L(b)+a(q/p)(z-b)=0 .
```

当 $z\ne b$ 时最多排除一个 $q$。当 $z=b\in F$ 时，旧式子已满足 $L(b)\ne0$，而临时加进的恒等式满足 $b\ne0$。故可取

```math
 D_0=(d+1)(r+1).
```

对恒等式的斜率限制已经删掉 $p=q$。按第 2 节选素数组，并只用留下的 $q\in A_p$。

### 3.2　加入哪些坐标

在 $x=b+\sigma n$，$n\in J$ 上，记录 $\omega(n)\le2H$、各 $p\mid n$ 以及所需的区间条件。对每个留下的 $(p,q)$，在 $p\mid n,\ qn/p\in J,\ T_{p,q}(x)\in[X]$ 时，加入

1. $f(T_{p,q}(x))$ 的量化值。
2. 全部旧坐标在 $T_{p,q}(x)$ 的取值。

域外只标记缺值。第 2 项足以精确计算 $s(T_{p,q}(x))$。设 $\widetilde U(qn/p)$ 是据此算出的 $U(qn/p)$ 的近似，误差至多 $\delta$，区间外的零值保持精确。得到新代数 $\mathcal B'$。

这些坐标仍满足第 1 节的限制。比如 $\omega(n)\le2H$ 只需各 $p\mid n$ 的布尔值。区间的仿射原像是区间，整数条件和一个同余条件的仿射原像可通过清分母写成线性同余。所有旧的读数只会产生 $L\circ T_{p,q}$，已通过上面的排除检验。

### 3.3　把许多小的读数合在一起

仅从 (4) 挑出一对素数，能量增量可能随所选素数变得很小。这里保留整个平方和。对 $n\in[X]$ 定义实函数

```math
 \begin{aligned}
 V(n)&=\operatorname{Re}\sum_j\sum_{\substack{p\in\mathcal P_j\\p\mid n}}
       \frac{m(p)}{M_j}\overline{B_j(n/p)},\\
 \widetilde V(n)&=\operatorname{Re}\sum_j
       \sum_{\substack{p\in\mathcal P_j\\p\mid n}}
       \frac{m(p)}{M_j}\sum_{q\in A_p}\overline{m(q)}\,\widetilde U(qn/p).
 \end{aligned}
```

只需在 $n\in J,\ b+\sigma n\in[X]$ 上计算第二式。展开即得

```math
 \mathbb E_n U(n)V(n)=Q,\qquad |V(n)|\le2\omega(n),\qquad
 |V(n)-\widetilde V(n)|\le\gamma\omega(n),\quad
 \gamma=\delta+\max_j 2D_0/M_j\le3\varepsilon^2/1024 .
```

最后一个界只在需要计算第二式处使用。令 $Y(b+\sigma n)=\mathbf1_{\omega(n)\le2H}\widetilde V(n)$，仅在上述有效范围内定义，$[X]$ 其余位置取零。于是 $Y$ 对 $\mathcal B'$ 可测。$m(p)$ 只作为证明中的系数出现，无须把 $m$ 的值作为新坐标。

由二阶矩界，
$\mathbb E\omega\mathbf1_{\omega>2H}\le(2/H)\mathbb E(\omega-H)^2\le4$。所以在 $[X]$ 上的归一化内积满足

```math
 \langle u,Y\rangle\ge Q-16-2\gamma H\ge Q/2 .
 \tag{6}
```

为估计范数，对每个 $n$ 上整除它的素数使用 Cauchy–Schwarz，随后写 $n=pt$，得到

```math
 \begin{aligned}
 \mathbb E_n\mathbf1_{\omega(n)\le2H}|V(n)|^2
 &\le\frac{2H}{X}\sum_j\frac1{M_j^2}
      \sum_{p\in\mathcal P_j}\sum_{t\le X/p}|B_j(t)|^2\\
 &\le2HQ .
 \end{aligned}
```

故 $\|Y\|_2\le\sqrt{2HQ}+2\gamma H\le2\sqrt{HQ}$。这里和 (6) 都用了 (3) 与 $H\ge1024/\varepsilon^2$。记 $s'=\mathbb E[f\mid\mathcal B']$。正交投影给出

```math
 \boxed{
 \|s'\|_2^2-\|s\|_2^2
 =\|s'-s\|_2^2
 \ge \frac{\langle u,Y\rangle^2}{\|Y\|_2^2}
 \ge\frac{Q}{16H}\ge\frac{\varepsilon^2}{128}.}
 \tag{7}
```

能量增量的下界与所选素数、已禁止的零点以及原来的坐标数无关。

## 4　同时性与复杂度

在每轮开始时，依据旧坐标数上界确定 $D_0$ 和素数组。给定 $b,\sigma,J$ 就可按第 3 节构造候选细化，无须知道造成大相关的是哪个 $m$。有交集的中心只需考虑 $|b|\le2X$，候选有限。可以直接最大化能量增量。只要最大增量小于 $\varepsilon^2/128$，由 (7) 的逆否命题得到 (2)。否则选用一次这样的细化。能量至多 $\|f\|_2^2\le1$，因此总共至多做 $\lceil128/\varepsilon^2\rceil$ 次细化。

为明确量词，若本轮用 $P$ 个素数，下一轮读数数目上界可取 $d+(d+1)P^2$。每条斜率至多再乘一个 $q/p$。域的描述只需复制旧条件、加入当前区间和整除条件。旧模数 $M$ 在 $T_{p,q}$ 下拉回后可用模 $pM$ 处理。每条量化读数的字母表大小至多 $\lceil2/\delta\rceil+2$。从 $d=0$ 递推到轮数上界，多准备一次用于最后的停止判定，取 $X_0$ 至少为每轮 $2P$ 的最大值即可。所有这些界在给出 $X,f,F$ 之前就能选定，实际大小可能极大。

## 5　回到整数平移

* 对任意给定的有界实权 $f$ 和任意有界乘性 $m$，(2) 允许把 $m(n)f(N-n)$ 中的 $f$ 换成 $s$，全和误差至多 $\varepsilon X$。允许 $m=\lambda$ 或 $m=\mu$。该结论只替换一端。换掉另一端后，剩下的 $s$ 通常没有乘性。
* 如果预先选定一个可独立估计的模型 $s_0$，满足 $|s_0|\le1$，则可把 (4) 直接用于 $u=f-s_0$。只需对每个中心、方向和区间控制留下的素数对的加权平均。这样可保留 $s_0$ 的算术含义。
* 若令 $m=f=\lambda$，即使使用 $F=\{0,N\}$，展开 $s(N-n)$ 之后仍可能有很多个 $\lambda$ 的仿射相关需要估计。式 (7) 保证读数足够预测，不保证这些读数能够独立算出。素数指示函数也不满足式 (1) 的乘性假设。

[平方自由权与多项式相位](moving-phases.zh.md)给出了独立估计这些素数对的一个实例。对更一般的权，下一项可检验的目标是为一个**只用原整数的局部素数信息和实数尺度**的具体 $s_0$ 证明 (4) 左端的上界。先检验移动中心的统一性，再问能否降低误差尺度。若只得到对中心取平均的上界，仍可能漏掉指定的反射。
