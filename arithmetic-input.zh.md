# 算术信息究竟从哪里进入

[研究首页](README.md) · [前篇的固定和矩阵](cohomology.zh.md) · [局部秩与高度的估计](height.zh.md) · [局部边缘分布的限制](marginals.zh.md) · [合作研究的次数观测](degree-observations.zh.md)

## 答案

有两个层次。代数上，要把乘法决定的素数坐标与加法决定的直线放在同一个空间里，求它们的交。估计上，本文把尚缺的下界定位到素数在大模数下的分布误差，具体要控制它在反射 $a\mapsto N-a$ 下的反对称部分相对于对称部分的超额。

下面先说明代数结构，再说明为什么会出现这个带符号的量。文中的素数对均有序，$N\ge 8$ 为偶数，大参数结论只讨论充分大的 $N$。

## 1　原来的证明用到多少加法

在[前篇第 4 节](cohomology.zh.md)中，将素数坐标换成 1，保留合数坐标。知道一个保留下来的坐标，就能从 $x+y=N$ 恢复另一端。这个步骤只用到两边的坐标投影各自单射。将固定和直线换成任意部分双射的图，同一个三角子矩阵证明仍然成立。

例如在 $\{3,5,15,21\}$ 上，恒等匹配有两个素数对。改成交换 3 与 15、交换 5 与 21 的对合，一个素数对也没有。两侧的整数、分支、互相的整除关系完全相同，两种匹配都满足所需的单射性。具体的整数反射比单射性携带更多信息。

## 2　用两个理想分别记录乘法与加法

令 $S$ 为小于 $N$、大于 1 的奇平方自由数的集合，取逐点乘法的函数代数

```math
 A=\mathbb Q^S,\qquad T(n)=n,\qquad u_d(n)=\mathbf1_{d\mid n}.
```

定义 $J=(u_{pq}:p<q\text{ 为奇素数})\subseteq A$。因为 $S$ 已经排除平方因子，$J$ 恰好是所有支撑在合数上的函数。具体地，若 $n$ 是合数，任选两个不同素因子 $p,q$，则其坐标幂等元 $\delta_n=\delta_n u_{pq}$。另一方面，所有生成元在素数坐标上取零。

在 $A\otimes_{\mathbb Q} A=\mathbb Q^{S\times S}$ 中取

```math
 I_\times=J\otimes A+A\otimes J,\qquad
 I_+=(T\otimes1+1\otimes T-N\cdot1\otimes1).
```

前一个理想删去至少一端为合数的坐标。后一个理想删去 $x+y\ne N$ 的坐标，因为在这些坐标上生成元的值是非零有理数，因而可逆。于是

```math
 \boxed{
 \mathcal G_N=(A\otimes A)/(I_\times+I_+)
 \simeq
 \mathbb Q^{\{(p,q):p,q\text{ 为奇素数},\ p+q=N\}} .
 }
 \tag{1}
```

特别地，$r_{\mathbb P}(N)=\dim_{\mathbb Q}\mathcal G_N$。若令 $D=A/J$，还可写成

```math
 \mathcal G_N\simeq D\otimes_{\mathbb Q[t]}D ,
 \tag{2}
```

其中左边的 $D$ 让 $t$ 作用为 $T$ 的像，右边的 $D$ 让 $t$ 作用为 $N-T$ 的像。式 (2) 的平衡关系正是 $x=N-y$。因此，两个抽象向量空间的维数并不足够，还要保留这两个 $\mathbb Q[t]$ 模的结构。

若用多项式表述，令 $f(t)=\prod_{3\le p<N,\ p\text{ 素}}(t-p)$。中国剩余定理给出 $\mathcal G_N\simeq\mathbb Q[t]/(f(t),f(N-t))$，故

```math
 r_{\mathbb P}(N)=\deg\gcd(f(t),f(N-t)).
```

这些都是同一个相交问题。断言 $I_\times+I_+$ 是真理想已经等价于存在性，不能把它当作免费的代数输入。

## 3　与 $B_4$ 的关系，特别是整数格

先除以 $I_+$ 得到有理行空间 $\mathbb Q^{\mathcal R}$。记 $Z$ 为前篇式 (9) 的所有正权整除列组成的整数矩阵，$B_4=Z W Z^{\mathsf T}$，其中 $W$ 是正对角阵。前篇的三角子矩阵行列式为 1，故

```math
 \operatorname{im}_{\mathbb Z}Z=\mathbb Z^{\mathcal R_*},\qquad
 \operatorname{im}_{\mathbb Q}B_4=\operatorname{im}_{\mathbb Q} Z
  =(I_\times+I_+)/I_+ .
 \tag{3}
```

这里 $\mathcal R_*$ 是至少一端为合数的行，右端坐标格以零延拓嵌入全体行。等式 (3) 表明 $Z$ 的所有非零 Smith 不变因子都为 1。有理数上，$\mathcal G_N$ 由素数对上的函数组成，零延拓后正是 $\ker_{\mathbb Q}B_4$。

**整除性要看选了哪个整数模型。** $B_4$ 每项都是 $4^j-1$，所以模 3 整个矩阵恒为零。这甚至发生在前篇 $N=118$ 那个行列式为 162 的可逆四行子矩阵上。若只看 $B_4$ 的模 3 降秩，看到的是权重引入的整除性。它没有给出有理数上的秩亏。相反，$Z$ 由于有单位子式，模任何素数的秩都等于其有理秩。

## 4　换一个可以比较整数大小的算子

这一次先除去乘法理想，保留加法方程。设 $\mathcal P=\{3\le p<N:p\text{ 为素数}\}$，$m=|\mathcal P|$。在 $\mathbb Z^{\mathcal P}\otimes_{\mathbb Z}\mathbb Z^{\mathcal P}$ 上取整数对角算子

```math
 F_N=\operatorname{diag}_{p,q\in\mathcal P}\frac{p+q-N}{2}.
 \tag{4}
```

两端都是奇数，所以除以 2 后仍整，避免把每一项共同带有的因子 2 算成额外信息。张量积来自先取商得到的 $D$ 的坐标整数格。把 (4) 张量到 $\mathbb Q$ 后，它的余核正是 (1)，有理核维数等于 $r_{\mathbb P}(N)$。

在整数上还有额外信息。逐坐标分解得到

```math
 \operatorname{coker}_{\mathbb Z}F_N
 \simeq \mathbb Z^{r_{\mathbb P}(N)}
 \oplus
 \bigoplus_{\substack{p,q\in\mathcal P\\p+q\ne N}}
   \mathbb Z/\bigl|(p+q-N)/2\bigr|\mathbb Z .
 \tag{5}
```

对于素数 $\ell$，记 $C$ 为这个整数余核。其逐层商满足

```math
 R_{\ell^a}:=
 \dim_{\mathbb F_\ell}\big(\ell^{a-1} C/\ell^a C\big)
 =\#\{(p,q)\in\mathcal P^2:2\ell^a\mid p+q-N\}.
 \tag{6}
```

证明只需在 (5) 上逐项考察。自由坐标在每一层贡献 1，有限循环坐标只在 $\ell^a$ 整除其阶的层贡献 1。这里不把一般的模素数幂核当作向量空间。

设 $Y=N/2-3$，它是所有对角元绝对值的上界。定义

```math
 \begin{aligned}
 \mathcal L_N&=\sum_{\ell^a\le Y}(\log\ell)\,R_{\ell^a},\\
 H_N&=\sum_{p,q\in\mathcal P}\log\max\bigl(1,|(p+q-N)/2|\bigr),\\
 \psi(Y)&=\sum_{\ell^a\le Y}\log\ell .
 \end{aligned}
```

对每个非零对角元 $b$，有 $\sum_{\ell^a\mid b}\log\ell=\log|b|$。零对角元在左侧每一层都出现，右侧的截断高度为零。因此有**精确公式**

```math
 \boxed{\mathcal L_N-H_N=\psi(Y)\,r_{\mathbb P}(N).}
 \tag{7}
```

当 $Y\ge2$，只要独立证明 $\mathcal L_N>H_N$，便能推出素数表示存在。若无表示，$\mathcal L_N=H_N=\log|\det F_N|$。截断到 $Y$ 是刻意的选择。若取模数大于所有非零对角元的绝对值，(6) 会直接给出目标计数。

## 5　可以把待估项缩到哪里

取 $L=\log N$、$D_0=N/L^6$。对奇素数 $\ell$，令

```math
 v_\ell(a)=\frac{\#\{p\in\mathcal P:p\equiv a\bmod\ell\}}m-\frac1\ell,
 \qquad (\rho_{N,\ell}v)(a)=v(N-a),\qquad
 v_\ell^\pm=\tfrac12(v_\ell\pm\rho_{N,\ell}v_\ell).
```

所有范数用剩余类上的计数测度。只用一端的素数分布就能定义这些量。反射把指定的 $N$ 放进了第二端。记

```math
 \begin{aligned}
 \mathcal A_N&=\sum_{D_0<\ell\le Y}
       (\log\ell)\big(\|v_\ell^-\|_2^2-\|v_\ell^+\|_2^2\big),\\
 \kappa_N&=\frac32-\gamma
 +\sum_{\substack{\ell\mid N\\\ell>2}}\frac{\log\ell}{(\ell-1)^2}
 -\sum_{\substack{\ell\nmid N\\\ell>2}}\frac{\log\ell}{(\ell-1)^3}.
 \end{aligned}
```

这里 $\ell$ 总遍历素数，$\gamma$ 为 Euler 常数。[配套证明](height.zh.md)从 (7) 推出

```math
 \boxed{\frac{\psi(Y)}{m^2}\,r_{\mathbb P}(N)
          =\kappa_N-\mathcal A_N+o(1).}
 \tag{8}
```

误差对充分大的偶数一致，$\kappa_N$ 有绝对正常数下界。**尚缺的一个充分输入**是找到固定 $\eta>0$，使每个充分大的偶数都满足

```math
 \mathcal A_N\le\kappa_N-\eta .
 \tag{9}
```

等价地，需要在指定的大素数模数区间，把反对称平方和超过对称平方和的量控制在阈值之下。若 $N$ 没有表示，(8) 迫使 $\mathcal A_N=\kappa_N+o(1)$。一个固定正间隙足以压过这里未定号的 $o(1)$。若要使用趋于零的间隙，还需对余项作相应的定量估计。

由于 $\psi(Y)/m^2\sim(\log N)^2/(2N)$，(9) 与 $r_{\mathbb P}(N)\gg N/\log^2 N$ 同强度，强于单纯存在性。精确的存在性条件仍是 (7) 中严格为正的差。每个真实素数对会进入每个模数的同余计数，所以不能把这些局部项当作独立样本。

这个定位依赖选择的整数算子和截断方式，不宣称所有证明都必须经过 (9)。[另一种局部模型](marginals.zh.md)说明，若仅保留某些模数上的边缘分布，甚至可能无法决定最后有没有剩余质量。两种模型的对象不同。
