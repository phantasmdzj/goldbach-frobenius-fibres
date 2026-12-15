# 每组的候选数与素数对上界

[返回逐组估计](persistence.zh.md) · [奇异级数和卷积记号](background/long-divisors.md)

这里证明逐组笔记的式 (2)。用到 [Mertens 的三个估计](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf?rev=1548106709#page=2)和初等的容斥、平方权上界筛。下文给出所需的筛权推导，特别保留整除 $N$ 的素数。

## 1　共同的分布公式

固定一个允许的 $S,\sigma,\tau$。令 $\mathcal A$ 为 $1\le x<N$ 中满足两个向量条件的整数。暂不筛去小素因子。令 $\rho=\rho_{\sigma,\tau}(Q)$，$X=N\rho/Q\asymp N/K^2$。对素数 $p\nmid Q$ 令

```math
 \nu_p=\#\{0,N\bmod p\},\qquad g(p)=\nu_p/p .
```

这里 $\nu_p=1$ 当 $p\mid N$，否则等于 2。因为 $2\mid N$，总有 $0<g(p)<1$。将 $\nu,g$ 乘性延拓到与 $Q$ 互素的平方自由数上，单位处取 1。由中国剩余定理，

```math
 \#\{x\in\mathcal A:d\mid x(N-x)\}
 = Xg(d)+O\big(\rho\nu(d)\big).
 \tag{A}
```

每个模 $Q$ 的允许类与每个模 $d$ 的根组合为一个模 $Qd$ 的类，计数误差至多 1。

设 $z\ge Z$，令 $V(z)=\prod_{p\le z,\ p\nmid Q}(1-g(p))$。由奇异级数的定义与 Mertens 乘积公式，

```math
 V(z)\asymp\frac{\mathfrak S(N)}{(\log z)^2}.
 \tag{B}
```

核对一致性时，可先补上 $p\mid Q$ 的因子。其总修正为 $1+O(k/L^2)$，因为 $\ell\ge L^2$ 且 $\ell\nmid N$。再比较截断与完整奇异级数。$p>z,\ p\nmid N$ 的对数误差是 $O(1/z)$，$p>z,\ p\mid N$ 的对数误差是 $O(\log N/(z\log z))$。二者都趋零。对充分大的偶数有 $\mathfrak S(N)\gg1$，因为除 2 外最小的局部因子为 $1-1/(p-1)^2$，无穷乘积正。

## 2　粗筛后还有多少行

筛去 $p\le Z,\ p\nmid Q$ 的根，$p\mid Q$ 已由向量条件排除。写 $H=\sum_{p\le Z,\ p\nmid Q}g(p)\le 2\log\log Z+O(1)$。取偶数 $J=2\lceil 20\log\log Z\rceil$。在 $J-1$ 阶和 $J$ 阶截断容斥，Bonferroni 不等式分别给出下界与上界。对两边应用 (A)。用完整乘积 $V(Z)$ 代替任一截断主项时，绝对误差至多

```math
 X\sum_{j\ge J}\frac{H^j}{j!}
 \le 2X(eH/J)^J=o\bigl(X/(\log Z)^2\bigr).
```

这里 $H/J$ 对充分大的 $N$ 小于 $1/10$。分布余项相加至多为

```math
 O\left(Q\sum_{j\le J}(2Z)^j\right)=N^{o(1)}.
```

最后一步因为 $\log Z=O((\log L)^2)$ 且 $J=O(\log\log Z)$，所以 $J\log(2Z)=o(\log N)$。排除 $x=1$ 或 $N-x=1$ 最多再付出 2。由 (B) 得

```math
 R_{\sigma,\tau}=(1+o(1))X V(Z)
 \asymp \frac{\mathfrak S(N)N}{K^2(\log Z)^2}.
```

## 3　每组能容纳多少对素数

取 $D=\lfloor N^{1/20}\rfloor$。本节 $D$ 是筛权的截断点，与前篇的二次标签无关。令 $\mathcal D$ 为所有不超过 $D$ 且与 $Q$ 互素的正平方自由数。取支撑在 $\mathcal D$ 的实权 $\lambda_d$，要求 $\lambda_1=1$。若 $x,N-x$ 都为大于 $D$ 的素数，下面平方中的和恰为 1。因此

```math
 P_{\sigma,\tau}
 \le 2D+\sum_{x\in\mathcal A}
 \left(\sum_{\substack{d\in\mathcal D\\d\mid x(N-x)}}\lambda_d\right)^2.
 \tag{C}
```

由 (A)，平方主项为 $X\sum_{d,e}\lambda_d\lambda_e g([d,e])$，其中 $[d,e]$ 为最小公倍数。

令 $h(p)=g(p)/(1-g(p))$，乘性延拓并取 $h(1)=1$。记 $G=\sum_{r\in\mathcal D}h(r)$。利用

```math
 \frac{1}{g((d,e))}=\sum_{r\mid(d,e)}\frac1{h(r)},
 \qquad y_r=\sum_{\substack{d\in\mathcal D\\r\mid d}}g(d)\lambda_d ,
```

可将二次型写为 $\sum_{r\in\mathcal D}y_r^2/h(r)$。取 $y_r=\mu(r)h(r)/G$，对倍数关系作 Möbius 反演得到

```math
 \lambda_d=\frac{\mu(d)}{g(d)G}
  \sum_{\substack{r\in\mathcal D\\d\mid r}}h(r).
```

这样 $\lambda_1=1$，$|\lambda_d|\le1/g(d)\le d$，主项为 $X/G$。用 $\nu([d,e])\le[d,e]\le D^2$，所有余项总共为 $O(QD^6)$。所以 (C) 至多为 $2D+X/G+O(QD^6)$。

最后给出 $G$ 的下界。取 $T=D^{1/8}$，对充分大的 $N$ 有 $T\ge Z$。让每个 $p\le T,\ p\nmid Q$ 以概率 $g(p)$ 独立入选，令 $r$ 为所选素数之积。这只是对确定性有限乘积的一种求和记法，不引入关于素数分布的概率假设。每个可能的 $r$ 的概率为 $V(T)h(r)$，并且

```math
 \mathbb E\log r\le 2\sum_{p\le T}\frac{\log p}{p}
 =2\log T+O(1)\le \frac12\log D .
```

由 Markov 不等式，$r\le D$ 的概率至少为 $1/2$，故 $G\ge1/(2V(T))$。由 (B) 及 $\log T\asymp L$，

```math
 P_{\sigma,\tau}
 \ll\frac{\mathfrak S(N)N}{K^2 L^2}+2D+QD^6
 \ll\frac{\mathfrak S(N)N}{K^2 L^2}.
```

$Q\le Z=N^{o(1)}$，$D^6\le N^{3/10}$，$K=O(L^5)$，所以最后两项被吸收。全部估计对辅助素数、子集和组别一致。

**为什么这个筛证不到所需的投影下界？** 第 2 节的下界只用到小素数，总余项为 $N^{o(1)}$。第 3 节的平方权在素数对上为 1，在其他数对上非负，因而只能提供上界。加入所有二次可解性条件后，不能用同一个平方权作下界。
