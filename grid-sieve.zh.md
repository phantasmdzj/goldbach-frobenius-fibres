# 用截断容斥控制多条线性式的剩余素因子

[返回矩形证明](degree-grid.zh.md) · [研究首页](README.md)

这里给出一个供矩形证明使用的初等筛引理。需要特别跟踪的是**每条式子的平均剩余次数随式子总数 $K$ 的增长**。如果只得到某个未控制的 $O_K(1)$，不能保证有限标签矩阵足够大。证明采用按素数区间分组的 Brun 容斥，不需调用具有未指定维数常数的筛下界。

## 1　设定与结论

先固定 $K\ge2$，取 $W\ge100K^2$。$N$ 趋于无穷，$t$ 在一个含有 $X$ 个整数的区间中变化，$N/(\log N)^C\ll X\ll N$，$C$ 固定。给出 $K$ 条整系数仿射形式 $L_i(t)$，值均为正且 $\ll N$。有一个例外素数集合 $\mathcal E$，含全部 $p\le W$ 以及所有整除任一斜率的素数。其余素数称为参与筛选的素数。对每个这样的 $p$，记 $\nu(p)$ 为模 $p$ 时 $\prod_i L_i(t)$ 的根数，故 $\nu(p)\le K$。

存在绝对常数 $C_1,C_2$，使得令 $z=N^{1/(C_1 K)}$，

```math
 V=\prod_{\substack{p\le z\\p\notin\mathcal E}}
         (1-\nu(p)/p),
 \qquad
 \mathcal S=\{t:p\nmid\prod_i L_i(t)
                 \ \text{对所有 }p\le z,\ p\notin\mathcal E\}
```

时，对充分大的 $N$ 有

```math
 \frac12 XV\le|\mathcal S|\le 2XV,\qquad
 V\gg_K(\log N)^{-K}.
 \tag{1}
```

对 $t\in\mathcal S$，记 $w_i(t)=\#\{p>z:p\notin\mathcal E,\ p\mid L_i(t)\}$。则

```math
 \frac1{|\mathcal S|}\sum_{t\in\mathcal S}\sum_{i=1}^K w_i(t)
 \le C_2 K\log(2K).
 \tag{2}
```

$N$ 的充分大门槛可以依赖所有固定参数，$C_1,C_2$ 不依赖它们。式 (2) 计不同素因子，应用时会删掉含平方因子的行。

## 2　区间分组与容斥

按

```math
 z^{2^{-b-1}}<p\le z^{2^{-b}},\qquad b=0,1,\ldots
```

把参与筛选且 $p\le z$ 的素数分组，只保留非空组 $\mathcal P_b$。记

```math
 H_b=\sum_{p\in\mathcal P_b}\nu(p)/p,\qquad
 V_b=\prod_{p\in\mathcal P_b}(1-\nu(p)/p).
```

由 [Mertens 素数倒数和估计](https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html)，存在绝对常数 $C_0$ 使 $H_b\le C_0 K$。又 $\nu(p)/p<1/2$，故 $V_b\ge e^{-2H_b}$。同理用 $\log(1-u)\ge-u-2u^2$ 和 $\sum_{p>W}K^2/p^2=O(1)$ 得到 (1) 中的乘积下界。

在每组把“没有根命中”的容斥截到偶数阶 $j_b=2\lceil c(K+b+1)\rceil$ 得到上界 $U_b$，截到 $j_b-1$ 得到下界 $L_b^-$。令 $D_b=U_b-L_b^-$，它是所有 $j_b$ 重命中的指示函数之和。若 $I_b$ 表示这一组没有命中的指示函数，则 $0\le I_b\le U_b$ 且 $0\le U_b-I_b\le D_b$。对乘积作望远镜分解，逐点有

```math
 \prod_b U_b-\sum_b D_b\prod_{a\ne b} U_a
 \ \le\ \prod_b I_b\ \le\ \prod_b U_b.
 \tag{3}
```

先在每个素数独立地以概率 $\nu(p)/p$ 命中的有限模型中计算主项，记期望为 $\mathbb E_0$。选绝对常数 $c$ 充分大，则

```math
 \frac{\mathbb E_0 D_b}{V_b}
 \le e^{2H_b}\frac{H_b^{j_b}}{j_b!}
 \le e^{2C_0 K}\left(\frac{e C_0 K}{j_b}\right)^{j_b}
 \le 2^{-b-6}.
```

最后一步可先令括号至多为 $1/4$，再增大 $c$ 吸收指数因子。于是 $V_b\le\mathbb E_0 U_b\le V_b(1+2^{-b-6})$。由不同组之间的独立性，(3) 两边的模型期望均在 $[0.9V,1.1V]$ 内。

## 3　把模型主项换回真实整数

展开 (3)，每个平方自由模数 $d$ 都满足

```math
 d\le z^{\sum_{b\ge0} j_b2^{-b}}
 \le z^{C_3 K}\le N^{1/30}
```

其中 $C_3$ 是绝对常数，取 $C_1\ge30 C_3$。同一模数的系数绝对值至多为 1 加上非空组数，即 $O(1+\log\log N)$。中国剩余定理给出准确计数

```math
 \#\{t:d\mid\prod_i L_i(t)\}
    =X\,\frac{\nu(d)}d+O(\nu(d)),\qquad
 \nu(d)=\prod_{p\mid d}\nu(p).
```

主项就是模型期望乘 $X$。用 $\nu(d)\le d$，全部误差为 $O(N^{1/10})=o(XV)$，得到 (1)。

若另有 $z<p\le N^{1/4}$、$p\notin\mathcal E$，固定一条 $L_i$ 并要求 $p\mid L_i(t)$，则模 $p$ 正好给出一个类，与上述 $d$ 互素。故 (3) 的上界计算只需把主项换成 $X/p$ 乘相同的模型期望，余项界不变。因此

```math
 \#\{t\in\mathcal S:p\mid L_i(t)\}
 \le 2XV/p+O(N^{1/10}).
```

对 $p$ 求和，全部余项 $O(N^{1/4+1/10})=o(XV)$。主项除以 $|\mathcal S|$ 后为 $O(1+\log(C_1 K))$，再次使用 Mertens 估计。每个 $L_i(t)\ll N$ 在 $N$ 充分大时最多含 4 个大于 $N^{1/4}$ 的不同素因子。对 $i$ 相加即证 (2)。

此证明只对实际余项用中国剩余定理。中间的独立模型用于求容斥主项，没有假设整数上的整除事件彼此独立。
