# 完全相同的局部统计可以对应不同的筛后质量

[算术输入主文](arithmetic-input.zh.md) · [研究首页](README.md)

这一附记单独考虑普通整数的局部筛选。它说明一个逻辑限制。即便把许多模数上的边缘分布给得非常精确，仍须使用真实整数区间的额外结构。这里的概率分布定义在一个大周期上，和主文的素数分布误差是两种对象。

## 1　整数区间怎样进入一个张量积

设 $N$ 为充分大的偶数，$z=\sqrt N$。对每个 $p\le z$ 定义局部幂等元

```math
 E_p(t)=\mathbf1_{t\not\equiv0,N\bmod p},\qquad
 E(t)=\prod_{p\le z} E_p(t).
```

在中国剩余定理给出的乘积函数代数中，$E$ 是纯张量。因为 $N$ 偶，每个因子都非零。若 $z<t<N-z$ 且 $t$ 为整数，$E(t)=1$ 恰好表示 $t,N-t$ 均为素数。任一合数端都必有不超过 $z$ 的素因子，而任一素数端都超过 $z$。区间外至多漏掉 $2\lfloor z\rfloor$ 个有序素数对。

因而对这个区间，所需的信息是限制映射

```math
 \operatorname{res}_I:\bigotimes_{p\le z}\mathbb R^{\mathbb Z/p}
 \longrightarrow \mathbb R^I,\qquad
 I=\{t\in\mathbb Z:z<t<N-z\},
 \quad f\longmapsto (f((t\bmod p)_p))_{t\in I}
```

是否在 $E$ 上非零。一个非零幂等元可以被限制映射送到零。

## 2　两种非负分布

令 $D=\lfloor N^{1.02}\rfloor$、$M=\operatorname{lcm}(1,\ldots,D)$，在 $\mathbb Z/M$ 上取均匀概率测度 $\mu$。存在两个关于 $t\mapsto N-t$ 对称的概率测度 $\mu_-,\mu_+$，满足

* 对**每一个** $1\le d\le D$，两个测度在模 $d$ 上的投影都严格均匀。
* 两者的密度相对于 $\mu$ 都在 $[0,2]$ 中。
* 两者的筛后质量分别为

```math
 \boxed{\mathbb E_{\mu_-}E=0,\qquad
 \mathbb E_{\mu_+}E=2\mathbb E_\mu E>0.}
 \tag{1}
```

**证明。** 取 $\alpha=7/10$，把较大的筛素数分成六组

```math
 \mathcal B_j=\{p:z^{\alpha^j}<p\le z^{\alpha^{j-1}}\},
 \quad 1\le j\le6,\qquad
 E_j=\prod_{p\in\mathcal B_j}E_p,\quad
 \delta_j=\mathbb E_\mu E_j .
```

记 $\nu_p=\#\{0,N\bmod p\}$。中国剩余定理与 [Mertens 公式的素数倒数和形式](https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html)给出

```math
 \log\delta_j=\sum_{p\in\mathcal B_j}\log(1-\nu_p/p)
 =-2\sum_{p\in\mathcal B_j}\frac1p+o(1)
 =2\log\alpha+o(1).
```

这里二次误差由 $\sum_{n>z^{\alpha^6}}n^{-2}$ 控制。整除 $N$ 的例外素数在六组中一共至多 $\log N/(\alpha^6\log z)$ 个，倒数之和为 $o(1)$。所以六个 $\delta_j$ 都趋近于 $0.49$，充分大时严格小于 $1/2$。

定义

```math
 g_j=\frac{E_j-\delta_j}{1-\delta_j},\qquad
 G=\prod_{j=1}^6g_j,\qquad
 d\mu_\pm=(1\pm G)\,d\mu .
```

每个 $g_j$ 均值为零，且在该组全部通过时等于 1，在其余位置等于 $-\delta_j/(1-\delta_j)$，绝对值小于 1。于是 $|G|\le1$。各组独立，$\mathbb E_\mu G=0$，故两个测度都非负并且总质量为 1。每个局部检验都在 $t\mapsto N-t$ 下不变，两测度也对称。

若一个模数 $d$ 在每一组都含至少一个素因子，则

```math
 d>z^{\sum_{j=1}^6\alpha^j}
   =z^{2.058819}=N^{1.0294095}>D .
```

所以每个 $d\le D$ 至少完全漏掉一组。给定 $t\bmod d$，这组的坐标仍均匀且与其余素数的坐标独立，即使 $d$ 包含其他素数的高次幂也成立。对漏掉的那一组先求平均，得到 $\mathbb E_\mu[G\mid t\bmod d]=0$。于是两个测度在每个这样的模数上都与 $\mu$ 相同。

最后，在 $E=1$ 的地方每个 $g_j=1$，故 $EG=E$。这证明了 (1)。

## 3　排除哪种下界证明

若函数 $w$ 是任意有限个周期不超过 $D$ 的函数之和，且在整个周期上逐点满足 $w\le E$，则

```math
 \boxed{\mathbb E_\mu w=\mathbb E_{\mu_-}w
        \le\mathbb E_{\mu_-}E=0.}
```

因此这种全周期逐点下界不可能有严格正的均匀平均。这里甚至允许每个模数上的函数任意取值。把六组换成足够多但固定的组，并使 $\alpha$ 从下方接近 $1/\sqrt2$，同样的构造对任意固定 $1<\theta<(1+\sqrt2)/2$ 和 $D=\lfloor N^\theta\rfloor$ 都成立，因为 $\sum_{j\ge1}\alpha^j=\alpha/(1-\alpha)$。这里未主张这是最佳指数。

**边界。** 这两个测度不支撑在实际的短区间 $I$ 上。对真实区间，给出一个大于区间长度的模数上的全部精确余数及其重数，就可以恢复区间内的点。因此这个例子没有排除利用区间位置、不同模数之间的联合条件、或在 $I$ 上才成立的代数关系。它只表明仅从全周期的局部均匀性、正性和反射对称性，不能推出正的筛后质量。同样，它没有构造任何 Goldbach 反例。
