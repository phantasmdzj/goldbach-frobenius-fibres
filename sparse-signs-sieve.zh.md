# 真素数一端的表示数下界

[研究首页](README.md) · [稀疏改号与表示定理](sparse-signs.zh.md)

本篇独立计算表示数。这里不选任何正负号。约定 $L=\log\log X$，$Y=2^{\lfloor\sqrt{\log_2 X}\rfloor}$，$S$ 为[主文第 2 节](sparse-signs.zh.md)的素数集。只用到对任意固定 $\alpha>0$ 有

```math
 \sum_{\substack{r\in S\\Y\le r\le X^\alpha}}\frac1r\asymp_\alpha\sqrt L .
 \tag{1}
```

筛法中的 $p$ 是表示里实际参与相加的素数。$r$ 是另一端特意抽出的一个素因子。

## 1　所用的素数分布与筛法

给定区间 $I\subset[1,X]$，记 $\pi(I)$ 为其中素数个数，$\pi(I;b,a)$ 为其中落在 $a\bmod b$ 的素数个数。记

```math
 E(b)=\max_{(a,b)=1}
 \left|\pi(I;b,a)-\frac{\pi(I)}{\varphi(b)}\right|.
```

对任意固定的 $\theta<1/2,A>0,C\ge1$，一致有

```math
 \boxed{
 \sum_{b\le X^\theta} C^{\omega(b)} E(b)
 \ll_{\theta,A,C} X(\log X)^{-A}.}
 \tag{2}
```

无权形式来自 [Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。具体地，在 $t\ge X/(\log X)^B$ 处，固定的 $X^\theta$ 仍在该定理的模数范围内。对 $\Lambda$ 先去掉素数幂（每个模数至多损失 $O(\sqrt X\log^2 X)$），再分部求和并对区间两端相减。$t<X/(\log X)^B$ 的贡献用每个类至多 $t/b+1$ 个整数和 $\sum_{b\le X}1/\varphi(b)\ll\log X$ 即可，取 $B$ 充分大。用 $\pi(I)$ 代替与模数互素的素数计数只增加每模至多 $\omega(b)/\varphi(b)$。最后由 $E(b)\ll X/\varphi(b)$ 和 Euler 乘积，

```math
 \sum_{b\le X^\theta} C^{2\omega(b)}E(b)
 \ll_C X(\log X)^{C^2}.
```

与无权形式用 Cauchy–Schwarz 得 (2)，无权界的对数幂可任意提高。

对每个筛素数 $\ell<z$，从素数 $p$ 中筛去 $\nu_\ell$ 个非零剩余类，局部密度为 $g(\ell)=\nu_\ell/(\ell-1)$。设 $\nu_\ell\le k$ 且 $\nu_\ell<\ell-1$。由 Mertens 乘积估计，

```math
 \prod_{w\le\ell<y}(1-g(\ell))^{-1}
 \ll_k(\log y/\log w)^k \qquad(2\le w\le y).
```

小素数处用 $1-g(\ell)\ge1/(\ell-1)$，大素数处用 $g(\ell)\le k/(\ell-1)$。因此适用[筛法基本引理，推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。记 $V(z)=\prod_{\ell<z}(1-g(\ell))$，$s=\log D/\log z$。在筛水平 $D$ 下，筛后计数的主项为起始质量乘 $V(z)(1+O_k(e^{-s}))$，余项由所有平方自由 $b\le D$ 的分布误差绝对值之和控制。若 $p$ 还先被限制在模 $R$ 的一个既约类内，就只对 $\ell\nmid R$ 再筛，起始质量取 $\pi(I)/\varphi(R)$。在这种情形，模 $b$ 的余项至多 $k^{\omega(b)}E(Rb)$，因为中国剩余定理给出至多 $k^{\omega(b)}$ 个模 $Rb$ 的既约类。第 4 节另行处理一个模 $r^2$ 的条件。

## 2　大部分移动位置都有各自的素因子

沿用[主文式 (7)](sparse-signs.zh.md)的 $G$，即要求每个 $m_i=|p+t_i|$ 有一个 $r_i\in S$，$r_i\ge Y$，只出现一次且不整除其他 $m_j$。这里 $t_i$ 互异非零，$1\le m_i\le2X$。

先固定 $i$，在 $Y\le r<X^{1/10}$ 的 $S$ 中删掉整除 $t_i$ 或某个 $t_i-t_j$ 的素数。删去的倒数和至多 $O_k(\log X/Y)$。对留下的每个 $r$，禁止 $p\equiv-t_i\bmod r$。以 $D=X^{1/3}$ 作上界筛。因为每个禁止类都非零，避开所有这些素数的 $p$ 至多有

```math
 \begin{aligned}
 &\ll \pi(X)\prod_{r\ {\rm 留下}}\left(1-\frac1{r-1}\right)
       +O(X(\log X)^{-4})\\
 &\ll \pi(X)\exp(-c\sqrt L).
 \end{aligned}
```

其余的 $p$ 至少命中一个留下的 $r$，且该 $r$ 不会整除其他 $m_j$。有 $r^2\mid m_i$ 的输入合计至多 $O(X\sum_{r\ge Y}r^{-2})=O(X/Y)$，因为 $|p+t_i|$ 的每个正值至多出现两次。对 $i$ 求并集即可。

## 3　一个素数同时给多个中心提供表示

现在 $m_i=N_i-p$，$X\le N_i\le2X$ 互异，$I=(X/4,X/2]$。对所有素数 $\ell$ 要求 $\{0,N_1,\ldots,N_k\}$ 不占满模 $\ell$ 的全部类。

取充分大的固定整数 $H\ge100$，大小只依赖 $k$。设

```math
 z=X^{1/H},\qquad D=X^{1/3},\qquad
 \mathcal R=\left\{r\in S:
    Y\le r\le X^{1/(2kH)},\
    r\nmid\prod_i N_i\prod_{i<j}(N_i-N_j)\right\}.
```

选取互异的 $r_1,\ldots,r_k\in\mathcal R$。令 $R=\prod_i r_i\le X^{1/(2H)}$。先令 $p\equiv N_i\bmod r_i$，这只指定了一个模 $R$ 的既约类。再对每个 $\ell<z,\ \ell\nmid R$ 筛去 $N_i\bmod\ell$ 中所有不同的非零类。由于 $p>X/4>z$，零类无须另行剔除。于是每个 $m_i$ 在 $z$ 以下只能有素因子 $r_i$，不可能含有另一个 $r_j$。

筛维数至多 $k$，$V(z)\gg_k(\log X)^{-k}$。取 $H$ 使基本引理中 $s=H/3$ 对应的相对误差上界小于 $1/2$。对所有有序选择求和，(2) 适用于 $Rb\le X^{1/3+1/(2H)}$。一个模数 $M=Rb$ 可能的有序选择至多 $(1+\omega(M))^k$，乘以 $k^{\omega(b)}$ 后仍可用 (2) 吸收。总余项为 $O_k(X(\log X)^{-k-3})$。

另一方面，(1) 给出

```math
 \sum_{\substack{r_i\in\mathcal R\\r_i\ {\rm 互异}}}\frac1{\varphi(R)}
 \gg_k L^{k/2}.
```

这是因为删除整除所列固定乘积的素数只损失 $O_k(\log X/Y)$ 的倒数和，每次再排除已经使用的 $r_j$ 也至多损失 $k/Y$。同一个 $p$ 不会被重复计入，$r_i$ 是 $m_i$ 在 $z$ 以下唯一的不同素因子。由素数定理得计数下界

```math
 \gg_k \frac{XL^{k/2}}{(\log X)^{k+1}} .
```

最后删去有某个 $m_i$ 被 $q^2$ 整除的表示。这里必有 $q\ge Y$，总共只损失 $O_k(X/Y)$ 项。余下的 $m_i/r_i$ 大于 1、小于 $X$，每个素因子都至少为 $z$。所以 $2\le\Omega(m_i)\le H$。这就证明了主文所需的多中心下界。

## 4　单个中心时把因子数降到四个

设 $X\le N\le2X$ 为偶数，$I=(X/4,X/2]$。取

```math
 \mathcal R=\{r\in S:Y\le r\le X^{1/200},\ r\nmid N\},
 \qquad z=X^{3/20},\quad y=X^{1/3},\quad D=X^{49/100}.
```

对每个 $r\in\mathcal R$，令 $p\equiv N\bmod r$，写 $N-p=ra$。我们要让 $a$ 至多含三个素因子。注意 $1<a<X$。

### 4.1　先筛掉 $a$ 的小因子

对每个奇素数 $\ell<z,\ \ell\ne r$，当 $\ell\nmid N$ 时剔除 $p\equiv N\bmod\ell$。当 $\ell\mid N$ 时，$p$ 本来就不会取零类，这时额外剔除 $p\equiv1\bmod\ell$，以保持相同的局部密度。对 $\ell=r$ 剔除 $p\equiv N\bmod r^2$。$p,N-p,a$ 都是奇数，无须筛 2。

这些是比 $P^-(a)\ge z$ 稍强的限制。我们对筛后集合本身计数，最后把它作为所求集合的子集。定义 $S_r(t)$ 为通过所有这些限制且 $rt\mid N-p$ 的素数 $p\in I$ 的个数。其中 $t=1$ 或 $t$ 是 $[z,y)$ 内的素数。若其中的素数 $t$ 整除 $N$，则 $S_r(t)=0$，因为 $p>y$。下文对非空的情形应用筛法。

两种起始集合的质量分别为 $\pi(I)/(r-1)$ 和 $\pi(I)/((r-1)(t-1))$。同一套局部密度为

```math
 g_r(2)=0,\qquad g_r(r)=1/r,\qquad
 g_r(\ell)=1/(\ell-1)\quad(\ell>2,\ \ell\ne r).
```

确实，模 $r$ 的既约类有 $r$ 个模 $r^2$ 的提升，恰好剔除一个。因此加入平方自由的筛模数 $b$ 后，若 $2\nmid b$，需计数的是模 $rtb$ 的一个既约类，即使 $r\mid b$ 也如此。偶数 $b$ 对应的筛事件为空。余项由 $E(rtb)$ 控制。

### 4.2　给素因子过多的数非正权重

在筛后集合使用线性权

```math
 W(a)=1-\sum_{\substack{z\le t<y\\ t\ {\rm prime},\ t\mid a}}
            \left(1-\frac{\log t}{\log y}\right).
```

若 $a$ 平方自由且至少有四个素因子，则和式至少为
$\Omega(a)-\log a/\log y>4-3=1$。这是因为把 $t\ge y$ 的非正项也加上只会变小。因此 $W(a)\le0$。在其余点上 $W(a)\le1$。要给至多三因子的平方自由 $a$ 计数下界，只需下界

```math
 \sum_{r\in\mathcal R}
 \left[S_r(1)-\sum_{z\le t<y,\ t\ {\rm prime}}
       \left(1-\frac{\log t}{\log y}\right)S_r(t)\right]
 \tag{3}
```

再扣去不平方自由的 $a$ 的个数。因为 $r$ 是 $N-p$ 在 $z$ 以下唯一的素因子，且只出现一次，同一 $p$ 至多计入一次。不平方自由的 $a$ 要求某个 $q\ge z$ 满足 $q^2\mid N-p$，故损失为 $O(X/z)$。

### 4.3　上下界可以留下严格正的差

用[线性筛定理 2 与公式 (10)、(11)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)。$g_r(\ell)=1/\ell+O(1/\ell^2)$，且 $0\le g_r(\ell)\le1/2$，常数统一。写 $V_r(z)=\prod_{\ell<z}(1-g_r(\ell))\asymp1/\log X$。给 $S_r(1)$ 用水平 $D$ 的下界，给所有 $S_r(t)$ 用同一个水平 $D/y$ 的上界。相应参数为

```math
 s_0=\frac{\log D}{\log z}=\frac{49}{15},\qquad
 s_1=\frac{\log(D/y)}{\log z}=\frac{47}{45}.
```

所有误差模数满足 $rtb\le X^{1/200}D=X^{99/200}$。同一个模数 $M$ 的分解数至多 $(1+\omega(M))^2$，因为指定 $r,t$ 后 $b$ 唯一。故 (2) 使总余项为 $O(X(\log X)^{-5})$。

按 [Mertens 公式](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)求和，

```math
 \sum_{z\le t<y,\ t\ {\rm prime}}
 \frac{1-\log t/\log y}{t-1}
 =\log(20/9)-11/20+o(1).
```

把整除 $N$ 的 $t$ 也放进这个上界无害。于是 (3) 中乘在
$\sum_{r\in\mathcal R}\pi(I)V_r(z)/(r-1)$ 前的下界系数可以任意接近

```math
 2e^\gamma\left[
   \frac{15}{49}\log(34/15)-
   \frac{45}{47}\big(\log(20/9)-11/20\big)
 \right] .
```

括号严格为正。事实上 $20/9<e^{4/5}<34/15$，用指数级数到四次项、余项按几何级数上界即可核对。因此括号大于
$12/49-45/188>0$。在线性筛中选足够小的固定误差后仍保持正值。

由 (1)，$\sum_{r\in\mathcal R}1/(r-1)\gg\sqrt L$。减去上述两个余项后还剩

```math
 \boxed{ |G_4|\gg X\sqrt L/(\log X)^2 .}
```

每个被保留下来的数是 $r$ 乘以一至三个不小于 $z$ 的不同素数，$r$ 自己也不小于 $Y$ 且只出现一次。这完成了[稀疏改号构造](sparse-signs.zh.md)所用的算术部分。这里没有数值搜索，也不需要假设筛后剩下的素数因子数具有任何奇偶分布。
