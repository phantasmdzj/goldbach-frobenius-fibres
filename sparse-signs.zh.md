# 在稀疏的一批素数上改号，给每个大偶数构造表示

[研究首页](README.md) · [筛法部分的证明](sparse-signs-sieve.zh.md) · [原来的移动中心构造](common-centres.zh.md)

记 $\lambda(n)=(-1)^{\Omega(n)}$。我们想造出一个完全乘性符号 $f$，保留绝大多数素数上的 $f(p)=-1$，同时让 $f(N-p)$ 的两种符号在每个大偶数上都出现很多次。这里 $p$ 必须是真素数。下面还把 $N-p$ 限制为平方自由且只有很少的素因子。

## 1　构造的结果

存在一批素数 $S$ 和一列取值于 $\{-1,1\}$ 的完全乘性函数 $f_1,f_2,\ldots$，满足

```math
 \#\{r\le x:r\in S\}\ll\frac{\pi(x)}{\sqrt{\log\log x}},
 \qquad f_j(p)=-1\quad(p\notin S,\ j\ge1).
 \tag{1}
```

同一列函数一次选定，此后不随目标整数或表示要求改变。以下取 $f=f_1$。记 $P^-(m)$ 为最小素因子，$P^-(1)=+\infty$，并记

```math
 h(X)=\lfloor\sqrt{\log_2 X}\rfloor,\qquad Y(X)=2^{h(X)}.
```

**一个素数加至多四个不同素数的乘积。** 对每个充分大的偶数 $N$，任意指定 $\epsilon=\pm1$，都有

```math
 \boxed{
 \#\left\{p\text{ 素数}:
 \begin{array}{l}
  N/4<p\le N/2,\quad m=N-p,\quad f(m)=\epsilon,\\
  \mu^2(m)=1,\quad 2\le\Omega(m)\le4,\quad P^-(m)\ge Y(N)
 \end{array}\right\}
 \gg\frac{N\sqrt{\log\log N}}{(\log N)^2}.}
 \tag{2}
```

这是一个下界。它没有声称所有至多四因子的候选在两种符号间等分。证明中会直接找到一个足够大的子集，在其上两种符号近乎等分。

**不限制第二端的因子数时**，所有充分大的整数 $N$ 都有

```math
 \#\{p<N:p\text{ 素数},\ f(N-p)=\epsilon\}
 =\frac{\pi(N-1)}2+
 O\!\left(\pi(N)e^{-c\sqrt{\log\log N}}\right)
 \tag{3}
```

其中 $c>0$。对 $f(p+1),f(p+2)$ 等不同的移动平移，也可以同时指定符号，见第 4 节。

**同一个素数服务多个中心。** 固定 $k$。取 $[X,2X]$ 内互异的整数 $N_1,\ldots,N_k$，满足对每个素数 $\ell$，$\{0,N_1,\ldots,N_k\}$ 没有占满模 $\ell$ 的所有类。只有 $\ell\le k+1$ 需要检查。存在只依赖 $k$ 的整数 $H_k$，可取 $H_1=4$。对任意 $1\le d\le\lfloor h(X)/(8k)\rfloor$ 及任意一张 $k\times d$ 的正负号表 $(\epsilon_{ij})$，至少有

```math
 \boxed{ \gg_k\ 2^{-kd}\,
 \frac{X(\log\log X)^{k/2}}{(\log X)^{k+1}} }
 \tag{4}
```

个素数 $X/4<p\le X/2$ **同时**满足

```math
 m_i=N_i-p,\qquad \mu^2(m_i)=1,\quad
 2\le\Omega(m_i)\le H_k,\quad P^-(m_i)\ge Y(X),
 \qquad f_j(m_i)=\epsilon_{ij}.
```

$X$ 足够大，只依赖 $k$。所有符号表共用相同的 $f_j$。即使只关心一个 $f$，取 $d=1$ 也给出同一素数上的 $k$ 个同时指定的符号。

**和原始 Liouville 函数的距离。** 这里的稀疏性是在素数集合上衡量的。$S$ 上的素数倒数和发散。式 (2) 的证明专门挑出了含有 $S$ 中因子的候选，正是在这些数上不能把 $f$ 换回 $\lambda$。这些结论没有给出 $\lambda(N-p)$ 的符号分布，也没有证明二元 Goldbach。

## 2　怎样挑出可以改号的素数

按升序列出素数 $r_i$。令

```math
 a(r)=\min\{a\in\mathbb N_{\ge1}:r\le 2^{2^{a^2}}\},
 \qquad W_j=\sum_{i\le j}\frac1{a(r_i)}.
```

每当 $\lfloor W_j\rfloor$ 比前一次增加时，就选入 $r_j$。故每段素数中入选的个数与权重之和相差至多 1。把 $r\le\sqrt x$ 的部分单独估计，剩下部分 $a(r)\asymp\sqrt{\log\log x}$，得到 (1) 的个数界。

以下用自然对数，$\log_2$ 除外。令 $L=\log\log X$，$Y=Y(X)$。对每个固定 $\alpha>0$，有

```math
 \sum_{\substack{Y\le r\le X^\alpha\\r\in S}}\frac1r
 =\sum_{Y\le r\le X^\alpha,\ r\ {\rm prime}}\frac1{r\,a(r)}
    +O(1/Y)
 \asymp_\alpha\sqrt L .
 \tag{5}
```

第一步来自分部求和。区间上 $a(r)\asymp\sqrt L$，而所有素数的倒数和由 [Mertens 公式](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)为 $L/2+O_\alpha(1)$。这就是少数素数为何仍能参与许多表示。

## 3　让乘法保留指定的正负号

在每个 $r\in S$ 上放一列二进制数 $b_j(r)\in\mathbb F_2$，只允许前 $\lfloor\log_2 r\rfloor$ 位非零。其他素数一律放零。定义

```math
 f_j(m)=\lambda(m)(-1)^{\sum_{r\in S} b_j(r)v_r(m)} .
 \tag{6}
```

这是把素因子指数向量模 2 后做线性映射。由 $v_r(mn)=v_r(m)+v_r(n)$，每个 $f_j$ 都完全乘性。

考虑 $1\le n\le X$ 的一个区间 $I$，令 $m_i=|n+t_i|$，其中 $t_i$ 是互异非零整数，且 $1\le m_i\le2X$ 在 $I$ 上成立。对一个素数 $p\in I$，要求每个 $m_i=|p+t_i|$ 都有一个自己的素因子，具体条件为

```math
 r_i\in S,\quad r_i\ge Y,\quad v_{r_i}(m_i)=1,\quad
 r_i\nmid m_j\quad(j\ne i).
 \tag{7}
```

把满足 (7) 的素数放入 $G$。另记 $G_H$ 为其中所有 $m_i$ 均平方自由、最小素因子至少为 $Y$、计重素因子数在 $[2,H]$ 内的子集。这两个集合都不依赖还未决定的数位 $b_j$。

**分配符号。** 可以决定全部数位，使对每个固定 $k,H$，每个上述移动配置，$A=G$ 或 $G_H$，每张第 1 节允许的符号表，都有

```math
 \boxed{
 \#\{p\in A: f_j(m_i)=\epsilon_{ij}\ (\forall i,j)\}
 =2^{-kd}|A|+O(XY^{-1/4}).}
 \tag{8}
```

这里只要 $X$ 足够大。即使再限定每个 $m_i$ 的 $\Omega$ 值，也可同时做到同一个绝对误差。

### 3.1　找到决定乘积的最后一批素数

对每个位置取一个向量 $\gamma_i\in\mathbb F_2^d$，不全为零。考虑乘积

```math
 V_\gamma(p)=\prod_{i,j} f_j(m_i)^{\gamma_{ij}},\qquad
 v(r,p)=\sum_i v_r(m_i)\gamma_i\in\mathbb F_2^d .
```

取 $\gamma_i\ne0$ 的一行，(7) 保证 $v(r_i,p)=\gamma_i\ne0$。因此

```math
 R(p,\gamma)=\max\{r\in S:v(r,p)\ne0\}
```

存在且至少为 $Y$。这个最大素数与所有数位的选择无关。它以上的素数在 (6) 的改号部分全部抵消，原先的 $\lambda$ 因子是已知的确定系数。

### 3.2　按素数大小逐批决定数位

按 $P=2^a$ 递增处理 $[P,2P)$ 中的素数，前面已经决定的数位固定。本批先把允许的数位看作独立公平比特。对给定的一组参数，考虑

```math
 Z=\frac1X\sum_{\substack{p\in A\\P\le R(p,\gamma)<2P}}V_\gamma(p).
```

非空时 $P\ge Y$，因为 $Y$ 也是 2 的幂。每项在最大素数上至少用到一个独立公平比特，$d\le h(X)\le\log_2 P$ 保证这位可以使用。因此无论以前如何选择，$\mathbb E Z=0$。

更改本批一个素数 $r$ 的整列数位，只影响至少有一个 $m_i$ 被 $r$ 整除的 $p$。每条式子至多影响 $X/r+1$ 个输入，且非空时 $P\le 2X$。故 $Z$ 的改变量至多 $6k/P$。本批至多 $P$ 个独立列。由[有界差分不等式](https://web.stanford.edu/class/stats300b/Slides/06-concentration.pdf#page=25)，

```math
 \Pr\{|Z|>P^{-1/4}\}
 \le 2\exp(-c_0 P^{1/2}/k^2).
 \tag{9}
```

在这一批同时考虑 $k,H\le a$，其中 $A=G$ 时不用 $H$。只需考虑 $X<2^{(a+1)^2}$，更大的 $X$ 有 $Y>P$。区间、平移、$\Omega$ 限制及向量的总选择数至多 $\exp(O((a+1)^3))$。确实，每个 $|t_i|\le3X$，每个 $\Omega$ 至多 $\log_2(2X)$，向量的总位数至多 $a$。因此 (9) 的并集界最终小于 1。

依次选用使所有这些和都小的第一种数位赋值，按素数和位次排序。若某个早期小批不存在这样的选择就全填零。每步只是有限选择，极其昂贵，证明不依赖实际搜索。对每个固定 $k,H$，当 $X$ 足够大时，所有可能用到的 $P\ge Y(X)$ 都已跨过这些早期小批。

### 3.3　从乘积恢复全部符号

固定非零 $\gamma$，按 $R(p,\gamma)$ 所在的批次求和。于是

```math
 \left|\sum_{p\in A}V_\gamma(p)\right|
 \le X\sum_{P=Y,2Y,4Y,\ldots}P^{-1/4}\ll XY^{-1/4}.
```

展开 $2^{-kd}\prod_{i,j}(1+\epsilon_{ij}f_j(m_i))$。常数项给出 $2^{-kd}|A|$，其余至多 $2^{kd}-1$ 个和的误差也除以 $2^{kd}$。这就证明了 (8)。

## 4　把真素数放回去

[筛法证明](sparse-signs-sieve.zh.md)给出以下三项。第三项需要加权线性筛，前两项用基本引理即可。

1. 对任意上述互异非零平移，$I$ 内落在 $G$ 外的素数至多 $O_k(\pi(X)\exp(-c\sqrt L))$。
2. 若 $m_i=N_i-p$，中心满足第 1 节的条件，$I=(X/4,X/2]$，则某个固定 $H_k$ 满足
   $|G_{H_k}|\gg_k XL^{k/2}/(\log X)^{k+1}$。
3. 单中心时同一结论可以取 $H_1=4$。

结合 (8)，对任意固定 $k,d$，即使不要求 (7)，也有

```math
 \#\{p\in I:p\text{ 素数},\ f_j(|p+t_i|)=\epsilon_{ij}\ (\forall i,j)\}
 =2^{-kd}\#\{p\in I:p\text{ 素数}\}
  +O_k(\pi(X)e^{-c\sqrt L}).
```

这里误差按整个 $[1,X]$ 计，对极短区间不保证相对精度。取 $k=d=1,t_1=-N,X=N,I=[1,N-1]$ 即 (3)。

在第二、三项中，即使 $d$ 随 $X$ 增长，$2^{kd}\le Y^{1/8}$，故

```math
 \frac{XY^{-1/4}}{2^{-kd}|G_{H_k}|}
 \ll_k Y^{-1/8}(\log X)^{k+1}=o(1).
```

由此得到 (4)，特别是 (2)。因为 $|G_{H_k}|$ 计数的每一行均含有 $S$ 中的素因子，(2) 的所有这些见证都可以要求有此性质。

## 5　原来的符号究竟还剩在哪里

有一个可以直接计数的差别。虽然 $f(p)$ 和 $\lambda(p)$ 在几乎所有素数上相同，但对每个充分大的 $N$，

```math
 \boxed{
 \#\{p<N:p\text{ 素数},\ f(N-p)\ne\lambda(N-p)\}
 =\tfrac12\pi(N-1)+O\!\left(\pi(N)e^{-c\sqrt{\log\log N}}\right).}
 \tag{9}
```

取 $k=d=1$，在 $G$ 上按 $\Omega(N-p)$ 分层。每层上 $\lambda(N-p)$ 为常数，式 (8) 允许选择相反符号。共有 $O(\log N)$ 层，累积的绝对误差为 $O(N\log N\cdot Y^{-1/4})$，可吸收到 (9) 的误差中。再加上第 4 节估计的 $G$ 外素数即可。同一推导对 $p+1$ 等任意允许的单个非零平移也成立，误差按整个 $[1,X]$ 计。

在单中心的 $G_4$ 内再固定 $\Omega(m)=a$，$a\in\{2,3,4\}$。式 (8) 仍然适用。至少有一层包含 $|G_4|/3$ 个以上的表示，在这一层中原始符号 $\lambda(m)=(-1)^a$ 完全相同，$f(m)$ 却有一半左右取相反的值。这一层可随 $N$ 改变。

所以极少的素数改号，在构造出来的表示中能改变大量符号。我们不能凭素数上的高相似度把估计传回 $\lambda$。这里的正面结果是一组确定的完全乘性函数及它们在真素数平移和反射上的表示定理。

相关背景可参看 [Tian Caolin 关于随机乘性函数固定和符号的预印本](https://arxiv.org/abs/2611.29521)。该文研究固定和两端的随机符号分布。本文按素数块选值，对一端为真素数的多个移动配置同时分配符号。这里不依赖该预印本的结论，也不主张优先权。
