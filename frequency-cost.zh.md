# 分离大素数频率的代价

[研究首页](README.md) · [频率构造与符号约定](joint-frequencies.zh.md) · [反射与目标常数](height.zh.md)

沿用上一篇 (1)–(7)。令 $L=\log N$、$M=N-1$、$I=[1,1+1/(2N))$、$r_I=R(I)$，取

```math
 \mathcal L=\{\ell\text{ 素数}:N/L^6<\ell\le N/2-3\},
 \quad \mathcal J=\{1\}\cup\mathcal L,\quad
 U=\bigcup_{j\in\mathcal J} jI.
```

本篇的两个结论都只涉及显式二次型，不依赖绝对谱高度主定理的证明。

**定理 A**　取支撑在 $U$ 内的非零实阶梯函数，允许任意有限分割。则

```math
 \boxed{\sup_{R(f)=0}
 \frac{\left|\sum_p C_p^0(f)\right|}{A(f)}
 \asymp \sqrt{\frac{\log L}{L}}.}
 \tag{8}
```

**定理 B**　对上一篇 (6) 的奇素数表，记相应的函数为 $f_\tau$。在这个具体构造中，

```math
 \boxed{\inf_{\tau\in\mathbb Q_{>0}}
 \frac{M A(f_\tau)}{\tau r_I}\asymp L^{3/2}.}
 \tag{9}
```

式 (9) 估计的是**该方法给出的上界**，不表示 $\mathcal A_N$ 本身有这样的增长率。式 (8) 还说明，在这组支撑内仅改变分割和符号，仍会有很大的余量。

## 1　无穷处二次型的下界

在 $s=1/u$ 下，每一段变为 $B_j=[(1-r_I)/j,1/j]$，长 $b_j=r_I/j$。置

```math
 E(f)=\int |f|^2\,dR,\qquad
 g(s)=f(1/s).
```

我们证明对任意上述分割都有

```math
 A(f)\ \ge\ \bigl(\tfrac13 L-O(1)\bigr)E(f).
 \tag{10}
```

将每个 $B_j$ 分成 $g$ 为常数的小区间 $K$，空白部分补零。记 $b=|K|$、$l=\inf K$、常值为 $g_K$。由 $\log(1+x)\ge x/(1+x)$，

```math
 \mathcal H(1+b/l)
 =\frac{1+b/l}{b/l}\log(1+b/l)+\log(l/b)
 \ge 1+\log(l/b).
```

先控制同一 $B_j$ 内的差核。对每个 $K$，

```math
 \int_K\int_{B_j\setminus K}\frac{dt\,ds}{|s-t|}
 \le 2\int_0^b\log(b_j/x)\,dx
 =2b(1+\log(b_j/b)).
```

这里对左右两侧分别从 $s$ 到端点的距离积分。将 $2|g_Kg_{K'}|\le g_K^2+g_{K'}^2$ 代入[上一篇 (3)](joint-frequencies.zh.md)，每个 $K$ 分担的负项至多是上式乘 $g_K^2/4$。与对角项合并，至少剩下

```math
 \frac{b g_K^2}{2}\bigl(\log(l/b_j)-\Gamma_0\bigr)
 \ge \frac{b g_K^2}{2}\bigl(\log(2N)-\Gamma_0\bigr).
```

用到了 $(1-r_I)/r_I=2N$。即使分割任意细，这个下界仍成立。

不同频段的差核也可以直接控制。对 $j\ne k$，

```math
 \operatorname{dist}(B_j,B_k)
 \ge \frac{|j-k|-\max(j,k)r_I}{jk}
 \ge \frac{3|j-k|}{4jk}.
```

故对 $s\in B_j$，

```math
 \sum_{k\ne j}\int_{B_k}\frac{dt}{|s-t|}
 \le \frac43 r_Ij\sum_{k\ne j}\frac1{|j-k|}
 \le \frac23(L+1).
```

同样用平方和控制，这一项至多扣去 $(L+1)E(f)/6$。最后，和核的行积分至多为

```math
 \sum_{k\in\mathcal J}\int_{B_k}dt/t
 =|\mathcal J|\log(1+1/(2N))=O(1).
```

结合三个估计即得 (10)。

**配套上界。** 若每个 $B_j$ 等分为至多 $N^C$ 个小区间，$C$ 是固定常数，且 $g$ 在各小区间为常数，则

```math
 A(f)\ll_C L E(f).
 \tag{11}
```

因为 $l/b\ll N^{C+1}$，所以 $\mathcal H(1+b/l)\le 1+b/l+\log(l/b)=O_C(L)$。同段差核的上界里 $\log(b_j/b)\le C L$，异段的差核与全部和核已有上界。逐项取绝对值即得。

## 2　全部有限处能达到的最大比例

令 $F(u)=f(u)$、$H_\ell(u)=f(\ell u)$，在 $I$ 上用 $dR/r_I$ 作平均。由[频率分离公式 (5)](joint-frequencies.zh.md)，

```math
 \begin{aligned}
 \sum_p C_p^0(f)
 &=r_I\sum_{\ell\in\mathcal L}
     \frac{\log\ell}{\ell}\,\mathbb E(FH_\ell),\\
 E(f)&=r_I\left(\mathbb EF^2+
             \sum_{\ell\in\mathcal L}\frac{\mathbb EH_\ell^2}{\ell}\right).
 \end{aligned}
```

定义 $S=\sum_{\ell\in\mathcal L}(\log\ell)^2/\ell$。Cauchy–Schwarz 不等式和 $2ab\le a^2+b^2$ 给出

```math
 \left|\sum_p C_p^0(f)\right|\le \frac{\sqrt S}{2} E(f).
 \tag{12}
```

这个常数在以 $E(f)$ 为分母时精确可达。把 $I$ 按 $dR$ 等分两半，令 $F$ 依次取 $1,-1$，并置 $H_\ell=(\log\ell)F/\sqrt S$。各段分别平衡，(12) 取等号。将所有 $H_\ell$ 同时反号即可得到负的极值。

素数定理给出 $S\asymp L\log L$。具体地，区间内有 $\asymp\log L$ 个完整二倍段。每个 $(D,2D]$ 上有 $\asymp D/\log D$ 个素数，每个贡献 $\asymp L^2/D$，端部不足一个二倍段的部分同样有上界。对所有函数用 (10)，对上面的两等分例子用 (11)，即得 (8)。用有理数逼近系数再清分母，也可在整数阶数下逼近这个比例。

## 3　素数表的代价为何与 $(\log N)^{3/2}$ 同阶

现在取 $w(x)=\mathbf1_{\mathcal P}(x)/m$，其中 $\mathcal P$ 是小于 $N$ 的奇素数集、$m=|\mathcal P|$。置

```math
 V_\ell=\sum_{x=1}^{M} v_\ell(N-x)^2,\qquad
 Q=\sum_{\ell\in\mathcal L}\ell V_\ell .
```

关键在于

```math
 \boxed{Q\asymp N.}
 \tag{13}
```

每个剩余类在 $1,\ldots,M$ 中出现 $\lfloor M/\ell\rfloor$ 或 $\lceil M/\ell\rceil$ 次，故 $\ell V_\ell\asymp N\|v_\ell\|_2^2$。若 $\mu_\ell$ 是素数表的剩余类分布，则

```math
 \begin{aligned}
 \sum_{\ell\in\mathcal L}\|v_\ell\|_2^2
 &\le\sum_{\ell\in\mathcal L}\|\mu_\ell\|_2^2\\
 &=\frac{|\mathcal L|}{m}+
 \frac1{m^2}\sum_{\substack{p,q\in\mathcal P\\p\ne q}}
  \#\{\ell\in\mathcal L:\ell\mid p-q\}
 \le \frac{|\mathcal L|}{m}+1.
 \end{aligned}
```

最后一步只用 $0<|p-q|<N$，而 $\mathcal L$ 中的两个不同素数之积大于 $N$。对角项被单独保留。反向只取 $N/4<\ell\le N/3$，则 $\|v_\ell\|_2^2=\|\mu_\ell\|_2^2-1/\ell\ge 1/m-1/\ell\ge1/(2m)$。由素数定理，该段有 $\asymp m$ 个素数。故总和上下均为常数量级，证明了 (13)。

由[上一篇 (6)](joint-frequencies.zh.md)直接得到

```math
 E(f_\tau)=\frac{r_I}{M}\left(\frac1m+\tau^2 Q\right).
```

每段等分为 $2M$ 块，所以 (10) 和 (11) 同时适用，常数不依赖 $\tau$。于是

```math
 \frac{M A(f_\tau)}{\tau r_I}
 \asymp L\left(\frac1{m\tau}+\tau Q\right).
```

括号在 $\tau=1/\sqrt{mQ}$ 时取最小值 $2\sqrt{Q/m}$，用有理数逼近不改数量级。代入 $Q\asymp N$ 和 $m\asymp N/L$ 得 (9)。这里优化的是能量表达式，足以确定原上界的最优数量级。

## 4　怎样读这两个界

不等式 (7) 的目标是给出常数尺度的独立上界。直接丢掉非负的同余计数，已有 $\mathcal A_N\le\sum_{\ell\in\mathcal L}(\log\ell)/\ell=O(\log L)$，仍不够用。这比 (9) 小。因此即使所有有限处的编码完全准确，单独调用这条谱高度上界也没有改善已有估计。

(8) 的范围是指定的 $U$、零旗标权重、两条有理坐标线与标准度量。一种可检验的改动是让更多比值进入支撑，再估计多出的素数幂项。若支撑改变为 $V$，对指定频段以外的接触，必须独立控制其**负贡献**，才能从总和上界推出目标部分的上界。仅证明新增接触的绝对值很大并无帮助。
