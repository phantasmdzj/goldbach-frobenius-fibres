# 由局部反交换控制整体迹

[研究首页](../README.md) · [有限阶版本](finite-traces.zh.md) · [反交换算子的构造与限制](dyadic-operators.zh.md)

本文是有限阶版本的起点。所有结论都以同一个整数矩阵在不同素数下的约化为对象。

## 引理

令 $A\in M_d(\mathbb Z)$，每个复特征值的绝对值至多 $R$，其中 $R\ge1$。给定 $0\le r\le d$ 和有限的奇素数集合 $\mathcal P$。假设对每个 $\ell\in\mathcal P$，都存在 $D_\ell\in M_d(\mathbb F_\ell)$ 满足

```math
D_\ell A+AD_\ell=0,\qquad \operatorname{rank}D_\ell\ge d-r.
```

若 $\sum_{\ell\in\mathcal P}\log\ell\ge2d\log(2R)$，则

```math
|\operatorname{tr}A|\le 2rR.
```

## 证明

记 $P(t)=\det(tI-A)$，$Q(t)=\det(tI+A)$。取首一最大公因子 $G$，写成 $P=GP_0$ 与 $Q=GQ_0$。由 Gauss 引理，所有因子都可取为首一整数多项式。设 $P_0,Q_0$ 的共同次数为 $s$。若 $s=0$，则 $P=Q$，一次迹为零。以下设 $s>0$。

两剩余因子互素，故 $\Delta=\operatorname{Res}(P_0,Q_0)$ 为非零整数。每对复根之差的模至多 $2R$，故

```math
1\le|\Delta|\le(2R)^{s^2}.
```

在 $\mathbb F_\ell$ 上，$D_\ell$ 使 $A$ 在 $V/\ker D_\ell$ 上的作用与 $-A$ 在 $\operatorname{im}D_\ell$ 上的作用同构，$V=\mathbb F_\ell^d$。所以 $P,Q$ 模 $\ell$ 的最大公因子次数至少为 $d-r$。约去首一的 $G$ 后，$P_0,Q_0$ 模 $\ell$ 的最大公因子次数至少为 $(s-r)_+$。

设这个次数为 $e$。Sylvester 矩阵对应于次数均小于 $s$ 的多项式对到 $UP_0+VQ_0$ 的映射。模 $\ell$ 约去次数为 $e$ 的最大公因子后，互素性说明所有核向量都由两个约化因子交叉相乘并取相反号得到，公共乘子次数小于 $e$。故核维数为 $e$。在模 $\ell$ 下将核基扩充为一组列基，提升到整数，便可在行列式中提出 $\ell^e$。因变换行列式与 $\ell$ 互素，$\ell^e\mid\Delta$。

合并所有素数，得到

```math
(s-r)_+\sum_{\ell\in\mathcal P}\log\ell
\le s^2\log(2R).
```

若 $s>r$，则 $2d(s-r)\le s^2\le ds$，所以 $s\le2r$。若 $s\le r$，结论已成立。两张谱的公共部分在迹之差中消去，于是 $2|\operatorname{tr}A|\le2sR$，证毕。

## 与固定和的关系

令 $d$ 为不小于 $N$ 的最小二次幂。取 $|f|,|g|\le1$ 的整数权，在区间 $[1,N-1]$ 外补零。令

```math
H_d=\begin{pmatrix}1&1\\-1&1\end{pmatrix}^{\otimes\log_2 d},
\qquad A=\operatorname{diag}(f(x))H_d\operatorname{diag}(g(N-x)).
```

$H_d$ 的对角元均为 1，且 $H_dH_d^\top=dI$，因此 $\operatorname{tr}A=\sum_{1\le x<N}f(x)g(N-x)$，算子范数至多 $\sqrt d$。引理把单个固定和的上界归结为一批局部假设。对于具有正主项的素数对计数，还须先分离主项。适用的整数模型见[有限阶笔记第 5 节](finite-traces.zh.md)。这里未证明真实权重满足局部假设。
