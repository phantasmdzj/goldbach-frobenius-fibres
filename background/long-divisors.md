# 从 von Mangoldt 卷积到长除数和

[返回导数纤维的覆盖定理](../derivative.zh.md)

记 $\mu$ 为莫比乌斯函数，$\lambda(n)=(-1)^{\Omega(n)}$，$\Lambda$ 为冯·曼戈尔特函数。下文 $N$ 是充分大的偶数。所求的强下界为

```math
G(N)=\sum_{1\le n<N}\Lambda(n)\Lambda(N-n)\gg\mathfrak S(N)N,\qquad
 \mathfrak S(N)=\prod_{\ell\mid N}\frac{\ell}{\ell-1}
 \prod_{\ell\nmid N}\left(1-\frac{1}{(\ell-1)^2}\right),
```

两积均遍历素数。偶数上 $\mathfrak S(N)$ 有绝对正常数下界。任一项为真素数幂（指数至少 2）的总贡献是 $O(\sqrt N\log^2 N)$，足以排除。该下界比每个充分大的偶数有一组表示更强。

## 短除数主项与长除数余项

对 Möbius 反演的除数和作双曲线分割。取 $R=\lfloor\sqrt N/(\log N)^B\rfloor$，常数 $B$ 足够大。定义

```math
\begin{aligned}
 U_R&=\sum_{d\le R}\mu(d)\log(R/d)
       \sum_{\substack{1\le a<N\\a\equiv N\pmod d}}\Lambda(a),\\
 V_R&=\sum_{\substack{m\ge1,\ r>R\\ mr<N}}
       \mu(r)\Lambda(N-mr)\log(r/R).
\end{aligned}
```

有精确恒等式与渐近式

```math
G(N)=U_R-V_R-\Lambda(N-1)\log R,\qquad
 U_R=\mathfrak S(N)N+o(N).
```

第一式来自 $\sum_{d\mid n}\mu(d)\log(R/d)=\Lambda(n)+1_{n=1}\log R$。将 $d>R$ 写作 $r$，令 $n=mr$。这一步没有假设 $n$ 无平方因子，也没有删去 $mr=N-1$ 或改变对数权。

第二式的证明如下。

1. 对 $(d,N)=1$ 用 [Bombieri–Vinogradov 定理](https://arxiv.org/pdf/2006.05954#page=1)，在 $N-1$ 处取上限，误差多付 $\log R$ 仍为 $o(N)$。把主项中的 $N-1$ 换成 $N$ 代价也为 $o(N)$。若 $(d,N)>1$，非零项的 $a$ 必是某个 $\ell\mid N$ 的幂，所有这类 $a$ 共 $O(\log^2 N)$ 个。每个 $a$ 至多涉及 $\tau(N-a)=N^{o(1)}$ 个除数。
2. 剩下的纯数论乘子满足

```math
\sum_{\substack{d\le R\\ (d,N)=1}}
 \frac{\mu(d)}{\varphi(d)}\log(R/d)=\mathfrak S(N)+o(1).
```

可对照 [Aquila 式 (22) 前的计算](https://hexagonmath.org/pdf/2612.00985v1#page=29)。为说明一致性，把系数写成 $(\mu(n)/n)*h_N$。$h_N$ 在 $\ell\mid N$ 处的生成函数是 $(1-z/\ell)^{-1}$，其余处是 $(1-z/(\ell-1))/(1-z/\ell)$。在 $z=1$ 取积即 $\mathfrak S(N)$。对 $\delta=1/\log(3+\log N)$ 有 $\sum_b|h_N(b)|b^\delta\ll(\log\log N)^{O(1)}$。这是因为不整除 $N$ 的局部非恒项绝对和为 $O(\ell^{-2+\delta})$，其余素数在 $(\log N)^2$ 处分开，小的用 Mertens 界，大的至多 $O(\log N)$ 个。卷积中 $b>\sqrt R$ 的部分即使乘上 $O(\log^2 R)$ 也可忽略。其余部分用经典素数定理的推论 $\sum_{a\le y}\mu(a)\log(y/a)/a=1+O_A((\log y)^{-A})$，其中 $y=R/b\ge\sqrt R$。

这里的目标是找到绝对常数 $\eta>0$，对每个充分大的偶数证明

```math
\boxed{\quad V_R(N)\le(1-\eta)\,\mathfrak S(N)N.\quad} \tag{1}
```

只需单侧控制。若证明 $V_R=o(\mathfrak S(N)N)$，就得到二元 Hardy–Littlewood 主项。由恒等式，(1) 在调整正常数后与上述强下界等价。这给出工作量的标尺，并未降低问题的已知难度。
