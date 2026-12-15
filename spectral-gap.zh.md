# 谱侧还差多少，进位函数能否补足

[研究首页](README.md) · [反射的联合编码](joint-frequencies.zh.md) · [代价的上下界](frequency-cost.zh.md)

第四篇后半部给出一个比定理陈述更适合这里的量。它精确记录无穷处上界与有限处贡献之间的差。我们可以区分两种操作的作用，一种是在原来的函数上叠加低能量函数，另一种是重新设计整个函数，使它在零点上的取值发生实质变化。

## 1　把差额写成零点和

沿用前两篇的 $A(f)$、$C_p^0(f)$ 和 $R(f)$。置

```math
 \begin{aligned}
 T(f)&=\sum_p C_p^0(f),\qquad B(f)=\int f(u)\,\frac{du}{u},\\
 W(f)&=A(f)+B(f)R(f)-T(f),\\
 H_f(s)&=\int_0^\infty f(u)u^{-s}\,\frac{du}{u}.
 \end{aligned}
```

按原稿[标量能量的定义](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L14309-L14318)和[特征能量引理的主特征情形](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L14738-L14751)，对紧支撑实阶梯函数有

```math
 \boxed{W(f)=\frac12\sum_\rho
         H_f(\rho)\overline{H_f(1-\bar\rho)}.}
 \tag{14}
```

这里 $\rho$ 遍历 Riemann ζ 函数的非平凡零点，计重数。原文给出绝对收敛。保留反射点 $1-\bar\rho$ 很重要。把右端每项直接换成模平方会用到额外的零点信息。以下推导不作这种替换。

若 $R(f)=0$，则 $W(f)=A(f)-T(f)$。对[上一篇](frequency-cost.zh.md)的窄频段 $U$，式 (8) 给出一致估计

```math
 W(f)=A(f)\left(1+O\left(\sqrt{\frac{\log L}{L}}\right)\right),
 \qquad L=\log N.
 \tag{15}
```

对具体的素数表函数 $f=f_\tau$，令 $K=M/(\tau r_I)$，则 $K T(f)=\mathcal A_N$。从上一篇 (9)–(13) 还可得

```math
 K W(f)\asymp L\left(\frac{1}{m\tau}+\tau Q\right)
 \gg L^{3/2}.
 \tag{16}
```

因此这个模型的大部分无穷处代价都留在差额里。式 (15)–(16) 只用显式二次型的计算。式 (14) 进一步指明这一差额在零点侧的表达。

## 2　加入其他频段时，怎样避免把未知量带回去

设 $R(g)=0$，允许 $g$ 在任意正频率上有紧支撑。若能独立给出

```math
 D\le T(f+g)-T(f),
```

则引用[谱高度不等式的平衡情形](joint-frequencies.zh.md)得到

```math
 \mathcal A_N\le \mathcal U:=K(A(f+g)-D).
```

把右侧减去目标，精确地有

```math
 \boxed{\mathcal U-\mathcal A_N
   =K W(f+g)+K\bigl(T(f+g)-T(f)-D\bigr).}
 \tag{17}
```

右端两项都非负，第一项的非负性在此来自引用的谱高度不等式，第二项来自对额外接触的下界。若把 $D$ 定义成未知差本身，(17) 只能用于诊断。要产生新的算术估计，需要给出计算 $D$ 的独立理由。

**必要条件。** 要在上述框架里获得一个固定常数上界 $\mathcal U\le C$，必须有

```math
 \frac{W(f+g)}{W(f)}\ll L^{-1/2}.
 \tag{18}
```

事实上，上一篇 (13) 的证明给出 $\sum_\ell\|v_\ell\|_2^2=O(1)$，故 $|\mathcal A_N|\le L\sum_\ell\|v_\ell\|_2^2=O(L)$。由 (17)，$K W(f+g)\le C+O(L)$，再用 (16) 即得。这里没有假设固定和已经有素数表示。

对 $R=0$ 的实阶梯函数，引用的平衡不等式使 $W$ 成为半正定二次型。可在原分割上同时逼近正负系数并微调一处正段或负段的端点来保持平衡。下节给出这种延拓的细节。

记 $\langle f,g\rangle_W=(W(f+g)-W(f)-W(g))/2$。半范数的反三角不等式和 (18) 要求

```math
 \sqrt{W(g)/W(f)}=1+O(L^{-1/4}),\qquad
 \frac{\langle f,g\rangle_W}{\sqrt{W(f)W(g)}}=-1+O(L^{-1/2}).
 \tag{19}
```

第二式由 $2\sqrt{W(f)W(g)}+2\langle f,g\rangle_W=W(f+g)-(\sqrt{W(f)}-\sqrt{W(g)})^2$ 得到。也就是说，辅助函数必须具有可比的能量，而且在这个二次型下要与原函数几乎反向。取 $g=-f$ 虽然满足这一点，却让额外接触恰为 $-T(f)$，估计 $D$ 就回到了原问题。这个检查排除了一个表面的捷径。

### 实系数的延拓

为完整起见，设 $f$ 为非零平衡实阶梯函数。对固定分割，把非零值用同号有理数逼近，保持零值为零。若积分有小偏差，选一个与偏差同号的非零区间，将其缩短一小段，缩掉的 $dR$ 质量等于偏差绝对值除以该段系数的绝对值。区间端点在原定理中允许为实数。这样得到精确平衡且可清分母的数据。所有支撑在同一个远离零的紧区间内，$T$ 中只有有限个素数幂。各交叠长度连续，无穷处差核积分的连续性由[原文的 $t\log t$ 公式](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L870-L886)及 $0\log 0=0$ 得到。故平衡不等式延拓到实系数。将它用于 $f+t g$ 的所有实 $t$ 就得到上述半正定性。

## 3　直接叠加进位函数的检验

原稿[零能量函数引理](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L14579-L14600)中无平移的标量进位为

```math
 d_{a,b}(u)=\lfloor(a+b)u\rfloor-\lfloor au\rfloor-\lfloor bu\rfloor,
 \qquad a,b>0 .
```

将它在 $X$ 处截断，记为 $d_{a,b}^{[X]}$。对固定的有限组斜率，原引理给出任意两项的 $W$ 极化配对为 $O((1+\log X)^3/X)$。取有限个这样的截断函数的线性组合 $g_X$，系数有界且 $R(g_X)=0$。这种平衡可以通过减掉一个固定斜率的截断进位的适当倍数实现。进位在零附近消失且取值为 0 或 1，故 $R$ 有界。选取 $d_{1,1}$ 时，它在 $[1/2,1)$ 恒为 1，截断后的 $R$ 也有正常数下界。

于是 $W(g_X)=O((1+\log X)^3/X)$。固定 $N$ 和 $f$ 再让 $X$ 趋于无穷，得到

```math
 \boxed{W(f+g_X)=W(f)+o(1).}
```

这一步也可直接用原引理对固定 $f$ 的混合项估计。原文的常数允许依赖固定分割，不能凭此交换 $N$ 和 $X$ 两个极限。若让它们一起变化，由反三角不等式仍有一个明确界限，只要 $W(g_X)=o(W(f))$ 且二者平衡，就无法满足 (18)。

该结论针对把低能量函数**直接加在已有的带符号测试上**这一操作。原稿还用进位设计阶数的上包络和不同嵌入处的延拓，见[原稿的两项推论](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L14607-L14640)。这些操作改变了原始数据，不能由上述结论一并排除。

## 4　下一步要检验的两个量

若尝试让不同整数倍的频段发生更多交叠，应同时记录 (17) 的两项。一方面，按 (19) 检查新旧函数的混合项能否抵消原有差额。另一方面，对新增素数幂接触给出独立下界，明确是否又出现全部 $x+y=N$ 的计数。前一个要求是谱估计，后一个要求仍是加法算术。两者目前都没有在常数尺度上同时做到。
