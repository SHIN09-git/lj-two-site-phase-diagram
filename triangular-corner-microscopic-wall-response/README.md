# 无截断原子势中，水平松弛在双墙上究竟省多少能量

在[原子第三项](../triangular-corner-microscopic-third-term/README.md)的假设下，考虑三角 Mie 势、固定水平投影、真三维逐点球帽、去平移的零温问题。记 $\mathscr E_N=N^2(E_N-E_{\rm flat,N})$，$Q_N$ 是相同单位的纯竖向二次能。本文把[光滑帽连续第四项](../triangular-corner-finite-wall-threshold/smooth.md)转到**真原子最小值之差**，且允许完整分辨范围

$$
 p>q>2,\quad 6\mid N,\quad
 M^2=-N^2\Lambda_{\tau_N}(K)/2\to\infty,\quad \delta=M/N\to0 .
$$

仍需[严格非退化谐波窗](../triangular-mie-phase-boundary/README.md)。用缩放后的水平、竖向样本 $U=N u,\ f=N z$，即每个原子满足 $|U_v|^2+f_v^2\le B^2$ 且两者分别平均为零。$B>0$ 固定，$\Omega=\sqrt3/2$，$R^2=8B^2/9$，$\tau_N=a_N^{p-q}\uparrow\tau_z$。所有极小值均在这些局部限制内取得。

## 1. 两个可直接相减的公式

定义 $E_N^*=\min\mathscr E_N$，$E_N^\perp=\min_{U=0}\mathscr E_N$，$Q_N^*=\min Q_N$。令 $\hat\sigma=\pi B^2\sqrt{C_Z+2C}/9$，$\beta=\beta(\tau_z)$，并保留**当期** $\beta_N=\beta(\tau_N)$。用 $E_s=\sum_{v\notin\Lambda_0}|v|^{-2s}$ 表示不同色键之和，$D_\tau=p a^{-p-2}$，则

$$
 \beta(\tau)=\frac{27 D_\tau}{32a^2}
        [(p+2)E_{2+p/2}-(q+2)\tau E_{2+q/2}],\qquad
 P_*=\frac{\beta\hat\sigma}{2}(B^2/6-2R^2).
$$

令 $J_*$ 为下述单墙松弛获益。对以上每一条联合极限序列，

$$
 \begin{aligned}
 E_N^\perp-Q_N^*
   &=\beta_N R^4+\frac{2P_*}{\Omega M}+o(M^{-1}),\\
 E_N^*-Q_N^*
   &=\beta_N R^4+\frac{2(P_*-J_*)}{\Omega M}+o(M^{-1}),\\
 \boxed{\displaystyle M(E_N^\perp-E_N^*)}
   &\ \longrightarrow\ \boxed{\displaystyle 2J_*/\Omega} .
 \end{aligned} \tag{1}
$$

若 $g\ne0$，对充分大的 $N$，真原子极小点必须用到非零的水平位移。其水平谐波能仍趋于零。这两个结论可同时成立。[分项极限 (12)](dual.md)还给出水平谐波、帽内竖向损失与混合三次分别占多少。

**为什么将 $Q_N^*$ 留在左端。** 当格点修正大于 $M^{-1}$ 时，分别截断两个大能量再相减会丢失这里的信号。本证明在一个超胞内做可行比较，未把未知的谐波余项当成 $o(1/M)$。同理 $\beta_N-\beta=O(\delta^2)$，在 $M\delta^2$ 不趋零时不能随意替换。

## 2. 右端只需解一堵墙

写 $h=(C_Z+2C)/18$，$\omega=\sqrt{2/(9h)}$，$a_0=\pi/(2\omega)$。取

$$
 x_0(s)= B\sin(\mathrm{clip}(\omega s,-\pi/2,\pi/2)),\qquad
 v_0(s)=2(B^2-x_0(s)^2)/9,\qquad
 k(s)=\begin{cases}2/3,& |s|<a_0,\\8/9,&|s|>a_0.\end{cases}
$$

端点取值无关。$g,\alpha_L,\alpha_T$ 为[物理连续系数](../triangular-nonlinear-cell-gamma-limit/README.md)，在 $\tau_z$ 取值。则

$$
 J_*=-\min_{w\in H^1(\mathbb R)}\int_{\mathbb R}
       \left[\frac{\alpha_L}{2}w'^2+k w^2-g v_0w'\right]ds .
$$

[闭式和区间核算](../triangular-corner-finite-wall-threshold/smooth.md)取 $\kappa=1$。单墙最优解是奇函数，墙外有指数尾。$k$ 在墙内外不同，原因是活动色在墙内可沿竖向自由移动。下界须从逐原子球帽恢复这两个系数。

## 3. 证明顺序

1. [精细的三、四次替换](expansion.md)先在离散格上证明 $H_\parallel=O(M^{-1})$ 和 $Q_N(f)-Q_N^*=O(M^{-1})$。对四次项，单靠场的 $L^2$ 误差无法覆盖快窗口。
2. [切片和第一变分](profiles.md)处理任意 $Q_N(f)-Q_N^*=o(M)$ 序列。墙的位置可以随切片漂移，无须晶格锁定或逐格收敛。
3. [真实帽下的双向比较](variation.md)先放大或缩小竖向样本，再在墙心修复零均值。以此直接向 $Q_N^*$ 比较，得到有界截断下的水平质量代价。
4. [二维下界和原子恢复列](dual.md)用法向对偶试探，靠截断质量控制未截断的散度。上界从真谐波极小点出发，因而两边含有完全相同的格点项。

本文只研究确定性盆内最小值，不涉及热态、实验位移或未分辨的原子级薄墙。

[逐行键和检验](strips.md)在三种 Mie 幂各五个尺寸上分别核对竖向损失、水平弹性、混合三次和竖向四次，并给出 8–2.5 的有限尺寸反例。[全原势区间证明](finite.md)包含对无限键尾和 Taylor 余项的显式上界。[完整可行振幅的唯一最优点](amplitude.md)给出两个有限原子胞的最优倍数及获益区间。

[长程修正和振幅预报](prediction.md)将这族原势的收益展开到 $N^{-1}$。不拟合有限尺寸数据，两个最优振幅和两个峰值的预测均落入独立区间。

![极限和有限尺寸两种振幅收益曲线](amplitude.png)
