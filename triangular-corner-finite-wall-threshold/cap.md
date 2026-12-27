# 同一个热蚀缩模型的三种端部几何，与水平松弛的精确消失

采用[仓库的形貌速率泛函](../triangular-corner-sharp-ginzburg-erosion/README.md)和[本目录记号](README.md)。先固定极限椭球与球帽，再让连续泛函的负失谐增大。以下只解释这个有序极限，不宣称对有限温度原子 Gibbs 态已经取得同一精度。

记热椭球**水平半轴**为 $a$、竖半轴为 $b$，二者均为正。此处 $a$ 不表示原子间距。外球半径 $A>\max(a,b)$。给定 $\rho=|U|$ 后，任一颜色可用的竖向半径为 $H(\rho)$，令 $B=H(0)$，
$d(\rho)=B^2-H(\rho)^2$。在水平投影允许范围内 $d$ 连续，对 $\rho>0$ 严格为正。

| 条件 | $d(\rho)$ 在零点的首项 | 畴壁的水平松弛 |
|---|---|---|
| $a^2>bA$ | $\kappa\rho$ | 所有足够大质量下，任一极小图的水平位移恒为零 |
| $a^2=bA$ | $\kappa\rho^{4/3}$ | 以冻结水平位移时的精确最小值为参照，[获益为 $m^{-3/2}$ 阶](transition.md)（$g\ne0$） |
| $a^2<bA$ | $\kappa\rho^2$ | [墙内与墙外共同决定 $m^{-1/2}$ 项](smooth.md) |

[临界窗口](transition.md)给出外球半径距接触阈值为 $O(1/m)$ 时的统一过渡公式。

## 1. 由切点算出端部

按水平旋转对称性，判定可行需使下式不超过 $A^2$：

$$
 \max_{0\le t\le1}
 \big[(\rho+a\sqrt{1-t^2})^2+(y+bt)^2\big],\qquad y=|q_j|.
$$

当 $\rho=0$，这是二次多项式最大值。若 $a^2>bA$，切点在内部，

$$
 B^2=(A^2-a^2)(a^2-b^2)/a^2,\qquad
 t_0=\frac{bB}{a^2-b^2}<1,\qquad
 \kappa=\frac{2B a\sqrt{1-t_0^2}}{B+b t_0}.
$$

最后一式由唯一的非退化最大点求导。此时 $d(\rho)$ 在整个可行区间上至少为某个正常数乘 $\rho$。

其余两种情形 $B=A-b$。记 $u=\sqrt{1-t^2}$。在 $a^2<bA$ 时，$y=B$ 处相对 $A^2$ 的增量是
$\rho^2+2a\rho u-(bA-a^2)u^2+O(u^4)$。最大点满足 $u=a\rho/(bA-a^2)+O(\rho^3)$，再解 $y=H(\rho)$，得

$$
 \kappa=Bb/(bA-a^2).
$$

若 $a^2=bA$，$y=B$ 处的增量精确为
$\rho^2+2a\rho u-bB(1-\sqrt{1-u^2})^2$。最优 $u\sim(2a\rho/(bB))^{1/3}$。两种极点情形在 $\rho\to0$ 时关于 $y$ 的斜率都趋于 $2A$，故临界情形

$$
 \kappa=\frac{3B}{4A}(2a)^{4/3}(bB)^{-1/3}.
$$

这些展开也可直接在最大化后用上下两个切点夹住斜率。真零热球帽单独取 $H(\rho)=\sqrt{A^2-\rho^2}$，$B=A,\ \kappa=1$。

## 2. 线性损失使全耦合最优解完全冻结

记 $P_\beta(u)=u+\epsilon^2\beta(u^2-2R^2u)$，令 $E_0$ 为要求 $U=0$ 的精确最小值，包含常数项。沿用[有限质量定理](README.md)的截断中位坐标 $x$。对每个可行场，在半径 $H(\rho)$ 的小盒子内用相同的未截断中位数校准，并利用方差的盒内最大值，得

$$
 V\ge\max\left(v(x)+\tfrac23 d(\rho),\ \tfrac89 d(\rho)\right). \tag{3}
$$

这里若未截断值越过 $B$，第一项由第二项直接推出。令 $\Delta=V-v(x)$。在总能不超过 $E_0$ 时，配方给 $\langle V\rangle=O(\epsilon)$，符号面积满足 [第 2 节](README.md)的前提。令 $E$ 是其中标量能量以 $f=P_\beta\circ v$ 计算的非负余量，故

$$
 \left\langle\left(\sqrt h|\nabla x|-\sqrt f/\epsilon\right)^2\right\rangle\le (1+O(\epsilon))E .
$$

由于 $P_\beta'=1+O(\epsilon^2)$，全能减 $E_0$ 至少为

$$
 E+(1-O(\epsilon^2))\epsilon^{-2}\langle\Delta\rangle
    +\langle Q(U)-g\Delta\operatorname{div}U+g\,v'(x)\nabla x\cdot U\rangle,
\quad Q=\tfrac12[\alpha_L(\operatorname{div}U)^2+\alpha_T(\operatorname{curl}U)^2].
$$

交叉项中 $-g\Delta\operatorname{div}U$ 可用一半弹性能和 $C\langle\Delta\rangle$ 吸收，因为 $\Delta$ 有界。最后一项用前述平方误差与 Young 不等式。$d(\rho)\ge c\rho$ 且水平域有界，故 $\rho^2\le C\Delta$。合得

$$
 \mathcal G-E_0\ \ge\ E/2+\tfrac12\langle Q\rangle+
  (1-O(\epsilon^2))\epsilon^{-2}\langle\Delta\rangle
   -\epsilon^{-1}\langle L_\epsilon(x)\rho\rangle,\qquad
 L_\epsilon=|g v'|\sqrt{f/h}. \tag{4}
$$

$L_\epsilon$ 一致有界。由 (3)，质量代价严格压过可能的水平获益，除非 $\rho=0$ 几乎处处。于是完整耦合模型的极小值恰为 $E_0$，全部极小图都由[有限质量定理](README.md)给出。此处并未假设 $g$ 很小。证明对任意具有 $d(\rho)\ge c\rho$ 和有界水平投影的同类帽有效。

## 3. 哪类 Mie 势能出现线性损失？

由[声学与两谷的对数系数](../triangular-corner-realspace-law/README.md)，原 Hessian 的点对角块给

$$
 \left(\frac ab\right)^2
 = \frac{(\alpha_L^{-1}+\alpha_T^{-1})/2}{C_Z^{-1}+2C^{-1}} .
$$

只用硬谐波对数系数，这一步不需要关于非线性热分布的弱收敛假设。两个光学谷都要计入。对原 $p>q>2$ 的 Mie 势，令 $Z_u$ 为单位三角格 $|v|^{-2u}$ 的全非零和，$E_u=(1-3^{-u})Z_u$，$\tau_z=E_{1+p/2}/E_{1+q/2}$，$P=Z_{p/2},\,D=\tau_z Z_{q/2}$。去掉共同的物理正因子后，

$$
 \begin{aligned}
 C_Z&=(D-P)/4,&
 C&=[(3^{1-q/2}-1)D-(3^{1-p/2}-1)P]/8,\\
 \alpha_L&=[(3p+2)P-(3q+2)D]/16,&
 \alpha_T&=[(p-2)P-(q-2)D]/16 .
 \end{aligned}
$$

前两项由 [K 点法向符号](../triangular-heat-ratio/README.md)的二次展开得到，角点余弦在同色子格为 1、其余为 $-1/2$。后两项由六重旋转下的四次角均值 $3/8,1/8$ 得到。$\alpha_L>0$ 等价于位于[稳定幂域](../triangular-mie-phase-boundary/README.md)的严格一侧。

| $(p,q)$ | $\alpha_L$ 约值 | $a/b$ 的外包区间 | 可行例子 |
|---|---:|---:|---|
| $(12,6)$ | 6.34143 | (0.07280997, 0.07280998) | 对每个 $A>b$ 都是二次损失 |
| $(8,5/2)$ | 0.00778523 | (2.68648475, 2.68648476) | $A/b=4$ 线性损失，$A/b=9$ 二次损失 |

第二行的临界 $A/b=(a/b)^2$ 在 $(7.21720034,7.21720035)$。两例均检验四个二次系数严格为正。这些例子涉及固定幂与给定极限约束的理论模型，不是材料实验值。

[axes.py](axes.py) 用 python-flint 0.9.0 的 Arb 复核，运行 `python -B axes.py`。采用 $Z_u=6\zeta(u)3^{-u}(\zeta(u,1/3)-\zeta(u,2/3))$。这个因式分解来自 Eisenstein 整数按范数计数，六个单位，素数 3 分歧、模 3 余 1 分裂、余 2 惰性。其欧拉乘积即给该等式。脚本另以格点部分和及平方外框的尾界检查 $u=2$ 的归一。
