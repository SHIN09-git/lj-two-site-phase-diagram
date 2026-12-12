# 二维 Lennard–Jones 二原子胞的基态相图

**SHIN09-git** · 研究记录、计算机辅助证明与复算代码

给定任意二维晶胞的形状，两个相同的原子应该怎样摆放，能使零温每原子势能最低？这里将胞内相对位置和整体尺度都放开，计入无限多个周期像。每个相对位置都独立优化尺度。

> **Scale-relaxed planar two-site Lennard–Jones configurations.** The period lattice has basis $(1,0),(\tau,H)$ up to a positive dilation. We optimize the relative shift of its two cosets on the whole torus, using the full 12–6 potential. Two inverted shifts represent the same unlabeled structure. The notes and interval certificates document the precise scope of each result.

设 $\Lambda=\mathbb Z(1,0)+\mathbb Z(\tau,H)$，第二个原子的错位为 $q$。物理点集是 $a[\Lambda\cup(\Lambda+q)]$。对势为 $V(r)=r^{-12}-2r^{-6}$。将从原点到其他所有原子的无量纲距离的 $-6$ 次幂和与 $-12$ 次幂和分别记为 $T,U$，则

$$
a_*=(U/T)^{1/6},\qquad E_*=-T^2/(2U).
$$

## 完整相图

**[全局分类、证明和复算](PHASE-DIAGRAM.md)** · [绘图截面的区间数据](phase_boundary.csv) · [并行复算脚本](verify_phase.py) · [English figure](PHASE-DIAGRAM-en.png)

任选最短晶格向量作为第一基向量，将基约化为 $0\le t\le1/2,\ H^2+t^2\ge1$。在这个区域内，只有两种结果。深色曲线及左侧只有胞心全局最优，其余区域恰有两个反演等价的最低点。远处的竞争错位不会先于胞心分岔改变全局最低点。

![完整的形状相图](PHASE-DIAGRAM.png)

曲线只折返一次。对图中虚线所示的 20% 水平错开，从高向低经过约 2.058744 和 1.418838 两个临界高度。中间只有胞心最优，两侧各有两个最优错位。图上方一直到无限高都属于两支区域。

## 允许排间水平错开自行调整

[全高度分类表与低处证明](STACKING-LOW.md) · [剪切跳变的证明](STACKING.md) · [独立核定三个临界高度](STACKING-POINTS.md) · [覆盖统计](stacking.csv)

固定无量纲高度，放开形状的水平错开量 $t$。在约化区域，$H<1$ 时应取两条基向量等长的形状。自 $H=1$ 起，最优形状先保持对齐，随后在 $H_c\simeq2.154861160712788365$ 从 0 直接跳到 1/2，等号处两者同时最优。在约 2.14847 至 2.16068 之间，两个形状同时是严格局部最低点，内部唯一驻点是能垒顶。每种形状的胞内位置与整体尺度都各自重新优化。

## 能量界

[两支区域的精确能量差](ENERGY-GAP.md)给出，当形状、错位和尺度都可调时，唯一基态是等边三角晶格。若限定在最优错位有两个的形状中，最好的每原子能量比三角晶格高出至少 $0.232734884453325\ldots$ 个势阱深度。该下确界只能在逼近分界时达到极限，极限形状为 $(t,H)\simeq(0.25572724,1.81632130)$。

[从能量反推几何误差](STABILITY.md)对任意错位给出晶胞形状和原子位置的联合约束。若每原子能量比最优三角晶格高出至多 0.001，则以排内周期为单位，第二基向量与理想值之差的长度不超过 0.02，第二个原子到胞心的距离小于 0.01291。另有一个覆盖任意高晶胞的最优形状常数。

## 高晶胞与胞心失稳

[统一高度定理与复算](UNIFORM-HEIGHT.md) 证明，充分高的晶胞恰有两个互为反演的全局最优错位，最小统一高度界为 $H_*=2.13840521416777\ldots$。严格条件为 $H>H_*$。等号处的矩形胞仍只有胞心一个最低点。对 $H\ge547/256$，该证明还给出完整分类。

向低高度继续追踪，得到[胞心稳定边界的唯一折返点](CENTER-CURVE.md)。这条曲线在水平错开约 25.64952% 处折返，最终到达基向量等长的边界。该篇证明局部稳定性和分岔方向。

[高晶胞的排间错开](STACKING-LIMIT.md)进一步比较不同 $t$ 的最优能量。充分高时，水平错开半格最优。对齐与错开半格的能量差约为 $15358.42\,H^{-3}e^{-2\pi H}$，比任何 $H$ 的负幂都衰减得快。

## 特定晶胞与复算入口

| 问题 | 证明记录 |
|---|---|
| 长短边比为 $\sqrt3$ 时的能量差下界 | [胞心与三角晶格](RECTANGLE.md) |
| 任意矩形胞 | [首次分岔](ASPECT-RATIO.md) · [两支延续到无穷高](LONG-CELLS.md) |
| 长短边比为 3，变化胞角 | [直角响应](SHEAR-H3.md) · [首次合并](SHEAR-ANGLES.md) · [再次分出](SHEAR-SPLIT.md) |
| 同一路径继续向锐角推进 | [合并到边中点](SHEAR-EDGE.md) · [再次分出](SHEAR-EDGE-SPLIT.md) · [趋于零角](SHEAR-STRIP-LIMIT.md) |

各篇末尾或正文内列出对应的复算步骤和适用条件。涉及浮点区间的 C++ 代码要求 IEEE 754 严格运算，需禁用快速数学优化及乘加收缩。Python 作图只用于展示。证明以文中的解析估计和覆盖全部参数区间的判据为准。

这些是研究记录，尚未经过同行评审。AI 辅助了数学推导、程序编写、复算与文稿整理。
