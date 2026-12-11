# 二维 Lennard–Jones 二原子胞的基态相图

**SHIN09-git** · 研究记录、计算机辅助证明与复算代码

给定任意二维晶胞的形状，两个相同的原子应该怎样摆放，能使零温每原子势能最低？这里将胞内相对位置和整体尺度都放开，计入无限多个周期像。每个相对位置都独立优化尺度。

> **Scale-relaxed planar two-site Lennard–Jones configurations.** The period lattice has basis $(1,0),(\tau,H)$ up to a positive dilation. We optimize the relative shift of its two cosets on the whole torus, using the full 12–6 potential. Two inverted shifts represent the same unlabeled structure. The notes and interval certificates document the precise scope of each result.

设 $\Lambda=\mathbb Z(1,0)+\mathbb Z(\tau,H)$，第二个原子的错位为 $q$。物理点集是 $a[\Lambda\cup(\Lambda+q)]$。对势为 $V(r)=r^{-12}-2r^{-6}$。将从原点到其他所有原子的无量纲距离的 $-6$ 次幂和与 $-12$ 次幂和分别记为 $T,U$，则

$$
a_*=(U/T)^{1/6},\qquad E_*=-T^2/(2U).
$$

## 任意排间水平错开

[统一高度定理与复算](UNIFORM-HEIGHT.md) 证明，充分高的晶胞恰有两个互为反演的全局最优错位，最小统一高度界为 $H_*=2.13840521416777\ldots$。严格条件为 $H>H_*$。等号处的矩形胞仍只有胞心一个最低点。对 $H\ge547/256$，该证明还给出完整分类。

![接近矩形胞的分界](UNIFORM-HEIGHT.png)

向低高度继续追踪，得到[胞心稳定边界的唯一折返点](CENTER-CURVE.md)。这条曲线在水平错开约 25.64952% 处折返，最终到达基向量等长的边界。该篇证明局部稳定性和分岔方向。

## 特定晶胞与复算入口

| 问题 | 证明记录 |
|---|---|
| 长短边比为 $\sqrt3$ 时的能量差下界 | [胞心与三角晶格](RECTANGLE.md) |
| 任意矩形胞 | [首次分岔](ASPECT-RATIO.md) · [两支延续到无穷高](LONG-CELLS.md) |
| 长短边比为 3，变化胞角 | [直角响应](SHEAR-H3.md) · [首次合并](SHEAR-ANGLES.md) · [再次分出](SHEAR-SPLIT.md) |
| 同一路径继续向锐角推进 | [合并到边中点](SHEAR-EDGE.md) · [再次分出](SHEAR-EDGE-SPLIT.md) · [趋于零角](SHEAR-STRIP-LIMIT.md) |

各篇末尾或正文内列出对应的复算步骤和适用条件。涉及浮点区间的 C++ 代码要求 IEEE 754 严格运算，需禁用快速数学优化及乘加收缩。Python 作图只用于展示。证明以文中的解析估计和覆盖全部参数区间的判据为准。

这些是研究记录，尚未经过同行评审。AI 辅助了数学推导、程序编写、复算与文稿整理。
