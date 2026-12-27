# 六阱墙距离的接续研究

接续[作者的 2026-12-18 阶段稿](../six-well-wall-metric/README.md)，沿用该稿的约化距离。本文为独立推导的研究稿。立方体 $[-1,1]^3$ 上，

$$
 V(q)=4-\tfrac12\sum_{i<j}(q_i-q_j)^2,\quad
 G_\theta=(1-\theta)I+\theta\mathbf1\mathbf1^\top,\quad
 L(q)=\int\sqrt V\,|dq|_{G_\theta}.
$$

颜色和为 $\pm1$ 的六个顶点是零阱。按立方体边相连成环。记一步距离为 $\sigma=\pi/2$，两步（同色和）为 $\tau$，三步（对顶）为 $\chi$。一步距离对所有 $-1/2<\theta<1$ 可用[中位数校准](../../triangular-corner-deep-detuning-walls/README.md)。

## 1. 两步距离的完整正耦合公式

对每个 $0<\theta<1$，最短路唯一（忽略参数化），全程留在两端点共享的那个立方体面上。它从一条原色边进入一段自由弧，再沿另一条原色边到达终点。作者在接近 1 的极限所用的接触方程在**整个正耦合区间**适用。令 $\epsilon=1-\theta,\ \kappa^2=3(1+\theta)/\epsilon$，解

$$
 \kappa\cot(\phi/\kappa)=
   \tan\phi+\frac{\kappa^2+3}{2\tan\phi},\quad 0<\phi<\pi/2 .
$$

根唯一、简单。以 $u=\tan\phi$，定义

$$
 X=\frac{4u^2}{\kappa^2+3+4u^2},\quad
 Y=2-X,\quad v=X/u,\quad z=2X-1 .
$$

距离为

$$
 \boxed{\tau=\sigma-\arcsin z-z\sqrt{1-z^2}
      +2\sqrt{2\epsilon/3}\left[2\phi+\tfrac12(3X-\kappa^2Y)v\right].} \tag{1}
$$

$\tau$ 严格递减，正耦合一侧刚开始绕开中间阱时有
$$
 \tau=2\sigma-\frac{16\sqrt6}{5}\theta^{5/2}+O(\theta^{7/2}) .
 \tag{2}
$$

因此存在唯一 $\theta_*$ 使 $\tau=\sigma$。用 Arb 在两端点验证严格异号，得
$$
 0.82884361734681884768 < \theta_* < 0.82884361734681884769 .
$$

在[三角 Mie 色度量](../../triangular-corner-deep-detuning-walls/README.md)下，$\theta=(C_Z-C)/(C_Z+2C)$，所以换序发生在 $C_Z/C\simeq15.52783013$。

| 幂 $(p,q)$ | $\theta$ | $\tau/\sigma$ |
|---|---:|---:|
| 12, 6 | 0.240141 | 1.917476 |
| 8, 2.5 | 0.774960 | 1.140999 |
| 12, 2.4 | 0.804133 | 1.067387 |
| 12, 2.3 | 0.846583 | 0.948218 |

最后两例仅改变吸引幂就位于换序点的两侧。这里比较单条给定端阱墙的代价。若另有全局平均为零的条件，两同号阱本身不能平衡平均色和，不能从表中直接推出基态换相。

[同色和公式的证明](same_sum.md)不使用原稿中限定大耦合的离面距离预算。[same_sum.py](same_sum.py) 用 python-flint 0.9.0 的 240 位球运算求根，核对接触条件、上表、两端极限及原阶段稿的高耦合两项。运行 `python -B same_sum.py` 生成[数表](same_sum.csv)。四个 Mie 例子按[原仓谐波窗](../../triangular-mie-phase-boundary/README.md)检查刚度和幂不等式。`x` 为接触处的半色差，`y` 是弧中心的高度，`edge` 和 `free` 各计半条路径。

## 2. 对顶路径的接触顺序

[接触分类](opposite.md)证明最短路的颜色和始终在 $[-1,1]$。拼接两条同色和最短路的临界耦合是 $\theta_e\simeq0.132926765$，超过它时对顶极小路必须进入内部。其余候选化成四种接触顺序、每种四个参数。

全文限于约化的确定性墙度量。未将其视为任一给定 $N$ 的原势、有限温度自由能或实测材料参数。
