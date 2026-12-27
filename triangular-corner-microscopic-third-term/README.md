# 原子胞最小能的第三项与长程误差尺度

接续 [#193 的原子条带上界](../triangular-corner-microscopic-deep-stripe/README.md) 和 [#195 的全分辨宽度两项式](../triangular-corner-microscopic-full-wall-window/README.md)。假设不变。取固定实幂 $p>q>2$，无截断势 $\phi(r)=r^{-p}-(p/q)r^{-q}$，处于[严格非退化谐波窗](../triangular-mie-phase-boundary/README.md)，三角参考格，水平投影不变。$6\mid N$，去掉平移，真实三维逐点位移球半径 $B/N$，$B>0$ 固定。研究零温局部问题。设

$$
 \mathscr E_N=N^2(E_N-E_{\rm flat,N}),\qquad
 M^2=\mathfrak m_N=-\tfrac12 N^2\Lambda_{\tau_N}(K),\qquad
 M\to\infty,\quad \delta=M/N\to0 .
$$

$\tau_N=a_N^{p-q}\uparrow\tau_z$，$\Lambda$ 用物理面外 Hessian，$K$ 是角点。$\Omega=\sqrt3/2$，$R^2=8B^2/9$，$\hat\sigma=\pi B^2\sqrt{C_Z+2C}/9$，各刚度与四次系数 $\beta$ 都在 $\tau_z$ 取值，按[连续模型](../triangular-nonlinear-cell-gamma-limit/README.md)的单位。

## 1. 匹配的常数项

定义
$$
 r_q(\delta)=
 \begin{cases}
 \delta^{q-2},&2<q<4,\\
 \delta^2\log(1/\delta),&q=4,\\
 \delta^2,&q>4.
 \end{cases}
$$

在上述**全部**联合窗口，
$$
 \min\mathscr E_N=-M^2R^2+\frac{2\hat\sigma}{\Omega}M
                   +\beta R^4 + O(M r_q(\delta))+o(1).
$$

因此下表条件下，**真实微观最优能的第三项为 $\beta R^4$**，并且在整个分辨窗口内（无须表中额外限制），任何 $o(1)$ 能差的近最小状态，其水平谐波能在 $\mathscr E_N$ 单位下都趋于零。这里 $O(M r_q)$ 允许在较快窗口超过常数，不能把第一式中的常数直接当作全域第三项。

| 吸引幂 | 令 $M r_q(\delta)\to0$ 的质量窗口 |
|---|---|
| $2<q<4$ | $\mathfrak m_N=o(N^{2(q-2)/(q-1)})$ |
| $q=4$ | $\mathfrak m_N=o(N^{4/3}/(\log N)^{2/3})$ |
| $q>4$ | $\mathfrak m_N=o(N^{4/3})$ |

始终按**真实** $\mathfrak m_N$ 扣除体相项。用线性失谐代替它时，须另行控制 $O(\mathfrak m_N^2/N^2)$ 的体相误差。

[精确格点修正](sharp.md)进一步证明上表三个条件对保留该常数项也必要。首个格点修正严格为负，且在所有可分辨墙宽上有解析系数。[独立的行和检验](rows.md)给出五组幂、六种超胞大小的数值比较。

[吸引幂四的对数有限部](logarithm.md)再算出一阶，证明真正谐波极小点的带权谱矩误差界。最大测试周期的平均条带偏差由 15.39% 降至 0.00134%。

[全原势相对于真谐波极小值的第四项](../triangular-corner-microscopic-wall-response/README.md)在整个分辨窗口给出 $1/M$ 松弛量，含原子帽反力与水平弹性分配。此时体相四次项用当期系数。

## 2. 证明结构

1. [同色平移与正核插值](harmonic.md)先在原格上最小化纯竖向谐波。沿同色格的凸平均给出额外的离散二阶导数界。颜色样本在**自己的实际位置**插值，既不破盒约束，也不需要估计折叠声、光分量之间的一阶相位损失。
2. 角点奇三次色散一般不为零。[混合梯度估计](harmonic.md#4-不能丢掉的角点三次项)把它与偏离中位数校准的能量联系起来。纯竖有限质量极小值可用[精确条带定理](../triangular-corner-finite-wall-threshold/README.md)。上界在所有平移的条带中选一个，不把单一采样的误差计到常数项。
3. [回到原势](nonlinear.md)对任意能量足够低的原子图证明混合三次的可获益为 $o(1)$、四次为 $\beta R^4+o(1)$，从而可以把全局的谐波上下界用于原约束极小问题。

## 3. 数值与代数复核

在本目录运行 `python -B check_shift.py`，需要 NumPy。核查原子到物理位置插值的相位、按色的正权与盒约束、同色平移恒等式、三次项所用的局部截断恒等式及平移平均去混叠。有限样本不替代极限证明。
