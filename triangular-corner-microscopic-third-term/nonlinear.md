# 为什么原势最小值与纯竖向二次最小值只差一个常数到 $o(1)$

在[主文](README.md)的原子问题写 $U_x=N u_x,\ f_x=N z_x$，其中 $u_x,z_x$ 是实际水平、竖直位移，$\delta_v$ 表示平移 $v$ 后减原值。以下 $\langle\cdot\rangle_N$ 是格点平均，所有势均取同一 $\tau_N$。记水平物理二次能在 $\mathscr E_N$ 单位为 $H_\parallel$。严格稳定窗给

$$
 H_\parallel\ge c N^2\sum_{|v|=1}\langle|\delta_v U|^2\rangle_N,\qquad
 N\|\delta_v U\|_2\le C |v|\sqrt{H_\parallel}.
$$

第一式来自面内原点的两条正声学系数与其余处正谱隙，第二式用格路径。

## 1. 任意低能序列都趋于分片常色

逐键 Taylor 展开保留竖向二次 $Q_N$、水平二次、混合三次 $J_N$ 及纯竖向四次 $P_N$。平层力为零，所有面外位移同时变号时能量不变，排除了奇数个竖向差。由固定帽和逐键绝对可和的导数，

$$
 J_N=N\sum_{v\ne0} a_v\cdot\langle\delta_v U(\delta_v f)^2\rangle_N,
 \qquad P_N=\sum_{v\ne0} b_v\langle(\delta_v f)^4\rangle_N .
$$

径向势给 $a_v$ 为沿 $v$ 的向量，$a_{\mathcal R v}=\mathcal R a_v$，其中 $\mathcal R$ 是 120 度旋转。$\sum |a_v| |v|,\sum |b_v|$ 尾部一致可控。纯水平三次至多 $C H_\parallel/N$，含水平的四次至少有两个水平差，至多 $C H_\parallel/N^2$。五次及以上统一 $O(1/N)$，这些估计用到三四阶键导数的二阶矩可和。粗估 $|J_N|\le C\sqrt{H_\parallel},\ |P_N|\le C$。

取 $\mathscr E_N+M^2R^2=O(M)$ 的任一序列（纯竖向二次低能样本也可取 $U=0$）。由[谐波式 (1)](harmonic.md)得 $H_\parallel+H_N=O(M)$，$\langle V(q)\rangle=O(1/M)$，$\langle|\nabla q|^2\rangle=O(M)$。取六个色阱的加权距离，线元 $2\sqrt V\,|dq|_G$。由 Cauchy 不等式，其复合函数的一阶变差一致有界；它们在六阱上分离各点，故抽子列后有 $q$ 强 $L^2$ 收敛到六阱值图 $q^*$，细节见 [#178](../triangular-corner-deep-detuning-selection/README.md)。这里不需要知道是哪一种条带。

对每一色，用真实样本在它的同色格平移小胞上分片常值。它与 $q_j$ 的 $L^2$ 差为 $O(\sqrt M/N)$：先在格点比较，离散 Parseval 给平方差 $\sum (1-w)^2|F|^2\le C H_N/N^2$（对三色平均）；再在小胞内平移，用 $w$ 的带宽小于同色格 Nyquist 和连续一阶导数界。于是这些原子分片图也强收敛到 $q^*$。对固定键 $v$，端点色号相差 $\kappa=K\cdot v/(2\pi/3)\bmod 3$，两端宏观位置之差为 $O_v(1/N)$，用 $L^2$ 平移连续性即可把极限两色取在同一点，毋须对不连续极限作点采样。

## 2. 平台应力与振荡源分开处理

对任何固定 $\kappa$，定义 $A_{\kappa,j}(X)=(q^*_{j+\kappa}(X)-q_j^*(X))^2$。在任一六阱，其颜色平均若 $\kappa=0$ 为零，否则恒为 $8B^2/3$。这个常数乘任何水平键差求和精确为零。其余部分可写成两种颜色振荡
$\sum_{\nu=\pm1} a_{\kappa,\nu}(X)e^{2\pi i\nu j/3}$。

先把键截到固定的完整旋转壳，尾部代价至多是可任意小系数乘 $\sqrt{H_\parallel}$。再把这有限组 $a_{\kappa,\nu}$ 在连续 $L^2$ 中逼近到任意精度的三角多项式，**同一个色移用同一个近似**。由第 1 节的分片收敛和帽内有界，原子平方差与所用三角多项式采样的离散 $L^2$ 误差可任意小，所以替换代价也满足上述界。

对一个固定宏观模 $\xi$，水平傅里叶系数位于 $-\nu K-\xi/N$，由硬谱隙，乘 $N$ 后模不超过 $C\sqrt{H_\parallel}$。而它的向量乘子含有
$$
 \sum_{v:\ {\rm shift}=\kappa}
       a_v \left(e^{-i(\nu K+\xi/N)\cdot v}-1\right) .
$$
在选定的完整壳内 $\mathcal R$ 保持 $\kappa$，三个旋转向量相加为零，故 $\xi/N=0$ 时整个乘子消失。固定 $\xi$ 下余项为 $O_\xi(1/N)$。先取 $N\to\infty$，再令逼近误差、尾部趋零，得到 $J_N=o(1)\sqrt{H_\parallel}$。若 $H_\parallel=0$ 该项本就为零。子列论证适用于每一个低能序列。

## 3. 四次常数与极小值

对 $P_N$ 用相同的强收敛和绝对可和尾，逐键取三色平均。在阱中，非零色移只有两次 $2B$ 幅度和一次零，平均四次为 $32B^4/3=(27/2)R^4$。对所有异色键求和就是原物理系数 $\beta R^4$，归一见[三色四次系数](../triangular-corner-quartic-gibbs/README.md)。故

$$
 \mathscr E_N=Q_N+H_\parallel+\beta R^4
       +o(1)+o(1)\sqrt{H_\parallel}.
$$

这里 $H_\parallel/N=O(M/N)=o(1)$。用平方配方和 $Q_N$ 的独立最小值给下界；反向直接取 $Q_N$ 的极小点和零水平场，满足逐点球帽。于是对整个 $M\to\infty,\ M/N\to0$ 窗口，
$$
 \min\mathscr E_N-\min Q_N=\beta R^4+o(1).
$$
并且任意总能距极小值 $o(1)$ 的序列满足 $H_\parallel\to0$、$Q_N-\min Q_N\to0$。此处没有限制 $M r_q(\delta)$，限制只用于随后把 $\min Q_N$ 近似成两项。
