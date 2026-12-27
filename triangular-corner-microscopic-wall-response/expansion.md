# 三、四次能量在 $1/M$ 尺度的替换

沿用[主文](README.md)和[谐波记号](../triangular-corner-microscopic-third-term/harmonic.md)。除注明外，$\|\cdot\|_r$ 按相应的归一平均定义。竖向原样本三支为 $F_\nu$，$H_N(f)=N^2\sum |k|^2|F_\nu(k)|^2$。同样定义任意标量格函数的 $H_N$。其与 $N^2$ 乘最短同色键差的平均平方和双边可比。这里 $k$ 作波数时与单墙的 $k(s)$ 区分。

## 1. 目标精度

用[正核实际位置插值](../triangular-corner-microscopic-third-term/harmonic.md)得 $q_j$，$Z=\sum q_j/3$，$|W|^2=\sum(q_j-Z)^2/3$，$V=R^2-|W|^2$。固定乘子 $w$ 的支撑足够小，至多八个支撑球相加仍在同色格小区内部。另令 $\widetilde U$ 为水平样本在原点的插值，乘子取 $w(k/\rho)$，$\rho=\sqrt\delta$，这次仅取原格的零点一支。写 $H=H_\parallel$ 为原格水平谐波能。

对总能加 $M^2R^2$ 至多为 $O(M)$ 的样本，[粗 Taylor 界](../triangular-corner-microscopic-third-term/nonlinear.md)与[谐波式 (1)](../triangular-corner-microscopic-third-term/harmonic.md)给

$$
 H+H_N(f)=O(M),\qquad \langle V\rangle=O(M^{-1}),\qquad
 \|\nabla q\|_2=O(\sqrt M).
$$

保留混合三次 $J_N$ 和竖向四次 $P_N$，有

$$
 \mathscr E_N=Q_N(f)+H+J_N+P_N+O((1+H)/N).
$$

下面证明

$$
 \begin{aligned}
 P_N&=\beta_N\langle(R^2-V)^2\rangle+O(M/N^2),\\
 J_N&=-g\langle V\operatorname{div}\widetilde U\rangle
                                     +o(1)\sqrt{H/M}.
 \end{aligned}\tag{2}
$$

$g$ 在极限处取值。水平频谱的正性和原点两条声学展开还给

$$
 H\ge (1-o(1))
 \left\langle\tfrac{\alpha_L}2(\operatorname{div}\widetilde U)^2+
              \tfrac{\alpha_T}2(\operatorname{curl}\widetilde U)^2\right\rangle .
 \tag{3}
$$

事实上保留乘子平方的低频部分，其余均非负，低频球内相对余量一致趋零。本文用 $w$ 表示滤波乘子时不指单墙位移。

## 2. 先消除四次项的一阶误差

置 $\tau=\tau_N$，$a=a_N$。对键 $v\ne0$ 写

$$
 d_v=(p+2)|v|^{-p-4}-(q+2)\tau|v|^{-q-4},\qquad
 a_v=\frac{D_\tau}{4a}d_v v,\qquad
 b_v=\frac{D_\tau}{16a^2}d_v .
$$

由每向键计半的势直接求导，有
$P_N=\sum b_v\langle(\Delta_v f)^4\rangle_N$，
$J_N=N\sum a_v\cdot\langle\Delta_v U(\Delta_v f)^2\rangle_N$，
$\Delta_v$ 为格平移差。两类系数均有一致可和的二阶矩。

设 $\bar f_x=q_j(x/N)$，$j$ 为 $x$ 的真实色号。在三支上 $\bar f=wF$。因 $1-w\le C|k|^2$，

$$
 |\langle (f-\bar f)b\rangle_N|
   \le C N^{-2}\sqrt{H_N(f)H_N(b)},\qquad
 \|f-\bar f\|_2\le C\sqrt M/N.
$$

将 $(\Delta_v f)^4-(\Delta_v\bar f)^4$ 分解为差乘三次多项式，并把平移差转移到后者。所得乘子 $b$ 有 $H_N(b)\le C M$，因为各因子一致有界，同色键差服从乘积估计，平移不改变该界。故替换代价为 $O(M/N^2)$，对所有 $v$ 一致。

现按色平均，带宽条件保证精确积分。若 $\kappa$ 是 $v$ 的色移，所需函数为

$$
 A_\kappa(y)=\tfrac13\sum_j
     \langle(q_{j+\kappa}(X+y)-q_j(X))^4\rangle,\qquad y=v/N.
$$

$\|D^2 A_\kappa\|_\infty\le C M$，对二阶导落在同一因子上的情形，在环面分部一次即可。一次项在相同 $\kappa$ 内求和为零，因为 $120^\circ$ 旋转保持色移且三个旋转向量和为零。二次余量可绝对求和。$A_0(0)=0$，$\kappa\ne0$ 时 $A_\kappa(0)=(27/2)\langle|W|^4\rangle$，由三个数的差直接展开。系数合并给出 (2) 首式。

## 3. 三次项只保留长波水平散度

先将每个 $(\Delta_v f)^2$ 换成真实色号的

$$
 B_{\kappa,j}(X)=(q_{j+\kappa}(X)-q_j(X))^2 .
$$

离散 $L^2$ 误差至多 $C(1+|v|)\sqrt M/N$。这用到第 2 节的 $L^2$ 界和带限平移的梯度界。由 $N\|\Delta_v U\|_2\le C|v|\sqrt H$，总代价 $O(\sqrt{HM}/N)$。

将 $B_{\kappa,j}$ 按色分解为三支，对每支宏观梯度的 $L^2$ 范数都至多 $C\sqrt M$。水平模与之配对时的向量乘子为

$$
 N\sum_{v:\,\mathrm{shift}(v)=\kappa}
       a_v(e^{-i(\nu K+k)\cdot v}-1).
$$

* 若 $\nu\ne0$，在 $k=0$ 按三个旋转求和消失，故乘子受 $CN|k|$ 控制。此处水平谱有正隙，配对所用水平模的 $\ell^2$ 范数至多 $C\sqrt H/N$。总量为 $O(\sqrt{HM}/N)$。
* 若 $\nu=0$，换成一阶乘子 $-iN\sum a_v(k\cdot v)$，所损至多 $CN|k|^2$。用水平 $N|k|$ 加权范数至多 $C\sqrt H$，另一因子带 $|k|$ 的范数为 $O(\sqrt M/N)$。再插入 $w(k/\rho)$，由 $1-w(k/\rho)\le C |k|/\rho$，所损至多 $C\sqrt{HM}/(N\rho)$。

零色模在非零色移时为 $3|W|^2$，否则为 0。旋转求和使 $3\sum_{\kappa\ne0} a_v\otimes v$ 为标量矩阵（和取所有非零色移的键），标量为

$$
 g_N=\frac{3D_\tau}{8a}
     [(p+2)E_{1+p/2}-(q+2)\tau E_{1+q/2}]\longrightarrow g.
$$

故得到 $g_N\langle|W|^2\operatorname{div}\widetilde U\rangle$。常数部分积分为零，$\|V\|_2=O(M^{-1/2})$，且 $M/(N\rho)\to0$。这证明了 (2) 次式。

## 4. 极小值附近的强制界

先取任一 $Q_N$ 极小点，水平场为零。上面各式给
$E_N^*\le E_N^\perp\le Q_N^*+\beta_N R^4+O(1/M)$。故对能量至多比这个上界高 $O(1/M)$ 的样本，用 $|J_N|\le C\sqrt{H/M}$ 吸收一半 $H$，并用 $M/N^2=\delta^2/M$，得

$$
 Q_N(f)-Q_N^*+H=O(M^{-1}). \tag{4}
$$

此处 $Q_N(f)-Q_N^*\ge0$，因为删掉水平分量仍是合法样本。于是所余 Taylor 误差 $O((1+H)/N)=o(1/M)$。这个论证也适用于冻结水平的极小值。
