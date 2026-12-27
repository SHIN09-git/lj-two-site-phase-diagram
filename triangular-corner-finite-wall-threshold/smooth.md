# 光滑位移帽下的第四项，墙外衰减的水平位移也要计入

接续[精确冻结子问题和连续模型第三项](README.md)。固定球帽，或取[二次端部损失](cap.md)的蚀缩帽。以下记 $B=H(0)>0$，$\rho=|U|$，$d(\rho)=B^2-H(\rho)^2=\kappa\rho^2+O(\rho^4)$，$\kappa>0$。假设水平可行域有界且 $d(\rho)\ge c\rho^2$，这两类帽均满足。取质量 $m=\epsilon^{-2}$。这是连续固定水平投影模型，未对有限原子胞作同阶断言。

[后续的真原子比较](../triangular-corner-microscopic-wall-response/README.md)对球帽另证了冻结与松弛的最小能之差，允许整个格点分辨窗口。

## 1. 结果和闭式

写 $\omega=\sqrt{2/(9h)}$，$a_0=\pi/(2\omega)$，$v_m=2B^2/9$。单墙法向尺度为 $s=z/\epsilon$，墙内 $|s|\le a_0$，
$v_0(s)=v_m\cos^2(\omega s)$，墙外 $v_0=0$。令

$$
 k(s)=\begin{cases}k_i=2\kappa/3,&|s|<a_0,\\
                    k_o=8\kappa/9,&|s|>a_0.\end{cases}
$$

单墙松弛获益为

$$
 J_*=-\min_{w\in H^1(\mathbb R)}\int_{\mathbb R}
      \left[\frac{\alpha_L}2 w'^2+k(s)w^2-gv_0 w'\right]ds .
$$

则完整耦合最小值满足

$$
 \boxed{\min\mathcal G=-mR^2+\frac{2\hat\sigma}{\Omega}\sqrt m+\beta R^4
       +\frac2{\Omega\sqrt m}
         \left[\frac{\beta\hat\sigma}{2}(B^2/6-2R^2)-J_*\right]
         +o(m^{-1/2}).} \tag{7}
$$

设 $\lambda_j=\sqrt{2 k_j/\alpha_L}$，$j=i,o$。定义

$$
 P=\frac{g v_m\omega}{4\alpha_L\omega^2+2k_i},\qquad
 T=\frac{2\omega P}{\lambda_i\coth(\lambda_i a_0)+\lambda_o}.
$$

驻值方程 $-\alpha_L w''+2kw=-g v_0'$ 有唯一奇解。对非负半轴，

$$
 w(s)=\begin{cases}
 P\sin(2\omega s)+T\sinh(\lambda_i s)/\sinh(\lambda_i a_0),& s\le a_0,\\
 T\exp[-\lambda_o(s-a_0)],& s\ge a_0 .
 \end{cases}
$$

$T$ 由函数和一阶导数连续确定。于是

$$
 J_*=\frac g2\int v_0w'
   =g v_m\omega\left(\frac{Pa_0}2+\frac{2\omega T}{4\omega^2+\lambda_i^2}\right).
$$

若 $g\ne0$，强制位移在墙边为零会漏掉严格正的第二项。直接忽略位移帽造成的质量代价则会高估获益。式 (7) 中含 $\beta$ 的项等于 $\beta\int(v_0^2-2R^2 v_0)$，因为 $\int v_0=\hat\sigma/2$ 且 $\int v_0^2/\int v_0=B^2/6$。

![两种 Mie 势的单墙法向水平位移，左图按自身峰值缩放，右图显示界外衰减](response.png)

[制图代码](response_plot.py)用第 4 节的球帽参数。到墙边值的 $1/e$ 所需距离，以墙半宽为单位，12–6 约为 5.83，8–2.5 约为 0.0477。左图对两个剖面分别归一，不能由峰高读取绝对位移比。

## 2. 靠近最小值的二维图

沿用[主文](README.md)的 $x,V,v,R^2,G,h$ 和标量余量 $E,J,D$，这里取 $f=v$。以直墙 $U=0$ 为上界，只研究总能至多为
$-mR^2+\beta R^4+2\hat\sigma/(\Omega\epsilon)+O(\epsilon)$ 的图。用一半水平弹性能配方，余下的非梯度项至多损失 $C\langle V\rangle$。先得 $\langle V\rangle=O(\epsilon)$，故主文符号面积和 (2) 适用。再用 $V\ge v(x)$、逐方向梯度校准、[帽不等式 (3)](cap.md)，得到

$$
 E+J=O(\epsilon),\qquad D=O(\epsilon^3),\qquad
 \langle V-v(x)\rangle=O(\epsilon^3),\quad
 \|\nabla U\|_2=O(\sqrt\epsilon),\quad\|U\|_2=O(\epsilon^{3/2}).
$$

这里周期场的散度和旋度平方积分之和正是全梯度平方积分。由二维插值不等式与零均值，$\langle|U|^4\rangle\le C\|U\|_2^2\|\nabla U\|_2^2=O(\epsilon^4)$。因此 $d(\rho)$ 在积分内按 $\kappa\rho^2$ 替换，乘 $\epsilon^{-2}$ 后只误 $O(\epsilon^2)$，即使没有逐点小位移保证。耦合项以 $v(x)$ 代 $V$ 只误 $O(\epsilon^2)$，因为差有界且 $L^1$ 为 $O(\epsilon^3)$。四次项可同样替换，再以[积分公式 (6)](transition.md)得到 (7) 中的 $\beta$ 修正。

为取得墙外正确的 $k_o$，取 $\delta=\epsilon^{3/2}$。只在 $B-|x|>\delta$ 的水平支付标量墙能。由于 $\delta>D$，余面积下界给出 $2\hat\sigma/(\Omega\epsilon)-O(\delta^{3/2}/\epsilon)$，最后的误差为 $o(\epsilon)$。在内部，按 (3) 剩下的势至少为 $2d/3$。在外部，**标量势尚未使用**，故保留 $8d/9$。记 $k_\delta(x)=k_i$ 若 $B-|x|>\delta$，否则 $k_o$。所余下界为

$$
 \mathcal H_\delta(U)=\left\langle Q(U)+\epsilon^{-2}k_\delta(x)|U|^2
                                   -g v(x)\operatorname{div}U\right\rangle . \tag{8}
$$

这里 $Q(U)=\tfrac12[\alpha_L(\operatorname{div}U)^2+\alpha_T(\operatorname{curl}U)^2]$。以下证明 $\liminf\mathcal H_\delta(U)/\epsilon\ge-2J_*/\Omega$。不能直接在 (8) 删去切向导数，因为散度平方含交叉项。

### 方向与切片

取子序列使标量相界面趋于一对平行最短测地线。这可直接由[原形貌分类](../triangular-corner-deep-detuning-selection/README.md)得到，也可对 $\phi(x)=2\sqrt h\int_{-B}^x\sqrt{v(u)}du$ 用 BV 紧性。两符号各趋半，极限周长为 2，故得上述条带。以 $n$ 为法向，$\tau$ 为切向，$\int|\partial_n\phi(x)|$ 的下极限至少为 $2\hat\sigma$。但

$$
 \epsilon\Omega F_x\ge\int |\partial_n\phi(x)|
                       +\epsilon h\int|\partial_\tau x|^2\to 2\hat\sigma
$$

中左端趋于 $2\hat\sigma$，从而 $\|\partial_\tau x\|_2=o(\epsilon^{-1/2})$。将耦合项中切向散度分部积分，付出的量为 $o(\epsilon)$。

三角环面可由沿 $(\tau,n)$ 的 $1\times 2\Omega$ 矩形双重覆盖。在法向圆周上极限有四次交替跳跃。再取子列使几乎每个切片有 $L^1$ 收敛。每片

$$
 e_\epsilon=\int_0^{2\Omega}(\epsilon h|\partial_n x|^2+\epsilon^{-1}v(x))\,dz
$$

的下极限至少 $4\hat\sigma$，全切片的平均值趋于此数，故有 $L^1$ 收敛（先对负偏差用支配收敛），再取子列得到逐片收敛。

在这样的切片上，每个极限平台内部选一点使 $x$ 趋于相应端值。四段都耗能趋于 $\hat\sigma$。以其中一次过零位置为中心，放大法坐标 $1/\epsilon$ 倍。每段沿正确符号配方，
$\int(\sqrt h\,\partial_s x\mp\sqrt{v(x)})^2ds\to0$。可在每个跳跃附近选趋近跳点的零点，由局部 $H^1$ 紧性，极限为从零出发的单调正弦段，两端接常数。它已经花完该段全部能量，所以各固定大窗口外的 $\int v(x)ds$ 在先取极限再放大窗口时趋零。这里未要求四个零点有统一于切片的位移展开。

### 一维试解控制二维交叉项

固定小 $\xi>0$。取 $k_\xi(x)$ 为 $[k_i,k_o]$ 内的 Lipschitz 插值，当 $B-|x|\le\xi/2$ 用 $k_o$，当 $B-|x|\ge\xi$ 用 $k_i$。它与 $k_\delta$ 的差只在 $\delta\le B-|x|\le\xi$，由主文 (1) 得该区域面积

$$
 O(\epsilon\sqrt\xi+\epsilon^2 J/\delta)=O(\epsilon\sqrt\xi+\epsilon^{3/2}).
$$

逐法向圆周求唯一周期标量解 $w=w_\epsilon$：

$$
 -\alpha_L\partial_{nn} w+2\epsilon^{-2}k_\xi(x)w=-g\partial_n v(x).
$$

方向微分在原物理坐标上。用周期延拓在双覆盖上求解时，唯一性保证它下降到原环面。测试自身得 $\|\partial_n w\|_2+\epsilon^{-1}\|w\|_2=O(\sqrt\epsilon)$。另有 $\|w\|_\infty\le C\epsilon$，常数独立于 $\xi$。为此取常系数 $k_o$ 的周期逆，其核为直线上指数核的周期化，核的 $L^1$ 范数为 $\epsilon^2/(2k_o)$，导数的 $L^1$ 范数至多 $\epsilon/\sqrt{2\alpha_L k_o}$。把变系数差置于右端，只需吸收比例 $1-k_i/k_o$。

沿 $\tau$ 作差商，用质量项、$\|w\|_\infty$ 和 $k_\xi,v$ 的 Lipschitz 界，得

$$
 \|\partial_\tau w\|_2\le C_\xi\epsilon\|\partial_\tau x\|_2=o(\sqrt\epsilon).
$$

具体地，以差商解本身测试，$v$ 的差商与法向导数配对，系数差商乘已有的 $O(\epsilon)$ 幅度和 $2\epsilon^{-2}$，再与解配对。两项均受 $C_\xi\|\partial_\tau x\|_2$ 乘差商的带质量能量范数控制。

写 $U=wn+Y$，在 (8) 展开。先用 $k_\xi$ 的方程消去法向线性项。散度交叉项满足
$\int\partial_n w\,\partial_\tau Y_\tau=\int\partial_\tau w\,\partial_n Y_\tau=o(\epsilon)$，旋度相关的交叉项也为 $o(\epsilon)$。保留 $Y$ 的实际质量项 $k_\delta|Y|^2/\epsilon^2$，吸收系数差给的 $2(k_\delta-k_\xi)wY_n/\epsilon^2$。因 $\|w\|_\infty\le C\epsilon$，总损失至多 $C$ 倍上述差异区域面积。于是

$$
 \mathcal H_\delta(U)\ge
 \left\langle\tfrac{\alpha_L}2|\partial_n w|^2
       +\epsilon^{-2}k_\xi(x)w^2-gv(x)\partial_n w\right\rangle
 -C\epsilon\sqrt\xi-o_\xi(\epsilon).
$$

右边主项就是一维切片极小值的平均。在每个正常切片上除以 $\epsilon$，平移放大各墙且以 $w/\epsilon$ 作未知量。极小值趋于四份独立整线极小值之和，系数为 $k_\xi$ 作用在截断正弦剖面上。上界可用互不相交的紧支试探；下界用局部弱 $H^1$ 下半连续，窗口外的负贡献至多是 $C\int v(x)^2ds$，已由切片的尾部能量排除。切片极小值除以 $\epsilon$ 的绝对值至多 $C e_\epsilon$，由前述 $L^1$ 收敛得一致可积。按双覆盖面积 $2\Omega$ 归一，再令 $\xi\downarrow0$，系数几乎处处趋于 $k(s)$。同样的变分比较或支配收敛给出所需下界 $-2J_*/\Omega$。

## 3. 满足帽的上界

取整线极小解的光滑紧支奇逼近 $w$，在两堵墙都用 $U=\epsilon w(s)n$。取两固定色为 $\pm b_\epsilon$，其中
$b_\epsilon^2=B^2-(\kappa+\nu)|U|^2$，$\nu>0$ 固定。活动色由原截断正弦剪到 $[-b_\epsilon,b_\epsilon]$。小 $\epsilon$ 时这满足真实帽。两墙反向、两平台等宽，两个均值恰为零。

在墙内未发生裁剪处，$V-v_0=2(B^2-b_\epsilon^2)/3$。在墙外 $V=8(B^2-b_\epsilon^2)/9$。墙内裁剪只可能在距端点 $O(\epsilon)$ 的放大坐标范围，因为正弦在端点二次贴合。该处两种活动色的物理导数都为 $O(1)$，势的变化 $O(\epsilon^2)$，物理长度 $O(\epsilon^2)$，总误差 $o(\epsilon)$。两侧色的梯度交叉抵消，单独的梯度代价为 $O(\epsilon^3)$。其余各项直接积分，先令 $\epsilon\downarrow0$、再令 $\nu\downarrow0$ 并逼近整线解，得到 (7) 的上界。

## 4. 与原 Mie 系数对接

[response.py](response.py) 使用 [axes.py](axes.py) 中的无量纲刚度再恢复公共因子 $p a_z^{-p-2}$，其中 $a_z=\tau_z^{1/(p-q)}$。取 $r_p=1+p/2,\ r_q=1+q/2$。按[原胞四次系数](../triangular-corner-quartic-gibbs/README.md)，$\beta$ 是该稿的 $N^2 b_N$。$g$ 由等向键长变化求得，等于角点物理 Hessian 对 $a_z$ 的导数除以 4（光学能有 $1/2$，平面等向伸长的散度有 2），即 $3p(p-q)\tau_z E_{r_q}a_z^{-p-3}/8$。

下面是球帽 $B=\kappa=1$ 时的模型归一数值。前三列能量系数都按单墙计，最后一列计两墙并按面积归一。

| 幂 | 强制墙边归零的获益 | 真实获益 $J_*$ | 删除帽代价后的获益上界 | 式 (7) 的 $m^{-1/2}$ 系数 |
|---|---:|---:|---:|---:|
| 12, 6 | 2.42768 | 6.53725 | 7.29932 | −361.19808 |
| 8, 5/2 | 143.20460 | 143.41799 | 14752.52371 | −1310.97682 |

1. `python -B response.py` 用 python-flint 0.9.0 做 Arb 区间核查，并校验[取整后的输入](wall_examples.py)。12–6 单墙获益在 $(6.53724990,6.53724991)$ 中。
2. `python -B check_response.py` 用 NumPy 和 SciPy。在外侧截断到 18 个衰减长度，独立用分片线性有限元解单墙问题，再对满足球帽的周期试探直接计算非线性能量。测试覆盖两组参数。第一个测试检查一维驻值，第二个检查上界极限，未用它们替代任意二维场的下界。
