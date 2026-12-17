# 三角 Mie 上边的经典谐波熵：q=3 时应变响应开始发散，及有限胞精确尺度

在已证非退化窗口 \(\tau_z<\tau_L\) 的固定三角水平参考投影、无截断 Mie 势 \(p>q,\ 2<q<4\)（模型非热力学平衡相图），从稳定侧 \(\delta=\tau_L-\tau\downarrow0\) 靠近只软化长纵波的上端。取正温度下**经典谐波近似**的每粒子自由能（去三平移；κ 用单位格波矢）
\[
\mathcal F(\delta)=\frac{k_BT}{2|\mathrm{BZ}|}\int_{\mathrm{BZ}}\log\det D(k,\delta)\,d^2k.
\]
物理刚度乘掉的共因子 \(p a^{-p-2}\) 只加解析项，不改下述奇性。记 \(s=q-2\in(0,2),\ \alpha=2/s>1,\ A=a/C_q\)，则在 q=3：
- 原点材料**固定模型的统一非线性小振幅半径**仍存在（既有证明），但此处 **负** \(\mathcal F''\) 已对数发散；
- \(q<3\) 的 \(\mathcal F''\) 有限；\(3<q<4\) 的发散为 \(\delta^{2/(q-2)-2}\)。
不是说明热相变或非谐涨落，也不把调模型间距 τ 的响应直接等同实验等温压缩率。

## 1. 精确首纵刚度和广义特征值

去物理共同刚度因子，\(\partial_\delta D\) 的纵向二次系数为 \(a=(3q+2)Z_{q/2}/16>0\)，来自 6 重角均值。零迹路径下，先前纯纵的长尾首修正规一为
\[
 C_q=\frac{\tau_L}{q}\frac{\pi}{\Omega\Gamma(q/2)}
        4^{1-q/2}\frac{\Gamma(2-q/2)}{q/2-1}>0,\quad \Omega=\sqrt3/2 .
\]
推导：标准正则分割中 G=0 的 \(\partial_i\partial_j\) Fourier 项符号为 −\(k_i k_j\)，再做 \(1-\cos\) 转为正的 \(k_i k_j\) 倍；在去 \(p a^{-p-2}\) 单位下乘吸引系数 \(-\tau_L/q\)。对这个积分减掉 \(k^2\) 项，并用 \(v=|k|^2/(4t)\)：
\[
\int_0^1 t^{q/2-2}(e^{-|k|^2/4t}-1)\,dt
=\left(|k|^2/4\right)^{q/2-1}
 \left[-\Gamma(2-q/2)/(q/2-1)+o(1)\right].
\]
较高 p 的尾较小，非零倒格与短程剩余解析偶，长尾首项纯纵。有效矩阵横和面外二次严格正，横纵混合 O(|k|⁴)；故临界纵为 \(C_q|k|^q(1+o(1))\)，方向一致，Schur 不改首项。记 \(B=\partial_\delta D\)，非零 k 的相对二次型 \(D(k,0)^{-1/2} B D(k,0)^{-1/2}\) 有一个特征值 \(\ell(k)\sim A|k|^{-s}\)，另外两个有界（在角点非退化窗口保证固定正隙）。这样不是对三个软波作独立且错误的 δ 外推。

## 2. 全域精确奇性等级

记去温度因子的 \(I_m(\delta)=\int_{\mathrm{BZ}}\sum_j [\ell_j(k)/(1+\delta\ell_j(k))]^m d^2k\)，则 \(\mathcal F^{(m)}=\frac{k_BT}{2|\mathrm{BZ}|}(-1)^{m-1}(m-1)! I_m\)。有界的两支和所有非软闭域只给连续有界项。定义 \(J=(2\pi/s)A^\alpha\)。精确为：
- \(m<\alpha\)：\(I_m(0)\) 有限，导数从稳定侧连续；
- \(m=\alpha\)（整数）：\(I_m\sim J\log(1/\delta)\)；
- \(m>\alpha\)：\(I_m\sim J B(\alpha,m-\alpha)\delta^{\alpha-m}\)。
缩放 \(|k|=(A\delta)^{1/s}y\)，首项径向积分是 \(\int_0^\infty y/(1+y^s)^m\,dy\)；用均匀方向等价与支配，临界整数另在中间环取对数，外区贡献有界或低阶。积分 m 次，在减去所有 \(j<\alpha\) 的 Taylor 项后，首个非解析项恰
\[
\frac{k_BT}{2|\mathrm{BZ}|}J\begin{cases}
\frac{\pi}{\alpha\sin(\pi\alpha)}\delta^\alpha,&\alpha\notin\mathbb N,\\
\frac{(-1)^{\alpha-1}}{\alpha}\delta^\alpha\log(1/\delta),&\alpha\in\mathbb N .
\end{cases}
\]
第一式可用 Gamma reflection 化开后直接核符号、并随 q 连续移到对数临界；不把跨指数的误差说成均匀。

## 3. 有限整比例 N×N 胞的共同截止

在每原胞平均量 \(I_{m,N}=N^{-2}\sum_{k\ne0}\sum_j(\ldots)^m\)（定义本来没有 \(|\mathrm{BZ}|\) 的显式积分因子），\(\delta=\theta/N^s\)、\(\theta\ge0\) 时，若 \(sm>2\)，则
\[
 N^{2-sm} I_{m,N}(\theta/N^s)
 \longrightarrow\sum_{G\in\Lambda^*\setminus0} (|G|^s/A+\theta)^{-m}.
\]
固定格点 G 的移动波矢是 G/N，尾由有限胞的统一 \(|G|^{-sm}\) 控，非软区消失。若 sm=2，\(I_{m,N} \sim (2\pi/|\mathrm{BZ}|) A^m \log N\)，并且
\[
 I_{m,N}(\theta/N^s)-I_{m,N}(0)
 \longrightarrow \sum_{G\ne0} \big[(|G|^s/A+\theta)^{-m}-(|G|^s/A)^{-m}\big].
\]
此差多一格次幂可和。若 sm<2，\(\delta\) 取同尺度也仍趋通常有界 Riemann 积分平均。特别 q=3 的负二导，在有限胞不再真发散但领先 \(\log N\)；同一个机制解释 \(\log(1/\delta)\)；不是用固定有限胞拟合连续体绝对误差。

## 复跑

python -B check_harmonic_entropy.py

五类指数以独立 hypergeometric 径向核验、三个 Gamma 非解析首项以及 Taylor 系数；同一相图与谐波符号仍由此前全幂域稳定窗口和长波 Poisson–Mellin 证书支撑。只 \(2<q<4\)、严格非退化上端、经典谐波。
