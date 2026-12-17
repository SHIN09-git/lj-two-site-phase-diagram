# q=4 经典谐波自由能 δ log log，q>4 各向异性 δ log：上边热响应的完整物理幂域

仍固定三角水平参考投影、无截断 \(p>q\ge4\) Mie 对势。假设上端与角点下端严格分离（在此幂域已有证明），\(\delta=\tau_L-\tau\downarrow0\)。同上一长程热稿的经典**谐波**自由能每粒子单位：
\(\mathcal F=(k_BT/2|\mathrm{BZ}|)\int\log\det D\)（三平移去掉，物理刚度因子只加解析）。在 q=4，
\[
\mathcal F(\delta)-\mathcal F(0)\sim
   \frac{k_BT}{2|\mathrm{BZ}|}\,2\pi A\,\delta\log\log(1/\delta).
\]
在 q>4，
\[
\mathcal F(\delta)-\mathcal F(0)\sim
   \frac{k_BT}{2|\mathrm{BZ}|}\,\frac12\!\int_0^{2\pi}\! A(\theta)\,d\theta\,
       \delta\log(1/\delta).
\]
\(A\) 和方向 \(A(\theta)\) 在下文；两个情况的一阶热响应均发散，不外推真实相变、固定有限振幅或实际薄膜。与上一稿 q<4（α>1）一起，经典谐波上边的全域首奇性和二导分级完整。

## 1. 两种小波矢核

q=4 时平方梯度的归一纵刚度为 \(C_\log r^4\log(1/r)(1+o(1))\)，\(C_\log=\pi\tau_L/(8\Omega),\ \Omega=\sqrt3/2\)。与上一稿 G=0 Poisson–Mellin 同式，但这时 \(t^{q/2-2}=1\)，
\(\int_0^1(e^{-r^2/(4t)}-1)dt\sim-\frac12 r^2\log(1/r)\)；吸引系数 −τ_L/4 给正号。较大 p 与解析格尾 O(r⁴)；混合不改领先。因 \(B=\partial_\delta D\) 的纵向系数为 \(a=(3q+2)Z_{q/2}/16\)，最大广义特征值
\(\ell(k)\sim A/(r^2\log(1/r)),\ A=a/C_\log>0\)。

q>4 时四阶矩可和、所有方向一致 Taylor。纵 \(C_4(\theta)r^4+o(r^4)\)，其中 \(c_R=\widehat k\cdot\widehat R\)，
\[
C_4(\theta)=-\frac1{24}\sum_{R\ne0}c_R^4
\left[|R|^{2-p}((p+2)c_R^2-1)-
      \tau_L |R|^{2-q}((q+2)c_R^2-1)\right].
\]
六重项不必为零，不能假借圆角平均来替代其逆。严格 **全方向** 正下界：沿用已经证明的归一 Gaussian 矩阵 \(F_t=T_t/L(t)\) 对 t 严格 Loewner 单调。Mellin 的 r,s 两分布为相同基密度乘严格递增的幂再归一，其上尾差 >0；对 t 导数积分给耗散差。只保倒格小实时间对应 \(z\in[16,18]\) 的正权区间，既有高斯证书在 k≈0 给纵 \(>c r^4\)、横 \(>c' r^2\)、混合 \(O(r^4)\)，故该区间矩阵 \(\succeq c'' r^4I\)，其余贡献半正。乘正定标后物理临界 \(D\succeq c''' r^4I\)。由于长/横四阶交叉，消横只耗 O(r⁶)，所以 \(C_4(\theta)\) 严格正且连续。此即原稿为 q≥6 给的 quartic 的全 \(q>4\) 扩展，不假定高于四阶角矩。因而 \(\ell(k)\sim A(\theta)/r^2\)，\(A(\theta)=a/C_4(\theta)\) 正有界。

## 2. 归一导数和自由能

沿用 \(I_m=\int_{\mathrm{BZ}}\sum_j[(\ell_j)/(1+\delta\ell_j)]^m\)，\(\mathcal F^{(m)}=(k_BT/2|\mathrm{BZ}|)(-1)^{m-1}(m-1)!I_m\)。q=4，只有一支无界；适配半径 \(r_\delta^2\log(1/r_\delta)=A\delta\)，故 \(r_\delta^2\sim2A\delta/\log(1/\delta)\)。对 \(m>1\) 按这个尺度缩放并用对数慢变支配给
\[
 I_m\sim \frac{2\pi A}{m-1}\frac{\delta^{1-m}}{\log(1/\delta)}.
\]
m=1 时径向临界环从 \(r_\delta\) 至固定小量，主积分 \(2\pi A\int dr/[r\log(1/r)]\)，内圆贡献 \(O(1/\log(1/\delta))\)，给 \(I_1\sim2\pi A\log\log(1/\delta)\)。若需严格同等常数，沿以 \(r_\delta^\gamma\) 作内截断的外环（0<γ<1）比较，遗漏整体只有更低阶。整积分 \(\int_0^\delta \log\log(1/x)dx\sim\delta\log\log(1/\delta)\) 即上式。q>4 每角的适配 \(r_\delta=(A(\theta)\delta)^{1/2}\)，
\[
 I_1\sim\tfrac12\Big(\int A(\theta)d\theta\Big)\log(1/\delta),\qquad
 I_m\sim\tfrac1{2(m-1)}\Big(\int A(\theta)d\theta\Big)\delta^{1-m}\quad(m>1).
\]

## 3. 有限胞与两个不同的 log

N×N 周期胞平均 \(I_{m,N}=N^{-2}\sum\)。q=4 设 \(\delta=\theta\log N/N^2,\ \theta\ge0\)，则 m>1 时
\[
(\log N)^m N^{2-2m}I_{m,N}
\to\sum_{G\in\Lambda^*\setminus0} (|G|^2/A+\theta)^{-m},
\quad
 I_{1,N}\sim (2\pi A/|\mathrm{BZ}|)\log\log N.
\]
离散支配用 \(\log N/\log(N/|G|)\le C_\epsilon |G|^\epsilon\)（|G|≤√N 比值≤2，其它用幂压 log），选 ε 小使尾可和；m=1 用对数环分层。q>4 同式去所有在 \(\delta\) 及 m>1 归一中的 log N、换 \(A\) 为 \(A(\arg G)\)，且 \(I_{1,N}\sim |\mathrm{BZ}|^{-1}(\int A(\theta)d\theta)\log N\)。对有限固定 N 均真有限；不混上边零平移与下边可能精确装到 K 的额外角点零。

## 复跑

python -B check_harmonic_marginal.py

用临界径向积分、余边 Mellin 和已知方向函数 \(2+\cos(6\theta)\) 的独立积分验证系数，不把独立 toy 函数当实际 C₄(θ)；四阶严格性来自引用的小实时间矩阵估计。
