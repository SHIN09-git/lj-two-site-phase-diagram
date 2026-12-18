# 原 Mie Ginzburg 的真实空间图：宏距共享三色幅，介尺度有 1−γ 精确高斯重叠

在已证真实原无截断 Mie 的局部 Ginzburg 律的同一固定参数、有限 \(\Theta\)、非退化窗、\(\lambda\in[0,1]\)、\(3\mid N\) 及精细移动盆，考察 m 个随胞变化的格点。令 \(d_{ij,N}\) 为周期胞距离，\(\gamma_{ij}=\lim\log(1+d_{ij,N})/\log N\in[0,1]\)（可取有极限的子列），各点的三色相位在该列固定。设 \(R_{ij}=1-\gamma_{ij}\)，\(R_{ii}=1\)。于是：
- 固定或亚多项式距，临界硬波规模相关为1；
- \(N^\gamma\) 介尺度，相关恰 \(1-\gamma\)；
- 宏距相关消失，垂直仍共享全胞软幅 X 造成的三色联系。

用先前的 \(r_T=(\epsilon/(\beta N^2))^{1/4}\)。X 取已经得到的 quartic 热质量律。独立于 X 的三个相互独立有限点 Gaussian 家族：两分量光学 \(O_i\)、一分量竖声 \(Z_i\)、两分量横声 \(U_i\)；各家的分量协方差分别 \(\sigma_o^2 R_{ij},\sigma_z^2 R_{ij},\sigma_u^2 R_{ij}\)，同家不同分量独立。则真实局部 Gibbs
\[
\left(u(x_i)/r_T,z(x_i)/r_T\right)_{i=1}^m
 \Rightarrow
\left(U_i,\ Z_i+\sqrt2\,e_{c_i}\cdot (X+O_i)\right)_{i=1}^m,
\quad e_{c_i}=(\cos(Kx_i),\sin(Kx_i)).
\]
\(J=2\pi\sqrt\beta\,\Theta/|\mathrm{BZ}|\)，
\(\sigma_o^2=J/C,\ \sigma_z^2=J/C_Z,\ \sigma_u^2=\tfrac J2(\alpha_L^{-1}+\alpha_T^{-1})\)，C 为 K 竖直曲率，\(C_Z,\alpha_L,\alpha_T\) 是 Γ 的声二次系数，均为同一物理刚度单位。Θ=0 三家族皆退化0。这里真是微观取点的联合**分布**；不宣称所有未控高矩收敛、真无限有序或热相变。

## 1. 周期 Green 的介尺度项及为什么张量要先角均值

对任一软标量支，取 \(\rho_N\) 半径的严格小口袋，标准化 \(1/k^2\)。把 sharp 或 smooth 截帽换成 \(e^{-|G|^2/T^2}\)，\(G=Nk,\ T=N\rho_N\)，其同尺度差的系数绝对和 O(1)（内球每项≤T^-2，外球指数和有限）。\(y=(x_i-x_j)/N\bmod\Lambda\) 的标量和是
\[
S_T(y)=\int_{T^{-2}}^\infty[\sum_{G\in\Lambda^*}e^{-t|G|^2+iG\cdot y}-1]dt .
\]
热 Poisson 在小 t 给 \(\Omega/(4\pi t)\) 乘周期实核。保最近格点 \(d=\mathrm{dist}(y,\Lambda)\)，余项积分 uniform O(1)；若两个最近点并称，它们都远离0，并无额外 log。用
\(\int_{T^{-2}}^1 t^{-1}e^{-d^2/(4t)}dt=\log[1/(d^2+T^{-2})]+O(1)\)
得 \( (2\pi/|\mathrm{BZ}|)\log[N/(1+d_{ij,N})]+O(\log\log N+1)\)。实际 K 光学逆的次项 O(|k|^-1) 可和；K 不对称带来的实分量交叉也只 O(1)。Γ 明确 \(D/k^2\) 统一首式及幂余量，逆差 O(|k|^{-2+\nu}) 可和。去掉软三口袋的竖现场余波方差 \(o(r_T^2)\)。

水平 Γ 是 \(|k|^{-2}(\alpha_L^{-1}P_L+\alpha_T^{-1}P_T)\)。等分成角均值和无迹核 \((k_i k_j-\delta_{ij}|k|^2/2)/|k|^4\)。无迹核不生 log：用 \(|G|^{-4}\) 的 t 积分后取无迹二阶导，最近点项被 \(d^2\int t^{-2}e^{-d^2/(4t)}dt=O(1)\) 支配，余项同样有界。故 \(\sigma_u\) 是纵横逆刚度平均，不是选其中一支。独立 Fourier 软块给三家族独立。\(R\) 半正可由 Gaussian 协方差极限，也可由 \(\gamma_{ij}\le\max(\gamma_{ik},\gamma_{kj})\) 的尺度等价类核积分得。

## 2. 原势的条件应变不是整体独立，但在固定有限点的 r_T 尺度消失

前稿混合源精确平方与水平三次存留的控制，给真实条件 u 与「平层水平 Gaussian + 均值 \(m_0(k)=-g H_\parallel(k)^{-1}ik\,\widehat{|w|^2}(k)\)」在 TV 匹配（\(\ell_N-\ell_0\) 的 whitened 范数差 o(1)，切和三次指数因子均给归一 TV）。需要对均值正面估计，而不能以全场粗 sup 换独立。按 \(w=h+v,\ h=r_T X\)、\(p\ne0\)，水平一点的 \(h v\) 贡献方差 \(\le C|h|^2\epsilon N^2\)（软带协方差×\(|k|^{-2}\)，二维 ∑|k|^-4）。平方 v 的 Wick 场则 \(\le C\epsilon^2N^2\)：缩到倒格整数后
\[
\sum_{p\ne0,k}|p|^{-2}|k-p|^{-2}\le
 C(1+\log(2+|k|))|k|^{-2}
\]
靠裂分两端及远尾得到，再乘 \(|k|^{-2}\) 之和绝对收敛，写回物理波矢、Fourier \(N^{-2}\) 一起给原先的 \(N^2\)。把二项除以 \(r_T^2\) 分别为 \(O(\epsilon N^2)\)、\(O(\epsilon^{3/2}N^3)\)，都趋零（有界 X，再用 quartic 尾）。该步骤只给有限点，不能将整个 whitened 水平条件均值说成零范数。竖场与 X 的真实 TV 比较、水平条件估计及 Gaussian 口袋协方差一起证明上述空间律。

## 复跑

python -B check_realspace_law.py

FFT 的六个介尺度 Green **差**（较慢 log 收敛时消掉加法常数）和三个对角首系数、三个 reciprocal convolution 验算，及一个层叠矩阵正性。原势空间律依赖真实局部 Gibbs 和上述解析 Poisson/卷积，不用模拟拟合相关指数。
