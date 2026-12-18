# 正 Ginzburg 的窄 cap：真微观配分伸展指数精确为 \(2-2A/A_*\)

在同一真实无截断固定投影三角 Mie、非退化窗、3|N、平层能扣除与原真实 A/N 局部帽下，\(\sqrt{\epsilon_N}N\log(2+N)\to\Theta>0\)。设硬参考 Gaussian 体积 \(V_N\)，站点 log 协方差矩阵 B，\(A_*=2\Theta\sqrt{\lambda_{\max}B}\)。对每个**严格** \(0<A<A_*\)，真实局部配分的正代价 \(K_N=-\log(Z_N/V_N)\) 满足
\[
                  \lim_{N\to\infty}\frac{\log K_N}{\log N}
                    =2\left(1-\frac{A}{A_*}\right).
\]
因此准确的是 \(K_N=N^{2(1-A/A_*)+o(1)}\)，不是已给 e 前因子或 \(\log N\) 修正。两侧均讨论原归一参考，不声称此区域的**条件**形貌率已经完全识别，也不是全局热相或实材料结果。固定临界 detuning t 进入原真势，仍不改变该伸展指数。证明把已证锐盒极值用于每盒接受，再分别用 Anderson/条件低谱与 Gaussian correlation，避开前稿粗谱切中损力的“低投影异常取并集”。

## 1. 上界：保留原盒独立性直到最后一次概率对比

任取 \(b\in(A/A_*,1)\)，令盒边 \(\ell=N^b\)，沿已证真实 Hessian+缓冲+massive 精确 log 盒构造独立 Z。高阈 \(T_N/N^2\)，\(T_N=N^\sigma\)，任取 \(0<\sigma<2(1-b)\)，低秩 \(d=O(T_N)\)。在每个高纤维极小 \(x_*\) 的真实差集 D 中，需要 \(x_*+Y\) 在原逐站球帽，其中 Y 是中心高 Gaussian。对中心对称凸帽，Anderson 可连续三步：
* 平移掉 x* 只会增大该概率；
* 从高 Y 换成 \(P_H Z\) 只会增大（前稿真实 Hessian 比较，高协方差支配）；
* 再换成独立盒场 Z 条件在 \(P_L Z=0\) 的 Gaussian \(Z_c\)，只会增大。因为该条件协方差≤原 Z，且已落在高子空间，因此≤投影 \(P_H Z\) 的协方差。在退化高子空间一样使用 Anderson（或在全空间小独立噪声趋零）。
这些只对 cap 概率作上界，**不**在 Gibbs 能量里把中心移掉。

写原 Z=\(Z_c+Z_r\)，独立，\(Z_r\) 是低线性观测的 Gaussian 回归，rank≤d、协方差 op≤\(C\epsilon_N\ell^2\)（Dirichlet D 盒有质量且最低尺度 \(\gtrsim\ell^{-2}\)，可直接由加质量 \(\mu\gtrsim\ell^{-2}\) 得此界，不要求 lattice Hess 本身有普通标量 Poincaré）。任取 \(\delta>0\) 使 \(A+\delta<bA_*\)；若 \(N\|Z_r\|_2\le\delta\)，capped \(Z_c\) 可送到半径 \(A+\delta\) 的原独立盒 Z。因此
\[
 \Pr(Z_c\text{ in cap }A)\ \le\
 \Pr(Z\text{ in cap }A+\delta)/\Pr(N\|Z_r\|_2\le\delta).
\]
分母可在 d 个标准 Gaussian 变量各绝对值 ≤\(\delta/[N\sqrt{C d\epsilon_N}\ell]\) 上取下界，概率≥\(\exp[-C d\log N]\)，即使此低观测回归并不采到小 sup 典型值。这是**分母**代价，不是把一个仅慢收敛的低投影异常和超小盒概率相加。协方差条件定义广义逆也一样，rank 实际≤d，随后用 d 上界。

最大方差方向 v 的每个内盒，同色点树锐下界给所需 Gaussian 极值 \(N\max v\cdot Z\) 至少接近 \(bA_*\)，其低于 \(A+\delta\) 的概率≤\(\ell^{-c}\)；独立盒 \( \asymp(N/\ell)^2\)。故 D 的概率 ≤\(\exp[-cN^{2(1-b)}\log N+C N^\sigma\log N]\)，前项主导。使用前稿截断运输**保留一半熵**，把此概率因子带入真实高纤维。迹平方梯度热误、强制控制与后续低 Gaussian 成本只给 \(O(s_N)+O(N^\sigma)\)（以及可吸收中心能），不会抹掉快于此的代价。此处不需形貌的宽→窄指数等价，只估整个配分。因此 \(K_N\gtrsim N^{2(1-b)}\log N\)，令 b↓A/A_* 得 liminf。

## 2. 下界：按块使用 Gaussian 相关不等式，而不是全格并集

任取 \(0<a<A/A_*\)，以 Hessian \(\lambda\sim N^{-2a}\) 切高谱、低硬维 \(d\asymp N^{2-2a}\)。低模与两软零取半径 \(\rho/\sqrt{d+2}\) Euclidean 小球，\(\rho>0\) 固定足够小：每点缩放中心 sup≤δ/2，中心二次 \(Q_l=O(N^{-2})\)，真实能也 \(O(N^{-2})\)。低球相对参考体积 log ≥\(-C N^{2-2a}\log N\)（同前稿）。
高 Gaussian 点协方差为 \(\epsilon_N(a L_N B+O(1))\)，通过两个 Gamma/K 二次谱袋从 \(|p|\asymp N^{-a}\) 开始积分（极化阈角度常数只改 O(1)）。划边长 \(N^a\) 的盒，选 δ>0 使 \(A-\delta>a A_*\)。单盒含 \(O(N^{2a})\) 站点：方向网+Gaussian 尾给单盒高噪球 cap \((A-\delta)/N\) 接收概率 \(1-O(N^{-c})\)，因为尾指数 \( (A-\delta)^2/(2\Theta^2 a\lambda_{\max}B)>2a\)。对所有盒，不用无法维持命中率的全格一次并集，而用 **Gaussian correlation inequality** 逐个合并对称凸盒事件（这里原高 Gaussian 可以强相关）。因此全帽接受概率≥\(\exp[-C N^{2-2a}]\) 足够。

对全局高帽条件后，其 Gaussian 仍中心对称、站点平移不变、硬协方差的 BL 控制不损。原能量减硬参考二次：线性项条件均值0，纯噪三次奇，背景一键差×同站协方差的三次迹严格零；其余 Hessian O(N⁻²) 给均值 \(O(\epsilon_N L_N)\)。用 Jensen 让真实高积分 ≥参考高体积×帽概率×\(\exp[-O(s_N)]\)，统一对所有低球中心。实际低球只占用 δ/2 余量，和高帽相加一定在原 A cap 内。由此 \(K_N\lesssim N^{2-2a}\log N\)，令 a↑A/A_* 给 limsup。没有假设条件 Gibbs 与 Gaussian 分布本身相同；只对能量平均和配分单侧比较。

复验：python -B check_ginzburg_sharp_small_ball.py；核谱维数/尾指数及高斯回归回填的尺度。伸展指数来自以上整个不等式链；不以数值拟合常数。
