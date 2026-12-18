# 用频谱切片扩展真 Gibbs 形貌大偏差：从 N⁻⁴ 到 N⁻³/log N 量级

保留原无截断三角 Mie、固定水平投影、非退化谐波窗、\(3\mid N\)、零整体平移、三维逐点 A/N 盆、\(\tau-\tau_z=t/N^2\) 与先前确定性 Γ 极限 \(\mathcal G\)。若
\[
             \epsilon_N N^3\log(2+N)\longrightarrow0,\qquad \epsilon_N>0,
\]
原局部 Gibbs 抽取的 (U,Z,W) 仍满足速度 \(s_N=(\epsilon_N N^2)^{-1}\)、速率 \(\mathcal G-\min\mathcal G\) 的强 \(L^2\) 大偏差。此充分条件显著宽于此前 \(\epsilon_N N^4\to0\)（如 \(N^{-7/2}\) 已新覆盖），但仍未到 Ginzburg 温标，不是必要条件、不判共极小权重、不识别全局真实热相变。

依赖：前稿确定性角点 Γ 极限及超冷 LDP 中已验证的平滑恢复梯度界。此处从真实势上作频谱切片，避免给全部 \(O(N^2)\) 高模付固定比例的行列式代价。

## 1. 只有低子空间允许付固定比例

写 \(F_N=E_N-E_{\rm flat,N}\)。去平移后临界平层 Hessian 有两个 K 光学实零模，其余正。以 \(H_N\) 表示正硬 Hessian。用阈值 \(T/N\) 把硬模式分为低 L 和高 H，T 是下面 Hessian 比较所需的固定大常数。两个零模放入低切片坐标，但不计硬 Gaussian 体积。已证明的二次口袋（Γ 的三支与 ±K 的光学支）给
\[
 d_L=O_T(N),\qquad \operatorname{tr}H_N^{-1}=O(N^2\log(2+N)).
\]
确切分块可以用原波矢和极化的波带，也可用特征值；选取光滑影像时不要把 cutoff 权重误作正交投影。由 Taylor 逐键系数可和、整个 A/N 盆位移差 \(O(A/N)\) 且 detuning \(O(N^{-2})\)，原真实 Hessian 在整盆上有算子差 \(\|\nabla^2 F_N-H_N^{\rm full}\|\le C_A/N\)。用 \(T>2C_A\)，高块 \(D_H=H_N|_H-(C_A/N){\rm Id}\) 正定且 \(D_H\ge H_N|_H/2\)。对任一非空仿射低坐标切片 \(\ell\)，盆内高纤维为紧凸集，必存在唯一限制最小点 \(h_\ell\)，在边界也有合法方向一阶变分非负。因此全高切片有
\[
 F_N(\ell,h)\ \ge F_N(\ell,h_\ell)+\tfrac12\langle h-h_\ell,D_H(h-h_\ell)\rangle.
\]
高积分除参考高 Gaussian 只付
\[
 \log\sqrt{\det(H_N|_H)/\det D_H}
 \ \le (C_A/N)\operatorname{tr}(H_N|_H)^{-1}
 =O(N\log(2+N)),
\]
和 \(\epsilon_N\) 无关。唯一最小点可按紧集的可测选择定理积分；或者所有高积分直接逐切片统一上界，除比较 \(h_\ell\) 大小外不使用其正则性。

对只依赖低坐标的事件，切片最小值同时 \(\ge m_N/N^2\)（事件上完全极小值）及 \(\ge c_0 E_{2,L}-C'_A/N^2\)（原 Γ 预紧强制界）。以固定 θ 混两者，低硬 Gaussian 积分除其参考体积只付 \((\theta c_0)^{-d_L/2}\)。两个零模 Euclidean 体积有统一上界 O(A²)。令 \(V_N\) 为全硬参考 Gaussian 体积，得到相对 log 积分的上界（乘 \(\epsilon_N N^2\)）
\[
 -(1-\theta)m_N+\theta C'_A+O_\theta(\epsilon_N N^3\log(2+N)).
\]
对强 \(L^2\) 闭事件再取确定性 Γ-liminf，并令 θ↓0。确定 Γ 结论可用本次低投影：若 \(N^2 F_N\) 有上界，遗漏的高块 Euclidean 范数 \(\le C/(N\sqrt{T/N})=O(N^{-1/2})\)。用原 Γ 抽取或窄低谱正交抽取产生同个紧极限（增量仅是有同样群速度标度的临界口袋中被省略的 Fourier 系数；两者重合的低波上原 cutoff 可选恒1）。

## 2. 恢复场必须先减参考二次，再估余项

对严格 cap 内部的固定平滑恢复场 \(x_N\)，保留原硬 Gaussian \(Y\sim N(0,\epsilon_N H_N^{-1})\) 和零模 N⁻³ 欧氏小盘。按原 Hessian 逆对角 O(log N)，\(Y\) 的 sup 为 \(O_{\mathbb P}(\sqrt{\epsilon_N}\log N)=o(N^{-1})\)，欧氏范数趋0。原梯度的硬能量对偶范数 \(O(N^{-1})\) 给线性项 SD \(O(\sqrt{\epsilon_N}/N)=o(N^{-2})\)。余下**先逐样本扣掉** \(Y^T H_NY/2\)，故 (i) 不需要它的均值 \(\epsilon_N O(N^2)\) 是 \(o(N^{-2})\)；(ii) 真 Hessian 与参考的不同只付
\[
 O\big(N^{-1}\mathbb E\|Y\|_2^2\big)=O(\epsilon_N N\log(2+N))=o(N^{-2}).
\]
以上在严格 cap 内的连线成立，cap 失败概率趋零；软盘的线性和二次也消失（平滑场软方向的梯度 O(N⁻²)，软盘半径 N⁻³，Hessian 有界且与硬参考交叉为零）。小盘 log 体积乘 \(\epsilon_N N^2\) 消失。相对 \(V_N\) 得开集下界，匹配整体归一化配分和低投影 LDP。

## 3. 原抽取量与窄投影指数等价

原 Γ 的投影口袋晚期覆盖 L 切片临界波段，在 L 上权重1；二者差的强 \(L^2\) 范数由 \(C\|h\|_2\) 界（缩放 N 与归一采样均值相消）。任取固定 \(\delta>0\)：
* 若 \(\|h_\ell\|_2>\delta/2\)，强制界和高谱下限给切片最低 \(F_N\ge c\delta^2/N-C'_A/N^2\)。与低 Gaussian 混合后在 \(s_N\) 速度为超指数小。
* 若 \(\|h_\ell\|_2\le\delta/2\)，则高异常 \(\|h\|_2>\delta\) 要求中心 Gaussian 的半径超过 \(\delta/2\)。其 \(\mathbb E\|Y_H\|_2=O(\sqrt{\epsilon_N N^2\log N})=o(1)\)，最大方差 \(O(\epsilon_N N)\)；标准 Gaussian Lipschitz 尾给 \(e^{-c\delta^2/(\epsilon_N N)}\)。高行列式和低切片积分比较仍相同，故亦超指数小。
归一化配分在原速度有有限 log 极限，不影响超指数性。由指数等价转回原来 (U,Z,W)。

复验：python -B check_mesocold_ldp.py。程序仅核归一化、谱计数和可比较温标；不拿有限玩具谱替代原无截断的解析谱正性或 Γ 极限。
