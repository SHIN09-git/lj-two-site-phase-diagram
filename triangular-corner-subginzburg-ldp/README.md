# 原 Mie 形貌大偏差覆盖整个严格低于 Ginzburg 的窗口

固定原无截断三角 Mie、非退化谐波窗、固定水平投影、\(3\mid N\)、去平移、真实三维 A/N 盆、\(\tau-\tau_z=t/N^2\) 原参数。原确定性角点 Γ 极限 \(\mathcal G\) 对应同一个强 \(L^2\) 抽取 (U,Z,W)。本稿将此前 \(\epsilon_N N^3\to0\) 的微观 Gibbs 形貌大偏差推进至
\[
 \epsilon_N N^2\log^2(2+N)\to0
       \quad\Longleftrightarrow\quad \sqrt{\epsilon_N}N\log(2+N)\to0 .
\]
速度仍 \(s_N=(\epsilon_N N^2)^{-1}\)，率 \(\mathcal G-\min\mathcal G\)，允许 λ>1 的受约束形貌。例 \(\epsilon_N=N^{-2}(\log N)^{-3}\) 已覆盖。**不**声称在非零 Ginzburg 常数（sup 噪声与 A/N 同尺）仍是原速率、该条件必要、共极小的权重或真实全局热相变。

依赖：原有确定性 Γ 极限、分量/C3 真 Hessian 半谱控、固定投影的临界平层 Γ/K 二次谱、硬 Gaussian 的 \(\operatorname{tr}H^{-1}=O(N^2\log N)\) 及各位移逆对角 \(O(\log N)\)。新做法用截断 Gaussian 的运输熵界，绕开按 Hessian 逐坐标付热体积的 O(N) 代价。估计只针对此小位移盆和真正 Mie 势，不把数值试探当 Gibbs 理论。

## 1. 一个不会付固定维数代价的截断运输界

用 \(L=\log(2+N)\)，\(\xi_N=\epsilon_N N^2 L^2\to0\)，按极化正交谱切到高 \(\lambda\ge T_N/N^2\)，其中 \(T_N\to\infty,\ T_N\le L\)。低秩 \(O(T_N)\)，两个精确软零模另外计体积。对固定可行低坐标，\(x_*\) 是高凸纤维的真实限制极小，非内点也满足高方向沿可行段的一阶变分非负。高噪声 y 位于相对该点的位移差集合，包含于按分量截断的对称凸盒 \(C_N=\{|y_{i,\nu}|\le2A/N\}\)。以 \(\nu\) 为参考高 Gaussian（协方差 \(\epsilon H_H^{-1}\)）条件于 \(C_N\)。它在 \(z=H_H^{1/2}y/\sqrt\epsilon\) 坐标是标准 Gaussian 裁凸集；仍满足 \(T_2(2)\)、Poincaré 常数1及 Brascamp–Lieb 协方差上界 I（用凸壁逼近）。参考盒按原坐标分量定义，平移格点不变、中心对称，水平与垂直高块因镜像极化而独立。盒概率趋1（逐点方差 \(O(\epsilon L)\) 加并集界、这里 \(\sqrt\epsilon N L\to0\)）。即使限制极小在原 cap 边界，**不**要求 Gaussian 接受原 cap 的比例有正下界，只对上界用大盒。

令
\[
 R(y)=F_N(x_*+y)-F_N(x_*)-DF_N(x_*)y-\tfrac12 y^TH_Hy,
    \qquad g(z)=-R(y)/\epsilon.
\]
背景加整个盒在一个固定倍数 A/N 盆中。由前稿半谱 Hessian 界，\(\|\nabla_z^2g\|=O(T_N^{-1/2})=:\delta_N<1\)；直线可留在大盒，不作破坏 C3 结构的逐点光滑 clipping。Gibbs 变分加 \(T_2(2)\) 给
\[
 \log\mathbb E_\nu e^g
       \le \mathbb E_\nu g +\frac{\mathbb E_\nu\|\nabla_zg\|^2}{2(1-\delta_N)}.
\]
证明对任一 \(\mu\ll\nu\) 的最优二次运输，用 Taylor 和 Cauchy：
\(\mathbb E_\mu g-\mathbb E_\nu g\le \|\nabla g\|_{L^2(\nu)}W_2+\delta_N W_2^2/2\)；
扣相对熵，再 \(W_2^2\le2D(\mu\|\nu)\) 并优化一元二次。可行高纤维的一阶项非负，放宽到盒作此上界，不移走原形貌限制最小值。相对的高 Gaussian 体积还含 \(\gamma(C_N)\le1\)，无需付任何大维度固定因子。

## 2. 控制均值与归一梯度：立方不能全取绝对值

写 \(Q_* = E_2^0(x_*)\)，包括原低高正二次（软零不计）。在统一大盒内有
\[
 |\mathbb E_\nu R|\le C\epsilon L,\qquad
 \mathbb E_\nu\|H_H^{-1/2}\nabla_y R\|^2
   \le C\bigl[\epsilon L^2(1+N^2Q_*)+\epsilon^2N^2L^2\bigr].          \tag{1}
\]
设 Δ_R 为键差，所有步骤的键矩由 q>2 原无截断绝对矩覆盖。给出逐类依据：
1. **均值**：真平层三次从 R 留下 \(C_3(x_*,y,y)+C_3(y,y,y)\)，第二项因参考中心对称是零。第一项的噪声键差协方差不随格点 x（条件盒与高谱投影平移不变）；其乘上背景一键差后 \(\sum_x\Delta_R x_*=0\)。故这一三次迹**也精确零**，即使盒条件改变了 Gaussian 独立性。高于三次及 detuning 的 Hessian 余差 O(\(N^{-2}\))，二阶余量用 \(\mathbb E\|y\|^2=O(\epsilon N^2 L)\) 给 μ 界。
2. **输出水平**：每个测试水平方向有键差，\(\|H_h^{-1/2}\Delta_R^\ast\|\le C|R|\)（真实水平声谱）。三水平导数或一水平两竖的导数对噪声剩形分别为背景键差×噪声键差和噪声键差平方。高 Gaussian 压在盒内，背景 sup O(\(N^{-1}\))，线上噪声二/四矩由未条件 Gaussian 加盒概率趋1控制，竖差方差 O(\(\epsilon L\))，横差方差 O(\(\epsilon |R|^2\))；归一二次贡献 \(\lesssim \epsilon L+\epsilon^2 N^2L^2\)。
3. **输出竖直，背景竖直**：项 \(\Delta_R^\ast[(\Delta_R x_z)(\Delta_R y_h)]\)。条件横键差协方差范数仍 \(\le C\epsilon |R|^2\)，因为凸盒 Brascamp–Lieb 及横梯谱控制。归一算符的 Hilbert–Schmidt 上界用每位点 \(\|H_z^{-1/2}P_H\Delta_R^\ast\delta_x\|^2\le C L\)，所以方差 \(\lesssim \epsilon L\,\|\Delta_R x_z\|_2^2=O(\epsilon L)\)。
4. **输出竖直，背景水平**：同样式中改为 \((\Delta_R x_h)(\Delta_R y_z)\)。两竖协方差任意条目以 \(C\epsilon L\) 界，输出 Gram 任意条目以 CL 界，于是 \(\lesssim\epsilon L^2\|\Delta_R x_h\|_1^2\le C\epsilon N^2L^2|R|^2 Q_*\)。这项必须用背景低能而非将整个水平背景仅按 sup 界。若二者都是噪声，条件于竖块，横与其独立；用第3项 HS 上界后再 \(\mathbb E\|\Delta_R y_z\|^2\) 给 \(\epsilon^2N^2L^2\)。
5. **余项**：梯度范数 \(\lesssim N^{-2}\|y\|\)，乘 \(H_H^{-1/2}\le C N\) 给期望平方 \(O(\epsilon L)\)。若下界用全硬而非高块，同样 \(\lambda_{\min}^+\ge c/N^2\)，无需该步 δ 小。上述向量和可先逐 R 估平方根，再按绝对权 Minkowski；投影造成的协方差只用其同平移和标准上界。

由 (1)，log 高体积的噪声代价乘 \(\epsilon N^2\) 后是 \(O(\xi_N(1+N^2 Q_*))\)；旧强制界 \(Q_*\le C(F_N(x_*)+C_A/N^2)\) 使实际高纤维代价可吸收入 \(-(1-o(1))N^2F_N(x_*)+o(1)\)。不需要对所有高维 x* 均有有限能界。低秩仅 \(O(T_N)\)，可对低方向照此前以固定 θ 分出一份参考低 Gaussian（其 log 成本在速度下 \(O(\epsilon N^2 T_N)=o(1)\)）并用原 Γ-liminf 后 θ↓0。有限能序列省去高块的 ℓ² 范数 \(O(1/\sqrt{T_N})\)；窄投影与原宽抽取有相同确定性 Γ 紧性。

## 3. 原抽取的指数等价和下界

若切片最小点的高范数大于 \(\delta/2\)，强制界将该片能量抬至 \(c\,T_N\delta^2/N^2-C/N^2\)。否则高异常需 y 的 ℓ² 范数≥\(\delta/2\)。把 \(g\) 加 \(\eta_N\|y\|^2/\epsilon\)（\(\eta_N=\sqrt{T_N}/N^2\)），再用截断运输。归一曲率添 \(O(T_N^{-1/2})\)，均值代价乘速度逆 \(O(\epsilon N^2\sqrt{T_N}L)=o(1)\)，梯度平方能量同样为小项（\(\eta_N^2/\lambda_{\min,H}=1/N^2\)）。事件外乘 \(e^{-\eta_N\delta^2/(4\epsilon)}\)，在速度单位负增 \(-\sqrt{T_N}\delta^2/4\) →−∞。这样得到宽/窄吸收端的指数等价，不把极小高范数小当作所有热态自动小。

下界用原严格 cap 内光滑 Γ 恢复、全硬参考 Gaussian及软盘，并先逐样本扣参考硬二次。条件对称大盒仍满足 (1)，此时 \(N^2Q_*=O(1)\)。噪声余项均值 \(o(N^{-2})\)，Poincaré 给方差 \(\le\epsilon \mathbb E\|H^{-1/2}\nabla R\|^2=o(N^{-4})\)。Gaussian 实际 sup \(O_{\mathbb P}(\sqrt\epsilon L)=o(N^{-1})\)，故恢复 cap 与开集接收趋1。线性力 SD \(O(\sqrt\epsilon/N)=o(N^{-2})\)，软盘尺度、配分归一同旧下界。得相同 Γ 速率及整体配分 log 极限，再借指数等价回原抽取。

复验：python -B check_subginzburg_ldp.py。工具核周期立方迹对任何平移不变协方差消去、谱归一 Young/运输常数及真实温窗量级；不把有限样例当 Gibbs LDP 证明。
