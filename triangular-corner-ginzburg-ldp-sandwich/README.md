# 非零 Ginzburg 温标下的原 Mie 形貌变分夹逼

固定原无截断三角 Mie、非退化谐波窗、固定水平投影、3|N、去平移、真实三维 A/N 盆、\(\tau-\tau_z=t/N^2\)，温标
\[
       L_N=\log(2+N),\qquad \sqrt{\epsilon_N}N L_N\to\Theta\in(0,\infty).
\]
在 \(s_N=(\epsilon_N N^2)^{-1}\) 速度、以原平层硬 Gaussian 体积 \(V_N\) 作参考的未归一 Gibbs 形貌积分（能量已扣平层），有原 \(\mathcal G\) 在**原 A 盆**的闭集上界，及同一 \(\mathcal G\) 在**有足够最大噪声余量的盆**的开集下界。写原色场 \(\mathcal C_j=(U,Z+\sqrt2 e_j\cdot W)\)，取
\[
 B=\lim_{N\to\infty}L_N^{-1}(H_N^{-1})_{xx},\qquad
 E_\Theta=2\Theta B^{1/2}\mathbb B_3 .
\]
下界的充分安全条件为某 \(\rho>0\) 有 \(\mathcal C_j(x)+E_\Theta+\rho\mathbb B_3\subseteq A\mathbb B_3\) a.e.、所有色。\(H_N^{-1}\) 仅硬谱，平移和两软零模剔除；B 由 Γ/K 二次谱的径向 Fourier log 系数给出，在临界非退化窗正定（水平旋转各向同性，竖分量和 Γ、K± 三袋）。没有声称安全体恰是有效盆、条件必要、或普通原盆的完整 LDP；也不判实际热相变。若 \(A>2\Theta\sqrt{\lambda_{\max} B}\)，安全盆含平态严格余量。在 t≥0,λ≤1 的已证唯一平态最小情形，整体配分的 speed 归一因子确为0，真实 Gibbs 形貌在强 \(L^2\) 收敛平态；对偏离的精确速率仍只夹逼。

## 1. 恰好消除在 Ginzburg 会留下虚假常数的梯度粗估

照严格次 Ginzburg 稿，用 \(\lambda\ge T_N/N^2\) 的高谱，\(T_N\to\infty,T_N\le\sqrt{L_N}\)。固定低纤维限制极小 \(x_*\)， 参考高 Gaussian 截在分量中心盒。盒概率在此**不一定趋1**；但其归一标准 Gaussian 凸裁的 Poincaré、T2 与 BL 仍有效。线性函数的条件二/四矩可用无条件协方差同阶控制且无需盒有正比例：对任意线性 ℓ，tilt 后 BL 给 \((\log E_\nu e^{t\ell})''\le\operatorname{Var}_\mathrm{free}\ell\)，条件均值为0（参考对称），故 subGaussian。水平/竖直条件独立，站点平移也保持，真三次均值两项（奇噪声、背景键差乘平移不变协方差）仍精确零。盒归一概率对上界直接丢掉，只增上界。

惟一要改严的项是输出竖直的「背景横键差乘竖噪键差」。设 \(a_x=R\) 键的横背景系数，\(D\) 为该键差作用器，\(B_R=D P_H H_z^{-1}P_HD^\ast\)。条件协方差 \(\preceq\epsilon B_R\)，所以归一梯度平方期望 \(\le\epsilon\mathrm{tr}(B_R M_a B_R M_a)\)。它由
\[
 \epsilon\sum_{x,y}|(B_R)_{xy}|^2|a_x a_y|
 \ \le\epsilon\,\frac{\operatorname{tr}B_R^2}{N^2}\|a\|_2^2
 \ \le C_R\epsilon\,\frac{N^2}{T_N}\|a\|_2^2 .
\]
此处 B_R 平移不变，其矩阵元素平方的**每行和**恰为 \(\mathrm{tr}B_R^2/N^2\)，用 Schur 或 \(2|a_xa_y|\le |a_x|^2+|a_y|^2\)；不能用每元 \(\log^2 N\) 乘全 L¹ 而留同阶假熵。谱二次数数 \(\mathrm{tr}H_H^{-2}=O(N^4/T_N)\)，键算符有界。先前的其他梯度项用相同条件次矩估计不变。于是
\[
 |E_\nu R|\le C\epsilon L_N,\quad
 E_\nu\|H_H^{-1/2}\nabla R\|^2
 \le C\big[\epsilon L_N+(\epsilon N^2/T_N)Q_*+\epsilon^2 N^2 L_N^2\big].
\]
速度逆乘热 log 代价后，均为 o(1)（含 \(o(1)N^2Q_*\) 可由强制界吸收）。T2 归一曲率仍 \(O(T_N^{-1/2})\)，所以高纤维上界与次 Ginzburg 证明完全继承，低模 \(O(T_N)\) 相对体积依然 \(o(s_N)\)。倾斜指数等价添 \(\eta_N=\sqrt{T_N}/N^2\)，其均值乘速度逆 \(O(\epsilon N^2\sqrt{T_N}L_N)=o(1)\)，归一梯度项仍小，而给高偏移超指数代价；这一步不能用 \(T_N\) 长得比 L² 还快。得到原宽抽取上界。

## 2. 安全盆的下界

对目标在上述噪声安全条件内，Fejér 凸卷积保持每色约束，取有严格安全余量的光滑 Γ 恢复。原硬 Gaussian 的 \(N\,Y_x\) 某方向方差为 \((\Theta^2/L_N)(e^T B e+o(1))\)。\(2\Theta\sqrt{e^T B e}\) 是 \(E_\Theta\) 的支撑函数；取固定有限方向细网和严格余量，正态上尾指数严格大于 \(2L_N\)，对 N² 站点并集，\(\sup_x\operatorname{dist}(NY_x,E_\Theta)\le\rho/2\) 概率趋1。这只用上尾并集，不假设原 Gaussian 极值渐近，也未声称半径锐。该站点逆对角 log 公式由各二次谱在 k 尺度 1/N 到固定半径的二维径向 \(\int dr/r\)，其余频域/高阶误为 o(log N)；截掉两个真正零点不改系数。

下界绝不把当前 Gaussian 的 sup 说成 \(o(1/N)\)，只以此安全余量保证真实 cap 概率趋1。噪声 Euclidean 范数仍 \(O_\mathbb P(\sqrt{\epsilon N^2 L_N})=O_\mathbb P(L_N^{-1/2})\to0\)。选更大的对称分量盒便有条件概率趋1；(1) 用本稿迹平方版、全硬 \(T_N\asymp1\) 和固定光滑 \(N^2Q_*=O(1)\)，故校正余均值 \(o(N^{-2})\)、Poincaré 方差 \(o(N^{-4})\)，线性恢复力同旧。逐样本扣去 Gaussian 二次与软小盘，得到匹配指定安全目标的下界。归一配分若上下极小一致即可相减；一般只得两个极小值的夹逼，不假装已经知道真正有限 Θ 率函数。

复验：python -B check_ginzburg_ldp_sandwich.py（精确循环 Gram 行和，散阶迹平方，温标门槛）。程序不将有限网格极值当黑盒常数。
