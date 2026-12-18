# 精确临界帽厚：正 Ginzburg 归一形貌超指数塌缩到平层

同真实无截断固定投影三角 Mie、非退化窗、3|N、原硬谱 B、\(\Theta_N=\sqrt{\epsilon_N}N \log(2+N)\to\Theta>0\)。现在只取**等号厚度**
\[
                         A=2\Theta\sqrt{\lambda_{\max}B}.
\]
对任何固定 \(\delta>0\)，真实 cap 内归一 Gibbs 在强 \(L^2\) 形貌尺度 \(\|(U,Z,W)\|_2>\delta\) 的概率，在 speed \(1/(\epsilon_NN^2)\asymp\log^2 N\) 下超指数小。因此该速度的退化 LDP 率是平态0、其它∞。允许温标从热侧或冷侧以任意趋零速率逼近。这里**不**声称整体未归一 \(\log(Z_N/V_N)/s_N\) 有限或收敛，也不认定原热态相变；严格安全域在等号消失，不能拿前一篇严格内点下界直接归一。

## 1. 等号时，整体配分至少不是任何固定 N 幂的指数小

取软零欧氏小盘半径 \(N^{-3}\)，逐站对物理 cap 少留 \(O(N^{-4})\)，写硬参考站点球事件 C。其单站点 \(NY_x\) 的协方差为 \((\Theta_N^2/L_N)(B+o(1))\)。在等号 \(A=2\Theta\sqrt{\lambda_{\max}B}\)，三维 Gaussian 径向尾给 \(\Pr(C_x^c)\le N^{-2+o(1)}\)，不要求它实际是 \(o(N^{-2})\)。各站点球事件是对中心对称凸集，Gaussian correlation inequality 逐个合并得
\[
 \gamma(C)\ \ge\ \prod_{x}\gamma(C_x)
       \ \ge\ \exp[-N^{o(1)}].
\]
退化在硬子空间上的 Gaussian 同样适用。没有用站点独立或直接 union bound（偏热趋近可能使 union bound 无法给全场概率下界）。再与硬噪声 Euclidean 模 \(\|Y\|_2\le\eta\) 相交仍可，因为对 C 条件的高斯凸样本中心对称，BL 给 \(\mathbb E[\|Y\|^2\mid C]\lesssim \epsilon_N N^2 L_N\to0\)。相交后仍站点平移不变、中心对称。即使此事件很罕见，也可**在此条件上**估能均值并 Jensen：平层线性0，软零不贡献参考 Hessian，纯噪三次奇、软背景三次迹按键差求和精确零，四次及 detuning 余的期望 \(O(\epsilon_N L_N)=o(N^{-2})\)（真实 cap 内、条件协方差 BL）。软小盘 log 体积 O(L_N)。由此得整体 \(Z_N/V_N\ge\exp[-N^{o(1)}]\)，其中写法意指负 log 若正则小于任意固定 N 幂阶，不给它与 \(L_N^2\) 的比率。

## 2. 非平层的 cap 代价可以取固定正 N 幂，比上述归一代价强

等号下 \(A\mathbb B\ominus E_\Theta=\{0\}\)：取 B 的最高单位轴 e，则 ±Ae 属于噪声椭球，任何非零 c 至少一种符号使 \(|c\pm Ae|>A\)。且固定 \(|c|\ge\eta>0\) 时至少一个余量≥\(\sqrt{A^2+\eta^2}-A>0\)，无需 c 方向统一。对任一可行高纤维极小 x*，若 \(\|x_*\|_2\ge\eta\)，因 \(N|x_{*,r}|\le A\)，至少固定比例站点有 \(N|x_{*,r}|\ge\eta/2\)；用有限方向网可选共同 v、正比例站点满足 \(Nv\cdot x_*>A-2\Theta\sqrt{v^TBv}+\zeta\) 的严格违规，\(\zeta>0\) 只依该 η。这里直接用微观帽内的站点大小，**不**需要先将有界形貌能量的 x* 抽取成光滑色包。选前稿锐盒的 β<1 靠1（由 \(\zeta\) 决定），同色子集、massive Dirichlet 精确 log 度量、分层树最大值皆有效。在这一上界特意取高谱阈 \(T_N/N^2\)，\(T_N=N^\sigma\)，固定小 \(\sigma<1-\beta\)。低模规模 O(T_N)，不强求其在原速度免费。

对真实高 Gaussian，R 的 Euclidean 异常代价 \(e^{-cT_N s_N}\)，删掉 \(P_L Z\) 的点 sup 异常代价 \(e^{-c N^{2-2\beta}s_N/T_N}\)，而 N^{2−2β} 个独立盒的违规强制代价 \(e^{-cN^{2-2\beta} L_N}\)。因 \(0<\sigma<1-\beta\)，后二者更快；故任非小中心的 cap 概率 \(\le e^{-cT_Ns_N}\)。用前稿真实高纤维熵界保留一半 \(\log\) 罕事，这一代价留在真实 Gibbs，其他均值/梯度修正可吸收入 \(\mathcal G\) 型强制或常数速率界。低 \(O(T_N)\) 模按固定比例参考 Gaussian 体积只需 \(\exp(O(T_N))\)，软盘上界常量，小于主压制 \(\exp(-cT_N L_N^2)\)。

若高纤维极小 x* 小（\(\|x_*\|_2<\eta\)），一个总微观 Euclidean 非小的样本只能来自 \(\|y\|_2>\eta\)。用二次倾斜 \(\zeta_N\|y\|^2/\epsilon\) 且 \(\zeta_N=c_1 T_N/N^2\)（c₁充分小固定）代替上稿的较弱 \(\sqrt T_N/N^2\)：归一额外 Hessian op ≤\(2c_1\)，T2 仍成立；均值和梯度平方热成本在 speed 单位至多 \(O(T_N/L_N)\)（\(E\|Y\|^2\lesssim\epsilon N^2 L_N\)），而帽内去异常乘负惩罚 speed \(-c_1 T_N\eta^2\)。故同一阶压制覆盖小中心而大样本。原强 \(L^2\) 抽取算符的有界范数 \(\|{\rm extract}(x)\|_2\le C\|x\|_2\)（N 放大与每点平均归一抵消），所以不必将原宽投影指数等价到现在刻意较大的低谱截面即可推出形貌非零事件的上界。

比较 §1 的整个配分下界与 §2 的固定正 N 幂指数，得归一非平层超指数。开放集靠近平态则概率趋1，故这个拓扑速度的退化 LDP。无法由此判精确临界温标的次领体积项；特别没从 \(\Theta_N\to\Theta\) 偷换为恰 \(\Theta_N=\Theta\)。

复验：python -B check_critical_ginzburg_cap.py。核椭球等号几何、归一速度分离和较强二次倾斜的量级；Gaussian correlation 是解析工具，不靠模拟极值。
