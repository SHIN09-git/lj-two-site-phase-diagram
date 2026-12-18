# 正 Ginzburg 的精确椭球蚀缩及原 Mie 形貌 LDP

固定真实无截断三角 Mie、非退化窗口、固定水平投影、3|N、去平移、真实每点三维 cap A/N、\(\tau-\tau_z=t/N^2\)。设
\[
 \sqrt{\epsilon_N}N\log(2+N)\to\Theta\in(0,\infty),\qquad
 B=\lim_{N\to\infty}(\log N)^{-1}(H_N^{-1})_{xx},\qquad
 E_\Theta=2\Theta B^{1/2}\mathbb B_3 .
\]
\(H_N^{-1}\) 仅正硬谱，Γ/K 二次谱给 B（上稿）。定义 \(K_\Theta=A\mathbb B_3\ominus E_\Theta=\{c:c+E_\Theta\subseteq A\mathbb B_3\}\)。若 \(A>2\Theta\sqrt{\lambda_{\max}B}\)（使 0 是其内点），原真实局部 Gibbs 形貌在强 \(L^2\) 以 \(1/(\epsilon_N N^2)\) 满足 LDP，速率是**原确定性** \(\mathcal G-\min\mathcal G\)，但可行域严格换成 \(\mathcal C_j(x)\in K_\Theta\) a.e.、所有颜色（其余率∞）。这是一个系数非模糊的“同能量、换约束”结论。临界厚度等号、全局 Gibbs 热相、实材料和共极小权重不在证明内。

安全域下界与非锐必要蚀缩已经建立。本稿只补**锐必要方向**，使用真实无截断二次的独立盒比较+精确 log 矩+多层正密度点树。若先给热噪声的单中心并集下界，最多得到约一半几何系数，不够本结论。以下所有高 Gaussian 都是实际硬平层参考，不改原高纤维 Gibbs。

## 1. 以精确局部矩系数支配带缓冲的独立盒

取 \(b=N^\beta+O(1)\)，固定 \(0<\beta<1\)；以间隙 \(b^\gamma\) 排边长 b 的盒，\(2/q<\gamma<1\)。可丢弃的间隙比例趋0。取 \(0<\delta<1\)，\(\mu=b^{-2(1-\delta)}\)。Z 是独立盒的三向量 Gaussian，协方差 \(\epsilon_N (H_{D_b}+\mu I)^{-1}\)，其中 \(H_{D_b}\) 是周期真平层 Hessian 在盒的 Dirichlet 主子块，不替换成各向同性梯度。盒间真二次 offdiag 的绝对行和 \(O(b^{-q\gamma})=o(\mu)\)：三次平层前 Hessian 键尾每条 \(O(|R|^{-q-2})\)，二维超距行和为 \(O(r^{-q})\)。故在支持于盒联合的 z 上，\(z^THz\le\sum_b z_b^T(H_{D_b}+\mu I)z_b\)；μ 吸收交叉项，无固定乘常数。对先前高谱 \(P_H\) 用逆二次变分以 \(P_H z\) 测，因为 \(P_H\) 与 H 交换，真实高 Gaussian 可分成
\[
                       Y=P_H Z+R ,
\]
R 独立于所有盒场、同样高谱，协方差不超过原版。盒内从现在看 Z 本身，不能假定 \(P_H Z\) 仍独立。

## 2. 盒内对角和距离度量的精确量级

以下先省去 \(\epsilon_N\)。记无限格同一平层 Hessian H∞，用其 massive Green \(G_\mu=(H_\infty+\mu I)^{-1}\)。任何固定内盒比例的两点 x,y，选方向 v，令 \(\sigma_v^2=v^TBv>0\)。若 x,y 是**同一原三色**，\(e^{\pm iK\cdot(x-y)}=1\)。有
\[
 \operatorname{Var}(v Z_x)/\epsilon_N\le
   \sigma_v^2(1-\delta)\log b+O(1),\qquad
 \operatorname{Var}(v(Z_x-Z_y))/\epsilon_N\ge
   2\sigma_v^2\log\min(|x-y|,b^{1-\delta})-O(1).                    \tag{1}
\]
常数可依固定内盒比例、b 足够大；对内盒的任意同色点对一致。证明各步：
* 无限 massive Green 在临界袋用 \(H_2(k)\) 正二次替换；真符号余 \(O(|k|^{2+\eta})\) 的 \(\eta>0\) 由真实 q>2 允许稍高于二阶的 Hessian 键矩。逆差以 \(O(r^{2+\eta}/(r^2+\mu)^2)\) 可积统一控制。对角其 log 系数就是 \(\sigma_v^2\)。距离度量把 \((1-\cos(k\cdot(x-y)))\) 放进分子；同色让两个 K 移位后有同一因子。取径向 r≥max(\(\sqrt\mu,1/|x-y|\))，质量误积分 O(1)，角振荡项对光滑正定二次型的逆角权 \(\lesssim (r|x-y|)^{-1/2}\)（把角上的驻相小邻域与余处分部，常数转角一致），径向积分 O(1)。余频变差非负可舍；这给 (1) 所需低界。无需用无限图的无质量 Green（在二维发散）。
* 周期 H 的盒内块与 H∞ Dirichlet 主块之差 op \(O(N^{-q})\)，因为只差距离 \(O(N)\) 的周期图像行尾。故块协方差上界由无限 \(G_{\mu/2}\) 子块（主子块逆≤全逆限制），常数质量因子只变 O(1)。
* 距离低界用逆二次变分，以 \(g=G_{2\mu}v(\delta_x-\delta_y)\) 乘一个内盒为1、外为0、梯度 O(1/b) 的切函数 \(\chi\)。\(\|g\|_2^2=O(\mu^{-1})\) 由二维二次谱积分。真格点 IMS 交换误绝对值 \(\le C b^{-2}\|g\|_2^2=o(1)\)（对称 Hessian 元乘 \((\chi_x-\chi_y)^2\)，二阶绝对矩可和），周期图像误也 o(1)。因为 \((H_\infty+2\mu)g\) 是所测源，块能量≤该 massive Green 自配对+o(1)，配对本身不变，得所需下界。此法不把含负键系数的 Hessian 误当随机游走。

## 3. 任意正密度同色集内的盒最大值下界

固定一个盒中任意 S：内盒同色点，\(|S|\ge c b^2\)，c>0 固定。任给小 \(\eta>0\)，取深度 \(\ell-1\) 的树（\(\ell\) 大固定，\(\delta<1/\ell\)）。以边长 \(r_j\asymp b^{1-j/\ell}\) 逐层划子盒；正密度父盒中至少常数倍 \((r_{j-1}/r_j)^2\) 子盒仍保有正密度（每层密度常数可减半，层数固定）。用子盒索引平面模3分组，保留一组至少1/9 数量，从而不同子盒间距至少 \(c_1 r_j\)。最终每叶选 S 中一个点。对任两叶若在第 j 层首次分开，其距离下界 c₁r_j；由 (1)，它们归一后的平方增量至少 \(2(1-\eta)\sigma_v^2(\ell-j)\log b/\ell\)（b 大，吸收 O(1)，\(1-j/\ell\le1-\delta\)）。这正支配每步增量方差 \((1-\eta)\sigma_v^2\log b/\ell\)、深度 \(\ell-1\) 的独立枝树随机和。Sudakov–Fernique 用增量比较；该树最大值的期望至少逐层贪取最大的期望和，每层有 \(c b^{2/\ell}\) 个独立 Gaussian，故 ≥
\(2(1-o(1))(1-1/\ell)\sqrt{1-\eta}\,\sigma_v\log b\)。
再以 \(\sup\operatorname{Var}(vZ_x/\sqrt\epsilon)\le C\log b\) 用 Gaussian 最大值浓缩下尾。对任预定 γ>0，先使 \(\ell\) 大、η 小并选择 δ 后，大 b 得均匀
\[
  \mathbb P\big(\max_{S} v\cdot Z_x/\sqrt\epsilon
                     <(2-\gamma)\sigma_v\log b\big)\le b^{-c_\gamma}.
\]
这只需正密度 S，无需它是规则网格或与其余实变量独立；S 依独立 R 选择时可条件应用。注意有限层的分支是比较工具，未断言原 Hessian 是逐层独立 Gaussian。

## 4. 由盒极值强制精确 \(E_\Theta\) 支撑函数

若宏观某色在正测度区域有 \(v\cdot\mathcal C_j>A-2\Theta\sigma_v+\zeta\)（\(\zeta>0\)），有限能强 \(L^2\) 抽取给真实中心 x* 的同色近壁站点至少 cN²。选 β<1 足够靠1，再小 γ，使 \((2-\gamma)\beta\Theta\sigma_v>2\Theta\sigma_v-\zeta/2\)。用前稿的两路高 Gaussian 尾：R 的欧氏范数小使其物理缩放在绝大多数站点绝对小；\(P_LZ\) 站点 sup 异常超指数，因为 \(\|P_LZ\|\) 的最大方差 \(O(\epsilon b^2)\)、点值放大仅 \(O(\sqrt{T_N}/N)\)， \(N^2/(T_N b^2)\to\infty\)。对 R 条件后，至少 c′\(N^2/b^2\) 盒有正密度的同色站点同时近壁且 R 下移不足 \(\zeta/8\)；先丢边缘比例小的窄盒边，并行视作各盒 S。除低投影另计的异常外，要满足真实 cap，每个这类盒的 Z 最大必须低于 \((2-\gamma)\sigma_v\log b\)（物理单位乘 \(N\sqrt\epsilon\)）。由盒间独立，概率至多 \(\exp[-c (N/b)^2\log b]\)，对 \(s_N\asymp(\log N)^2\) 超指数。这里没有把其余场的稀疏点值默认为小，也不条件化掉改变 Z 独立性的低谱异常；低投影用并集异常单独加。

再用前稿保留一半熵的真实高纤维上界，原 cap 概率超指数仍强制真正 Gibbs。有限能中心 compactness 与宽/窄抽取指数等价按前稿，加所有方向支撑函数 \(2\Theta\sigma_v\) 即必要 \(K_\Theta\)。充分下界由上篇的真实 Gaussian 并集安全余量；当 0 是 K 内点时，对任可行有限能场取向 0 的轻缩幅并 Fejér 卷积进入严格安全盆且 \(\mathcal G\) 收敛。这让相对参考 \(V_N\) 的上下界同一个受蚀缩 Γ 极小值，归一后得完整 LDP。此常数2来自二维极值多层结构，不是直接比较一个盒探针的方差。

复验：python -B check_sharp_ginzburg_erosion.py；核层数/增量常数、盒 cross-mass 的几何指数与 Gaussian 盒极值的比较缩放。程序不以随机模拟替代 Gaussian 比较或原 Gibbs 归一。
