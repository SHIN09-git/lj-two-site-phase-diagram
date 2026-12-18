# 严格稳定侧的天然局部盆：原 Mie Ginzburg 律不需要额外的人为 L⁴ 切

沿用已经核验的真实无截断三角 Mie、水平投影固定、\(3\mid N\)、非退化稳定下端和低温联合尺度
\(\sqrt\epsilon N\log N\to\Theta<\infty,\ \Delta=\eta\sqrt{\epsilon\beta}/(cN)\)。
这里加严格 \(0\le\lambda<1\)；不覆盖临界等号的较大盆，也不把任何盆论证当不限构型热力学。此前原势定理用了光学/普通竖直/水平梯度的独立 L⁴ 切。本稿显示在严格侧，只用
\[
\mathcal B_N(A)=\{ \|\mathbf u\|_\infty\le A/N\}
\]
（去平移；A 是与 Θ 上界和 p,q 相关的一个足够大常数），真 Gibbs 中有概率 \(1-o(1)\) 落在以前精细盆内。故在这自然 sup 盆同样有色幅/硬竖直变维 TV 与质量 \(\eta+4(2-\lambda)s_\Theta^2\)，不只是给上界。它与 λ>1 时**稍慢收缩** sup 盆的真实长波逃逸是不同定理，不声称有 λ 的热相界。截断 \(\mathcal B_N\) 仍随 N 变小，不能略去径阶 A/N。

## 1. 粗盆里原势的统一相对上界

为了对整个 sup 盆作确定性估计，本节用**光滑**光学双口袋分割（核心等1、外面等0、与前稿同阶 \(\rho_N=(\log N)^{-b}\)）。其离散核绝对和 uniform，所以 \(\|z_{\rm reg}\|_\infty,\|z_{\rm opt}\|_\infty=O(A/N)\) 硬界。它与前稿用于最终收敛的 sharp Fourier 分割无须同一；求参考 Gaussian 下两部分**不**要求独立。完整场 z 的 Gaussian 协方差仍原样。记
\[
P_o=\|w\|_4^4/\epsilon,\quad
P_r=\|\nabla z_{\rm reg}\|_4^4/\epsilon,\quad
K_r=\|\nabla z_{\rm reg}\|_2^2 .
\]
在尚未给任何 L⁴ 切的 sup 盆，原势的 mixed-cubic 逐键估计正好给
\[
\|H_\parallel^{-1/2}(\ell-\ell_0)\|
 \le C(\rho_N\|w\|_4^2+\|w\|_4\|\nabla z_{\rm reg}\|_4+\|\nabla z_{\rm reg}\|_4^2).
\]
把 Young 常数选得比固定 \(1-\lambda\) 小，并用低 k 散度算子界 \(\|H_\parallel^{-1/2}\ell_0\|^2\le(1+o(1))\,2\beta\lambda\|w\|_4^4\)：全水平平方完成只夺去 \( \lambda\) 的主比例，余项消耗任意小固定比例光学 quartic，代价 C P_r。逐键同色角光学四次仍给 \(\beta\|w\|_4^4\)；纯竖四次余、混水平四次与高次由相同 Young（和 sup O(1/N)）控制。Δ 竖温标二次只给 \(C|\Delta|(\|w\|_2^2+K_r)\)，前者吸收进保留下来的 \(\gamma\|w\|_4^4\) 和 \(O(n\Delta^2)\)（在 ε 单位 O(1)）。因此接下来若能上界纯水平 cubic 的条件配分，竖边际相对平层硬竖 Gaussian×dX 的未归一密度有 uniform
\[
  C\,e^{-c|X|^4}\,{\bf 1}_{R_r\le C_A/\sqrt N}
   \exp(C P_r+C|\Delta|K_r/\epsilon),\qquad R_r=\|\nabla z_{\rm reg}\|_4.
\]
这里 \(P_o\ge |X|^4/\beta\) 用空间均值 h；所有常数可依 λ 固定 slack，不宣称 λ↑1 uniform。

## 2. 水平 cubic 的 dyadic 积分：不以最大梯度当典型

完全平方后 \(u=u^0+m(z)\)，\(u^0\) 是平层同硬 Gaussian。写 \(M=\|\nabla m\|_2\)，在任意竖配置之 sup 切，\(M^2/\epsilon\le C(P_o+P_r)\)，亦有 \(M\le C/N\)（直接以物理 z sup 控 \(\|\ell\|_{H^{-1}}\)）。在真实 u sup 切内，\(R=\|\nabla u^0\|_4\le C_A/\sqrt N\)。移位引起的纯水平三次误差（除 ε）以
\(C[M R^2+M^2\|\nabla u^0\|_\infty+M^3]/\epsilon\)
控制；后两项只占 \(o(P_o+P_r)\)，首项可用任意小 \(\kappa(P_o+P_r)\) 加 \(C_\kappa R^4/\epsilon\)。水平 quartic、Δ 二次与混合高项同样只再给小 \(\kappa P_o\)、C P_r 及 \(C R^4/\epsilon+C|\Delta|\|\nabla u^0\|_2^2/\epsilon\)；\(\|\nabla m\|_4^4/\epsilon=o(P_o+P_r)\)。因此没有需要统一 m 的 sup 概率为1的假设。

\(R\) 的 Gaussian Lipschitz \(\le C\sqrt\epsilon\)，均值 \(O(n^{1/4}\sqrt\epsilon)\)。在 \(R\le2r\) 的对称凸集，\(\Gamma_3(u^0)/\epsilon\) 的 whitened Lipschitz \(\le C r^2/\sqrt\epsilon\)，延伸为奇，指数矩可用。对 dyadic \(R\in[r,2r]\) 且 \(r\ge2E R\)，Cauchy–Schwarz 将其纯三次指数期望压在
\(\exp(Cr^4/\epsilon-cr^2/\epsilon)\)（常数可含任一固定阶矩）。sup 切容许的 \(r^2=O(1/N)\) 使此和真小。典型底层 \(r_0=C_0 n^{1/4}\sqrt\epsilon\)，指数矩趋1因为 \(r_0^4/\epsilon=O(n\epsilon)=o(1)\)。水平附带 quartic 同带转移；其 Δ 二次用 covariance op \(O(\epsilon)\) 和 trace \(O(n\epsilon)\)，指数矩对任固定系数趋1（\(n|\Delta|\to0\)）。Hölder 汇总给水平积分 ≤固定倍；而若竖构型已在以前的精细切内，右侧有既有的真归一 \(1+o(1)\)，超出水平原精细梯度切贡献按同样 dyadic 尾趋0。这就证明 §1 的竖统一上界并保留精细盆的真实下界。

## 3. 硬竖尾的指数一致可积，和真正盆概率

在硬竖参考 Gaussian，\(R_r\) 的 Lipschitz \(\le C\sqrt\epsilon/\rho_N\)（移掉 K 小口袋，Γ 的键差抵消 Γ 的方差峰），均值 \(O(n^{1/4}\sqrt{\epsilon\log\log N})\)。以 \(r_0\) 取此上界的大固定倍，\(r_0^4/\epsilon=O(n\epsilon(\log\log N)^2)\to0\)。在 \([r,2r]\) 的外层尾，负指数 \(cr^2\rho_N^2/\epsilon\) 压过 \(Cr^4/\epsilon\)，因为 sup 切 \(r^2=O(1/N)\ll\rho_N^2\)；起始尾指数也趋∞（\(N\rho_N^2\log\log N\to\infty\)）。因此带上 \(R_r\le C_A/\sqrt N\) 后，\(e^{C P_r}\) 任固定幂的期望至多 \(1+o(1)\)。\(K_r\) 的 Gaussian covariance trace \(\lesssim n\epsilon\log\log N\)、op \(\lesssim \epsilon \rho_N^{-2}\)；故 \(|\Delta|K_r/\epsilon\) 的任固定指数矩也趋1（\(|\Delta|n\log\log N=o(1)\)，\(|\Delta|\rho_N^{-2}=o(1)\)）。这些结论不用光学与普通竖块独立。连同 §1 的 \(e^{-c|X|^4}\)，可用 Holder 将任何参考 Gaussian×软幅下 o(1) 的坏事件压灭。

以前精细盆所用 sharp 光学 L⁴、普通竖差 L⁴ 与场 sup 切，都是该参考 Gaussian 下高概率（有软 h 仍在紧 X；尾用上式），不需用于本节的 smooth 分割来定义同一事件。水平梯度切按 §2 的尾控制。在自然 sup 盆中，失去精细盆的**总归一质量**趋零，分母有前稿真实局部积分的严格正相对极限。于是上述原势真 TV 与热质量在自然盆保持。没有声称较大于 A/N 的任意盆仍如此、或者 λ=1 的剩余非谐坏事件可忽略。

## 复跑

python -B check_natural_basin.py

独立验证五组慢截帽/极硬高斯尾的规模和四种 Young 拆分实例（共二十判断）。真实吸收依赖严格 \(1-\lambda\) 与前稿精确 mixed-cubic，而非对随机模拟取拟合极限。
