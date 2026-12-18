# 原无截断 Mie 的 Ginzburg 双尺度：真局部非线性 Gibbs 保留可算的热质量

固定 \(p>q>2\) 的二维三角水平投影、三维位移、原无截断 Mie 相互作用；严格非退化谐波稳定窗，\(\tau\) 靠近下角点 \(\tau_z\)，N×N 超胞且 \(3\mid N\)。进一步假设机械应变放松比 \(0\le\lambda\le1\)。之前条件硬 Gaussian 与显式约化模型并不是这一结论；此稿逐项比较**完全原势**在明示的随 N 及温度移动的**局部相对开盆**里，未证明固定大盆、不限构型热力学、最优 Ginzburg 温标、相变或真实材料。先固定 p,q，再作 N→∞ 与 \(\epsilon=k_BT\downarrow0\) 的联合极限。

单位每粒子色幅 \(h\in\mathbb R^2\) 取真实零色 Fourier 两实坐标除以 N，软四次每粒子系数 \(\beta=81B/2>0\)、软二次系数 \(c\Delta\), \(\Delta=\tau-\tau_z\)。物理纵声二次模量 \(\alpha>0\)、面外 K 曲率 \(C>0\)，三次散度系数 \(g=9A'/2\)，\(\lambda=g^2/(2\alpha\beta)\)。用
\[
\Theta_N=\sqrt\epsilon\,N\log N\to\Theta\in[0,\infty),\quad
r_T=(\epsilon/(\beta N^2))^{1/4},\quad h=r_T X,\quad
\Delta=\eta \sqrt{\epsilon\beta}/(cN)
\]
（η 固定）。在 §1 盆内真原子 Gibbs，X 的边际在总变差趋
\[
  p(X)\propto \exp\!\left[-|X|^4-
           \{\eta+4(2-\lambda)s_\Theta^2\}|X|^2\right],
 \qquad s_\Theta^2=
 \frac{2\pi\sqrt\beta}{|\mathrm{BZ}|\,C}\Theta .
\]
这包括 \(\lambda=1\)，并且 \(\Theta=0\) 时退回纯 quartic；不是把较低温条件的 #118 强行外推。局部归一后的**硬竖直场**与 X 也向其 N 自己的平层 Gaussian / 上式产品作变维总变差；水平场不作独立断言（其给定竖场的 Gaussian 均值有真实应变反应）。热质量符号 \(\lambda\le1\) 在此真模型范围内为非负；**不**由此把条件 Gaussian 的 λ=2 称原势热界。

## 1. 明示的相对开局部盆与 Fourier 坐标

去三平移，写水平实位移 u、竖直实位移 z。选 \(\ell=\log N,\ n=N^2,\ L_\beta=\min(q-2,1)>0,\ \rho_N=\ell^{-b},\ b\ge\max(4,2/L_\beta)\)。柔性部分为 **两个物理** K,K′ 口袋半径 \(\rho_N\)：若 \(w=h+v\) 是以真实坐标规范的两实包络（v 均值0），则
\[
z_{\rm opt}(x)=\sqrt2\,\Re((w_1(x)-i w_2(x))e^{iK\cdot x}),\qquad
z=z_{\rm opt}+z_{\rm reg}.
\]
低口袋隐含至多 \(\rho_N\) 的带宽；常色场每粒子平均 \(z_\mathrm{opt}^2=|h|^2\)。用常规计数 ℓ⁴ 范数。盆（可用严格不等号；边界零体积）由下列独立范数界组成：
\[
\begin{gathered}
 |X|\le\ell^{1/100},\quad
 \|v\|_4\le C_0 n^{1/4}\sqrt{\epsilon\ell},\quad
 \|\nabla_\Lambda z_{\rm reg}\|_4
       \le n^{1/4}\sqrt{\epsilon\ell}\,\ell^{-1/8},\\
 \|z\|_\infty,\|u\|_\infty\le A/N,\qquad
 \|\nabla_\Lambda u\|_4\le C_1 n^{1/4}\sqrt\epsilon .
\end{gathered}
\]
常数 \(C_0,C_1,A\) 可由 p,q 与 \(\Theta_N\) 有界上限选大；对每个 N 和 ε>0 含完整相对开邻域，不是单侧或直接限制能量误差。实际 \(\Theta_N\) 可以趋0，此时必须用 \(r_T\) 而不是用 \(\sqrt{\epsilon\ell}\) 估计色**常**幅；后者至多 \(O(r_T)\)。用 \(K_N=\ell^{1/100}\) 记于是 \(\|w\|_4=O(n^{1/4}r_TK_N)\)。

所有参考 Gaussian 取在 \(\tau_z\) 平层；水平 H∥ 在非零波有 \(\lambda_\parallel(k)\gtrsim |k|^2\)，竖直硬符号在 Γ,K,K′ 各 \(\asymp\) 到锚离差的二次，余处固定正。由格层求和，每点原位移方差 \(\le C\epsilon\ell\)。**竖直余块只用键差**：Γ 的声学原位移本也有 log，但最近键差抵消该奇性，K 口袋外到 Γ 的剩余贡献入 \(\log(1/\rho_N)=O(\log\ell)\)，所以每点最近键差方差 \(O(\epsilon\log\ell)\)，对应上式 L⁴ 切 w.h.p.。水平键差 covariance op norm \(O(\epsilon)\)，边际的四次空间均值由 Parseval/Wick 集中；故水平梯度切 w.h.p.。光学 v 的四次范数同理，详 §4。原位移 sup 的 Gaussian 并合尾只需 \(A\) 固定够大（\(\epsilon\ell\le\mathrm{const}/(N^2\ell)\)）。这些是参考分布估计而非偷换真实局部 Gibbs；真实匹配由下一节证明。

## 2. 原势逐键 Taylor：混合三次做精确条件积分，不扔掉 O(1) 的涨落

对 \(R=v\in\Lambda\setminus0\) 写 \(\Delta_R=(f(x+R)-f(x))\)。水平三次只含三个水平键差，记 \(\Gamma_3(u)\)。镜面对称使唯一别的三次项是 \(\langle \ell_N(z),u\rangle\)，其逐键式
\[
\frac12 \sum_{x,R} C_R\,(\widehat R\cdot\Delta_Ru)(\Delta_R z)^2,\quad
 C_R=\frac{\varphi''(a_z|R|)}{2a_z|R|}
             -\frac{\varphi'(a_z|R|)}{2a_z^2|R|^2}
 =O(|R|^{-q-3}).
\]
水平 H∥ 的平方根逆作用键差的 op norm ≤C |R|（Fourier）。差分沿格路径在任意 ℓ⁴ 范数≤C|R|最近键差；\(\sum|R|^3|C_R|<\infty\)。剔除 \(\Delta_R z_{\rm reg}\) 的源误差在 \(H_\parallel^{-1/2}\) 范数 \(\le C\|z_{\rm reg}\|_{\nabla,4}(\|w\|_4+\|z_{\rm reg}\|_{\nabla,4})\)，依盆界为 \(O(\sqrt\epsilon K_N\ell^{-1/8})\)。这里也包含 Γ 垂声（靠键差界而不是振幅界）。

对光学项，先将 \(\Delta_R z_{\rm opt}\) 中包络平移换同点：在 ℓ⁴ 误 \(\le C\rho_N|R|\|w\|_4\)。可从光滑 Fourier 截帽核的均匀 ℓ¹ 及其导核的 ℓ¹ 尺度 \(\rho_N\) 得（连续快速衰减核周期化并按格采样，\(N\rho_N\to\infty\)）；远键求和仍需至多 \(\sum |R|^2|C_R|<\infty\)。令 \(d_R=e^{iK\cdot R}-1\)，同点光学差平方的 Γ 项恰 \(|d_R|^2|w|^2\)，其它两项在 ±2K 同余 K,K′。Γ 项的水平差符号从 \(e^{ikR}-1\) 换 \(ik\cdot R\)，在 \(H_\parallel^{-1/2}\) 下误 \(\le C\rho_N|R|^2\)；根号逆已吸收一次 |k|，没有 Γ 除零，k=0 散度正好零。C3 和壳二阶矩给其常数 \(g=\frac14\sum |R|C_R|d_R|^2\)，代入临界即 \(9A'/2\)。同谷的 ±2K 项在其中心系数正好0：\(\sum C_R\widehat R d_R^2(e^{-2iK\cdot R}-1)=0\)，因为每个 |R|/色移的 120° 轨道矢量和零；近移只有 \(O(\rho_N\sum |C_R||R|)\) 且水平这里硬。故令 \(\ell_0(z)\cdot u=g\sum |w|^2\operatorname{div}_{\rm low}u\)（散度是 Γ 小波的准确 \(ik\cdot u(k)\)），则统一
\[
 \|H_\parallel^{-1/2}(\ell_N-\ell_0)\|
   =O(\sqrt\epsilon[\rho_N K_N^2+K_N\ell^{-1/8}]),\qquad
 \|H_\parallel^{-1/2}\ell_N\|=O(\sqrt\epsilon K_N^2).
\]
这给完整水平 Gaussian 平方完成差 \(o(1)\)（除 ε 后）；此三次主项本身不必小。

四次逐键只需保纯竖直光学部分：带至少一项 z_reg 的误差除 ε 为 \(O(K_N^3\ell^{-1/8})\)，含水平键差的因 \( \sqrt\epsilon/r_T=O(\ell^{-1/2})\) 更小（镜面对称也省奇数垂位项）。色快相位的 ±2K、±4K 不在零，包络带度≤4ρ_N，所以体平均只留两正两负项，给原势**同一** \(\beta\sum |w|^4\)。键换同点误 \(O(\rho_N K_N^4)\)。五次以上统一用 sup≤A/N 乘纯四范数能 \(\le C K_N^4/N\)（除 ε），即使 Θ=0 也没有裸 \(1/\epsilon\) 恶化。真实二次的 \(\Delta\) 微扰在光学上给 \(c\Delta\sum|w|^2\)（余 \(O(\rho_N\,|\Delta|\|w\|_2^2)+O(\Delta^2\|w\|_2^2)\)），在竖余或水平块用各最近键差，除 ε 为 o(1)；二次项 Fourier 对角故切开的垂两块不互串。用 a≃a_z 替换各高阶系数的真误同样小，所有小量一致到盆上，不是只给一个 Gaussian 平均展开。

## 3. 水平纯三次的归一也严格，不用「期待小」偷过 Gibbs 尾

完成真实混合项平方，将水平 Gaussian 均值移到 \(m(z)=-H_\parallel^{-1}\ell_N(z)\)。由上式和逆迹现场界，
\[
 \|\nabla_\Lambda m\|_4\le \|\nabla_\Lambda m\|_2=O(\sqrt\epsilon K_N^2),\quad
 \|m\|_\infty=O(\sqrt{\epsilon\ell}\,K_N^2)=o(N^{-1}),
\quad
 \|H_\parallel^{1/2}m/\sqrt\epsilon\|=O(K_N^2).
\]
故水平两范数切对这个移位后的 Gaussian 仍**一致**高概率。以零均值 whitened Gaussian 坐标 \(u=\sqrt\epsilon H_\parallel^{-1/2}Y\)，在上述水平盆（凸且对称）中 \(\Gamma_3/\epsilon\) 的 Lipschitz 常数 \(O(\sqrt{n\epsilon})\)：导出一条键差，用 H 根号逆键差上述界和 \(\|\nabla_\Lambda u\|_4^2\le C \sqrt n\epsilon\) 即得。取任一等 Lipschitz 延伸后作奇对称化，延伸的 Gaussian 均值仍零，指数矩由 Gaussian concentration 给 \(E e^{\pm f}\le e^{O(n\epsilon)}=1+o(1)\)；移位的 Y 只改它 \(O(\sqrt{n\epsilon}K_N^2)=o(1)\)，高概率盆外的指数质量用 Cauchy–Schwarz 控。如此纯水平三次在**条件配分**中给一体 \(1+o(1)\)，而不是说每条构型的三次能绝对小。水平高次已由 §2 控制。

在余下竖场模型，对 f=|w|² 的 Fourier 加权
\(k^T H_\parallel(k)^{-1}k=1/\alpha+O(\rho_N^{L_\beta})\)（支持 \(|k|\le 2\rho_N\)，除 k=0）。利用 \(\rho_N^{L_\beta}K_N^4=o(1)\)，平方完成主项严格是
\[
-\frac{g^2}{2\alpha}\sum_x (|w_x|^2-\overline{|w|^2})^2.
\]
因此真实条件能量在 ε 尺度整体与 #120 约化 Gibbs 的**精确四次表达**比 \(e^{o(1)}\)；硬竖直原真实平层 Gaussian 还保留，而不是把色以外的声学误删。体平均修正 \(\bar f\) 为固定水平投影所必须。

## 4. 竖直真实 Gibbs 正规化

竖直 Gaussian 光学包的每个实分量方差 \(\sigma_N^2\sim(2\pi\epsilon/(|\mathrm{BZ}|C))\log N\)（半径 \(\rho_N\) 只少 \(O(\log\log N)\)）。圆复 Fourier 无同谷自共轭，相应真实实分量同方差；若 K 小口袋两方向有三阶偏差，相关矩阵仍由平方可和谱统一界。Parseval 得归一两点相关的均方空间平均 \(O(\ell^{-2})\)，有限 Wick 收敛每个定 X 的空间二、四次矩；故 \(\sigma_N^2/r_T^2\to s_\Theta^2\)。在标准竖 Gaussian 下所有垂范数切几率→1（可对紧 X 一致），δ 质量和纯 quartic 经平均给 #120 的同一指数。对 λ≤1，总有效四次至少 \(\beta n(\overline{|w|^2})^2\)；因 \(\bar v=0\)，加任意固定 η 的导比可由 \(C_\eta e^{-|X|^4/2}\) 支配。参照修正 \(e^{o(1)}\) 统一在盆内，故 Lebesgue×变维竖 Gaussian 下归一密度 L¹ 收敛，证明首页的真实微观 Gibbs 结论。这里没有用仅凭固定胞的 Laplace 延拓，且不排除在盆外有其它实际构型。

## 复跑

python -B check_microscopic_ginzburg.py

独立检查异快色 Fourier 二/四次真实共振平均、同谷混合源 C3 消去、对谷的一阶迹顶角、以及尺度选择。程序不是原模型概率的模拟拟合；完整证明由前稿确切谐波谱、逐键增长界、上述 Fourier/凸盆积分和可积 Wicks 构成。冷审重点应查「Γ 垂声必须用键差」「移位水平三次的奇 Lipschitz 延伸」「固定投影的均值修正」「Θ=0 仍用 r_T」。
