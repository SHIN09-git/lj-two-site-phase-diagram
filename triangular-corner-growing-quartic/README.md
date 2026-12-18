# 不靠先固定 N：真非线性角点 Gibbs 的可控联合大胞低温窗

固定一组 \(p>q>2\) 且 \(\tau_z<\tau_L\) 的无截断三角 Mie，水平投影仍固定，N×N 且 \(3\mid N\)；去三个翻译。以前真有限胞正四次软模公式现在在一个**充分条件**下对 N→∞ 同时 \(\epsilon=k_BT\downarrow0\) 成立：
\[
\epsilon^{1/4}N^{3/2}\log N\longrightarrow0
\quad\text{（等价于 }\epsilon N^6(\log N)^4\longrightarrow0\text{）}.
\]
本稿只选择一个倾向平层的**随胞缩小局部盆**，并未证明固定统一半径的热限制、最优温标，或实体薄膜的相变。温标可以比实际临界波动所需更苛刻。以先前 \(b_N=\beta/N^2>0,c>0\) 和 \(\Delta=\eta\sqrt{\epsilon b_N}/c\)（η固定），让两软正交坐标 \(\zeta\) 及硬位移 y 满足 \(\|h\|_\infty\le b/N^2\) 与 \(\|y\|_\infty\le N^{-5/2}/\log N\)，这里物理三色高度 \(h=\sqrt3\,\zeta/N\)，b 是足够小的固定正数。盆包含完整相对开邻域，不是单侧约束。

和上一稿相同，\(X=(b_N/\epsilon)^{1/4}\zeta\) 的分布在总变差上趋 \(e^{-|X|^4-\eta|X|^2}/J(\eta)\)；并且在随维模型上
\[
(X,H_N^{1/2}y/\sqrt\epsilon)
\quad\text{与}\quad
\frac{e^{-|X|^4-\eta|X|^2}}{J(\eta)}\otimes
     \mathcal N(0,I_{3N^2-5})
\]
的总变差趋零（这里不是声称变维向量可直接弱收敛成同一个欧氏测度）。局部配分归一项也与前稿固定胞的 \(e^{-E_{\rm flat}/\epsilon}(2\pi\epsilon)^{(3N^2-5)/2}(\epsilon/b_N)^{1/2}J(\eta)/\sqrt{\det H_N}\) 的比趋1；未声称固定胞的六方角次阶也联合统一。

## 1. 真谱提供 trace，而不采用最小本征值乘维数的坏界

在下端所有非零平移软点是 Γ 的三声支与 K,K′ 的面外软支，三处刚度有各自严格统一的二阶正开口。移掉平移和精确 K 双色软方向后，平层硬块正且
\[
\lambda_{\min}(H_N)\ge c_1N^{-2},\qquad
\operatorname{tr}H_N^{-1}\le c_2 N^2\log N.
\]
理由是按倒格格层计数，对 Γ,K,K′ 邻域各做二维 \(\sum_{k\ne0}|k|^{-2}\)，其余符号有正隙。平层平移对称（保留 Fourier 投影与去掉的有限 K 模），因此每一现场笛卡尔对角量 \((H_N^{-1})_{xx}\le C\log N\)。对与之二次型可比的其它硬 Hessian 也同上界。

## 2. 条件硬积分点态匹配且对软尾一体控制

在任意纯三色 h，硬力严格为0（前稿转色和水平 C3 轨道）。由于逐键 Taylor 权绝对可和且差分的 ℓ² 算子范数≤2，所有 N 一致
\[
\|H_N(h,\Delta)-H_N\|\le C(\|h\|_\infty+|\Delta|),\qquad
|E(\zeta,y)-E(\zeta,0)-\tfrac12 y^TH_N(h,\Delta)y|
    \le C\|y\|_\infty\|y\|_2^2.
\]
盆内可用 \(H_-=H_N(h,\Delta)-2C\rho_y I\) 和 \(H_+=H_N(h,\Delta)+2C\rho_y I\) 夹真实硬能，\(\rho_y=N^{-5/2}/\log N\)。取 b 小、利用 \(|\Delta|N²=o(1)\)，各矩阵与 H_N 严格可比。Gaussian 超出 y 盆的概率统一至多 \(6N^2\exp[-c\rho_y^2/(\epsilon\log N)]\to0\)，因为各现场方差≤C ε log N。

定义 \(u_N=\epsilon^{1/4}N^{3/2}\log N\)。对固定 X，\(\|h\|_\infty\le C\epsilon^{1/4}N^{-1/2}|X|\)。用行列式对数的迹范数界，
\[
|\log\det H_\pm-\log\det H_N|
 \le C\operatorname{tr}(H_N^{-1})(\|h\|_\infty+|\Delta|+\rho_y)
 \le C u_N|X|+o(1).
\]
矩阵扰动归一的迹范数本身也小（在 X 紧集），从 Gaussian 二次夹和行列式比较便给硬条件密度 L¹ 匹配。特别 \(\rho_y N^2\log N=N^{-1/2}\)，不是用维数乘谱条件数得到的过苛温标。对所有盆内 X，上配分边界至多 \(C e^{C u_N|X|}\) 乘平层硬行列式。三色原势按 ε 尺度仍趋 \(|X|^4+\eta |X|^2\)，盆内下界 \(c|X|^4-C|X|^2\) uniform；软盆按该 X 归一的半径 \(\propto (\epsilon N^6)^{-1/4}\to\infty\)。因此可全域支配软尾，给联合变维总变差与配分比。未把更大的热尺度、尖锐的 Ginzburg 区域或自由能钉扎外推。

## 复跑

python -B check_growing_quartic.py

六组周期软点 trace 的尺度、局部化温标与行列式比较的独立格层检查。真正模型谱下界依赖已经核验的三角 Γ/K 二阶符号；Gibbs 联合极限来自以上正二次夹和局部势估计，不靠这组数值外推。
