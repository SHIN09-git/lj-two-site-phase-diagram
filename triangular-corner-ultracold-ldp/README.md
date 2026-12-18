# 真微观超低温形貌：由约束连续能量给 Gibbs 大偏差，而不用忽略高维熵

固定上一稿原无截断三角 Mie 非退化窗与 \(3\mid N\)。每点真实三维 sup 盆 A/N，去平移，\(\tau=\tau_z+t/N^2\)；t 固定。设 \(\epsilon_N=k_BT_N\)，在
\[
 \epsilon_N N^4\longrightarrow0
\]
（特意只是充分超冷条件，不是 \(\sqrt\epsilon N\log N\to \Theta>0\) 的 Ginzburg 温标），原微观 Gibbs 经 Γ/角点抽取的 \(U,Z,W\) 在上一稿强 L² 空间有速度 \(s_N=1/(\epsilon_N N^2)\) 的大偏差法则，速率
\[
 I(U,Z,W)=\mathcal G(U,Z,W)-\min\mathcal G
\]
（超出实际三色 sup 约束为∞）。特别其质量远离全部确定性形貌最小点趋零。若有几个相同能量图案，本结果不分各概率；不将其误说成真实有限温度态或 Ginzburg 温标的完整相图。它可同时覆盖 λ≤1 与 λ>1；后一情形若 A 允许非匀低能，粗提取会向相应的**约束连续**最小点靠拢，而非只是说逃逸。

此前精细 Gibbs 治理的是临界软波，不自动给这一局部形貌原理。这里巧处是把共同硬 Gaussian 体积除掉；天真用整个高维 sup cube 体积估计会平白要求 \(\epsilon_N N^4\log N\to0\)，如下证明不需要多余 log。

## 1. 上界：只切一小比例硬二次作积分

令 E0 是同 τ 的平层能，\(H_N\) 为 τ_z 处扔去三平移与二实 K 零模的正硬 Hessian，\(E_{2,H}=\frac12y^T H_Ny\)。记参考硬 Gaussian 体积 \(V_N=(2\pi\epsilon_N)^{(3N^2-5)/2}/\sqrt{\det H_N}\)，将微观配分乘 \(e^{E_0/\epsilon_N}/V_N\)。上一 Γ 极限证明已给任意 A/N 盆的下界
\[
 E_N-E_0\ \ge c_0 E_{2,H}-C_A/N^2 .
\]
若 B 为抽取像中的闭集，记 \(m_N(B)=\inf_{B\ {\rm preimage}}N^2(E_N-E_0)\)。取固定 \(0<\theta<1\)，将指数分 \((1-\theta)\) 倍用能量 inf、θ 倍用上述 hard Gaussian。余下两软 Euclidean 体积在盆内有 O(A²) 上界，硬积分除 \(V_N\) 恰 \((\theta c_0)^{-(3N^2-5)/2}\)。所以以 \(s_N^{-1}\log\) 计的上界为
\[
 -(1-\theta)\liminf m_N(B)+\theta C_A
       +O_\theta(\epsilon_N N^4).
\]
靠 Γ 紧性与 liminf，\(\liminf m_N(B)\ge\inf_B\mathcal G\)（无有界能序列则原就是∞）；再令 θ↓0 给正确上界。没有把高维原 sup volume 全并进惩罚。

## 2. 下界：在光滑恢复的确定场上加完整硬 Gaussian

对任一开集中的有限能目标，以之前正的 Fejér卷积和小缩幅取**严格 cap 内部**的光滑周期恢复场 \(\xi_N\)，\(\mathcal G\) 精度可任意；旧离散映射已核 U,Z,W 的非线性项与 detuning。将硬向量换 Y~\(\mathcal N(0,\epsilon_N H_N^{-1})\)，另加去平移 K 两维半径 \(N^{-3}\) 欧氏小盘（软体积 log 只有 O(log N)）。真实 Y 的 sup \(O_{\mathbb P}(\sqrt{\epsilon_N}\log N)\)=o(1/N)，因现场 \(H_N^{-1}\) 对角 O(log N) 和 Gaussian union；欧氏范数亦趋0（trace \(\le C N^2\log N\)）。所以 cap 与开集条件有概率→1。

需验证把 hard Gaussian 体积乘进真实势而不是把噪声硬掐掉。对任该固定**平滑**恢复场，真实稳定比对
\[
  \|H_N^{-1/2}P_H\nabla E_N(\xi_N)\|=O(N^{-1}).
\]
平态线性力的该范数是 quadratic 能平方根，匹配尺度 O(N^-1)；水平混合源按上一稿键差逆算子与光学 L⁴ 给 O(N^-1)。其余竖三次 force 每粒子含一个竖色幅 O(N^-1) 与水平键梯度 O(N^-2)，quartic force 也 O(N^-3)；转欧氏 \(O(N^{-2})\)，乘 \(H_N^{-1/2}\le C N\) 即所需（高阶更小）。τ detuning 矩阵在本位移的 force 差同样 O(N^-2)。故真实线性噪声 SD \(O(\sqrt\epsilon_N/N)=o(N^{-2})\)。硬二次 Gaussian 期望 \(O(\epsilon_N N^2)=o(N^{-2})\)；恢复背景及噪声小 sup 下 Hessian 相对平层的**算子差** \(O(1/N)\)，额外期望用 \(N^{-1}\mathbb E\|Y\|_2^2=O(\epsilon_N N\log N)=o(N^{-2})\)。于是有概率→1，
\(E_N(\xi_N+Y)-E_N(\xi_N)-\frac12Y^TH_NY=o(N^{-2})\)，加软小盘仍同。整个比较只需速度上的 o(N^-2)，不要求余项 \(o(\epsilon_N)\)。

在上述事件用 \(V_N\) 真实 Gaussian 测度表示积分，可得开集的下限 \(-\mathcal G(\text{目标})\)；soft 小盘的 \(|\log \mathrm{vol}|\) 在 s_N 下消失。取目标 inf。用全空间得到 \(-\min\mathcal G\) 的参考配分 log 极限，再相除即所述 LDP。对温标接近 Ginzburg（\(s_N\sim\log^2N\)）高维正则部分并不可以这样丢，未据本稿给该尺度大偏差。

## 复跑

python -B check_ultracold_ldp.py

四组定标比较，另演示 \(\epsilon_N=N^{-4}(\log N)^{-1/2}\) 满足本判据但不满足天真 sup cube 对数体积判据。真实能量紧性及系数由已核的前稿 Γ-limit，不从有限程序拟合。
