# 上边临界的联合低温尺度：纵声波从普通 Debye 转成软模比热

固定水平三角投影、Mie 无截断 \(p>q>2\)、严格非退化稳定窗，靠近上间距端，\(\delta=\tau_L-\tau\ge0\)。本稿是**平层量子谐波**，不声称真实非谐薄膜的低温/相变。以前两稿说对固定 T>0 的应变奇性和零点不同；这里求真正两个趋零参数的 crossover。设单位模频 \(\Omega_L=\sqrt{pa_L^{-p-2}/m}\)，\(\epsilon=k_BT/(\hbar\Omega_L)\)，比较扣除同 δ 的零点值后的热部分
\[
F_{\rm th}(T,\delta)=\frac{k_BT}{|\mathrm{BZ}|}\int \sum_j
      \log(1-e^{-\hbar\omega_j(k,\delta)/(k_BT)})\,d^2k .
\]
即使在机械上端，热积分收敛；Γ 零模去除，热力学极限先取。

## 1. 可直接计算的低温/应变联合曲线

归一长纵支 \(\lambda_L\sim a\delta r^2+C_qr^q\)（2<q<4）、\(C_\log r^4\log(1/r)\)（q=4）或 \(C_4(\vartheta)r^4\)（q>4）；同旧确切系数。用上端 \(\Omega_L\) 代实际 \(\Omega(\delta)\) 的相对差 o(1)。
- 2<q<4：\(r_T=(\epsilon^2/C_q)^{1/q}\)，\(\Theta=a\delta r_T^2/\epsilon^2\)（δ 与 \(\epsilon^{2(q-2)/q}\) 同量级）。
- q=4：r_T 是 \(C_\log r_T^4\log(1/r_T)=\epsilon^2\) 的小根，\(r_T^2\sim\epsilon\sqrt{2/[C_\log\log(1/\epsilon)]}\)，同 \(\Theta=a\delta r_T^2/\epsilon^2\)。
- q>4：取 \(r_T=\sqrt{\epsilon}\)，\(\Theta=a\delta/\epsilon\)，保留 \(C_4(\vartheta)\) 各角。

若 \(\Theta\to\Theta_0\in[0,\infty)\)，在前两类
\[
\frac{F_{\rm th}(T,\delta)}{2\pi k_BT r_T^2/|\mathrm{BZ}|}
\longrightarrow
\Phi_{\bar q}(\Theta_0)=\int_0^\infty y\log
        (1-e^{-\sqrt{\Theta_0 y^2+y^{\bar q}}})dy,\quad \bar q=\min(q,4).
\]
第三类同式用角均值及根号内 \(\Theta_0y²+C_4(\vartheta)y⁴\)。所以不是把量子零点尾加某个固定温度 Taylor：这是从临界软波延展到线性声波的同一尺度函数。由 Bose 展开
\(\Phi_{\bar q}(0)=-(2/\bar q)\Gamma(4/\bar q)\zeta(1+4/\bar q)\)，q>4 的 θ角核在0额外乘 \(\langle C_4^{-1/2}\rangle\)。大 Θ 时 \(\Theta\Phi(\Theta)\to-\zeta(3)\)；且真正联合 \(\Theta_T\to\infty,\delta\to0\) 时，改标 \(r_{\rm lin}=\epsilon/\sqrt{a\delta}\) 可得到
\[
F_{\rm th}\sim-\frac{2\pi k_BT}{|\mathrm{BZ}|}\frac{\epsilon^2}{a\delta}\zeta(3).
\]
这里增强的是纵支的 T³/δ，不意味着其它声学支或热力学系数真的发散于任意 T 序。

## 2. 控制熵核和硬支

近 Γ 后的归一本征式和统一正下界来自已证非退化窗口与长程尾；近 Γ 的两个其它支为正二次，给热 O(T³)，且非零 k 的余域有固定正隙、给 Boltzmann 小量，包 K 因上边非退化不软。软纵 \(k=r_T y\) 的热核在大 y 指数支配（log 因子情形可用 \(\log(1/(r_Ty))/\log(1/r_T)\ge c_\eta y^{-\eta}\) 当 y≥1 且在固定小 Γ 帽内），小 y 的 \(y|\log y|\) 可积。适配半径线性极限同理：长尾在 \(r_{\rm lin}\) 标度上的比在 q<4 为 \(\Theta^{-q/2}\)，q=4 为 \(\Theta^{-2}(1+\log\sqrt\Theta/\log(1/r_T))\to0\)，q>4 为 Θ^-2。所有声明都是稳定侧、经典零点之外的热贡献；不说固定枝振幅发散。

## 3. 可观测的上端临界模型比热

在 \(\delta=0\)，真正固定机械参数求 T 导数，可对**Planck 热容核** \(x^2 e^x/(e^x-1)^2\) 单独使用同样支配，无需对带小 o 的自由能式强行求导。热容去外部 \(\Omega\) 变化，得
\[
C_V(T)\sim \frac{2\pi k_B r_T^2}{|\mathrm{BZ}|}
   \frac{2}{\bar q}\Gamma(2+4/\bar q)\zeta(1+4/\bar q)
\]
（q>4 仍乘 \(\langle C_4^{-1/2}\rangle\)）。所以模型内临界 \(C_V\) 的阶在 q<4 为 \(T^{4/q}\)，q=4 为 \(T/\sqrt{\log(1/T)}\)，q>4 为 T。离边固定 δ>0 的标准 2D Debye 是 T²；数值常数须用原三角 Hessian 和粒子质量，**不是**推广实测薄膜比热。

## 复跑

python -B check_thermal_crossover.py

四组指数的 Bose 积分、独立热容核、强 detuning 及 q=4 带 log 的径向非同次模型校验。实际矩阵稳定与低波首系数仍依前稿，支配证明无需有限网格的温度拟合。
