# 原子胞的深负联合壁极限：在 \( \mathfrak m_N=o(N^{4/3})\) 有匹配两项和形貌刚性

与 #193 相同：原**零热**无截断 Mie、固定投影、固定严格非退化幂域、\(6\mid N\)、每点位移球帽 \(B/N\) 并去平移。真光学质量 \(\mathfrak m_N=-N^2\Lambda_{\tau_N}(K)/2\to\infty\)、\(\mathfrak m_N=o(N^{4/3})\)、\(\tau_N<\tau_z\)。此处证明真正**微观联合极限**（不是把旧两个次序反过来），
\[
 \min\mathscr E_N=-R^2\mathfrak m_N+
          (2\hat\sigma/\Omega)\sqrt{\mathfrak m_N}
          +o(\sqrt{\mathfrak m_N}) .
\]
\(R^2=8B^2/9,\hat\sigma=\pi B^2\sqrt{C_Z+2C}/9\) 如 #193。任达到该精度的近最小序列，低 \(\Gamma/K\) 包络的有界色图到 #178 的平移/三定向/相邻双色条带族的 \(L^2\) 距离趋零。此处不判 \(\mathfrak m_N\gtrsim N^{4/3}\)、联合最优第三项、热/真实材料；真格点和海量趋近 detuning 的证据来自下面的误差预算。

## 1. 原子二次保留梯度和高频支付池

在帽内 \(\|z\|_{\ell^2},\|u\|_{\ell^2}\) 有界。原水平 Hessian 在代表性参数处有统一非零正声刚度和全 BZ 稳定性；\(\tau_N\) 附近按原逐键绝对二阶矩连续，故控制最近键 \(\|\nabla_\Lambda u\|_{\ell^2}^2\) 的统一正常数。真立体 Taylor：纯水平三次≤\(C N^{-1}\|\nabla_\Lambda u\|^2\)；混合三次≤\(C N^{-1}\|\nabla_\Lambda u\|\|z\|_{\ell^2}\)（各键一个 Δu、两个 Δz，用一个帽和梯度键矩）；四次及更高 \(N^2\) 归一后下界 \(-C\)。Young 以水平二次能付掉三次、仅误常数；因此下界保留真实垂直二阶，仅 \(-C\)。

以小半径 \(\rho\) 的不相交硬傅里叶选区取垂直 Γ 和 K/K′，原位移的余量 r_N（这里是物理 \(z\) 的 ℓ²，未乘 N）；抽取乘 N 后的实包络 Z,W。归一相配的光学 L² 是原两个 K 口袋的能，\(\langle Z\rangle=0\)。真二阶下界为
\[
 -\mathfrak m_N\langle|W|^2\rangle
 +(1-C\rho^\eta-C\mathfrak m_N/N^2)\langle|\nabla q|_G^2\rangle
 +cN^2\rho^2\|r_N\|_{\ell^2}^2-C ,
\quad q_j=Z+\sqrt2\,e_j\cdot W .
\]
K 符号在取区内精确扣质量，再用 C 二阶；Γ 同理；内口袋余 \(\eta<\min(1,q-2)\)。其余在 \(\tau_z\) 下界 \(c\rho^2\)，近软点靠原非退化曲率，离开三点用紧性；\(\tau_N-\tau_z=O(\mathfrak m_N/N^2)\) 边移若 \(\mathfrak m_N/(N^2\rho^2)\to0\) 时只用掉固定一半。不能丢余频正能再假定帽转移免费。

## 2. 严格三色采样误与对 G 无膨胀的帽投影

在每个真实色 j 的指数3子格采样点，\(q_j(X)=N(z-r_N)_x\)，故违反 \(|q_j|\le B\) 的 L² 样本≤\(C\|r_N\|_{\ell^2}\)。用同色子格微胞铺格，样点到胞内距离≤C/N。对任统一位移 d 的同色样本，\(|q_j(X+d)-q_j(X)|^2\) 的归一离散和**等于**其连续空间均值（带宽远低于该子格 Nyquist，整数频率的离散正交）；再对微胞位移 d 积分，差范数≤\(C N^{-1}\|\nabla q_j\|_2\)。所以
\[
 \|\operatorname{dist}(q,[-B,B]^3)\|_2
 \le C(\|r_N\|_{\ell^2}+N^{-1}\|\nabla q\|_2).
\]
取 \(\tilde q\) 为在 G 内积下对立方体的正交凸投影：映射 1-Lipschitz **在 G 中**，链式法则给 \(\langle|\nabla\tilde q|_G^2\rangle\le\langle|\nabla q|_G^2\rangle\)。不要按三色独立裁切并误认为仍不过度改变非对角 G。两色包络差 L² 同上；W 原范数有界（正交提取、真实帽），投影后也有界，故质量修正乘 \(\mathfrak m_N\) 后仅 \(C\mathfrak m_N(\|r_N\|+N^{-1}\|\nabla q\|)\)。

在近最小序列（#193 上界）尚未投影的下界已给 \(\|r_N\|^2=O(\mathfrak m_N/(N^2\rho^2))\)、\(\|\nabla q\|^2=O(\mathfrak m_N)\)；\(\langle\tilde Z\rangle=o(1)\)，只需在相面积推导中保留这小量，不强制再移动 \(\tilde q\) 破帽。质量误使用 §1 的余频正项和所保留一小份 \(\gamma\) 梯度 Young 预算，得
\[
 \mathscr E_N+\mathfrak m_N R^2
 \ge (1-C\rho^\eta-C\mathfrak m_N/N^2-\gamma)
        \langle|\nabla\tilde q|_G^2\rangle
       +\mathfrak m_N\langle R^2-|\tilde W|^2\rangle
       -C-C\,\frac{\mathfrak m_N^2}{N^2}(\rho^{-2}+\gamma^{-1}).
\]
立方体中势差始终非负。取 \(a_N=\mathfrak m_N^{3/2}/N^2\to0\)，例如 \(\rho=a_N^{1/8},\,\gamma=a_N^{1/4}\)（加足小常因子无妨）。误项除 \(\sqrt{\mathfrak m_N}\) 都趋零、\(\sqrt{\mathfrak m_N}/(N\rho)\to0\)，保住了墙的完整刚度。

## 3. 匹配的墙下界和真正形貌紧性

除 \(\sqrt{\mathfrak m_N}\)，上式成为 #173 的立方体彩场墙能（c=1）仅带趋 1 的梯度系数。#193 的上界和上式给势差积分趋0。投影后竖均值=o(1)，故六阱两号相面积趋各半。中位校准/coarea 下界 \(2\hat\sigma/\Omega\)，得到两项精确极限。沿任何达到该能的近最小序列，实际几何已无多余墙能；#178 的逐对 BV 下界与等号分类适用，得到所有可见子列的相邻双色、三定向紧性。投影前后包络差 L²→0，原余频 ℓ²→0；所以不是只对某个人工替代色图断言。这里仍没有给未抽取的点态近似（只有采样归一 L²）。复验：python -B check_microscopic_deep_wall_limit.py；有理幂账、G-正交盒投影和色样本范数；解析匹配不靠脚本离散证明。
