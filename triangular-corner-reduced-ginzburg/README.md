# Ginzburg 温标下并不只求高斯行列式：光学—应变约化模型的精确四次 Gibbs 极限

本项是**显式约化**三角色幅与纵应变模型，不用它代替原 Mie 在同尺度的 Gibbs 定理。它精确处理该约化 Hamiltonian 明示的四次 hard 项，不把列项本身当原势的余项证明，以及此前原 Mie 力学正规形中的三次 \(g|w|^2\operatorname{div}u\)。证明在 \(\sqrt\epsilon\,N\log N\to\Theta\)（\(\epsilon=k_BT\)）的尺度，约化模型的真正非线性软幅热质量**恰**与条件 Gaussian 推出的 \((2-\lambda)\) 相同，但全配分多常数。当 \(\lambda>1\) 固定时，该未额外限幅的约化四次模型在大胞已经不归一；不能从条件 Gaussian 的阈 λ=2误判真实约化 Gibbs 可存。

## 1. 明确模型与积分

令 \(n=N^2\)，两实分量的色场 \(w_x=h+z_x,\ \bar z=0\)，其中 h 自由、z 的梯度二次能 \(C\langle z,Lz\rangle/2\)。离散三角 L 取 \(\kappa(k)=|k|^2+O(|k|^4)\)，只杀常数。用均值零实应变 s（纵位移非零波的线性像，Jacobian 与 h,z 无关），能量
\[
E_N=\frac C2\langle z,Lz\rangle+\frac\alpha2\sum s_x^2+
   g\sum s_x|w_x|^2+\beta\sum|w_x|^4+c\Delta\sum|w_x|^2 .
\]
定义 \(\lambda=g^2/(2\alpha\beta)\) 等于之前的机械应变比。严格积分 s 后，余真实四次恰
\[
 \beta(1-\lambda)\sum|w_x|^4+\beta\lambda n\big(\overline{|w|^2}\big)^2 .
\]
这也是保宏观投影不可略去的均值修正。若 \(0\le\lambda\le1\)，两项相加由 Jensen ≥ \(\beta n(\overline{|w|^2})^2\)，真概率可归一。

## 2. 变维 Gaussian 光学场的自平均

设 \(r_T=(\epsilon/(\beta n))^{1/4}\)，\(X=h/r_T,\ \Delta=\eta\sqrt{\epsilon\beta/n}/c\)，这些参数使纯软幅能为 \(|X|^4+\eta|X|^2\)（在 ε 单位下）。参考 z 各分量为均值零 Gaussian，自由协方差 \(\epsilon L^{-1}/C\)。每坐标单点方差 \(\sigma_N^2\sim (\epsilon/C)(2\pi/|\mathrm{BZ}|)\log N\)，故 \(\sigma_N^2/r_T^2\to s_\Theta^2=(2\pi\sqrt\beta/(|\mathrm{BZ}|C))\Theta\)。

把各点 z 按 \(\sigma_N\) 归一，其协方差相关 \(\rho_N(x)\) 满足
\[
 n^{-1}\sum_x|\rho_N(x)|^2=
     \frac{\sum_{k\ne0}\kappa(k)^{-2}}{(\sum_{k\ne0}\kappa(k)^{-1})^2}
     =O((\log N)^{-2})
\]
（Fourier Parseval，二维格层 \(\kappa\asymp |k|^2\)）。对任意固定有限次多项式，用 Hermite chaoses（或有限 Wick 展开）将两点协方差界为 C|\rho_N|，所以各项空间均值 L² 收敛到标准二元 Gaussian 的单点期望，紧 X 有界一致。含 \(\Theta=0\) 用 \(z/r_T=(\sigma_N/r_T)\widetilde z\) 不需除以极限零。

对 \(W=X+s_\Theta Z,\ Z\sim{\cal N}(0,I_2)\)，
\(\mathbb E|W|^2=|X|²+2s_\Theta²,\quad \mathbb E|W|^4=|X|^4+8s_\Theta²|X|²+8s_\Theta^4\)。
于是实际四次加质量的缩放指数，在参考 Gaussian 上依概率趋
\[
 |X|^4+\big[\eta+4(2-\lambda)s_\Theta^2\big]|X|^2+
 (8-4\lambda)s_\Theta^4+2\eta s_\Theta^2 .
\]
零点 shift 来自硬波的 Wick 均值，不是略掉 z⁴ 后对 h 形式求导。由于总真实四次≥\((\overline{|w|^2}/r_T^2)^2\) 且 \(\bar z=0\)，其指数因子由 \(C_\eta e^{-|X|^4/2}\) 支配。于是对 (X,z) 相对于 Lebesgue×变维 Gaussian 的归一密度 L¹ 收敛；X 的软边际
\[
 \propto e^{-|X|^4-(\eta+4(2-\lambda)s_\Theta^2)|X|^2}
\]
且与参考 hard z 在总变差趋独立。归一配分相对于不含硬交叉四次的参考，还多出明确常数 \(e^{-(8-4\lambda)s_\Theta^4-2\eta s_\Theta^2}\)（之后乘改 η 的软积分）。λ≤1 时这是真约化非线性结果，包括临界等号。

## 3. λ>1 的范围边界

取 w 仅在一个格点非零。局部与平均四次的比给实际首系数 \( (1-\lambda)+\lambda/n\)，若 \(\lambda>n/(n-1)\) 就严格负，幅度任大压过正梯度二次。由开锥性得到整个无界约化配分发散，不是只有测度零的单向扰动。故任意固定 λ>1 的足够大胞必须另限盆或更高阶稳定机制，不能引用这条概率极限。它与条件 Hessian 行列式的 λ=2 换号可并存。

## 复跑

python -B check_reduced_ginzburg.py

精确有理核四次 Wick 身份，六种格尺度 Fourier trace/covariance，及三个负四次方向。真原 Mie 的零频/混合 Taylor 已见前稿，但原 Mie 能否在这一温标替换为本约化模型，需要另验证所有余项与真实局部盆。
