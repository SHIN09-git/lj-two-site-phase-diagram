# λ>1 时同为 A/N 的盆也会给相反答案：明确的小半径保律、大半径逃逸

同一固定 \(p>q>2\) 原无截断 Mie、三角水平投影、非退化稳定窗下端、N×N 且 3|N。令固定 \(\lambda>1\)、\(\sqrt\epsilon N\log N\to\Theta>0\) 与前稿同一 \(\Delta=\eta\sqrt{\epsilon\beta}/(cN)\)。以前的宽盆反例用了 O(1/j) 和不同胞规模，比 A/N 大。这次在**相同阶**自然 sup 盆 \(\mathcal B_N(A)=\{\|{\bf u}\|_\infty\le A/N\}\)：
- 对足够小的常数 A，若固定 Θ 也足够小相对于 A，精细 moving-basin 律真实地延伸到这个自然盆。
- 对任一固定有限 Θ，足够大的**常数** A 足以使精细盆本身的真实 Gibbs 概率→0；在大的自然盆内，局部光学 Fourier 位移分布不能由精细盆定律直接推出。

没有给最锐 A 阈、过渡阶数或较宽盆的主形貌，**仍**是趋零的相对开局部盆、不是全空间热平衡。两条结论可在同一 Θ 小量下比较大小 A。

## 1. 小 A 可以用光学四次指数尾，而不是 λ<1 的性质

沿用真实原势的水平条件平方完成与 sharp/smooth 比较，保留均值四次。将光学 w=h+v，\(\bar v=0\)，对任固定 λ 有
\[
(1-\lambda)\overline{|w|^4}+\lambda\big(\overline{|w|^2}\big)^2
 \ge \tfrac12 |h|^4-C_\lambda\overline{|v|^4}
\]
（展开，带 \(|h|^2 \overline{|v|^2}\) 和 \(|h|\overline{|v|^3}\) 的项 Young）。普通竖余块和水平积分的误差用小固定 Young 预算可把 |h|⁴ 留正，代价仍只有固定倍 \(\|\nabla z_\mathrm{reg}\|_4^4/\epsilon+\|v\|_4^4/\epsilon\)。故天然 sup 盆的竖边际有 \(Ce^{-c |X|^4}\) 乘两个 Gaussian 四次指数。普通竖仍由较低方差浓缩。对均值零光学 \(R_o=\|v\|_4\)，上一临界稿的离散 Sobolev 给 Gaussian Lipschitz \(O(\sqrt{\epsilon N})\)。自然盆使 \(R_o\le C A/\sqrt N\)；于是对任何所需固定幂，正 quartic 指数 \(C r^4/\epsilon\) 相对于 tail \(c r^2/(\epsilon N)\) 的比至多 \(C'A^2\)。选 A 足够小则压住所有尾。典型层 \(R_o\sim N^{1/2}\sqrt{\epsilon\log N}\) 的 quartic 指数为 O(Θ²)（有界，不必消失），已足一致可积。

选 Θ 足够小相对于 A 保平层参考的 sup 高概率（单点方差 O(εlogN)、\(N^2\) 并合，\(A/\Theta\) 大）；条件 m 的 sup 在精细盆内 o(1/N)。于是坏事件压灭与旧真精细盆分配给小 A 情形。这个结论不是说 λ>1 不限幅约化 Gibbs 可归一。

## 2. 同一 N 上的真实较宽盆逃逸（不用极小欧氏球的高维损失）

固定 \(\lambda>1\)。取以前真实色幅/散度负 quartic 的光滑周期包 f，使
\(c_4=(B/2)[(1-\lambda)\langle R_0^2\rangle+\lambda\langle R_0\rangle^2]<0\)，用纯单位颜色向量定义 \(R_0\)。令场的实际竖幅 \(\gamma=A_0/N\)（\(A_0\) 是**固定**但可大），慢波只用整个 N 胞。水平位移典型幅 \(N\gamma^2=A_0^2/N\)，梯度 \(O(N^{-2})\)，取旧稿零均值散度松弛场。保留竖梯度，不再假设它低于 quartic；由原势低波符号、逐键 Taylor 和慢差支配
\[
E_{\mathrm{esc}}-E_{\mathrm{flat}}
 =N^{-2}\left(c_2 A_0^2+c_4 A_0^4\right)+o(N^{-2}),\qquad c_2>0.
\]
这里 \(c_2\) 是角点二阶波费；不靠让 N 比 1/γ 大无穷倍。取 A₀ 足够大使括号 \(-d_{\rm esc}<0\)。Ginzburg 的 Δ 修改对这个场能量只为 \(O(|\Delta|)=O(1/(N^2\log N))\)（Hessian 的 τ 导数 uniform，平层力0，位移欧氏范数 O(1)），所以仍有 \(-d_{\rm esc}/N^2+o(N^{-2})\)。整确定性场 sup \(C(A_0+A_0²)/N\)。

以这个确定性微观场为中心，在软零模增一个半径 \(O(r_T)\) 的实两维圆盘（物理色幅单位、对应正交半径 \(N r_T\)），其它方向加**平层**硬 Gaussian Y，仍用原真 E 权积分。去平移的构型维数为 \(d_N=3N^2-3\)，比较归一 \(\mathcal Z_*=e^{-E_\mathrm{flat}/\epsilon}(N r_T)^2(2\pi\epsilon)^{(3N^2-5)/2}/\sqrt{\det H_N}\)。平层高斯典型 sup ≤CΘ/N（并合界）且 deterministic 中心和圆盘大小均受 A/N 包住，若 \(A>C(A_0+A_0²)+C'\Theta\)。与 §1 不同，这里 Gaussians 不需给非驻逃逸 Hessian 作真实性假设。

关键估计：对这样的 Y 及软圆盘，原能量
\[
E(\mathrm{esc}+Y+\mathrm{circle}) =
 E_\mathrm{flat}-d_{\rm esc}/N^2
 +\tfrac12Y^TH_NY+o_{\mathbb P}(\epsilon(\log N)^2).
\]
给出足够的逐块尺度：
- 圆盘色位移每点 \(O(1/(N\sqrt{\log N}))\)，其于 deterministic 能量的纯改变是 \(o(N^{-2})\)；平层二次 cross 的 SD/\(\epsilon\) 是 \(O(\log N)\)，因确定性包的原图二次费 \(O(N^{-2})\)。调参所加二次近项至多 \(O_{\mathbb P}(\log N)\)（已去 flat 常量）。
- 纯水平三次 Gaussian：线性 chaos 项由平移求和的键差为零精确消掉。其三次 Wick 方差 ≤C n ε³，因每键 covariance 平移算子≤C ε |R||R'|、单点对平方和 Parseval，按 \(\sum|R|^3|C_R|\) 汇总；除 ε 的量 \(O_\mathbb P(N\sqrt\epsilon)\)。含确定性梯度 \(O(N^{-2})\) 的余纯水平项不更大到 log²。
- 混合 \(u z^2\)：无确定性项的条件水平方差 ≤ C ε n(ε log N)²，除 ε SD 有界。确定性水平梯度乘两噪声竖的期望除 ε 仅 O(log N)。确定性一竖（sup O(N^-1)）乘两噪声的条件水平 SD/\(\epsilon\) 为 \(O(\sqrt{\log N})\)。两确定性一噪声，用源 \(H^{-1/2}\) 范数 \(O(N^{-1})\)：水平靠键差逆、竖直靠源 ℓ²≤CN^-2 和 \(H_z^{-1/2}\le CN\)，结果 \(O(\log N)\)。
- 原四次含至少一噪声，逐键 Hölder 给除 ε 最坏 \(O_\mathbb P((\log N)^{3/2})\)，因确定性竖 \(\ell^4=O(N^{-1/2})\)、噪声竖 L⁴ \(O_\mathbb P(N^{-1/2}/\sqrt{\log N})\)，横梯度更低。高次余用物理 sup O(N^-1) ×四次，除 ε \(o(1)\)。所有加权远键和收敛。这不是仅用「逃逸微小球」去打败整难以控制的维数熵。

故绝大多数该参考 Gaussian×圆盘样本的 Boltzmann 相对于平层硬积分至少 \(e^{c(\log N)^2}\)。真实 \(Z_{\rm wide}/\mathcal Z_*\to\infty\) 更确切以此速度下界，而精细盆的比由已证真实窄盆律有限正，故其大盆概率→0。除了因 p,q,Θ 可以选出足够的 A，不断言恰某 A 打开此机制。也没有推宽盆的主形貌或粒子实际热跃迁。

## 复跑

python -B check_same_order_basins.py

独立检查四个 λ 的 \(A_0^2\) 与 \(A_0^4\) 负合成以及四个同阶 Gibbs 比较尺度；实际波包浓度来自原势逐键展开、固定投影驻波及 Gaussian 二三四矩估计。
