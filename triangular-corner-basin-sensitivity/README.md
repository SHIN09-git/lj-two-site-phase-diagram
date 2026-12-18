# λ>1 的真实微观双尺度：极窄盆仍有同一热质量，但稍宽且仍趋零的盆压倒它

固定 \(p>q>2\) 的非退化三角 Mie 窗、原无截断势和同一固定水平投影。这里不是把已证的 \(\lambda\le1\) 原势 Gibbs 结论推广成无条件局部稳定。结论有**相反的两部分**：
1. 前稿明确的独立 L⁴/位移范数**极窄移动盆**，软幅/竖直硬场律事实上也可延伸到任何固定有限 \(\lambda>1\)，包括局部热质量变负的 λ>2；原因是切掉了会逃逸的过大非匀光学场。
2. 对同一真微观势与同样的 \(\sqrt\epsilon N\log N\to\Theta>0\)、\(\Delta=\eta\sqrt{\epsilon\beta}/(cN)\)，能明确构造另一完整的、半径也趋零的平层 sup 盆，其中第1点的盆的 Gibbs **概率趋零**。容量不是任意扩大到别的材料；使用真正周期长波降能构造表明 moving-basin 条件不可删。

两点都没有给固定宏观非匀态、热力学转变或实际薄膜计量；部分2不声称已经识别较宽盆的支配形貌。

## 1. 为什么受控窄盆仍能延拓

前稿原势混合三次积分、水平纯三次延伸和完全 Taylor 误差只要求固定 p,q、非退化窗口与明示范数切。唯一使用 λ≤1 是纵应变完成平方后用全局 Jensen 作统一支配。改用**已经写在盆定义里的**光学 L⁴ 切。令 \(Z_x=v_x/r_T\)，\(\bar Z=0\)，则 \(\overline{|Z|^4}\le C\)（有限 Θ，温度为零端不用除以 σ）。精确主四次为
\[
 Q_N(X,Z)=(1-\lambda)\overline{|X+Z|^4}
                  +\lambda(\overline{|X+Z|^2})^2.
\]
展开：其 \(|X|^4\) 系数永远1，剩余中仅 \(|X|^2 m_2,\ \overline{(X\cdot Z)^2},\ \overline{(X\cdot Z)|Z|^2},\ m_4,m_2^2\)；所有系数在固定 λ 及 m₄≤C 下由 \(C_\lambda(1+|X|^2)\) 夹。故 \(Q_N+\eta\overline{|X+Z|^2}\ge\frac12|X|^4-C_\lambda'\) uniform。这样原 *restricted* 硬竖 Gaussian/Wick 与原 mixed-cubic 真积分仍给同一变维 TV 及
\[
p(X)\propto\exp(-|X|^4-[\eta+4(2-\lambda)s_\Theta^2]|X|^2),\qquad
s_\Theta^2=(2\pi\sqrt\beta/(|\mathrm{BZ}|C))\Theta .
\]
概率支配完全以这道 L⁴ 切为核心。它不矛盾于 λ>1 不限幅约化四次发散，也不矛盾于真原势的非匀逃逸。

## 2. 另一任意小但较宽的 sup 盆：一族严格逃逸

固定 λ>1，既有力学色幅-散度构造选一个固定平滑局域包，使 quartic 松弛系数
\[
 B\big[(1-\lambda)\overline{R_0^2}+\lambda\bar R_0^{\,2}\big]/2<0.
\]
取整数 j→∞，色幅 \(\gamma_j=j^{-2}\)，微胞周期 \(M_j=3j^3\)（与 \(\gamma_j^{-3/2}\) 同阶），大胞 \(N_j=3j^5\)。将真非匀试探逐格重复覆盖大胞。因原势无截断但成对和绝对收敛，重复**每原子能**和小胞完全同一；原力学证书给
\[
 E_\mathrm{esc}-E_{\rm flat}\le-c N_j^2\gamma_j^4=-c'j^2 ,
 \quad \|u_\mathrm{esc}\|_\infty=O(M_j\gamma_j^2+\gamma_j)=O(1/j).
\]
原自由能模型的 \(\Delta=O(1/(N_j^2\log N_j))\)，移到微观调参时仍真负：平层力在所有这些 τ 为0，Hessian 的 τ 导数对 sup 小盆的 ℓ² op norm 一体有界，额外差至多 \(C|\Delta|\|u_\mathrm{esc}\|^2=O(|\Delta|N_j^2/j^2)=o(j^2)\)。所有翻译可以减共同均值，保持上式。取大完整 sup 盆 \(\|\mathbf u\|_\infty\le B/j\)，B固定够大。以逃逸为中心半径 \(j^{-3}\) 的 Euclidean 整球在盆内；均匀 Hessian 界给梯度 \(\le C N_j/j\)，所以球内原能量仍比 flat 至少低 \(c''j^2\)。在去平移的 \(d=3N_j^2-3\) 空间，球内的边长 \(2j^{-3}/\sqrt d\) 超立方体给 \(\log\mathrm{Vol}\ge-C d\log j\)。

故大盆分配函数（去 \(e^{-E_{\rm flat}/\epsilon}\)）的对数下界
\[
 \log Z_\mathrm{wide}+E_{\rm flat}/\epsilon
 \ \ge\ \frac{cN_j^2\gamma_j^4}{\epsilon}-C d\log j.
\]
在 \(\epsilon\asymp 1/(N_j^2\log^2N_j)\)，首项是 \(j^{12}\log^2j\) 量级，远胜体积损失。反观前稿极窄盆中所有笛卡尔位移 sup \(\le A/N_j\)，能量差绝对值 \(\le C\|\mathbf u\|_2^2=O(1)\)（平层力0，Hessian uniform），体积上界也 \(\log\mathrm{Vol}=O(d\log d)\)。其 Boltzmann 额外指数 \(O(1/\epsilon)+O(d\log d)\) 仅 \(O(j^{10}\log^2j)\)。由此真大盆条件概率的窄盆质量 \(\to0\)，不用牵涉宽盆全部能量面或 Hessian 形状。两个盆半径均真正趋0；区别来自控制哪些长波可容纳，不是一个无限位移假反例。

## 复跑

python -B check_basin_sensitivity.py

用四个有理 λ 选择严格负的松弛 quartic 支撑比例，另核五组复制/真能量/体积指数。微胞真实势的负展开引用原力学稿，物理 Gibbs 结论来自上面球体与指数比较，而非程序拟合 Gibbs。
