# 真有限胞的非谐角点：双零模被四次势修复，低温软幅 erfc、六方角偏好可精确算

固定 \(N\times N\) 的三角水平投影（N 为3的倍数），三维位移和先前无截断 Mie 势，假设严格非退化窗 \(\tau_z<\tau_L\)。在平层附近一个**固定小封闭盆**内对真正非线性势作经典低温 Gibbs 积分；该盆在去平移构型空间中必须包含平层的完整相对开邻域，不能取单侧截断。剔除三个翻译。只固定 N 后 T→0；不把盆内积分当不限构型热力学，不下有限温度相变结论。N 不被3整除则下端没有精确 K/K′ 零，在固定 N 下恢复普通 Gaussian。N 被3整除时前稿纯 Gaussian 角点分配函数发散，此处是其实际四次解除。

令 \(n=N^2,d=3n-3,\epsilon=k_BT,\Delta=\tau-\tau_z\)，\(a_z\) 对应 \(\tau_z\)，取两维 K 角点实振幅 \(\zeta=\sqrt{n/3}\,h\)，其中 \(h=(h_0,h_1,h_2), \sum h_i=0\) 为三颜色的竖直高度。令 \(y\) 为正交的 \(d-2\) 个硬坐标，\(H_N\) 是它们在下端平层的严格正 Hessian。精确正系数
\[
\begin{aligned}
c&=\frac{3p}{4}a_z^{-p-2}E_s,\\
b_N&=\frac{27p\,a_z^{-p-4}}{32n}
 [(p+2)E_{r+1}-(q+2)\tau_z E_{s+1}],\\
g_N&=\frac{9p\,a_z^{-p-6}}{128n^2}
 [(p+2)(p+4)E_{r+2}-(q+2)(q+4)\tau_z E_{s+2}],
\end{aligned}
\]
其中 \(r=(p+2)/2,s=(q+2)/2,E_v=(1-3^{-v})Z_v\)。沿精确低温配置 \(\Delta=\eta\sqrt{\epsilon b_N}/c\)（η固定实数，允许轻微负侧），在尺度 \(X=(b_N/\epsilon)^{1/4}\zeta,Y=y/\sqrt\epsilon\)，局部 Gibbs 密度**总变差**趋互相独立
\[
 X\ \propto e^{-|X|^4-\eta|X|^2},\qquad
 Y\ \propto e^{-Y^T H_NY/2},\qquad
J(\eta)=\int e^{-|X|^4-\eta|X|^2}d^2X
    =\frac{\pi^{3/2}}2 e^{\eta^2/4}\operatorname{erfc}(\eta/2).
\]
于是真局部位移分配函数主因子为
\(e^{-E_{\rm flat}(\Delta)/\epsilon}(2\pi\epsilon)^{(d-2)/2}(\epsilon/b_N)^{1/2}J(\eta)/\sqrt{\det H_N}\)。
两软坐标合计只供 \(\epsilon^{1/2}\)（Gaussian 正模本会是 ε），不是有限胞无限熵。η=0，缩放三色半径平方 \(|X|^2\) 是密度 \(2e^{-u^2}/\sqrt\pi,\ u\ge0\)，均值 \(1/\sqrt\pi\)。

## 1. 真多体势与硬坐标不发生隐藏四次重整化

纯三色高度时，每个给定 v 的两端颜色只由 v 的色移决定。源点颜色均匀平均，非同色的 v 轮到三对高度差一次，因此每粒子纯势差为
\(\frac16\sum_{\{i,j\}}\sum_{v:\operatorname{col}(v)\ne0} [V(\sqrt{a^2|v|^2+(h_i-h_j)^2})-V(a|v|)]\)。
二次、四次用 \(\sum(h_i-h_j)^2=3\|h\|^2\)、\(\sum(h_i-h_j)^4=\frac92\|h\|^4\)，换 \(\zeta\) 后确得 \(c\Delta|\zeta|^2+b_N|\zeta|^4\)。六次用 \(h_i=\sqrt{2/3}\|h\|\cos(\vartheta+2\pi i/3)\)：
\(\sum(h_i-h_j)^6=(3/4)\|h\|^6(10-\cos6\vartheta)\)，本势六次是 \(-g_N(10-\cos6\vartheta)|\zeta|^6\)。严格 \(b_N,g_N>0\) 因 \(\tau_z=E_r/E_s\) 且 \(E_{u+j}/E_u\) 随 u 严格增（对数和的凸性）；p+2、p+4 亦严格大于相应 q。势的各整数阶导在小局部域可逐键求和平滑。

在任意纯三色 h，垂直力也是三色，硬竖直正交分量无力；每个副格的水平力按保持色移和距离的 C3 轨道求和为0，故**全部**硬方向一阶力在 y=0 恒为0，并非只在 h=0 或某角。其余自由度的有限胞 Hessian 在 h,Δ=0 正（严格谐波窗及 K 正余量）；小域中
\(E(\zeta,y)-E(\zeta,0)=\frac12y^TH_Ny+O((|\zeta|+|\Delta|+|y|)|y|^2)\)。
这样无 \(h^2 y\) 到硬极小的松弛，四次项恰上面的裸几何值，不把另一类长胞应变松弛偷套到固定 N。用一致正硬下界、三色 quartic 控制和有限 η 时二次项有界，缩放密度受 \(e^{-C|Y|^2-C'|X|^4+C''|X|^2}\) 支配，Laplace 即得。

## 2. 超过首极限：六方角微弱偏向上一稿的起伏形状

首极限 X 连续各向同性；但下一阶有严格方向信号
\[
\mathbb E_\epsilon[\cos(6\vartheta)] =
-\frac{g_N}{2 b_N^{3/2}}\,
        \mathbb E_{\eta}(|X|^6)\sqrt\epsilon+o(\sqrt\epsilon).
\]
纯六次项进入 Boltzmann 为 \(+(g_N/b_N^{3/2})(10-\cos6\vartheta)|X|^6\sqrt\epsilon\)；角均匀平均 cos²(6θ)=1/2。硬积分可先以正 Hessian Laplace：行列式和平滑校正具颜色循环与竖直反号的六重对称，四阶前只径向；硬三次奇项积分消掉，O(ε) 后低于 √ε。径向变化（Δ 修正四次、二次）不会在首阶产生 cos6。故偏向 cos6θ=−1 的相间升/降/中三高度，不是 η 固定缩放中真的自发选了单个角，也不能当无限晶体热有序。代数比 \(g_N/b_N^{3/2}\propto N^{-1}\)，但这里余项没有对 N 的一致保证。η=0 时 \(\mathbb E_\eta|X|^6=1/\sqrt\pi\)。

## 复跑

python -B check_corner_gibbs.py

625 格点整数四次关系、39 个独立角度、6 个 erfc 与 Bessel 角加权检查。代码验证系数与尺度代数，实际有限胞完整势的阶次由色移/旋转、严格硬谱与 Laplace 控制，而非 toy 配分函数替代。
