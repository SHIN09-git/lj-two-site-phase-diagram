# 规则软势的密堆极限：平层总有一种声子不稳

设任一 d 维 Bravais 格嵌入至少 d+1 维，参考晶格按 a>0 缩放，允许面内和面外小位移、固定整体投影。令 \(V(x)=v(|x|)\) 是在整个 \(\mathbb R^d\) 光滑、非零、快速衰减的**实径向软势**（例如 Schwartz 类，有限 Gaussian 及多项式乘 Gaussian）。不要求势近斥远吸，也不要求热参数的符号序。

**结论：对所有充分小的晶格间距 a，平层谐波不稳定。** 实际上存在一个固定非零**物理**波矢 \(\xi\) 及一种纵向/面外极化，使邻间距单位的 Bloch 波矢 k=aξ 上，窗口归一刚度 \(a^d D_a(a\xi)\) 在该极化收敛到严格负数。不是只给一串特殊 a，也不是零声速数值近似。对有限 Gaussian 混合，若最低阶压力矩相消，此结论仍成立。这里排除奇异硬核（其另有短距主导机制），也不声称单个固定小周期胞一定采到 k=aξ。

## 同一 Fourier 量为何不能同时满足两种稳定符号

设未缩放单位格胞体积 Ω。令 \(\psi(x)=v'(|x|)/|x|\)，在原点连续延拓为 \(v''(0)\)；径向光滑确保这是光滑且快速衰减。面内单键 Hessian 是 \(\nabla^2 V\)；每个面外极化的系数是 \(\psi\)。所有交叉方向为零。用 Fourier 约定 \(\widehat V(\xi)=\int V(x)e^{-i\xi\cdot x}dx\)，有 \(\partial_i V=x_i\psi\)，故
$$
\partial_{\xi_i}\widehat\psi(\xi)=-i\widehat{x_i\psi}(\xi)
=-i\widehat{\partial_iV}(\xi)=\xi_i\widehat V(\xi).
$$
Riemann 和 \(a^d \Omega\sum_{v\in\Lambda}\) 趋物理坐标积分，对各实际 Hessian 元与 \(1-\cos(\xi\cdot av)\) 的乘积可逐项用快速衰减支配尾；原点项倍因子为0。于是
$$
a^d\Omega\,D_{\parallel,a}(a\xi)\to\xi\xi^{\mathsf T}\widehat V(\xi),\qquad
a^d\Omega\,D_{\perp,a}(a\xi)\to
\widehat\psi(0)-\widehat\psi(\xi)=-\int_0^{|\xi|} s\,\widehat V(s)\,ds .
$$
第一式积分分部两次，平面 Hessian 的无余弦积分为0；第二式是上面 Fourier 微分恒等式沿半径积分。帽符号因实径向而实、只依模。若 \(\widehat V(q)<0\) 某 q>0，直接选纵向；若所有 q>0 非负，因 Fourier 可逆性和 V≠0，必某开环上正，于是再选较大 q 的面外给严格负。这个互斥无需拟合低频声速；例如不同热量组合可把 \(\widehat V(0)\) 恰消掉，却仍无法稳定全部有限物理波长。

## 三角层有限 Gaussian 类的稀疏端也不稳定

可再给任意有限 \(v(r)=\sum P_j(r^2)e^{-t_j r^2}\)（真实多项式、t_j>0、合并同热参数后不全零）的两端完整结论：稳定尺度集有离零和有限上界。短端由上述密堆定理；远端由最小 t_j 的非零最高次多项式项主导。若其首系数正，则对所有充分大 r 有 v'(r)<0，所有非零面外模负。若其系数负，则 v'>0，v''<0 且 \(|v''|/(v'/r)\to\infty\)。在最近邻壳，三角轨道投影下界 \(G_1\ge W(k)I/4\) 给严格面内负（非零 k）；更远壳除去第一壳指数后有统一指数小尾，按 \(\sum_Q N_Q Q \|H(a\sqrt Q)\|/6\) 除 W 界即可，幂因子无法抵消固定壳间距。由尺度连续性，半正的稳定尺度集合于是是 \((0,\infty)\) 内的紧集；结合上一有限性为有限个闭区间/点。此远端补论只针对有限 Gaussian 多项式，不外推到有对数周期曲率的尾势。混合正逆实幂若存在，短距主导最陡幂或其 log 多项式，不能用软势定理。

## 复算

python -B check_dense_limit.py

用解析 Gaussian Fourier/垂直公式，与一维、二维直接成对 Hessian 格和交叉校验；包含 Fourier 零频恰消的正、负两例。严格一般定理来自 Fourier 恒等式与 Riemann 极限。
