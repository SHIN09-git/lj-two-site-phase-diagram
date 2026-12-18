# 三色角点的 Hessian 消去：真实局部 Gibbs 形貌温窗再增 \(\sqrt{\log N}\)

保留确定性 Γ 极限及上一频谱切片定理的全部约束。本文证明同一个真实微观 Gibbs 强 \(L^2\) 大偏差在更宽充分窗口成立：
\[
                \epsilon_N N^3\sqrt{\log(2+N)}\ \longrightarrow 0 .
\]
指数速度仍为 \(1/(\epsilon_N N^2)\)，速率仍为 \(\mathcal G-\min\mathcal G\)。新覆盖例 \(\epsilon_N=N^{-3}(\log N)^{-3/4}\)。此不是必要温度，也没有到达 Ginzburg 温标。

关键不是尝试忽略高维熵，而是给无截断真实 Hessian 偏差多取得半个谱幂的混合二次型界。记 \(Q(v)=v^TH_{\rm flat}v\) 为临界平层全 Hessian（允许软零模），\(x\) 为 A/N 确定盆内背景，则有
\[
 |\langle v,(\nabla^2 F_N(x)-H_{\rm flat})v\rangle|
 \ \le \frac{C}{N}\left[Q(v)+\|v\|_2\sqrt{Q(v)}\right]
        +\frac{C}{N^2}\|v\|_2^2.                                      \tag{1}
\]
不能把 \(\|v\|\sqrt{Q(v)}\) 无故换成 \(\langle v,H_{\rm flat}^{1/2}v\rangle\)；两者的 Cauchy 不等式恰是反方向。这里用全局 Young 取得正确比较，再计其谱迹。

## 1. 逐键真实 Hessian 及两谷消去

令 \(u,z\) 为背景水平/竖直场，\(a,b\) 为测试场。Taylor 三次只有全水平与一水平两竖直（竖镜像）。全水平测试两次水平键差，可用真纵横谱正性控制，给 \(C Q(v)/N\)；混合项若背景为竖直差，两个测试中一个水平梯度，给 \(C\|v\|\sqrt{Q(v)}/N\)。余项系数由 \(\|x\|_\infty^2=O(N^{-2})\) 或 detuning 控制，为 \(C\|v\|^2/N^2\)。

剩下的项，吸收常数，是 \(\sum_{R,x} b_R (R\cdot \Delta_Ru_x)(\Delta_R b_x)^2\)，\(b_R\) 随真实距离径向，且 \(\sum_R |b_R|\,|R|(1+|R|)<\infty\)（三次中央对势导数；q>2）。将测试竖场分为 Γ、K± 两固定窄口袋与正隙余部。任何含 Γ 键差或正隙余部的积至少有一个 \(O((1+|R|)\sqrt{Q})\) 的因子。只剩两光学谷；写
\[
 b_\sigma(x)=e^{i\sigma K\cdot x} w_\sigma(x),\quad
 \Delta_R b_\sigma=e^{i\sigma K\cdot x}
   [c_\sigma(R)w_\sigma(x)+e^{i\sigma K\cdot R}\Delta_R w_\sigma(x)] .
\]
\(c_\sigma(R)=e^{i\sigma K\cdot R}-1\)。包络键差也 \(O(|R|\sqrt Q)\)，可舍去其出现的项（估计误差，不丢实际项）。剩下乘积同色或异色 m=σ+σ′。将 \(\Delta_R\) 移到 \(e^{imK\cdot x}w_\sigma w_{\sigma'}\)，高相位那一项的系数包含
\[
 \sum_R b_R R\,c_\sigma(R)c_{\sigma'}(R)(e^{-imK\cdot R}-1) .
\]
异谷 m=0 自身为零；同谷整个**向量**自旋一系数在 \(R\) 的 C3 轨道上各标量相同、三向量和为0。余下的包络积差用离散乘积法及 Cauchy 界，仍为 \(O(|R|\|b\|\sqrt Q)\)。q>2 的绝对权保证无截断换和；这一消去不能只在首壳做。即得到 (1)，包括光学常模、任意测试向量和二者的混合，不是背景也必须光滑的陈述。

## 2. 用 (1) 改进频谱切片

写 \(L=\log(2+N)\)。把 (1) 的混合项 Young 比较为 \((C\sqrt L/N)Q(v)+[C/(N\sqrt L)]\|v\|^2\)。选择阈 \(T/(N\sqrt L)\)、T 固定足够大，高块一致比较矩阵
\[
 D_H=(1-C\sqrt L/N) H_H-C/(N\sqrt L)\,{\rm Id}.
\]
连同高块正定（大 N），这给相对 Gaussian 行列式 log 代价
\[
 O\!\left(N^2 \sqrt L/N+
    \operatorname{tr}H_H^{-1}/(N\sqrt L)\right)=O(N\sqrt L).
\]
低硬秩 \(O(N/\sqrt L)\)，对其只付原固定 Gaussian 比例；高切片约束最小的强凸、低切片 inf Γ 上界和软体积原样。原宽抽取与新切片抽取的指数等价：有限能遗漏范数 \(O(L^{1/4}/\sqrt N)\)，大高场的高切片高最小与高 Gaussian 尾两路都得到比原速度大 \(N/\sqrt L\) 倍的指数惩罚。Hessian 比较不仅在切片中心：在任意合法连线全成立，故不需未经证明的局部行列式积分替代。

平滑恢复下界继续先逐样本扣掉硬参考二次。对硬 Gaussian，\(\mathbb E\|Y\|^2=O(\epsilon_N N^2 L)\)、\(\mathbb E Q(Y)=O(\epsilon_N N^2)\)，用 (1) 后未被扣除的真实余项期望 \(O(\epsilon_N N\sqrt L)=o(N^{-2})\)。线性力 SD 和 cap 接受仍与旧证明相同。于是相对配分及 LDP 全继承。这里不声称温窗最佳；低模秩、参考体积和高维熵的归一必须同时保留。

复验：python -B check_cancelled_hessian_ldp.py；有限壳 exact 相位轨道验证与标度交叉，不能替代无穷权的解析绝对和。
