# 机械临界 λ=1 也可去掉 L⁴ 人为切：保固定投影均值四次与光学 Sobolev Gaussian 尾

取前稿同一原无截断 Mie、严格非退化窗口及 \(3\mid N\)，固定机械临界 \(\lambda=1\)。真实原势局部 Gibbs，联合 \(\sqrt\epsilon N\log N\to\Theta<\infty\)、\(\Delta=\eta\sqrt{\epsilon\beta}/(cN)\)，去三平移。只给定自然 sup 盆 \(\|\mathbf u\|_\infty\le A/N\)（A 固定、足够大），已核验的精细 moving-basin 概率趋1，故同样真联合色幅律
\[
  p(X)\propto\exp[-|X|^4-(\eta+4s_\Theta^2)|X|^2],\qquad
  s_\Theta^2=(2\pi\sqrt\beta/(|\mathrm{BZ}|\,C))\Theta .
\]
变维硬竖场仍和自身平层 Gaussian 的产品 TV 相合。此前 λ<1 自然盆用了严格局部 quartic \(1-\lambda\) 的余量，在临界不能复用；本稿的补数依赖**全体 h+v 的均值四次**和光学场正确的有限胞 **ℓ²→ℓ⁴** Gaussian Lipschitz。仍缩小 A/N 盆；不推出固定半径的热吸引域或全结构相变。

## 1. 让 Young 误差趋零，不牺牲宏观均值项

使用 λ<1 当时的 smooth 低口袋划分与 \(\rho_N=(\log N)^{-b}\)，\(b\) 取固定够大（对 \(q-2\) 很小也合法）。这次把上拟合/Young 损失预算选 \(\gamma_N=(\log N)^{-1/4}\)。在同一低波矩阵，
\[
\tfrac12 \|H_\parallel^{-1/2}\ell_0\|^2
   =\beta \left[\sum|w|^4-n(\overline{|w|^2})^2\right]
      +O(\rho_N^{\min(q-2,1)}\|w\|_4^4).
\]
**不可**先以更粗的 \(\beta\|w\|_4^4\) 全部吸收，因那样丢失正均值项。误 \(\ell-\ell_0\)、光学/普通部件四次和混合竖横四次，借 Young 至多花 \(C\gamma_N\|w\|_4^4\)；代价普通竖 \(\le C\gamma_N^{-3}\|\nabla z_{\rm reg}\|_4^4\)、水平 \(\le C\gamma_N^{-1}\|\nabla u\|_4^4\)。这些幂是由三次光学一次普通 Young 产生的最坏预算，纯源误平方相同。其它 \(\rho_N\) 尾与 \(\sup O(1/N)\) 都更小。水平移位 \(\gamma_3\) 的 dyadic Gaussian 指数估计保留；底层新增期望 \(\gamma_N^{-1}n\epsilon=O((\log N)^{-7/4})\)，尾 quartic/平方比至多 \(C\gamma_N^{-1}/N\to0\)。水平仍以精细梯度切的坏事件指数小作比较。色均值 quartic 由 \(\bar v=0\) 给 \(\beta n\overline{|w|^2}^2/\epsilon\ge |X|^4\)；\(\gamma_N\|w\|_4^4/\epsilon\le C\gamma_N|X|^4+C\gamma_N\|v\|_4^4/\epsilon\)。热二次完成平方仅耗固定比例 mean quartic 加常数。故真竖未归一密度上界为
\[
C e^{-|X|^4/4}\exp\!\left[
  C\gamma_N \|v\|_4^4/\epsilon+
  C\gamma_N^{-3}\|\nabla z_{\rm reg}\|_4^4/\epsilon+
  C|\Delta|\|\nabla z_{\rm reg}\|_2^2/\epsilon\right]
\]
乘可由自然 sup 盆推出的各场 L⁴ 截断（半径 \(O(N^{-1/2})\)）。上界在参考 Gaussian×dX 下有任固定次的一致可积质量，以下关键处理光学项。

## 2. 为什么光学不应使用 ℓ²→ℓ² 的坏常数

在 \(N\Lambda\) torus，均值零每分量的分片线性插值给
\[
 \|v\|_{\ell^4}\le C N^{1/2}\|\nabla_\Lambda v\|_{\ell^2}.
\]
元素三角上梯度/节点 L⁴ 范数等价、均值仍零；缩到单位环面后用通常 \(H^1\hookrightarrow L^4\)，梯度 L² 在二维尺度不变而 L⁴ 带 \(N^{1/2}\)。此处 v 是 K,K′ 的**包络**（色常零模已移 h），其 Gaussian 精确协方差符号近 K 的逆被 \(C\epsilon/|\Delta k|^2\) 支配，故 \(R_o=\|v\|_4\) 的 whitened Lipschitz \(\le C\sqrt{\epsilon N}\)，不是 \(C N\sqrt\epsilon\)。同时 \(E R_o\le C N^{1/2}\sqrt{\epsilon\log N}\)（此 \(N^{1/2}=n^{1/4}\) 来自四范数）。在均值的固定倍以内，\(\gamma_N R_o^4/\epsilon=O(\gamma_N n\epsilon(\log N)^2)\to0\)。在 dyadic 外尾 \(R_o\sim r\le A'/\sqrt N\)，Gaussian 负指数为 \(\gtrsim r^2/(\epsilon N)\)，正的四次权相对最多 \(C\gamma_N N r^2\le C'\gamma_N\to0\)。首个倍尾的负指数 \(\gtrsim\log N\)。因此截断的光学指数四次任固定幂期望≤1+o(1)；若错用光学 ℓ² op norm，就只能得到无效或更苛温标。

普通竖硬场 \(R_r=\|\nabla z_{\rm reg}\|_4\) 的 Lipschitz \(\le C\sqrt\epsilon/\rho_N\)、均值 \(O(N^{1/2}\sqrt{\epsilon\log\log N})\)，情况同前稿。此时底层 exponent \(\gamma_N^{-3}n\epsilon(\log\log N)^2=O((\log N)^{-5/4}(\log\log N)^2)\to0\)；尾比 \(\gamma_N^{-3}/(N\rho_N^2)\to0\)。Δ 的 regular 二次 Gaussian trace/op 仍使任固定指数矩趋1。这三类上界可用 Hölder，不要求两个竖坡 Fourier 滤波后独立。

## 3. 真实测度比较与边界

旧精细盆在 Gaussian 参考下的高概率，配合 §1 一致可积支配与已拥有的正归一，推出自然盆中其概率趋1。对水平需同样截掉超过原梯度切的 dyadic 部分，竖精细盆以内条件均值小如旧稿，故遗漏也趋0。不把 \(\lambda=1\) 错约成「严格光学局部 quartic」；有效控制来自光学 mean-zero Sobolev 与固定投影均值项。对 \(\lambda>1\) 正四次局部项有固定负比例，\(\gamma_N\) 吸收策略不能照抄；较大盆的实际逃逸先前已有严格反例。所有结论仅在给定缩小的自然盆和有限 Θ；没有证不受限热态或临界 relaxation 的真实热相变。

## 复跑

python -B check_critical_basin.py

核十五组 gamma_N 尾的完整幂关系及 3375 个有限元 L⁴ 单元恒等。真正 ℓ⁴ 尾和 Gibbs 上界是前稿逐键比较、分片线性 Sobolev 与此处 dyadic Gaussian 支配，复跑不推其他边界。
