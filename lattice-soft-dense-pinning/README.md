# 垂直基底弹簧能否救回密堆平层？精确阈值与稠密极限

在上一规则径向软势的 Bravais 平层模型加入**竖直**谐波基底，每粒子能量 \(\frac12\kappa|z|^2\)，\(\kappa\ge0\)。它只移位面外谱，不改面内。记 \(\psi(x)=v'(|x|)/|x|\)，Ω 为单位原格胞，\(\kappa_{\rm req}(a)=\max_{k\ {\rm in\,BZ}}[-D_{\perp,a}(k)]\)（包含 k=0，故非负）。则对实径向非零 Schwartz 势：
$$
\Omega a^d\kappa_{\rm req}(a)
=\sup_{\xi\in\mathbb R^d}\widehat\psi(\xi)-\widehat\psi(0)+O(a^m)
$$
对任意固定 m>0 都成立。该极限是**全波矢统一**，不是只对某个固定物理波长的 Riemann 极限。若 \(\widehat V(q)<0\) 某 q>0，充分密时无论 κ 多大，纵向负模仍在，无法靠垂直基底稳定全谱。

## 统一 Fourier 证明

用中心倒格 Voronoi BZ。Poisson 直接给
$$
\Omega a^d D_{\perp,a}(k)=
\sum_G\widehat\psi(G/a)-\sum_G\widehat\psi((k+G)/a).
$$
任何 k 落在该胞、G≠0 时，\(|k+G|\ge|k|\)，又由三角不等式 \(|k+G|\ge|G|/2\)。Schwartz 尾于是使两组 G≠0 的总误差在整胞同时 O(a^m)（先用次数大于 d 和 m 的衰减）。令 BZ/a 增大；若 \(\sup\widehat\psi\) 在有限 ξ 取到，小 a 时直接采到，若只在无穷逼近，则 supremum 必为0，选任何固定非零 BZ k，把 \(\hat\psi(k/a)=O(a^m)\) 补齐取最大值的下边。于是得到全局阻尼门槛。注意只有面外模式被加 κ，不能把面外正误当成总正。

## 三角正 Gaussian 混合有每个 a 的精确阈值

设 \(v(r)=\sum_j A_j e^{-t_j r^2}\)，所有 A_j,t_j 正（也允许满足绝对收敛的正混合做积分）。在三角层，纯热面内 \(T_s(k)\) 对每个非零 k 均正定：前稿 \(T_s/L_s\) 严格 Loewner 增并在 s↓0 趋零。角点 \(K,K'\) 严格最大化每个 \(S_s(k)\)（热差比单调且 s↓0 的比为1）。因此**全部谐波半正的精确条件**为
$$
\kappa\ge\kappa_c(a)=2\sum_j A_j t_j S_{a^2t_j}(K).
$$
等号仅两个角点面外软化；平移面内另计。有限环不采样 K 时实际所需门槛可更低。

对有限混合的两端还有精确首项。设 t_+、t_- 为最大、最小热参数，A_+、A_- 是各自同参数项系数和，\(r_K=\min_G|K+G|\) 为角点物理倒格距离归一（单位最近邻）。密堆 a↓0：
$$
\Omega a^2\kappa_c(a)=2\pi\sum_j A_j
-6\pi A_+\exp[-r_K^2/(4t_+a^2)]\,[1+o(1)].
$$
因为在角点有三个最近倒格点，原点去零后最近 G 严重更远；最高 t 决定最慢指数校正。稀疏 a↑∞：
\(\kappa_c(a)\sim 18 t_- A_- e^{-t_- a^2}\)，因为角点六个第一壳各权 3/2、最低 t 的热尾最慢。该基底是明确的模型修复量，不把 κ 解释成真实材料的拟合工艺参数。

## 复算

python -B check_pinning.py

高精度倒格角点的首个指数修正；对有符号 Gaussian 的有限物理 q 峰值，用独立直格和验证密堆归一。
