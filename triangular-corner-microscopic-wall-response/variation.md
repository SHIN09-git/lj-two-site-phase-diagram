# 在真逐点球帽下向两个方向比较

沿用[切片和式 (7)](profiles.md)。我们将同一套竖向样本略微放大，或为加入水平位移而略微收缩。两种操作都可能破坏零均值。以下给出一个不付主阶代价的修复。

## 1. 局部乘法扰动与均值修复

设 $\eta_v$ 为一致有界的实格函数，且

$$
 H_N(\eta)=O(M),\qquad M\langle|\eta|\rangle_N=O(1).
$$

设三色分片场均以同一实函数 $\eta(X)$ 逼近，$\|\eta_i^{\rm pc}-\eta\|_{L^1(d\mu)}\to0$，$\|\eta\|_\infty\le C$。这里 $\eta(X)$ 可依赖 $N$。令 $g_v=(1+\eta_v/M^2)f_v$。假设 $g$ 满足目标竖向帽，且该帽的可用高度至少 $3B/4$（应用中为 $B$ 或 $B-O(M^{-2})$）。取非负 Lipschitz 函数 $\Phi$，支撑在 $(-B/2,B/2)$，在零附近严格正，置

$$
 f_v'=g_v+c_N M^{-2}\Phi(g_v),\qquad
 c_N=-\frac{\langle\eta f\rangle_N}{\langle\Phi(g)\rangle_N}.
$$

分母乘 $M$ 有严格正极限。具体地，

$$
 M\langle\Phi(g)\rangle_N\longrightarrow
            \frac{2}{3\Omega}\int_\mathbb R\Phi(x_0(s))ds .
$$

若两堵墙的符号相反，其积分一样。为证该式，先看
$M\langle B^2-f^2\rangle_N\le \int\sum_i(B^2-q_i^2)/3\,d\mu=O(1)$。前一不等式因 $w$ 缩小平方范数，后一估计由 $V\ge(2/9)\sum_i(B^2-q_i^2)$。$g$ 与 $f$ 的差的缩放 $L^1$ 为 $O(M^{-2})$。故 $\Phi(g)$ 和 $\Phi(q_i)$ 所用集合的 $\mu$ 测度有界，可以用分片 $L^2$ 逼近和 Cauchy 转成 $L^1$。再用 (5)，管外 $|\Phi(q_i)|\le C V$，即得。于是 $c_N=O(1)$，最终样本满足帽且均值精确为零。

以 $b=\eta f+c_N\Phi(g)$ 用式 (7)。其两个界由同色键差的乘积估计、Lipschitz 性和上面的支撑估计给出。右侧可将 $b^{\rm pc}_i$ 换成 $\eta q_i+c_N\Phi(q_i)$，因为括号一致有界，$\eta$ 在 $L^2(d\mu)$ 有界，分片误差如上。写

$$
 R_i^{\rm var}=(q_i-Z)/3+(G[(q^0)''])_i,\qquad
 k_N(X)=8/9-\tfrac29[\mathbf1_{|s|<a_0}].
$$

$k_N$ 在双覆盖的各墙内取 $2/3$，其余为 $8/9$。在单墙上，活动色反力 $2x_0/9+h x_0''$ 恰为零，另两色上 $\Phi$ 为零。管外仍用 $\Phi(q_i)\le C V$。故修复项的积分趋零。另一方面，

$$
 \sum_i R_i^{\rm var}q_i
   = R^2-V+q\cdot G[(q^0)'']
   = B^2 k_N+o_{L^1(d\mu)}(1).
$$

在墙内最后的导数项按剖面等于 $h x_0 x_0''=-2x_0^2/9$，两固定色的交叉因符号相反消去。在墙外直接用 (5)。总之，

$$
 M[Q_N(f')-Q_N(f)]
     =-2B^2\int k_N\eta\,d\mu+o(1). \tag{8}
$$

## 2. 下界中把竖向余量变为水平代价

设 $(U,f)$ 是[式 (4)](expansion.md)所述低能样本。记 $Y=M\widetilde U$，则

$$
 \|\mathcal D Y\|_{L^2(d\mu)}=O(1),\qquad
 \|(MU)_i^{\rm pc}-Y\|_{L^2(d\mu)}=O(\delta/\rho)=o(1).
$$

第一式用 (3)，第二式先看全格样本，乘子给滤波平方损失至多 $C H/(N\rho)^2$，分到每色只多固定倍，再用小胞平移界。缩放后取平方根得到 $C M^{3/2}\sqrt H/(N\rho)$。此处并未得到 $Y$ 在全域的 $L^2(d\mu)$ 界。

记 $T_K$ 为欧氏投影到半径 $K$ 的闭球。对固定 $A>a_0$，令 $\mathcal T_A$ 为各切片中心放大半径 $A$ 的管之并。下面证明对任意固定 $K>0$，

$$
 M(Q_N(f)-Q_N^*)\ \ge\
    \int_{\mathcal T_A} k_N|T_K Y|^2\,d\mu-o(1). \tag{9}
$$

构造在物理环面上取值的截断，无须知道中心的横向光滑性。取一维非负光滑紧支核 $\psi$，在 $[-A-a_0,A+a_0]$ 恒为 1，定义

$$
 S(X)=\int_\mathbb R\psi(r) V(X-r n/M)\,dr,\qquad
 \chi=\theta(S).
$$

$\theta$ 光滑，值在 $[0,1]$，在 $[0,c/4]$ 为 0，在 $[c/2,\infty)$ 为 1，其中 $c=\int v_0>0$。由 (5)，$S-[\psi*v_0]\to0$ 于 $L^1(d\mu)$ 和 $L^2(d\mu)$，所以 $\int_{\mathcal T_A}(1-\chi)d\mu=o(1)$。$S$ 有界，$\int S\,d\mu=O_A(1)$，$\|\mathcal D S\|_{L^2(d\mu)}=O_A(1)$。它仍是带限场，色样点上的平均和差分界直接由正交得到。因此 $\chi$ 及其离散样本有缩放测度有界的支撑，$\chi(v/N)$ 的分片场与 $\chi$ 的 $L^2(d\mu)$ 差为 $O_A(\delta)$。

取

$$
 \eta_v=\chi(v/N)|T_K(M U_v)|^2/(2B^2),\qquad
 \eta(X)=\chi(X)|T_K Y(X)|^2/(2B^2).
$$

上述支撑与 $L^2$ 界给所需 $L^1$ 逼近，$H_N(\eta)=O_{A,K}(M)$ 用 $\chi$ 的差分界、投影的 Lipschitz 性和 $M^2 H=O(M)$。由于 $\eta_v/M^2\le |U_v|^2/(2B^2)$，由 $(1+t/2)\sqrt{1-t}\le1$ 可知 $g$ 满足去掉水平位移后的 $B$ 帽。用 (8) 与 $Q_N(f')\ge Q_N^*$ 即得 (9)。

特别地，由 (4) 和 $k_N\ge2/3$，存在与 $A,K$ 无关的常数，使

$$
 \limsup_N\mu(\mathcal T_A\cap\{|Y|>K\})\le C/K^2. \tag{10}
$$

这里先对每一固定管和截断取上极限。没有将未知的全域位移二阶矩直接换成截断矩。
