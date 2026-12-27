# 如何用墙的剖面测试真原子第一变分

只需[竖向谐波](../triangular-corner-microscopic-third-term/harmonic.md)的近极小序列 $Q_N(f)-Q_N^*=o(M)$。保持盒约束和零均值。取

$$
 d\mu=M\,dX/\Omega,\qquad \mathcal D=\nabla/M.
$$

用 $\mathcal D_n,\mathcal D_t$ 表示法向与切向缩放导数。下文 $L^r(d\mu)$ 不再按总质量归一。$q$ 仍为[式 (2)](expansion.md)所用的**固定**小带宽正核插值。

## 1. 一阶能量无损

有 $H_N(f)=O(M)$。先把插值乘子换成 $w(k/\rho)$，$\rho=\sqrt\delta$，所得场记 $q^\rho$。在其支撑上原正符号 $L_\nu(k)$ 与 $b_\nu|k|^2$ 的相对误差一致趋零，$b_0=C_Z/2,\ b_\pm=C/2$。负质量滤波损失至多 $C\delta^2 H_N(f)/\rho^2=o(M)$。因此

$$
 \begin{aligned}
 Q_N(f)+M^2 R^2\ \ge\
 &\ \mathcal F(q^\rho)+
 c N^2\sum_{k,\nu}(1-w(k/\rho)^2)|k|^2|F_\nu(k)|^2-o(M),\\
 &\mathcal F(q)=\langle|\nabla q|_G^2+M^2 V(q)\rangle,\qquad
 G=\tfrac C6 I+\tfrac{C_Z-C}{18}\mathbf1\mathbf1^\top .
 \end{aligned}
$$

这里 $G_{ii}=h$。[连续校准](../triangular-corner-finite-wall-threshold/README.md)给 $\mathcal F(q^\rho)\ge LM$，$L=2\hat\sigma/\Omega$，左端为 $LM+o(M)$。故剩余正能为 $o(M)$。特别地，任意固定小球外的 $H_N(f)$ 均为 $o(M)$。再用固定 $w$：梯度二次近似的误差和滤波所损梯度都为 $o(M)$（任意小球内用相对误差，外部用刚得的界），质量误差为 $O(M\delta^2)$。故

$$
 \mathcal F(q)=LM+o(M).
$$

没有对非谐波极小点使用同色平移的二阶矩估计。

## 2. 把极限剖面放回每一条切片

按[等号分类](../triangular-corner-deep-detuning-selection/README.md)，可沿子列选定条带方向、相邻两阱及极限平移。用 $1\times2\Omega$ 矩形双重覆盖环面，坐标为切向 $t$ 与法向 $z$，积分用 $M\,dt\,dz/(2\Omega)$。法向圆周上有四次交替跳跃。沿用[谱稿第 1 节](../triangular-corner-microscopic-third-term/spectrum.md)中仅需 $\mathcal F/M\to L$ 的切片部分。在每个正常切片上，选四个过零点 $z_j(t)$，在相应跳跃的互不相交小邻域内。可取该邻域内距极限跳点最近的标量零点，平局取左者；无零点时用极限跳点。由连续性选择可测，且中心保持正间距。

用 $[b]$ 表示在各中心放置 $b_j(M(z-z_j(t)))$ 再求和的场。$b_j$ 固定紧支，取法向周期延拓。若相同就只写一个 $b$。这些比较场只需在双覆盖上定义。对所有足够大的 $M$，

$$
 \int |[b]|^r\,d\mu=\frac1{2\Omega}\sum_{j=1}^4\int_\mathbb R |b_j(s)|^r\,ds,
 \qquad \mathcal D_n[b]=[b'] .
$$

导数式用于 $H^1$ 剖面或分布意义。不会对中心 $z_j(t)$ 作切向微分。设 $q^0_j(s)$ 为各段的三色墙，除固定两色 $\pm B$ 外，活动色依次取 $x_0$ 或 $-x_0$。导数紧支。整个法向管 $|M(z-z_j)|\le A$ 上，$q$ 与相应 $q^0_j$ 在 $L^r(d\mu)$ 中之差对每个固定 $A$ 和有限 $r$ 趋零，且

$$
 \begin{aligned}
 \mathcal D_t q&\longrightarrow0,\qquad
 \mathcal D_n q-[(q^0)']\longrightarrow0 &&\text{于 }L^2(d\mu),\\
 V-[v_0]&\longrightarrow0 &&\text{于 }L^1(d\mu)\ \text{及 }L^2(d\mu).
 \end{aligned}\tag{5}
$$

确实每片沿子列有剖面强收敛，单墙已经花完相应能量，法向切片能在 $t$ 上一致可积。对没有在小管里取到零点的例外切片，其测度与总能贡献均趋零。固定宽度管内 $q$ 有界，故可用支配收敛。对外尾先扩管，因极限导数与 $v_0$ 紧支且总能无损便得 (5)。这正是[连续切片证明](../triangular-corner-finite-wall-threshold/smooth.md)与谱稿中的一阶结论。

特别地，对[四次能量](expansion.md)，只要 $Q_N(f)-Q_N^*=o(M)$，就有

$$
 M(P_N-\beta_N R^4)
 =\beta_N\int(V^2-2R^2V)d\mu+o(1)
 \longrightarrow\frac2\Omega P_* . \tag{6}
$$

当水平冻结时，用 $Q_N^*$ 本身取上界、用 (4) 和 $Q_N(f)\ge Q_N^*$ 取下界，已得主文首式。

## 3. 只对第一因子分部

对格函数 $b$ 用 $b^{\rm pc}_i(X)$ 表示在色 $i$ 的实际样点上取值、在这些点的同色平移小胞内取常数的三色场。每个小胞直径 $O(1/N)$。记 $b^w$ 为与 $f$ 同法插值所得场。若 $H_N(b)=O(M)$，

$$
 \|b^{\rm pc}-b^w\|_{L^2(d\mu)}\le C\delta,\qquad
 \|\mathcal D b^w\|_{L^2(d\mu)}\le C .
$$

前者由离散 Parseval 比较样点的滤波差，再对小胞内平移使用带限正交。特别地 $f^{\rm pc}-q\to0$ 于此范数。

对任意实格扰动 $b$，假设

$$
 H_N(b)=O(M),\qquad M\langle b^2\rangle_N=O(1).
$$

则

$$
 M[Q_N(f+M^{-2}b)-Q_N(f)]
 =-2\int\sum_i
   \left(\tfrac{q_i-Z}{3}+(G[(q^0)''])_i\right)b^{\rm pc}_i\,d\mu
       +o(1). \tag{7}
$$

这是二次型恒等式的渐近版，不假定 $f$ 为无约束驻点。具体证明如下。

* 纯扰动项为 $M^{-3}Q_N(b)=O(M^{-2})$。双线性项中的正部分，因 $f$ 在固定小球外的 $H_N$ 是 $o(M)$，可换成 $2\int \mathcal D q:G\mathcal D b^w\,d\mu+o(1)$。同第 1 节用任意小球与 Cauchy，误差第二因子只需 $H_N(b)=O(M)$。
* 用 (5) 将第一因子换成法向剖面，沿每片分部得到 $-2\int (G[(q^0)''])\cdot b^w\,d\mu$。墙剖面一阶导数连续，在端点为零，故二阶导数没有点质量。现在可将 $b^w$ 换成 $b^{\rm pc}$。
* 负质量项为 $-2M\sum\chi_\nu\operatorname{Re}(F_\nu\overline{\widehat b_\nu})$。在第一因子插入 $w$ 的代价至多 $C M N^{-2}\sqrt{H_N(f)H_N(b)}=O(\delta^2)$。结果恰是用 $(q_i-Z)$ 的**真实样点值**乘 $b$ 的离散平均再乘 $-2M$。把前者延为分片常量后与连续场的 $L^2(d\mu)$ 误差为 $O(\delta)$，故用 $M\langle b^2\rangle_N=O(1)$ 得 (7)。这里保留了每色面积权 $1/3$。

最后这一步避免让不趋零的体相背景去乘一个只在 $L^2(d\mu)$ 中小的误差。
