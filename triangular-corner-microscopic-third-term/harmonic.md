# 同色平移、相位对齐插值与纯谐波余量

符号和假设见[主文](README.md)。仅此处最小化竖向谐波，$f_v=N z_v\in[-B,B]$，平均为零。$Q_N(f)$ 记它在 $\mathscr E_N$ 单位的能量。离散和与连续积分均按全域取平均，傅里叶系数采用相应 Parseval 归一化。用 $q_j$ 表示三色时不要与吸引幂 $q$ 混同。

## 1. 把三套离散样本放在真实位置

$K\cdot v=2\pi j/3\bmod 2\pi$ 定义颜色 $j$。同色子格 $\Lambda_0$ 的倒格以 $\Lambda^*$ 为指数 3 子格。选其中心 Voronoi 基本区，边界任取不重复代表。允许的原波数为 $k+\nu K$，$k$ 在上述小区内，$Nk\in\Lambda^*$，$\nu=0,\pm1$。写 $F_\nu(k)=\widehat f(k+\nu K)$，$\chi_\nu=\mathbf1_{\nu\ne0}$，

$$
 L_\nu(k)=\tfrac12[\Lambda_{\tau_N}(k+\nu K)-\Lambda_{\tau_N}(\nu K)],\qquad
 Q_N(f)=\sum_{k,\nu}(N^2 L_\nu(k)-M^2\chi_\nu)|F_\nu(k)|^2 .
$$

由角点与原点严格正曲率、其余处正谱隙，$c|k|^2\le L_\nu(k)\le C'|k|^2$ 一致成立。这只用到[全幂域法向阈值](../triangular-heat-ratio/README.md)和 #195 的同一非退化假设。

取固定实偶径向 $C^\infty$ 乘子 $w$，小球支撑严格在小区内部，$0\le w\le1,\ w(0)=1,\ 1-w=O(|k|^2)$。取非负光滑小球函数的归一化自相关即可，其反变换非负。定义

$$
 q_j(X)=\sum_{k,\nu}w(k)F_\nu(k)e^{2\pi i\nu j/3}e^{iNk\cdot X},\quad X\in\mathbb R^2/\Lambda .
$$

这恰是以各色**真实样本** $f_v$ 在 $v/N$ 处放置原子测度，质量因子 $3/N^2$，再与傅里叶系数 $w(\xi/N)$ 的周期核卷积。展开颜色指示函数即得等式。由 Poisson 求和核非负，令每色数据恒 1 得权重和恰为 1。故 $|q_j|\le B$ 且 $\langle Z\rangle=0$。没有把同胞不同位置移到中心再做低通。特别地，

$$
 0\le\sum_{k,\nu}\chi_\nu|F_\nu|^2-\langle|W|^2\rangle
   =\sum_{k,\nu}(1-w^2)\chi_\nu|F_\nu|^2\le C'\sum_{k,\nu}|k|^2 |F_\nu|^2 .
$$

记 $H_N=N^2\sum |k|^2|F_\nu|^2$，$V=R^2-|W|^2$。对任意可行样本都有
$$
 Q_N+M^2R^2\ge(c-C'\delta^2)H_N+M^2\langle V\rangle. \tag{1}
$$
因而只要左端 $O(M)$，必有 $H_N=O(M)$，$\langle V\rangle=O(1/M)$。

## 2. 极小性给出比一般低能样本更强的高频控制

取 $Q_N$ 的一个盒内零均值极小点。令 $T_d$ 是同色格短周期向量 $d$ 的平移。平均 $(f+T_df)/2$ 可行，故

$$
 Q_N(f-T_df)=4[Q_N(f)-Q_N((f+T_df)/2)]\le0 .
$$

对同色子格六个最短向量求和并归一，得乘子 $D(k)$ 为 $|1-e^{ik\cdot d}|^2$ 的正倍数之和，满足 $D=|k|^2+O(|k|^4)$，在整个小区与 $|k|^2$ 可比。因此

$$
 \sum D(k)(N^2L_\nu-M^2\chi_\nu)|F_\nu|^2\le0,\qquad
 N^4\sum |k|^4 |F_\nu|^2\le C'M^2 H_N. \tag{2}
$$

由第 5 节的独立上界，极小点满足 (1) 的低能条件。故最后一式右端为 $O(M^3)$。特别地 $\langle|D_X^2 q|^2\rangle=O(M^3)$。将 $F$ 换成 $wF$，$Q_N$ 的变化至多 $C'\sum |k|^2(N^2|k|^2+M^2)|F|^2=O(M\delta^2)$。这一步没有把所有低能样本假设成极小点。

## 3. 物理符号与非三次余项

物理符号为
$$
 \Lambda_\tau(k)=p a^{-p-2}\sum_{v\ne0}
    \left(\tau |v|^{-q-2}-|v|^{-p-2}\right)(1-\cos(k\cdot v)).
$$
沿 $\Gamma$ 的二次余项为 $O(|k|^2 r_q(|k|))$。为此把余弦减去二次近似，误差至多 $C\min(|k|^4|v|^4, |k|^2|v|^2)$，以 $|v|=1/|k|$ 分壳。远离倒格点时符号光滑，乘上任意高次 $(1-e^{ik\cdot d})^j$ 把傅里叶系数变成 $j$ 阶有限差分，其尾为 $O(|v|^{-q-2-j})$。固定一个在角点处乘子不为零的原格向量 $d$ 即可。三重旋转使角点一次项为零、二次项各向同性。两角点的奇三次项相反，四次余项一致有界。又 $\tau_N-\tau_z=O(\delta^2)$，因为过零斜率严格正。

据此，对平滑后的 $Q_N$，取出 $\tau_z$ 的二次梯度能、**当期**质量和两角点三次项 $S_3$，余量为 $O(Mr_q(\delta))$。当 $2<q<4$ 时用 (1)、(2) 插值；在 $q=4$ 时把 $|k|\le\delta$ 和余部拆开，小段的 $|k|^2\log(1/|k|)$ 至多为 $\delta^2\log(1/\delta)$，大段的对数用 $\log(1/\delta)$；$q>4$ 直接用 (2)。也就是说

$$
 Q_N(f)+M^2R^2=
 \mathcal F(q)+S_3+O(Mr_q(\delta)),\qquad
 \mathcal F=\langle|\nabla q|_G^2+M^2 V\rangle . \tag{3}
$$

## 4. 不能丢掉的角点三次项

$S_3$ 在色坐标中是若干
$$
 \frac{c_{ijabc}}{N}\langle(\partial_a q_i)\partial_b(\partial_c q_j)\rangle,
 \qquad i\ne j,
$$
之和，系数一致有界。确实两角点相减在三色基下为纯虚反对称矩阵，配上三次单项式正好对应实的三阶导数，分部一次即得。单纯用一、二阶导数界只给 $O(M\delta)$，不足以识别短程幂的常数项。

设 $L=2\hat\sigma/\Omega$，$A=\mathcal F-LM\ge0$。对任意空间方向，令 $i_*$ 是中位颜色，在 $|x|<B$ 处（$x$ 是[主校准坐标](../triangular-corner-finite-wall-threshold/README.md)）有正交分解
$$
 |\partial q|_G^2=h|\partial x|^2+
       |\partial q-e_{i_*}\partial x|_G^2 ,
$$
$e_{i_*}$ 在此为三维色空间标准基。截断区用 $\partial x=0$。因标量能量已至少为 $LM$，全余梯度的平方积分至多 $C A$，故对任意两异色、任意方向
$$
 \langle\min(|\partial_a q_i|,|\partial_c q_j|)^2\rangle\le C A.
$$

关键是周期积分能把小的那一个放在零阶因子上。对标量 $u,v$ 取
$\Psi(u,v)=u\,\mathrm{clip}(v,-|u|,|u|)$。若 $|u|\ge|v|$，则 $u\partial v-\partial\Psi=-v\partial u$；否则 $\Psi=\operatorname{sgn}(v)u|u|$。在分支交界上用对应梯度几乎处处相等。于是
$$
 |\langle u\partial v\rangle|
 \le 3\|\min(|u|,|v|)\|_2(\|\nabla u\|_2+\|\nabla v\|_2).
$$

取 $u=\partial_a q_i,v=\partial_c q_j$，由 (2) 得 $|S_3|\le C M^{3/2}\sqrt A/N\le A/2+C'M\delta^2$。结合 (3) 给出所需下界，且 $A=O(Mr_q(\delta))$。

## 5. 用全体平移的均值给出上界

沿 [#193](../triangular-corner-microscopic-deep-stripe/README.md) 的三色条带，取一活动色 $x$ 和两常色 $B,-B$，两墙为满足 $h|x'|^2=M^2 v(x)$ 的截断正弦，两个平台等宽。将法坐标按 $[0,\Omega)$ 上任意平移。每条水平格行三色等量，半周期反号且 $6\mid N$，故每一个平移的原子采样都严格满足位移与零均值约束。

对平移取平均，离散抽样的混叠交叉项全部消失。具体说，连续法向模 $\xi=2\pi l/\Omega$ 在三条切向通道 $0,\pm K$ 进入原符号 $\Lambda_{\tau_N}(\nu K+\xi n/N)$，$n$ 是法向。切向相位互异使三通道离散正交，每个非恒定模的各通道系数绝对值为 $|\widehat x(l)|/3$；不同 $l$ 的法向混叠经平移后正交，零模保留完整三色常数。因而精确质量与连续同值，奇三次项恰相消。无需限制连续频率在离散主带内。

$\sum \xi^2|\widehat x|^2=O(M)$，$\sum\xi^4|\widehat x|^2=O(M^3)$。小波数处依第 3 节，大波数 $|\xi|/N$ 离开小球时，完整符号有界，减去常、二次项后按 $C|\xi/N|^4$ 控制。故平移平均的 $Q_N+M^2R^2$ 为 $LM+O(Mr_q(\delta))$。至少一个合法平移不高于平均。证明至此给出纯谐波的两侧估计。
