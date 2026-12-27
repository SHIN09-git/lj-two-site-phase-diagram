# 第一个格点修正严格为负，三个窗口都不能再放宽

沿用[主文](README.md)的真光学质量 $M^2$、$\delta=M/N$、$r_q$ 和全部假设。令 $L=2\hat\sigma/\Omega$。下面对整个 $M\to\infty,\ \delta\to0$ 给出

$$
 \min Q_N=-M^2R^2+LM-\mathcal D_q M r_q(\delta)+o(Mr_q(\delta)),
 \qquad \mathcal D_q>0 . \tag{4}
$$

这里 $Q_N$ 只保留面外二次。由[非线性分离](nonlinear.md)，全原势有

$$
 \boxed{\min\mathscr E_N=-M^2R^2+LM+\beta R^4
       -\mathcal D_q M r_q(\delta)+o(1+M r_q(\delta)).} \tag{5}
$$

因此扣掉头两项后趋于 $\beta R^4$ **当且仅当**主文对应的质量条件成立。若 $M r_q\to d>0$ 有限，常数要减去 $d\mathcal D_q$。若 $M r_q\to\infty$，余量首项是负的格点修正，(5) 不再辨认常数精度。反向的必要性按子列取 $M r_q$ 在 $(0,\infty]$ 内的极限即可。

[另一条计算路线](rows.md)对真实平移平均条带求行和，给出与本式的数值对照。

## 1. 数值所需的常数

置 $D_\tau=p a^{-p-2}$，$D_z=D_{\tau_z}$。写 $Z_u=\sum_{v\in\Lambda\setminus0}|v|^{-2u}$，$E_u=(1-3^{-u})Z_u$，$S_t=3^{-t/2}Z_{t/2}$ 是同色非零格的 $|v|^{-t}$ 和。定义

$$
 h(\tau)=\frac{D_\tau}{24}(\tau S_q-S_p),\quad h=h(\tau_z),\quad
 \omega^2=\frac2{9h},\quad
 d(s)= B\omega\cos(\omega s)\mathbf1_{\{|\omega s|\le\pi/2\}}.
$$

这是单墙活动色的放大导数。取非归一连续傅里叶变换 $\widehat d(u)=\int d(s)e^{-ius}ds$，记
$$
 I_\gamma=\frac1{2\pi}\int_{\mathbb R}|u|^\gamma|\widehat d(u)|^2du,\qquad
 I_0=\frac{\pi B^2\omega}{2},\quad I_2=\omega^2 I_0 .
$$

* $2<q<4$ 时，$\mathcal D_q=L_q I_{q-2}/(9\Omega)$，其中
$$
 L_q=\frac{D_z\tau_z}{\Omega}
       \frac{\pi\Gamma(-q/2)}{2^q\Gamma(1+q/2)} .
$$

* $q=4$ 时，$\mathcal D_4=L_4 I_2/(9\Omega)$，$L_4=D_z\tau_z\pi/(32\Omega)$。
* $q>4$ 时，令
$$
 c_z=\tfrac34 D_z E_{1+q/2},\qquad
 h_t=-h'(\tau_z)/c_z,\qquad
 h_4=-\frac{D_z}{384}(\tau_z S_{q-2}-S_{p-2}).
$$
则 $\mathcal D_q=-2I_0(h_t+h_4\omega^2)/\Omega$。这一项同时计入失谐刚度变化和四阶色散。下标 $q$ 为简写，常数也依赖 $p,B$。

证明分为两部分。[谱收敛与奇项控制](spectrum.md)证明真正的谐波极小点可用上述单墙谱计算下一阶。以下推导每个系数和匹配的上界。

## 2. 长程端 $2<q\le4$

原点的余弦二次余量有固定符号。若 $2<q<4$，以 $k$ 为第一轴缩放格点，得
$$
 C_Z(\tau)|k|^2-\Lambda_\tau(k)
   =(L_q+o(1))|k|^q,\qquad
 L_q=\frac{D_z\tau_z}{\Omega}\int_{\mathbb R^2}
       \frac{y_1^2/2-1+\cos y_1}{|y|^{2+q}}\,dy>0.
$$
这里 $(k,\tau)\to(0,\tau_z)$。近零用四次、无穷用二次，分环估计使格点和与积分的两尾一致小，中间紧环的 Riemann 收敛对方向一致。较高幂 $p$ 给 $o(|k|^q)$，可用[谐波稿](harmonic.md)的分壳上界。积分常数由 $|y|^{-2-q}$ 的 Gamma 积分表示得到，先作二维 Gaussian 积分，余下
$$
 \frac{\pi}{2^q\Gamma(1+q/2)}\int_0^\infty
                 u^{-1-q/2}(u-1+e^{-u})du .
$$
被积项非负，分部两次给第 1 节公式。

$q=4$ 时，$|v|\le1/|k|$ 的四阶 Taylor 项给
$L_4 |k|^4\log(1/|k|)$，其余 $O(|k|^4)$。六重旋转给四次角均值 $3/8$，而
$\sum_{0<|v|\le R}|v|^{-2}=2\pi\log R/\Omega+O(1)$，后者用每格与其中心值比较、误差按 $O(|v|^{-3})$ 求和即可。这里对变化的 $\tau$ 先在 $L_4$ 中用 $D_\tau\tau$，再取极限。

两角点处符号光滑，偶余量 $O(|k|^4)$。刚度随失谐改变的量为 $O(\delta^2)$，这两项都只影响 $O(M\delta^2)=o(Mr_q)$。由[谱稿第 4 节](spectrum.md)奇三次项也为 $o(Mr_q)$。按谱稿 (6) 对原点一支积分，乘物理符号前的 $1/2$，得到 $-\mathcal D_q M r_q$。在对数情形，归一乘子在有界 $u=k/\delta$ 上趋于 $|u|^2$，包括 $u=0$，全域受 $C(1+|u|^2)$ 控制。谱稿给出的二阶矩一致可积足以通过极限。剩余的连续能量至少为 $LM$。

## 3. 短程端 $q>4$

这时四阶矩绝对可和。三支偶四次色散各向同性（四次齐次式的角频只有 $0,\pm2,\pm4$，还须三重旋转不变）。按谱稿 (6) 三支极限权重相同，且谱稿证明奇项和滤波误差均为 $o(M\delta^2)$。只需将三支的二、四次系数相加。用同色格恒等式
$$
 \sum_{\nu=0,\pm1}[\Lambda_\tau(\nu K+k)-\Lambda_\tau(\nu K)]
 =3D_\tau\sum_{v\in\Lambda_0\setminus0}
     (\tau |v|^{-q-2}-|v|^{-p-2})(1-\cos(k\cdot v)).
$$
除以 18 后二次系数为 $h(\tau)$，四次系数在 $\tau_z$ 为 $h_4$。因
$\delta^2=c_z(\tau_z-\tau_N)+O((\tau_z-\tau_N)^2)$，二次系数为 $h+h_t\delta^2+O(\delta^4)$。这给出下界中的修正 $2M\delta^2(h_t I_0+h_4 I_2)/\Omega$。

### 两个系数合并后严格为负

先证在所有非零同色向量上括号中的权重为正。$\tau_z=E_{1+p/2}/E_{1+q/2}$，而 $E_{1+x/2}$ 是所有异色键的 $|v|^{-x-2}$ 之和。对 $x\ge4$，其负对数导数至多
$$
 (2/\sqrt3)^5\sum_{j\ge2}j^{-4}
 \le(2/\sqrt3)^5(1/16+1/24)<1/2 .
$$
确实第一层对导数贡献为零，六边形第 $j$ 层有 $6j$ 点、半径至少 $\sqrt3 j/2$，用 $\log r\le r$，分母至少为 6。故 $3^{-(p-q)/2}<\tau_z<1$，而同色键长至少 $\sqrt3$。因此
$$
 h_4\omega^2=-\frac1{72}
       \frac{\tau_z S_{q-2}-S_{p-2}}{\tau_z S_q-S_p}
 \le-1/24 .
$$
分式是以正权加权的同色键长平方均值。

另有
$$
 h_t=\frac{(q+2)S_q-(p+2)S_p/\tau_z}{18(p-q)E_{1+q/2}} .
$$
在分子中用 $\tau_z\le1$，再估 $F(x)=(x+2)S_x$ 的负导数。每个同色键 $r\ge\sqrt3$ 的 $r^{-x}((x+2)\log r-1)$ 随 $x\ge4$ 递减。$x=4$ 时它还随 $r\ge\sqrt3$ 递减。第一层取精确半径 $\sqrt3$，其余用 $3j/2$，得
$$
 -F'(x)\le\frac23(3\log3-1)
   +\frac{32}{27}\sum_{j\ge2}j^{-3}(6\log(3j/2)-1)<4 .
$$
最后一和用第 2 项加从 2 起的积分，至多 $(12\log3+1)/8$。所以 $h_t<4/108<1/24$，负修正不会被失谐抵消。

## 4. 上界与下界是同一个数

用[平移平均](harmonic.md#5-用全体平移的均值给出上界)的精确截断正弦条带。平均后可在整条连续频率轴上用原格符号，三支当前质量和梯度二次主项的和恰给连续条带能。各支频率矩满足谱稿 (6) 的同样极限：除均值外每支是活动色的三分之一，相关函数由两段相隔半周期的固定剖面直接得到，二阶谱矩总值由精确二阶导数平方给出。每个频率上的奇三次项相消。

以上各余量在固定小球外也可一起处理。令 $u=\xi/M$，$k=\delta u$，把偶符号扣掉二次近似后除以 $|k|^2 r_q(\delta)$。小球外因为周期符号有界、$|u|\gtrsim1/\delta$，绝对值至多 $C(1+|u|^2)$。小球内用第 2、3 节的界。于是统一可积给出与下界相同的系数，至少有一个合法平移不超过此平均。这完成 (4)。

以上方法要用的是原子格同色平移的变分不等式在墙尺度**达到等号**，一般低能图只有不带二阶矩的紧性。不能由一次采样、形式 Taylor 展开或纯色周期均态推出 (4)。
