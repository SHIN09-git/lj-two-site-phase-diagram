# 吸引幂四时，对数之后还有一个可识别的格点项

在[原假设](README.md)下取 $p>q=4$，保留整个 $M\to\infty,\ \delta=M/N\to0$ 的窗口。设 $T=\log(1/\delta)$。本页结论为

$$
 \min Q_N=-M^2R^2+LM-\mathcal D_4 M\delta^2T
              +\mathcal C_4 M\delta^2+o(M\delta^2). \tag{8}
$$

在[全原势](nonlinear.md)中应另加 $\beta R^4+o(1)$。若 $M\delta^2\to0$，仅凭该 $o(1)$ 不能在全原势中分清 $\mathcal C_4$ 项。

记号沿用[前一阶公式](sharp.md)。$\gamma_E$ 为 Euler 常数，$I'_2$ 是 $I_\rho$ 关于阶数 $\rho$ 在 2 的导数。定义

$$
 \begin{aligned}
 F_0&=\lim_{s\downarrow1}\left(3^{-s}Z_s-\frac{\pi}{3\Omega(s-1)}\right),\\
 C_0&=\frac{F_0}{64}+\frac{\pi}{96\Omega}
                    (\log 2+3/2-\gamma_E),\\
 b_*&=\frac{D_z\tau_z\pi}{576\Omega},\qquad
 H_*=\frac{D_z}6(S_{p-2}/64-\tau_z C_0),\\
 \mathcal C_4&=\frac2\Omega
      \big(h_t I_0+H_* I_2+b_* I'_2\big),\qquad
 \mathcal D_4=\frac2\Omega b_* I_2 .
 \end{aligned}
$$

用 $q=4$ 处的 $h_t=-h'(\tau_z)/c_z$。$\mathcal C_4$ 含失谐、格点有限部与墙谱的对数矩。三项都按同一长度单位取值。

## 1. 同色格有限部

对 $\Lambda_0$ 上的和 $U(k)=\sum_{v\ne0}|v|^{-6}(1-\cos(k\cdot v))$，有一致方向展开

$$
 U(k)=\tfrac14 S_4 |k|^2-|k|^4
       \left(\frac{\pi}{96\Omega}\log(1/|k|)+C_0+o(1)\right).
$$

先从二次余量取出 $|v|\le1/|k|$ 的 Taylor 四次项。六重对称使该部分除以 $|k|^4$ 后恰等于 $\tfrac1{64}\sum_{0<|v|\le1/|k|}|v|^{-2}$。扣去 $2\pi\log R/(3\Omega)$ 后的截圆和趋于 $F_0$。确实计数函数为 $\pi R^2/(3\Omega)+O(R+1)$，将从半径 1 起的 $2s\int_1^\infty r^{-2s-1}\#(0<|v|\le r)\,dr$ 分成面积和误差两部分，误差在 $s=1$ 仍可积，面积的常数部与截圆边界项相同。

余下按 $y=|k|v$ 缩放，使第一轴平行于 $k$。被积函数为

$$
 |y|^{-6}
 (y_1^2/2-1+\cos y_1-y_1^4\mathbf1_{|y|\le1}/24).
$$

原点附近有界，无穷为 $O(|y|^{-4})$，故格点和趋于积分除以 $3\Omega$。为计算该积分，先将 6 换为 $2+x$，取 $x\uparrow4$。扣除项的积分正好是 $\pi/(32(4-x))$。由[幂次积分](sharp.md)与 Gamma 递推，剩余极限为

$$
 \lim_{x\uparrow4}\left[
 \frac{\pi\Gamma(-x/2)}{2^x\Gamma(1+x/2)}
        -\frac{\pi}{32(4-x)}\right]
 =\frac{\pi}{32}(\log2+3/2-\gamma_E).
$$

同理可对整个原格取有限部，面积改为 $\Omega$，$3^{-s}$ 改为 1。两角点光滑。待证明三支各自有足够的矩控制后，就能用同色格恒等式合并各项。

## 2. 带速度的原点二阶矩

式 (8) 中乘 $T$ 的二阶矩要精确到 $o(1/T)$。只知道[谱的弱收敛](spectrum.md)不够。以下给出一个有意保守的幂次估计。令 $\mu_\nu$ 表示该文的 $\mu_{\nu,N}$。对谐波极小点，

$$
 \left|\int |u|^2\,d\mu_\nu-\frac{2I_2}{9\Omega}\right|
       \le C'\delta^{1/16},\qquad
 \int_{|u|>H}|u|^2\,d\mu_\nu\le C'H^{-1/8}\quad(H\ge1).
 \tag{9}
$$

常数不要求对 $p$ 或 $B$ 一致。证明不需要给条带方向或界面位置的收敛指定速度。

### 2.1 标量分布与活动边

本节令 $\mathcal D=\nabla/M,\ X_i=\mathcal D q_i$，用 $Y_i=\Delta q_i/M^2$ 表示缩放的 **Laplacian**。内积、范数一律用 $d\mu=M\,dX/\Omega$，色度量可取 $G$ 或欧氏。设 $e=A/M$，则 $e=O(\delta^2 T)$。[连续校准](../triangular-corner-finite-wall-threshold/README.md)的 (2) 和[谐波稿](harmonic.md)的余梯度分解给出

$$
 \|X-e_{i_*}\mathcal D x\|_2^2+
 \|\sqrt h|\mathcal D x|-\sqrt{v(x)}\|_2^2+
 \int(V-v(x))\,d\mu\le C'e,
$$

其中 $e_{i_*}$ 是中位色单位向量。特别地，对任意集合 $S$，$\int_S|X|^2d\mu\le C'(\mu(S)+e)$。对任意可测 $|\Phi|\le C_\Phi v$，

$$
 \int\Phi(x)d\mu=\frac{2\sqrt h}{\Omega}
        \int_{-B}^B\frac{\Phi(y)}{\sqrt{v(y)}}\,dy+
        O(C_\Phi\sqrt e). \tag{10}
$$

这是[面积公式 (6)](../triangular-corner-finite-wall-threshold/transition.md)的定量版。将 $\Phi$ 中的一个 $\sqrt v$ 换成 $\sqrt h|\mathcal D x|$ 付 $O(C_\Phi\sqrt e)$，用到 $\int v\,d\mu=O(1)$。余面积公式中，完整周长 2 以外的花费受 $C_\Phi J/M=O(C_\Phi e)$ 控制，缺失的端点积分至多 $C'C_\Phi D^{3/2}$，其中缺口 $D=O(e/M)$。式 (10) 也给出 $\int|\mathcal D x|^2d\mu=2I_0/\Omega+O(\sqrt e)$。

取小量 $\xi>0$，光滑截断 $\chi_\xi$ 在 $B-|x|\ge2\xi$ 为 1，$B-|x|\le\xi$ 为 0，介于 0 与 1，导数为 $O(1/\xi)$。写 $P_*(x)=-\omega^2 x\chi_\xi(x)$。对每条连接异号平台的活动边做以下延拓。固定两非活动色分别在 $-B,B$ 的 $c\xi$ 管内时，在活动色 $i$ 放 $P_*(x)$；乘光滑管截断，在 $2c\xi$ 外为 0。各边贡献相加为 $P(q)$。取 $c$ 足够小，非零部分必有 $i$ 为唯一中位色，故不同管的非零部分不重叠，$|P|\le C',\ |\partial_qP|\le C'/\xi$。等价地，可先在各管中用未截断的线性坐标 $q_i+r(q_j+q_l)$ 定义以避免平局。

在 $|x|\le B-\xi$ 内，未落在相应内管的集合测度为 $O(e/\xi)$。将三色排序，用 $-B+d_1,B-d_2$ 表示两端色。[色边线性估计](spectrum.md)对 $d_1+d_2$ 小时一致给 $V-v\ge c'(d_1+d_2)$，因为两个一次系数在整个 $[-B,B]$ 有正下界。离开这些边用紧性与等号分类，包括 $|x|=B$ 时 $V=0$ 只能在阱上。故该坏集上梯度平方积分也为 $O(e/\xi)$。

### 2.2 逼近缩放 Laplacian

令 $P_\nu$ 为 $P$ 的三个颜色模。对 $a_\xi=\sqrt\xi+\sqrt e/\xi+e/\xi^2$，有

$$
 \|P_\nu\|_2^2=\frac{2I_2}{9\Omega}+O(a_\xi),\qquad
 \|P\|_G^2,\ \langle Y,P\rangle_G
          =\frac{2h I_2}{\Omega}+O(a_\xi). \tag{11}
$$

第二式表示两量分别有同一估计。平方项用 (10) 作用于 $P_*^2$，其与 $v$ 的比值为 $O(1/\xi)$。单墙上 $x_0''=-\omega^2x_0$ 只在活动段内取此值，截去两端长度 $O(\sqrt\xi)$ 即得，单色在每支的系数模为 $1/3$。

混合项在环面上分部为 $-\int X:G\,\mathcal D P\,d\mu$。坏集损失 $O(e/\xi^2)$。好集以 $e_{i_*}\mathcal D x$ 代 $X$，误差 $O(\sqrt e/\xi)$，留下 $-h\int P_*'(x)|\mathcal D x|^2d\mu$。以 $v/h$ 代梯度平方并用 (10) 再付 $O(\sqrt e/\xi)$。在单墙上反向分部为 $h\int x_0'' P_*(x_0)ds$，得到 (11)。全过程均可按几乎处处的 Sobolev 导数理解。

### 2.3 频率截断

对[谱稿第 2 节](spectrum.md)的同色平移不等式记

$$
 B_\nu(k)=\frac{D(k)}{|k|^2}\frac{L_\nu(k)}{|k|^2},\qquad
 b_0=C_Z/2,\quad b_\pm=C/2 .
$$

$B_\nu\ge c'>0$，且在 $|k|\le\sqrt\delta$ 内 $B_\nu=b_\nu+O(\sqrt\delta)$。式 (2) 已给出 $\sum_\nu\int |u|^2d\mu_\nu=O(1)$。平移不等式右端为

$$
 \sum_\nu\int\chi_\nu \frac{D(k)}{|k|^2}d\mu_\nu
       =\frac{2}{\Omega}\frac29 I_0+O(\sqrt e+\delta^2).
$$

确实 $D/|k|^2$ 可换为 $w^2$，误差 $O(\delta^2)$。各点梯度以单一中位色近似，上述两支梯度模方之和便是 $2|\mathcal D x|^2/9$，再用第 2.1 节。

用下标 $<$ 表示 $|k|\le\sqrt\delta$ 的正交投影，$>$ 为补投影。因 $0\le w\le1$，不等式左端至少为

$$
 \|Y_<\|_G^2 + c'\sum_\nu\int_{|k|>\sqrt\delta}|u|^2d\mu_\nu
           -C'\sqrt\delta .
$$

这里 $G$ 在色模下恰用系数 $b_\nu$。又 $\|\mathcal D P\|_2\le C'/\xi$，故 $\|P_>\|_2\le C'\sqrt\delta/\xi$，在 (11) 的内积中换成 $Y_<$ 也只付此量。用 $h I_2=2I_0/9$，配方得到

$$
 \|Y_<-P\|_G^2+c'\sum_\nu\int_{|k|>\sqrt\delta}|u|^2d\mu_\nu
          \le C'(a_\xi+\sqrt\delta/\xi). \tag{12}
$$

取 $\xi=\delta^{1/4}$，右边 $O(\delta^{1/8})$。低频上去掉 $w^2$ 的二阶矩误差只有 $O(\delta)$。由 (11)、(12) 及 Cauchy 得 (9) 首式。

再取 $1\ll H\le C'/\delta$，$\xi=H^{-1/4}$。由 $\delta\le C'/H$，(12) 右端为 $O(H^{-1/8})$，而 $P$ 在 $|u|>H$ 的平方尾至多 $C'/(H\xi)^2$。低频区有 $w\ge1/2$，故该区内的原谱尾也有同一所需上界，高频区由 (12) 直接控制。更大的 $H$ 在小布里渊区外。这样证明了 (9)，特别是 $|u|^2\log_+|u|$ 一致可积。

## 3. 合并各支

先取平移平均条带。其每支二阶谱矩由正弦墙直接积分，**恰为** $2I_2/(9\Omega)$。在连续法向频率格上，$u=2\pi l/(M\Omega)$，梯度系数由两段平移的 $\widehat d(u)$ 给出。故每个频点的谱质量至多 $C'M^{-1}(1+|u|)^{-4}$（由截断余弦变换），足以控制对数矩。弱极限同[式 (6)](spectrum.md)。对下界使用 (9) 和同一式 (6)。

原点的 $|k|^4\log(1/|k|)$ 项拆成 $|k|^4(T-\log|u|)$。其中 $T$ 乘的矩由 (9) 可换成精确墙值，误差 $O(T\delta^{1/16})=o(1)$。另一项用一致可积性，$u=0$ 处按连续极限取零。角点的偶四次项和二次失谐项直接用谱收敛。小球外原符号有界，扣除这些项、除以 $|k|^2\delta^2$ 后受 $C'|u|^2(1+\log_+|u|)$ 控制，因该区 $|u|\gtrsim1/\delta$。小球内第 1 节的 $o(1)$ 余项用同一控制，$\tau_N$ 对对数系数的影响为 $O(\delta^2 T)$。若使用滤后的谱，去掉 $w^2$ 的对数首项误差也是 $o(1)$，由 (9) 在 $|k|=\sqrt\delta$ 处分割即可。整个滤波能差为 $o(M\delta^2)$，见[谱稿第 2 节](spectrum.md)。

所以两端的偶修正相同。三支等权合并，除以 18 的符号和在四次阶正是
$|k|^4[H_*-b_*\log(1/|k|)]$，二次项变化为 $h_t\delta^2|k|^2$，遂得 (8) 的两个系数。上界奇项逐频相消。下界先保留 $A+S_3$。与刚算出的上界相比，$A+S_3\le o(M\delta^2)$，故用 $|S_3|\le A/2+C'M\delta^2$ 得 **$A=O(M\delta^2)$**。这时可直接用[谱稿第 4 节](spectrum.md)对短程幂的混合积分论证，该步只需此加强界、式 (7) 和活动边的线性代价。因此 $S_3=o(M\delta^2)$，由 $A\ge0$ 得匹配下界。证明中未假定极小点恰为一维。

[行和比较](rows.md)给出 $p=10,\ B=1$ 的独立数值检验。
