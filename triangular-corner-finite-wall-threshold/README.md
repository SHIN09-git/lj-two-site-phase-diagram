# 足够深但有限的负失谐下，双墙条带已经精确最优

接续 [#173 的中位数校准](../triangular-corner-deep-detuning-walls/README.md) 和 [#178 的极限形貌](../triangular-corner-deep-detuning-selection/README.md)。本页处理**连续投影模型**。记质量 $m=cs$，其中失谐 $t=-s$，$\epsilon=m^{-1/2}$。保留原来的三角平坦环面，最短非零周期为 1，面积 $\Omega=\sqrt3/2$，平均记作 $\langle\cdot\rangle$。

* 只含竖向梯度和负质量时，对所有充分大的有限 $m$，扣除体相能后的最小能**恰为** $2\hat\sigma\sqrt m/\Omega$。极小图必为两条平行正弦墙、两个等宽平台、同一对相邻色阱。可以加入关于 $|W|^2$ 的固定四次项，此时墙剖面由一个积分公式给出。
* 允许[原连续泛函](../triangular-nonlinear-cell-gamma-limit/README.md)的水平松弛并施加原帽约束后，最小值为
$$
 -mR^2+\frac{2\hat\sigma}{\Omega}\sqrt m+\beta R^4+O(m^{-1/2}),
 \qquad R^2=8B^2/9,\quad \hat\sigma=\frac{\pi B^2}{9}\sqrt{C_Z+2C}.
$$

这里的 $B$ 是能用的竖向半径。耦合结论对 #173 的蚀缩帽也成立，只需每个可行色都在 $[-B,B]$ 内，且取水平场零时该三色盒全部可用。没有用有限原子胞替代连续场。

[椭球蚀缩的端部几何](cap.md)进一步确定水平松弛何时严格消失，并给出两组 Mie 幂的区间复算。[临界窗口](transition.md)给出 $1/m$ 尺度上的冻结阈值与 $5/2$ 次律。

[光滑帽的完整第四项](smooth.md)把墙两侧的水平衰减一并算入，给出真实 Mie 系数及两套数值检查。

## 1. 一类可显式求解的势

沿用 $q_j=Z+\sqrt2 e_j\cdot W$，$Z=\sum q_j/3$，$\langle Z\rangle=0$，$q\in H^1(\mathbb T;[-B,B]^3)$。引入

$$
 V=R^2-|W|^2,\quad G=\frac C6 I+\frac{C_Z-C}{18}\mathbf1\mathbf1^\top,\quad
 h=G_{11}=\frac{C_Z+2C}{18},\quad r=\frac{C_Z-C}{2C+C_Z}.
$$

给定 $[0,R^2]$ 上连续严格递增的 $P$，满足 $u/2\le P(u)\le 2u$。允许随 $\epsilon$ 变。考虑

$$
 F_P=\left\langle|\nabla q|_G^2+\epsilon^{-2}P(V)\right\rangle,\qquad
 v(x)=\tfrac29(B^2-x^2),\quad f(x)=P(v(x)).
$$

记 $\sigma_P=2\sqrt h\int_{-B}^B\sqrt{f(x)}\,dx$。对足够小的 $\epsilon$，**统一于以上全部 $P$**，

$$
 \min F_P=2\sigma_P/(\Omega\epsilon).
$$

$P(u)=u$ 时 $\sigma_P=\hat\sigma$。令 $x$ 为三色中位数加上 $r$ 倍另两色之和，再截到 $[-B,B]$。由 #173，

$$
 |\nabla q|_G^2\ge h|\nabla x|^2,\qquad V\ge v(x).
$$

在 $|x|<B$ 时第二式取等需要另两色为 $B,-B$。第一个不等式按每个空间方向分别成立，因为未截断线性片的梯度是 $G e_i/h$。平局集上重合的 Sobolev 分量导数几乎处处相等。

候选条带沿任一最短周期方向。两墙都取 $q=(x,B,-B)$，法向物理坐标为 $z$，从 $-B$ 到 $B$ 的一墙服从

$$
 \frac{dx}{dz}=\frac{\sqrt{f(x)}}{\epsilon\sqrt h},\qquad
 L_P=\epsilon\sqrt h\int_{-B}^B\frac{dx}{\sqrt{f(x)}}.
$$

墙宽 $L_P=O(\epsilon)$ 一致成立。$2L_P<\Omega$ 时另一墙取反向，平台平分剩余长度。偶势保证均值为零。能量正好为所述值。

## 2. 如何防止端点截短省能

写 $\mu$ 为归一面积。对低能图 $F_P\le C_*/\epsilon$，有 $\langle V\rangle\le 2C_*\epsilon$。$C_*$ 固定，大于 $2\sqrt2\hat\sigma/\Omega$。先证明

$$
 \mu(x>0),\ \mu(x<0)\ \ge 9/20 .
$$

把每个 $q_j$ 独立随机舍入到 $\pm B$，使期望不变，记所得顶点为 $\xi$。由方差恒等式 $V(q)=\mathbb E V(\xi)+\tfrac29\sum_j(B^2-q_j^2)$，到最近顶点的坐标偏差之和至多 $9V/(2B)$。当 $V<2B^2/9$ 时最近顶点必为六阱之一（三色同号时 $|W|^2\le2B^2/9$），且 $x$ 与该阱的 $Z$ 同号，因为未截断线性片的每个系数绝对值不超过 1。在其余区域用粗界，合得

$$
 |Z-(B/3)\operatorname{sgn}_*(x)|\le 6V/B ,
$$

其中零点可任取一个符号。由均值条件，两个严格符号比例都至少为 $1/2-9\langle V\rangle/B^2$。因而以上结论对足够小的 $\epsilon$ 成立。

### 缺口、过渡带面积与能量余量

以下只需两个符号比例，不再用 $Z$。令 $a=2/5$，定义

$$
 D_\pm=\inf\{d\in[0,B]:\ \mu(\pm x>B-d)\ge a\},\qquad D=\max(D_+,D_-).
$$

当 $|u|<B-D$，集合 $\{x>u\}$ 和它的补集面积都至少为 $a\Omega>1/\pi$（忽略个别带原子的水平值）。因此对几乎所有这些 $u$，周长 $\mathcal P(u)\ge2$。这是 #173、#178 用过的环面等周论证，若边界均可缩，平面等周不等式给出严格大于 2 的下界；否则至少有两条单位或更长的非平凡曲线。取等必为一对平行最短闭测地线。

写
$$
 F_x=\left\langle h|\nabla x|^2+\epsilon^{-2} f(x)\right\rangle,\quad
 E=F_x-\frac{2\sigma_P}{\Omega\epsilon},\quad
 J=F_x-\frac{4\sqrt h}{\Omega\epsilon}
                \int_{-B+D}^{B-D}\sqrt{f(u)}\,du .
$$

按 [BV 余面积公式](https://www.mimuw.edu.pl/~rybka/dydaktyka/EltyTM/Evans_Gariepy_w8.pdf)，$J$ 是三个非负量的和。它们是全域的平方误差
$\langle(\sqrt h|\nabla x|-\sqrt{f(x)}/\epsilon)^2\rangle$、中间各水平的超额周长积分（以 $2\sqrt{hf}/(\Omega\epsilon)$ 加权）、其余水平的完整周长积分。因此

$$
 0\le J\le E+C_1 D^{3/2}/\epsilon .
$$

事实上 $k(B-|u|)\le f(u)\le K(B-|u|)$，可取 $k=B/9,K=8B/9$，从而 $C_1=16\sqrt{hK}/(3\Omega)$ 足够。

对中间闭区间内的任意可测集 $I\subset[-B+D,B-D]$ 且 $f_I=\inf_I f>0$，有

$$
 \boxed{\mu(x\in I)\le \frac{4\epsilon\sqrt h}{\Omega}\int_I\frac{du}{\sqrt{f(u)}}
                 +\frac{\epsilon^2}{f_I}J.} \tag{1}
$$

在 $x\in I$ 上，将 $1$ 用标量能量密度乘 $\epsilon^2/f(x)$ 从上估计。把密度分成上述平方误差和 $2\sqrt{hf(x)}|\nabla x|/\epsilon$；后者按水平积分，取出周长 2 的部分，余项与平方误差合计至多付一次 $J$。这也计入了有正面积的单一水平，其上梯度几乎处处为零。

若 $D>0$，在给出最大缺口的一端，严格超过阈值 $B-D$ 的比例至多 $a$，由下方趋近 $D$ 的定义可见。故 $\mu(|x|\le B-D)\ge1/20$。取整个中间区间代入 (1)，令 $C_0=(4\sqrt h/\Omega)\sqrt2\int_{-B}^B v^{-1/2}$，得到

$$
 \frac1{20}\le C_0\epsilon+\frac{\epsilon^2 E}{kD}
                       +\frac{C_1}{k}\epsilon\sqrt D .
$$

对 $(C_0+C_1\sqrt B/k)\epsilon\le1/40$，必有 $E\ge kD/(40\epsilon^2)>0$。若 $D=0$，已有 $E=J\ge0$。故对两种情形均有

$$
 E\ge0,\qquad D\le 40\epsilon^2 E/k,\qquad
 J\le (1+40C_1\epsilon\sqrt B/k)E . \tag{2}
$$

于是 $F_P\ge F_x\ge 2\sigma_P/(\Omega\epsilon)$。这是有限参数不等式，(1) 和 (2) 还控制近极小图的尾部面积。所用的充分阈值可以很保守。

## 3. 取等图只能是同一对相邻阱

取等时 $D=J=0$。几乎所有内部水平的超水平集都是单一最短方向条带，且 $\sqrt h|\nabla x|=\sqrt{f(x)}/\epsilon$ 几乎处处成立。条带彼此嵌套，不同方向的两个非退化条带不可能嵌套：两条独立整系数法坐标在环面上的联合分布是均匀的。因此仅有一个方向。用可数稠密的一组正常水平即可重建 $x$ 为一个法坐标上的函数。

沿切向的梯度等号给出 $q$ 本身也只依法坐标变化。取一维连续代表，$D=0$ 保证两个端值均有正长度平台。正常超水平集与其补集各为圆周上的单区间，所以从负平台到正平台的两段都单调。否则在一段连续高度范围内会出现分裂的超水平集或次水平集。内部无正长度停留，分离变量即得第 1 节的剖面。在每个过渡段内 $V=v(x)$，只能沿一条色边变化。平台上 $V=0$，连续性强制每个平台固守一个阱。故两墙连接同一对相邻阱。最后 $Z=x/3$ 和零均值固定两平台等宽。这给出全部平移、色置换、反向和三种无向最短方向。

## 4. 水平松弛与最小能第三项

在原连续泛函中记 $U$ 为水平周期位移，$\alpha_L,\alpha_T>0$，$g$ 为耦合常数，$\beta$ 为四次系数。提走 $-mR^2+\beta R^4$ 后，待最小化的量为

$$
 F_{\mathrm{id}}+
 \left\langle \frac{\alpha_L}{2}(\operatorname{div}U)^2+
 \frac{\alpha_T}{2}(\operatorname{curl}U)^2
 -gV\operatorname{div}U +\beta(V^2-2R^2 V)\right\rangle.
$$

利用 $\langle\operatorname{div}U\rangle=0$ 已消去常数源。下界配方但不要求配方解满足帽约束，上界取 $U=0$。定义

$$
 P_b(u)=u+\epsilon^2(bu^2-2\beta R^2 u),\qquad
 b_-=\beta-g^2/(2\alpha_L),\quad b_+=\beta .
$$

两势在充分小的 $\epsilon$ 下都符合第 1 节条件。扣除体相常数后的真实最小值落在

$$
 \left[\frac{2\sigma_{P_{b_-}}}{\Omega\epsilon},
       \frac{2\sigma_{P_{b_+}}}{\Omega\epsilon}\right].
$$

因为 $\sigma_{P_b}=\hat\sigma+O(\epsilon^2)$，这给出页首三项式。对 $U=0$ 子问题有精确上端点，对 $g=0$ 两端点完全重合。一般情形这个夹逼还不能决定 $\epsilon$ 项，原因是配方解的水平场会改变可用的竖向半径。

[复算脚本](check_threshold.py)使用有理数检验符号与势估计、对几组系数计算充分阈值，用独立剖面积分验证线张力和上下界展开。运行 `python -B check_threshold.py`，需 mpmath。代码提供代数与数值核查，几何下界和全部取等分类依赖上面的论证。
