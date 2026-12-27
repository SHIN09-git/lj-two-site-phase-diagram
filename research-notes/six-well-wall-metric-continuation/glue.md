# 拼接点的三次分离

记 $u_0(\theta)=2X(\theta)-1$ 为[同色和解](same_sum.md)的离边值，$\theta_e$ 为 $u_0$ 唯一的零点，$r_e=\sqrt{2(1-\theta_e)/3}$。令 $\delta=\theta-\theta_e$。公共边解在 $\delta\le0$ 时恰为 $\chi=2\tau-\sigma$。在另一侧，$\delta\downarrow0$ 时

$$
 \begin{aligned}
 T &= a_e\delta+O(\delta^2),\qquad
 a_e=\frac{2u'_0(\theta_e)}{r_e(1+2\theta_e)}\simeq9.658045169,\\
 \chi-(2\tau-\sigma)&=
 \frac{r_e\theta_e(1+2\theta_e)}4\,T^3+O(T^4)\\
 &=28.8128260271\ldots\,\delta^3+O(\delta^4).
 \end{aligned}
$$

因此最短距离在此为 $C^2$，不是 $C^3$。大于阈值时，右侧用于比较的 $2\tau-\sigma$ 是公式延拓，它不再是可行拼接的代价。

## 1. 入口位置与时间

[连续区间证明](compact.md)在阈值矩形中给出非奇异雅可比，并将 $\theta_e$ 的 $T=0$ 解包括在内。由隐函数定理，内部解可解析地延拓到阈值。确实在该小矩形，两个方程的光滑延拓均为解析函数。区间比较和中值式给出趋于已知根的线性距离界。以下各阶余项都在这个单侧解析分支上取。

记 $l_0=2\phi$ 为同色和自由弧时长。改用局部坐标
$$
 X_1=x,\qquad Y=y+1,\qquad Z=z-1.
$$
公共边是 $Y=Z=0$。同色和左面解在 $(u_0,l_0)$ 到达 $X_1=u_0,\ Y=\dot Y=0,\ \dot X_1=r\sqrt{1-u_0^2}$。对实际内部解，在左面末取 $(u,l)$。由[内部匹配式](strong.md)第 (1) 式和对称性，取 $a=3+bT/2$，
$$
 d=\frac{a(2\cos T-1)-2b\sin T}{3},\quad
 d'=\frac{2a\sin T+b(1+2\cos T)}3 .
$$
故
$$
 X_1=-bT/2+O(T^2),\qquad Y=T^2/2+O(T^3),\qquad
 \dot Y=-T+O(T^3) . \tag{1}
$$

在阈值同色和解处，面上 $Y$ 对 $u$ 的偏导是 $(\cos l_0+\cos(l_0/\kappa))/2>0$（此处 $\tan(l_0/2)=1/r_e$，$\tan(l_0/(2\kappa))=C_e/3$，$C_e^2=4-3r_e^2$，故符号由 $9r_e^2-C_e^2>0$ 决定），对 $l$ 的偏导为零，而 $\partial_l\dot Y=k_e=1/(1+\theta_e)$。以 $Y,\dot Y$ 作局部坐标，在同一 $\theta$ 比较两解，得
$$
 u-u_0=O(T^2),\qquad l-l_0=-T/k+O(T^2),\qquad k=1/(1+\theta).
$$
因此 $X_1=u_0-r\sqrt{1-u_0^2}\,T/k+O(T^2)$。代回 (1)，一阶项给出开头的 $a_e$。其严格正号可对同色和单根方程求导，见下方复算。由此 $T$ 与 $\delta$ 同阶。面末速度与内部中点高度还满足
$$
 \frac b r=1-\tfrac32 r_e T+O(T^2),\qquad
 H=1-T^2/8+O(T^3).
$$

## 2. 只比较末端短弧

对固定的 $\theta$，写
$$
 I(X_1)=\int_0^{X_1}\sqrt{1-q^2}\,dq,\quad
 W=I(X_1)+\theta(Y+Z),\quad
 \mathcal D=\frac{|\dot q|_{G_\theta}^2+r^2 V}{2r}-\dot W.
$$
用等能时间，积分第一项就是长度。设 $A(u,s)$ 为初边加左面至时刻 $s$ 的作用量，允许把面内解解析延长少许，延长部分不要求是可行路径。则
$$
 \tau-\sigma/2=A(u_0,l_0)-I(u_0).
$$

将标准端点的 $u_0$ 换成 $u$，仍计算到时长 $l_0$。这使 $A-W$ 只改变 $O(T^4)$。理由是面上作用量的一阶端点项为 $(G_\theta\dot q/r)\cdot dq$。初边和面段相切，连接处端点项抵消，变时长项由等能消失。在 $(u_0,l_0)$ 末端，该协向量在面内为 $\sqrt{1-u_0^2}(1,\theta)$，与 $dW$ 只差 $O(T^2)$。而 $u-u_0=O(T^2)$，二阶余项同为 $O(T^4)$。

实际中点处 $W=0$。从左面末端开始计新时间 $\xi$。将同一初始数据一份沿左面延长至 $l_0$，一份沿内部走至中点。故
$$
 \frac{\chi-(2\tau-\sigma)}2=
 \int_0^{T/2}\mathcal D_{\rm int}\,d\xi
 -\int_0^{l_0-l}\mathcal D_{\rm face}\,d\xi
 +O(T^4).
$$

## 3. 计算首个非零项

两条短弧上 $X_1=O(T),\ Y,Z=O(T^2)$。在起点由 (1) 和等能知 $\dot q=(r,0,0)+O(T)$，弧上保持此估计。在作用量中配方，$V=1-X_1^2+3(Y-Z)+O(T^3)$。扣去 $\dot W$ 后含 $X_1^2$ 的两项相消。于是
$$
 \mathcal D=\frac{|\dot q-r e_x|_{G_\theta}^2}{2r}
     +\tfrac32 r(Y-Z)+O(T^3).
$$
又 $\dot X_1-r=-\theta(\dot Y+\dot Z)+O(T^2)$，这是等能式的一阶项。故二次型为
$$
 |\dot q-r e_x|_{G_\theta}^2
  =(1-\theta)\left[\dot Y^2+\dot Z^2+\theta(\dot Y+\dot Z)^2\right]+O(T^3).
$$

在面上继续时 $\ddot Y=k+O(T)$，$Z=0$。所以
$$
 Y=T^2/2-T\xi+k\xi^2/2+O(T^3),\qquad \dot Y=-T+k\xi+O(T^2).
$$
把积分上限改成 $T/k$ 只损失 $O(T^4)$。积分得
$$
 \int\mathcal D_{\rm face}=\tfrac r4(3/k-1/k^2)T^3+O(T^4).
$$

进入内部时 $\ddot Y=1+O(T),\ \ddot Z=-1+O(T)$，所以
$$
 Y=(T-\xi)^2/2+O(T^3),\quad Z=-\xi^2/2+O(T^3),\quad
 \dot Y=\xi-T+O(T^2),\quad\dot Z=-\xi+O(T^2).
$$
积分至 $T/2$ 得
$$
 \int\mathcal D_{\rm int}=r(1/2+3\theta/8)T^3+O(T^4).
$$
相减再乘二即得所述严格正的三次系数。两段时长之差和公共边有符号的延拓都在计算中保留了。

## 4. 复算

运行 `python -B glue.py`。脚本用 python-flint 0.9.0 计算阈值及接触方程的隐导数，得到 $9.65804516<a_e<9.65804518$ 和 $28.8128260<r_e\theta_e(1+2\theta_e)a_e^3/4<28.8128261$。再从完整角度矩形开始获取包含根的区间，直接积分振子的平方并与端点公式交叉核对。以下是 $\delta$ 取值处的独立数值检查，极限由上面的短弧计算给出。

| $\delta$ | $T/\delta$ | $(1-H)/T^2$ | $[\chi-(2\tau-\sigma)]/\delta^3$ |
|---:|---:|---:|---:|
| $10^{-5}$ | 9.656881 | 0.125001020 | 28.80880248 |
| $10^{-7}$ | 9.658034 | 0.125000010 | 28.81278578 |
| $10^{-9}$ | 9.658045 | 0.125000000 | 28.81282562 |
| $10^{-11}$ | 9.658045 | 0.125000000 | 28.81282602 |
