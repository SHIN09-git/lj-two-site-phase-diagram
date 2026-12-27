# 临界切点附近的松弛能与冻结阈值

取[水平较宽的椭球](cap.md)，固定 $a>b>0$。外球半径 $A$ 在 $A_c=a^2/b$ 附近变化。记质量 $m=\epsilon^{-2}$，考察连续模型中的窗口

$$
 a^2-bA_\epsilon=\epsilon^2\ell_\epsilon,\qquad \ell_\epsilon\to\ell\in\mathbb R .
$$

记 $E_0$ 为水平场冻结在零时的精确最小值，$E_*$ 为真正约束下的耦合最小值。两者都按**当期** $B_\epsilon=H_\epsilon(0)$ 计算，不将随帽变化的体相能或墙能并入松弛。系数 $g,\beta,C,C_Z,\alpha_L,\alpha_T$ 固定，$g\ne0$。

## 1. 结论

令

$$
 B_c=A_c-b,\qquad c_0=\frac{2 B_c}{3 A_c},\qquad d_0=bB_c,\qquad
 \omega=\sqrt{2/(9h)},\qquad L_0=|g|\frac{2B_c^2}9\omega,\qquad
 \ell_p=\frac{d_0 L_0^2}{8a^2c_0^2}.
$$

对 $s\in[-\pi/(2\omega),\pi/(2\omega)]$ 写 $z(s)=\ell_p\sin^2(2\omega s)$。用 $x_+=\max(x,0),\ x_-=\max(-x,0)$，则

$$
 \boxed{\lim_{\epsilon\downarrow0}
       \frac{E_0-E_*}{\epsilon^3}
   =\frac{2c_0}{\Omega d_0}
       \int \big[(z(s)-\ell)_+^2-\ell_-^2\big]\,ds .} \tag{5}
$$

* 在精确临界帽 $A=A_c$，右端为 $2c_0\ell_p^2\cdot3\pi/(8\omega\Omega d_0)$。能量获益首项为 $m^{-3/2}$。
* $\ell<\ell_p$ 时右端严格为正。$\ell>\ell_p$ 时充分小的 $\epsilon$ 上，所有极小场已**精确**满足 $U=0$。$\ell=\ell_p$ 时本式只断言 $o(\epsilon^3)$。
* 先取 (5) 的极限，再令 $\ell\uparrow\ell_p$，右端等价于
$$
 \frac{32 c_0}{15\omega\Omega d_0\sqrt{\ell_p}}(\ell_p-\ell)^{5/2}.
$$
这是因为两个峰各有 $z(s)=\ell_p-4\omega^2\ell_p(s-s_*)^2+O((s-s_*)^4)$，而 $\int_{-1}^1(1-t^2)^2dt=16/15$。未把这一步宣称为一致的双参数等价式。

## 2. 缩放的可行高度

定义 $d_\epsilon(\rho)=B_\epsilon^2-H_\epsilon(\rho)^2$。对有界的 $r\ge0$，一致地有

$$
 \frac{d_\epsilon(\epsilon^3r)}{\epsilon^4}\ \longrightarrow\
 D_\ell(r)=\frac{B_c}{A_c}
 \left[\max_{u\ge0}\big(2ar u+\ell u^2-d_0u^4/4\big)
       -\max_{u\ge0}\big(\ell u^2-d_0u^4/4\big)\right].
$$

在[接触公式](cap.md)中把椭球水平参数写成 $\epsilon u$、令 $y=B_\epsilon$。由两支显式公式 $B_\epsilon=A_\epsilon-b+O(\epsilon^4)$。除了不依赖 $u,r$ 的常数，平方距离在 $\epsilon^4$ 阶的项正是第一个括号内的四次多项式。最大点满足 $u=O(1)$，因为未缩放的水平参数 $v$ 离开零后有固定损失，靠近零时上界相对于零点的增量为 $C\epsilon^3r v+C\epsilon^2 v^2-c v^4+O(\epsilon^6)$。用 $r=0$ 的最大值扣掉常数，再用高度导数 $2A_c+o(1)$ 即得结论。这里高度改变量先由导数有正下界得到 $O(\epsilon^4)$。

还需两种一致控制。

1. 当 $\rho\ge K\epsilon^3$ 且 $K$ 足够大时，$d_\epsilon(\rho)\ge c\rho^{4/3}$。对小 $\rho$ 在最大化中试 $v=c_1\rho^{1/3}$，取 $c_1$ 小使正线性项压过四次项，再放大 $K$ 吸收 $O(\epsilon^2\rho^{2/3}+\epsilon^4)$。离开零用紧性。
2. 当 $0\le r\le K$ 时，$d_\epsilon(\epsilon^3r)\ge c_K\epsilon^4 r^2$。在 $\rho=0,y=B_\epsilon$ 的切点 $v_0=O(\epsilon)$ 取 $v=v_0+c_2\epsilon r$。原平方距离关于 $v$ 的一阶导数为零，沿这小段二阶导数绝对值为 $O_K(\epsilon^2)$。新横向交叉项至少为 $2a c_2\epsilon^4r^2$。取 $c_2$ 足够小即可。两条估计中从平方距离回到高度亏损都只需有界的高度导数及 $B_c>0$。

## 3. 由面积估计转到单壁积分

给出一个两边都要用的推论。使用[有限质量定理](README.md)中 $f=P_\beta\circ v$、标量能量余量 $E$ 和 $J$。若两个符号均占至少 $9/20$ 且 $E=o(1/\epsilon)$，则对 $|\Phi_\epsilon|\le C f$，

$$
 \frac{\langle\Phi_\epsilon(x)\rangle}{\epsilon}
   =\frac{2\sqrt h}{\Omega}\int_{-B_\epsilon}^{B_\epsilon}
                      \frac{\Phi_\epsilon(u)}{\sqrt{f(u)}}\,du+o(1). \tag{6}
$$

事实上，由 (2) 有 $J=o(1/\epsilon)$ 且缺口 $D=o(\epsilon)$。将左侧的 $1/\epsilon$ 换成 $\sqrt h|\nabla x|/\sqrt f$，误差至多 $C\sqrt{\langle f\rangle J}=o(1)$，在端点取零。由余面积公式，中间区间的超额周长贡献和两端的全部贡献至多 $C\epsilon J$，补上两端周长 2 的基线代价为 $O(D^{3/2})$。这证明了 (6)。它对 $B_\epsilon$ 留在正紧区间的情形一致有效。

## 4. 任意二维可行场的能量下界

对总能不超过 $E_0$ 的场，(3)、(4) 仍成立，因为 $d_\epsilon(\rho)\ge c\rho^2$ 一致成立。取充分大的固定 $C$，定义

$$
 \Psi_\epsilon(L)=\sup_{\rho\ {\rm feasible}}
 \left\{L\frac{\rho}{\epsilon^3}-
 (1-C\epsilon^2)\frac{2d_\epsilon(\rho)}{3\epsilon^4}\right\}.
$$

对有界 $L\ge0$，第 2 节的第一条估计将上确界限制在 $\rho\le K\epsilon^3$；第二条给 $0\le\Psi_\epsilon(L)\le C' L^2$。它一致收敛到 $\Psi_\ell(L)=\sup_{r\ge0}(Lr-\tfrac23 D_\ell(r))$。令 $u_L=L/(2ac_0)$。四次多项式的正最大点在 $r>0$ 时满足 $2ar=d_0u^3-2\ell u$，从 $\sqrt{2\ell_+/d_0}$ 严格增大。因此最优 $r$ 和获益为

$$
 r(L)=\frac{(d_0u_L^3-2\ell u_L)_+}{2a},\qquad
 \Psi_\ell(L)=\frac{c_0}{d_0}
            \left[(d_0u_L^2/2-\ell)_+^2-\ell_-^2\right].
$$

由 (4) 可得
$$
 \mathcal G-E_0\ge E/2-\epsilon^2\langle\Psi_\epsilon(L_\epsilon(x))\rangle .
$$
又 $L_\epsilon^2\le C f$、$\langle f\rangle=O(\epsilon)$，故 $E=O(\epsilon^3)$。直接使用 (6)，再换元 $x=B_c\sin(\omega s)$（可先按 $B_\epsilon$ 归一积分再取极限），$L_\epsilon(x)$ 趋于 $L_0|\sin(2\omega s)|$。这给出 (5) 的获益上界。

若 $\ell>\ell_p$，零位移的切点满足 $v_0/\epsilon\to\sqrt{2\ell/d_0}$。在该切点代入 $\rho>0$，得到

$$
 \left(1+\frac{2b\sqrt{1-v_0^2}}{B_\epsilon+H_\epsilon(\rho)}\right)
 d_\epsilon(\rho)\ge 2a v_0\rho+\rho^2 .
$$

对 $\rho\to0$，左侧系数趋于 $A_c/B_c$。对离开零的 $\rho$，$d_\epsilon/(\epsilon\rho)$ 一致发散。因此 $(2/3)\inf_{\rho>0}d_\epsilon/(\epsilon\rho)$ 的下极限至少为 $2ac_0\sqrt{2\ell/d_0}>L_0$。由 (4) 和 $\max L_\epsilon\to L_0$，得到精确冻结。

## 5. 恢复构造

用 $U=0$ 子问题的两条精确墙，取法向坐标除以 $\epsilon$ 为 $s$，墙心为零。设法向单位向量为 $n$，令 $U=\epsilon^3 w(s)n$，其中 $w$ 是支撑在极限开墙内的光滑奇函数，两墙用同一 $w$，其余取零。记 $x_\epsilon$ 为原剖面。两侧固定色改成 $\pm H_\epsilon(\epsilon^3|w|)$，活动色仍为 $x_\epsilon$。因支撑离端点有正距离，三色满足帽约束，$Z=x_\epsilon/3$，两个均值精确为零。

在这些位移上最优接触位置的水平参数为 $O(\epsilon)$，接触方程的高度斜率有正下界，故 $H_\epsilon$ 的局部 Lipschitz 常数为 $O(\epsilon)$（用两个最大点分别估两高度之差）。两固定色沿物理坐标的导数为 $O(\epsilon^3)$，与活动色的梯度交叉项因反号抵消。水平弹性能为 $O(\epsilon^5)$。此时 $\Delta=2d_\epsilon/3$ 精确成立，除以 $\epsilon^3$ 后的单墙能量变化趋于

$$
 \int\left[\tfrac23D_\ell(|w|)+g\,v_0'(s)w(s)\right]ds,\qquad
 v_0(s)=\tfrac{2B_c^2}{9}\cos^2(\omega s).
$$

这里 $v_0(s)$ 表示单壁势剖面，与上文的椭球切点参数分开使用。最优函数为 $-\operatorname{sgn}(g v_0')\,r(|g v_0'|)$，它是有界奇函数，可在一致有界下用上述光滑函数逼近。两堵墙、面积归一给出 (5) 的其余方向。

[计算核查](check_transition.py)从原椭球和外球的截面独立求高，检查四次缩放、共轭函数、冻结端的 $5/2$ 次律和临界精确系数。运行 `python -B check_transition.py`，需要 mpmath。数值控制没有替代二维下界。
