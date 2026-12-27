# 由二维原子场得到整线松弛问题

记 $Y=M\widetilde U$，$Y_n,Y_t$ 为法、切向分量，$\operatorname{div}_{\mathcal D}Y=\mathcal D_nY_n+\mathcal D_tY_t=\operatorname{div}\widetilde U$。切片、中心和 $[b]$ 用[式 (5)](profiles.md)。本页 $w$ 表示单墙位移。

## 1. 切向配对与法向对偶

设 $b$ 是固定紧支有界 $H^1(\mathbb R)$ 函数，四堵墙用同一 $b$。对[式 (4)](expansion.md)的低能样本，

$$
 \int[b]\operatorname{div}_{\mathcal D}Y\,d\mu
       =-\int[b'](T_K Y)_n\,d\mu+O_b(1/K)+o_K(1). \tag{11}
$$

这里 $O_b(1/K)$ 表示对固定 $K$ 取上极限后的界。由[式 (10)](variation.md)，在 $\operatorname{supp}[b]$ 内用 $T_KY$ 的导数替代原导数，误差由 Cauchy 和 $\|\mathcal D Y\|_{L^2(d\mu)}=O(1)$ 给出，因两者只在 $|Y|>K$ 处有区别（水平集上按 Sobolev 链式法则）。法向沿每片分部即可。

切向项要证明趋零，不能对切片中心分部。先用 $b=\varphi*v_0^2$，$\varphi$ 光滑紧支。由 (5)，$[b]$ 与

$$
 S_\varphi(X)=\int\varphi(r)V(X-rn/M)^2\,dr
$$

的 $L^2(d\mu)$ 差趋零。且
$\|\mathcal D_t S_\varphi\|_{L^1(d\mu)}\le
2\|\varphi\|_1\|V\|_{L^2(d\mu)}\|\mathcal D_t V\|_{L^2(d\mu)}=o(1)$。
所以分部后只付 $K o(1)$。这些卷积在 $L^2(\mathbb R)$ 稠密。事实上 $v_0^2$ 非零且紧支，傅里叶变换为整函数，实零点为零测集。若与全部卷积正交，则与其反射核卷积后为零，按 Plancherel 原函数为零。以 $\|\mathcal D T_KY\|_{L^2(d\mu)}=O(1)$ 作稠密延拓，即得任意所需 $b$ 的切向结论。

## 2. 下界

用 (2)、(3)、(4)、(5)、(6)，在

$$
 M(\mathscr E_N-Q_N^*-\beta_N R^4)-2P_*/\Omega
$$

中除 $o(1)$ 外至少还剩

$$
 M(Q_N(f)-Q_N^*)+\int\left[
       \tfrac{\alpha_L}{2}(\operatorname{div}_{\mathcal D}Y)^2
      -g[v_0]\operatorname{div}_{\mathcal D}Y\right]d\mu .
$$

取任意光滑紧支 $a(s)$，以 $[a']$ 处的切线下估散度平方项。取 $b=\alpha_L a'-g v_0$，用 (11) 和[质量下界 (9)](variation.md)，令 $A$ 足够大覆盖 $b,b'$ 的支撑。对 $T_K Y$ 完全平方，再令 $K\to\infty$，得下极限至少为

$$
 -\frac2\Omega\int_\mathbb R
      \left(\frac{\alpha_L}{2}|a'|^2+
                  \frac{|\alpha_L a''-g v_0'|^2}{4k(s)}\right)ds .
$$

取 $a$ 在 $H^2$ 逼近整线极小解 $w$。确实 $-\alpha_L w''+2k w=-g v_0'$，故 $w''\in L^2$。括号积分趋于 $\int(\alpha_L w'^2/2+k w^2)=J_*$，最后一式用方程测试 $w$。至此得到下界，未丢掉散度内的切向交叉项。

## 3. 从真谐波极小点出发的恢复

任取 $Q_N^*$ 极小点 $f$，先沿子列固定极限墙。取实光滑紧支奇核 $\varphi$，写 $a=\varphi*v_0$。令

$$
 A(X)=\int\varphi(r)V(X-rn/M)\,dr,\qquad U_v=M^{-1}A(v/N)n .
$$

$A$ 一致有界，均值为零。其频带与 $V$ 相同或更小，故原格平均也**精确为零**。由 (5) 和沿法向对卷积核求导，

$$
 A-[a]\to0,\quad \mathcal D_n A-[a']\to0,\quad
 \mathcal D_t A\to0\qquad\text{于 }L^2(d\mu).
$$

$\mathcal D_n^2 A$ 也在该范数下有界。由此对 $U$ 的实际水平能有

$$
 MH\longrightarrow\frac2\Omega\int_\mathbb R\tfrac{\alpha_L}2|a'|^2ds,
 \qquad \|\mathcal D(Y-A n)\|_{L^2(d\mu)}\to0 .
$$

为看清两式，在 $|k|>\mathrm{const}\,\rho$ 的频带中，若法向波数占主导，$\mathcal D_n$ 的平方尾由 $\mathcal D_n^2$ 控制，为 $O((\delta/\rho)^2)$；其余由切向梯度趋零控制。小频带用一致声学展开，带外水平符号至多 $C|k|^2$。对滤波差可先取任意小的常数乘 $\rho$ 分割，再把常数降到零。

为满足球帽，用[式 (8)](variation.md)中

$$
 \eta_v=M^2\left(\sqrt{1-A(v/N)^2/(B^2 M^2)}-1\right),
 \qquad \eta(X)=-A(X)^2/(2B^2).
$$

$g_v$ 满足实际帽。由于 $A$ 与缩放导数的 $L^2(d\mu)$ 界，离散样本的 $M\langle A^2\rangle_N$ 有界，$H_N(\eta)=O(M)$。分片与连续 $A$ 的 $L^2(d\mu)$ 误差为 $O(\delta)$，故其平方在 $L^1(d\mu)$ 中逼近。根号展开余项为 $O(M^{-2}A^4)$，在所需积分下也趋零。修复均值后得到 $f'$，且

$$
 M(Q_N(f')-Q_N^*)\longrightarrow\frac2\Omega\int_\mathbb R k a^2 ds .
$$

扰动后的插值与 $q$ 的 $L^2(d\mu)$ 差为 $O(M^{-2})$，因为式 (7) 的 $b$ 满足 $M\langle b^2\rangle_N=O(1)$。所以 (2) 的耦合项仍能用原 $V$，得到 $MJ_N\to-(2g/\Omega)\int v_0 a'$。四次项用 (6)。这便给出 $a$ 对应的整线试探上界。

最后，这类 $a$ 在奇 $H^1(\mathbb R)$ 中稠密。卷积以 $v_0$ 为核是 $H^1$ 上有界自伴算子，傅里叶乘子几乎处处非零，在奇子空间内核为零，故像稠密。再以光滑紧支奇核逼近输入即可。极小解 $w$ 由唯一性为奇函数，故可逼近到 $-J_*$。每个子列均可进一步选出上述方向和剖面，最终值与选择无关。连同下界，证明[主文 (1)](README.md)。

## 4. 近极小点上各项能量的分配

上述证明还确定了各项。若 $\mathscr E_N-E_N^*=o(1/M)$，记

$$
 J_{\rm el}=\frac{\alpha_L}{2}\int w'^2,\qquad
 J_{\rm cap}=\int k w^2,\qquad J_*=J_{\rm el}+J_{\rm cap}.
$$

则

$$
 \boxed{\displaystyle
 M\big(H,\ Q_N(f)-Q_N^*,\ J_N\big)
 \ \longrightarrow\ \frac2\Omega
           \big(J_{\rm el},J_{\rm cap},-2J_*\big).} \tag{12}
$$

此外，按第 1 节同一切片平移，水平梯度在放大尺度下趋于纯法向，位移 $Y$ 在每个固定管内依测度趋于相应的 $w n$。

证明只需保留第 2 节删掉的非负项。令

$$
 D_a=\frac2\Omega\left(\int
   \left(\frac{\alpha_L}2|a'|^2+\frac{|b'|^2}{4k}\right)ds-J_*\right),
 \qquad b=\alpha_L a'-g v_0 .
$$

取 $A$ 也包含任一指定的固定管。对固定 $a,K$，以下各量之和的上极限至多 $D_a+C_a/K$：

* $MH$ 超过 (3) 右端乘 $M$ 的非负差；
* $\tfrac{\alpha_L}2\|\operatorname{div}_{\mathcal D}Y-[a']\|_{L^2(d\mu)}^2+
 \tfrac{\alpha_T}2\|\operatorname{curl}_{\mathcal D}Y\|_{L^2(d\mu)}^2$；
* $\int_{\mathcal T_A} k_N|T_KY-[b'/(2k)]n|^2d\mu$。

因 $D_a\to0$ 当 $a\to w$ 于 $H^2$，先令 $K\to\infty$ 再逼近 $w$，结合 (10) 即得位移在固定管内的测度收敛。这里允许扩张 $A$ 来容纳每个新试探。水平谐波极限由前两项得到。对 $J_N$ 用 (2)、(5) 和散度收敛；最后由总能减得 $Q_N(f)-Q_N^*$ 的极限。

具体说，梯度的强结论是
$\lim_{a\to w}\limsup_N\|\mathcal D Y-[a']n\otimes n\|_{L^2(d\mu)}=0$
（仍用紧支光滑逼近）。因为周期全梯度的平方积分等于散度和旋度的平方积分之和，且对固定 $a$，$[a']$ 与切向导数的配对趋零，见 (11) 的切向部分。展开平方即得。没有从测度收敛推出全域 $Y$ 的未截断二阶矩收敛。
