# 不用小波数展开求平均条带能量

这里检查[格点修正](sharp.md)的系数和符号。对象是**所有法向平移的条带试探均值**，不是逐原子优化或有限 $N$ 真极小值。取 $B=1$，$M=\sqrt N$，故 $\delta=N^{-1/2}$。由真实质量方程反求 $\tau_N$。定义

$$
 D_{\rm trial}=-\frac{\langle Q_N^{\rm stripe}\rangle_{\rm shifts}
               +M^2 R^2-2\hat\sigma M/\Omega}{M r_q(\delta)} .
$$

[30 组记录](averaged.csv)中，$N$ 表示原子胞每边周期数，最大规模用下述一维求和计算，未分配 $N^2$ 个原子。表中显示 $D_{\rm trial}/\mathcal D_q$。

| $(p,q)$ | $\mathcal D_q$ | $N=1536$ | $N=24576$ | $N=786432$ |
|---|---:|---:|---:|---:|
| $(8,2.5)$ | 0.702453 | 1.063837 | 1.007562 | 1.000560 |
| $(8,3)$ | 0.327954 | 1.014514 | 0.999820 | 0.999792 |
| $(8,3.5)$ | 0.348229 | 0.915493 | 0.956285 | 0.981580 |
| $(10,4)$ | 0.116053 | 1.285925 | 1.206763 | 1.153900 |
| $(12,6)$ | 0.242316 | 0.988565 | 0.997205 | 0.999510 |

$p=10,q=4$ 的趋近很慢，应保留这一行。单取对数首项在最大测试尺寸仍有约 15% 的相对偏差。

## 1. 对整行求和

取 60 度原格基，水平沿第一基向量，颜色为 $i-j\bmod3$。第 $n$ 行的同色位移水平分量为 $3(j+n/2)$，法向分量 $n\Omega$。记

$$
 A_t(n)=\sum_{j\in\mathbb Z}
  \left[9(j+n/2)^2+\Omega^2 n^2\right]^{-(t+2)/2},\qquad
 F(d)=\int_0^\Omega (x(y+d)-x(y))^2dy .
$$

对平移平均、合并三支后，除连续双墙能外的修正精确为

$$
 \frac{2M I_0}{\Omega}(h(\tau_N)-h)
 +\frac{D_{\tau_N}N^2}{6\Omega}\sum_{n\ge1}
 [\tau_N A_q(n)-A_p(n)]\,[F(d_n)-\pi k d_n^2],
 \quad d_n=n\Omega/N,\ k=\omega M.
$$

这里 $F$ 周期而 $d_n^2$ 不作周期折回。第一项来自按实际刚度加回二次项。第二项用原符号，未将格点色散换成 Taylor 截断。$n=0$ 没有贡献，正负行已合并。

## 2. 宽度有限的正弦段

取 $z=\operatorname{dist}(d,\Omega\mathbb Z)$，$w=\Omega/2-z$。设 $J(x)=\pi-(\pi-x)\cos x+2x-3\sin x$ 对 $0\le x\le\pi$，外延为 $4x-\pi$。则
$$
 F(d)=\frac2k[J(kz)-J(kw)+4kw-\pi].
$$
可由 $F''(d)=2\int x'(y)x'(y+d)dy$ 验证，两段导数形状相同、符号相反。$J''(x)=(\pi-x)\cos x+\sin x$ 恰为缩放后的单墙导数相关。近零用消去二次项后的级数，避免小差相减。

## 3. 无限尾与数值控制

令 $u=(t+2)/2,\ a=n\Omega/3$。对 $A_t(n)$ 用 Gamma 积分和一维 Gaussian 的 Poisson 求和，零模为
$\sqrt\pi\,\Gamma(u-1/2)n^{-t-1}/(3\Omega^{t+1}\Gamma(u))$，余项为

$$
 \frac{4\sqrt\pi}{3^{2u}\Gamma(u)}
 \sum_{j\ge1}(-1)^{nj}(\pi j/a)^{u-1/2}K_{u-1/2}(2\pi a j).
$$

零模用 Hurwitz zeta 求 $n>N$ 的幂尾，周期量按余数类求，二次量单独求。余项指数衰减，默认取前 36 行与前 36 个倒格模；以 60 项交叉核对最小 $N$。另用有限宽的直接行和、独立密格积分及 $I_0,I_2$ 的已知值检查行系数、平移差和谱积分。$I_\gamma$ 采用半余弦变换 $2\cos(\pi u/(2\omega))/(1-(u/\omega)^2)$，在可去奇点改写为 sinc。

运行 `python -B row_sum.py`（NumPy、SciPy）重建表。以上是双精度控制，未将截断误差写成严格区间。[主定理](sharp.md)不依赖数表。

## 4. 单独检查 $q=4$ 的下一项

[有限部公式](logarithm.md)按 $p=10$ 给出 $\mathcal D_4=0.1160526781134$，$\mathcal C_4=-0.1212184544125$。故在表中应以 $\mathcal D_4-\mathcal C_4/\log\sqrt N$ 与 $D_{\rm trial}$ 比较。未用上表拟合任何系数。

![10–4 势的相对偏差，对数首项与加入有限部之后的六点比较](log_comparison.png)

[六行原数](log_comparison.csv)中的相对偏差为行和结果除以各自预测再减一。最小周期的偏差由 28.59% 降至 0.0933%，最大周期由 15.39% 降至 0.00134%。图中两轴均为对数刻度。这里检验的是**谐波试探均值**。单独的余量在有限 $N$ 下仍可能依赖取样平移。

运行 `python -B log_term.py`（另需 mpmath），再用 `python -B plot_log.py`（Matplotlib）出图。前一个脚本用 $Z_s=6\zeta(s)L_{-3}(s)$ 的 Laurent 展开求 $F_0$，以不同的热核拆分复核。具体地，将同色格的 Mellin 积分在 1 处分开，小时间部分用 Poisson 求和，得

$$
 F_0=-1+\frac{\pi\gamma_E}{3\Omega}
 +\sum_{v\in\Lambda_0\setminus0}\frac{e^{-|v|^2}}{|v|^2}
 +\frac{\pi}{3\Omega}\sum_{\xi\in\Lambda_0^*\setminus0} E_1(|\xi|^2/4),
 \qquad E_1(x)=\int_x^\infty e^{-t}\frac{dt}{t}.
$$

两种实现给 $F_0\simeq-0.18514660253$。谱矩导数在积分内乘 $\log|u|$，以原谱矩的中心差分复核。表格使用已舍入的 `averaged.csv`，保留多位只为方便检查差值。
