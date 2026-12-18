# 直接在真原子胞里做深负条带：一条可证明的联合极限上界

不把此前「先连续，再深负」偷换为微观联合定理。这里单独在原**零热、无截断、固定水平投影三角 Mie** 的 \(N\times N,\ 6\mid N\) 原子胞做可行构造。固定非退化 \(p>q>2\)，取 \(\tau_N\uparrow\tau_z\) 在下方；令
\[
 \mathfrak m_N=-\frac{N^2}{2}\Lambda_{\tau_N}(K)\to\infty
\]
为真面外物理 Hessian 角点质量的绝对值（\(\Lambda\) 不省共同物理因子），假定 \(\mathfrak m_N=o(N^2)\)。各点位移 cap \(B/N\)，固定 B>0。记 \(\mathscr E_N=N^2(E_N-E_{\rm flat,N})\)，\(R^2=8B^2/9,\ \hat\sigma=\pi B^2\sqrt{C_Z+2C}/9\)（把势参数 c 归入 \(\mathfrak m_N\)）。则构造真实允许态满足
\[
 \min_{\rm cap}\mathscr E_N\ \le\
  -R^2\mathfrak m_N+\frac{2\hat\sigma}{\Omega}\sqrt{\mathfrak m_N}
       +o(\sqrt{\mathfrak m_N}),\qquad \Omega=\sqrt3/2.
\]
这里**仅可达上界**，不排除二维真原子态更低、不同墙向，且没有热蚀缩或 Gibbs 问题。若用 detuning \(\tau_N=\tau_z-s_N/N^2\)，精确质量 \(\mathfrak m_N=c_zs_N(1+O(s_N/N^2))\)；在 \(s_N=o(N^{4/3})\) 才可直接把右式两项的质量换成 \(c_zs_N\) 而不丢 \(\sqrt{s_N}\) 精度。

更慢的联合域：若 \(0<\eta<\min(1,q-2)\)，并 \(\mathfrak m_N=o(N^{2\eta/(1+\eta)})\)，同一态给
\[
 \mathscr E_N^{\rm trial}
    =-R^2\mathfrak m_N+2\hat\sigma\sqrt{\mathfrak m_N}/\Omega
       +\beta R^4+o(1)
\]
（这里是真试探态的等式，不声称联合最优能的第三项）。

## 1. 真颜色样本，cap 与均值严格通过

取 \(\varepsilon=\mathfrak m_N^{-1/2}\)；令壁沿一条单位最短格向，法周期 \(\Omega\)。活动色 t 是 #173 的两条正弦墙（取 c=1），各宽 \(O(\varepsilon)\)，中间等宽平台 ±B、半周期平移反号。令 \(q=(t,B,-B)\)，按三角子格颜色在原点放 \(z_{m,n}=q_{c(m,n)}(n\Omega/N)/N,\ U=0\)。样本逐点精确 legal；对每固定 n，m 扫全周期三色恰均匀，故均值是 t 样本均值/3，而 N 偶给精确0；无需删均值再冒一毫米不合帽。三色的可重构 \(Z=t/3\)、\(W\) 为常数加一分量 t，\(|W|^2=2B^2/3+2t^2/9\)。三个 Fourier 口袋分别有切向相位 0、±2π/3，哪怕一维调制高频，**它们互不 alias**。光学 mass 乘精确离散 \(\langle|W|^2\rangle_N\)，不误给竖声加一个角点质量。

## 2. 可解析误量：墙厚真的被格点分辨

\(t\) 是 C¹ 的分段正弦，\(\|t'\|_2^2=O(\varepsilon^{-1}),\ \|t''\|_2^2=O(\varepsilon^{-3})\)，总变差 O(1)。一维样本 DF 的系数是连续系数按 N 周期折叠。对主带余 alias 用 Cauchy 和 \(\sum_{j\ne0}|\ell+jN|^{-4}\le C N^{-4}\)，在 H¹ 的差 ≤\(CN^{-1}\|t''\|_2\)（含连续漏带），DF 的 H² 半范数 ≤\(C\|t''\|_2\)。故主导导数能与连续之差 \(O(N^{-1}\varepsilon^{-2})\)（因 \(N\varepsilon\to\infty\) 额外平方项更小），DF 的 H^{1+η/2} 平方为 \(O(\varepsilon^{-1-\eta})\)（插值）。样本光学 mass 的 Riemann 和误 \(\le C/N\)（总变差；因此能误 \(O(\mathfrak m_N/N)\)）。

真 \(\Gamma,K,K'\) 色散在固定参数邻域
\(\Lambda_\tau(K+k)=\Lambda_\tau(K)+C(\tau)|k|^2+O(|k|^{2+\eta})\)；
Γ 相同结构、质量零、系数 \(C_Z(\tau)\)。绝对 \(2+\eta\) 键矩给一致误，K 线性项由三重转对称为零；高波矢仍可给同一个宽界（离口袋不小、色散有界）。严格使用 \(\tau_N\) 的质量，刚度换 \(\tau_z\) 的误 \(O((\mathfrak m_N/N^2)\varepsilon^{-1})\)。故
\[
 \mathscr E_{2,N}=
 -\mathfrak m_N R^2+2\hat\sigma/(\Omega\varepsilon)
    +O\!\left(N^{-1}\varepsilon^{-2}+N^{-\eta}\varepsilon^{-1-\eta}
                    +N^{-2}\varepsilon^{-3}\right).
\]
这是二次试探能，用连续正弦 ODE 评价竖梯度加质量损就是墙常数；没有把 \(N\) 的格距设为已趋零。三种相对误量分别为 \(1/(N\varepsilon)\)、\((N\varepsilon)^{-\eta}\)、\((N\varepsilon)^{-2}\)。

## 3. 有界四次能与慢窗常数项

原纯面外逐键 Taylor 为偶，剩余高阶按真实 \(|z_x-z_y|\le2B/N\) 与绝对和得 \(N^2\) 归一后的六次余 \(O(N^{-2})\)，四次总量 \(O(1)\)。慢窗内 §2 的三项误全 o(1)。要把四次读出，不借用固定 s 的 Γ 极限：把每键两端 t(n) 与 t(n+\(\Delta n\)) 在平均下换成同一点，误 \(\le C|R|/N\)（一维采样总变差同阶，按 m 的每色均匀）；各真实四次键权的一阶矩绝对可和。剩下是每色光学相位平均，Γ 的常竖移在共点差消掉；原模型四次恰 \(\beta(\tau_N)\langle|W|^4\rangle_N\)。\(\beta(\tau_N)\to\beta\)，两墙面积 \(O(\varepsilon+1/N)\)，\(|W|^4=R^4\) 在两纯平台，因此四次为 \(\beta R^4+o(1)\)。这使慢窗上界可保 O(1) 常数，但仍不判断联合微观下界、更强的温度/Gibbs 或 #184 的有限微观形貌选择。

复验：python -B check_microscopic_deep_stripe.py。核精确颜色平均/均值，DF 别名与位移帽以及三种分辨率的导数误；独立测试不作为原势级数和的证明。
