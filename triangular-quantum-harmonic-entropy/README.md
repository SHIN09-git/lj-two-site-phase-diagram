# 零温与任何正温对软边的判断不同：量子零点二导阈值移动到 q>4

仍限固定水平三角投影、无限无截断 \(p>q>2\) Mie 非退化谐波窗。经典平板/非线性证明原样；本稿只计算把正谐波算子当量子独立振子的自由能。令标准化的 \(\mathcal Q=\int_{\mathrm{BZ}}\mathrm{tr}\sqrt{D(k,\delta)}\,d^2k\)（零点物理值乘光滑正的 \(\hbar\sqrt{pa^{-p-2}/m}/(2|\mathrm{BZ}|)\)）。对于**上边**从稳定侧 \(\delta=\tau_L-\tau\)：
- \(2<q<4\)：\(\mathcal Q''\) 有限；其首个高阶非解析指数 \(\alpha_Q=\frac12+3/(q-2)>2\)。
- \(q=4\)：\(\mathcal Q''(0)\) 仍有限，但 \(\mathcal Q''(\delta)-\mathcal Q''(0)\sim\pi\sqrt2\,a^2 C_\log^{-3/2}/\sqrt{\log(1/\delta)}\)，正的极慢趋零。
- \(q>4\)：\(\mathcal Q''\) 负对数发散，系数由真实各向异性 quartic 决定。
而在**任意固定正温**，量子谐波自由能的首奇性和前稿经典公式相同，二导发散阈值是 q≥3，不是这个零温阈值。这个**温度与临界次序**不等于真体系量子相变；不忽略真实非谐性。

## 1. 上边对零点的幂级数

令 \(r=|k|\)，纵低支除去 r² 后为 \(d(r,\delta)=a\delta+C_q r^{q-2}+o(r^{q-2})+o(\delta)\)（2<q<4），q=4 时 \(C_\log r²\log(1/r)\)，q>4 时 \(C_4(\theta)r²\)。a、C 三项与上两稿同一记法、全方向系数严格正。横/纵混合 O(r⁴) 来自解析偶余项、长尾纯纵，除 r² 后为 O(r²)；另一个平面二次横块在归一后保持正隙。因此对实际**特征支** \(d_\delta=a+o(1)\)，更高 δ 导数 \(O(r^4)\)（归一均匀谱隙二阶微扰至少两个 offdiagonal，解析结构到任意固定 δ 阶）。面外解耦且正声速。于是 \(\mathcal Q^{(m)}\) 的首奇项才可独立用
\(2\pi D_m a^m\int_0^\varepsilon r^2(a\delta+C_q r^s)^{1/2-m}dr,\ D_m=\prod_{j=0}^{m-1}(1/2-j), s=q-2\)。
其余 δ 链导数至少多一个 r^4 或少一个小分母，不改变第一次奇性内部常数。严格积分后：
\[
\mathcal Q^{(m)}\sim
 \frac{2\pi}{s}D_m\,a^{1/2}(a/C_q)^{3/s}
 \,B\!\left(3/s,m-\alpha_Q\right)\delta^{\alpha_Q-m}\quad(m>\alpha_Q).
\]
\(m=\alpha_Q\)（整数）时换最后两项为 \(\log(1/\delta)\)；\(m<\alpha_Q\) 连续到0。径向相空间从经典 \(\log\) 的 \(r\,dr\) 变为 \(\sqrt{\lambda_L}=r\sqrt d\) 的 \(r^2dr\)，这是阈值移动的原因。

q=4：令 \(r_\delta^2\log(1/r_\delta)=a\delta/C_\log\)。临界 \(\mathcal Q''(0)\) 的径向核 \(\propto [r(\log 1/r)^{3/2}]^{-1}\) 可积。差的领先量由失去的临界内圈决定：
\(\int_0^{r_\delta} dr/[r(\log 1/r)^{3/2}]=2/\sqrt{\log(1/r_\delta)}\)；
实际 δ 内圈与外圈差各只有 \(O([\log(1/r_\delta)]^{-3/2})\)，均匀首符号误差 o(1) 再加正支撑，给首页有限 cusp 常数。m>2 按此半径，首为
\[
  2^{3/2}\pi D_m\, a^2 C_\log^{-3/2}
          B(3/2,m-2)\,\delta^{2-m}/(\log(1/\delta))^{3/2}.
\]
q>4：\(\mathcal Q''\sim-\frac18a^2(\int C_4(\theta)^{-3/2}d\theta)\log(1/\delta)\)；系数不是取 C₄ 的算术平均。

## 2. 下角点与任一固定正温

下角点 \(a_K\Delta+C_K r^2\) 有两个相同口袋。零点修正一阶有限、二导 \(\mathcal Q''(\Delta)\sim-\pi a_K^{3/2} C_K^{-1}\Delta^{-1/2}\)，所以扣常数与线性项后的第一项是 \(-4\pi a_K^{3/2}\Delta^{3/2}/(3C_K)\)。它与经典的 \(\Delta\log(1/\Delta)\) 不是同一奇性；零点的一阶响应不靠软角点自动锁住间距端点。

对固定 β 或 T>0，单模自由能
\[
 k_BT\log(2\sinh[\hbar\omega/(2k_BT)])
 =\tfrac12k_BT\log(\omega^2)+\text{常数}
    +k_BT\log\!\left(\frac{\sinh[\hbar\omega/(2k_BT)]}{\hbar\omega/(2k_BT)}\right).
\]
最后对 \(\omega^2\) 在整个有界正谱的复邻域解析（最近虚频零点对应负 \(\omega^2\)）；对矩阵可用统一 Cauchy 函数演算，即在软点也给正则 \(\delta\) 贡献。故任意固定 T>0 的首非解析项严格是经典同一系数，而 **直接 T=0** 则是本节或 §1。没有声称把 T→0 与 δ→0 的联合 crossover 随意交换。

## 复跑

python -B check_quantum_entropy.py

五个径向 hypergeometric 阶、q=4 cusp、经典解析去奇项以及两角口袋的独立常数。实际 C 仍来自前稿 Gaussian/Poisson–Mellin、非退化相图与角点证明。边上零平移去除，所有量为局部量子谐波模型。
