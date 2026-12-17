# 三角格的长程临界带：吸引幂逼近维度时，三极化窗口何时才存在？

二维单位三角格，成对力无截断，\(V(d)=d^{-p}-(p/q)d^{-q}\)、\(a\) 为最近邻距、\(\tau=a^{p-q}\)，原水平尺度和胞形固定，准许三维谐波扰动。这里检查**明确的长程条带 \(2<q\le2+10^{-4}\)**，与已证的 \(q\ge6\) 相距很远；不把两端之间的指数地带外推。记 \(Z_u=\sum_{v\ne0}|v|^{-2u}\)、\(E_u=(1-3^{-u})Z_u\)，设
\[
  H(x)=\frac{(3x+2)Z_{x/2}}{E_{(x+2)/2}} .
\]
**对每个这样的 \(q\)，存在唯一 \(p_c(q)>6\) 满足 \(H(p_c)=H(q)\)。**
若 \(q<p<p_c\)，没有任何尺度能使全三极化半正定；若 \(p=p_c\)，恰有一个尺度（面外角点与面内纵长波同时到边界）。若 \(p>p_c\)，完整稳定尺度恰在
\[
 \tau_z=\frac{E_{(p+2)/2}}{E_{(q+2)/2}}
       \ \le\ \tau\ \le\
 \tau_c=\frac{3p+2}{3q+2}\frac{Z_{p/2}}{Z_{q/2}} .
\]
\(\tau=\tau_z\) 只有面外 \(K,K'\) 非平移有限软模；当 \(\tau>\tau_z\)（包括上端）所有非零有限波矢均严格正。必要的长波上边界并不自动是有限波矢的充分条件，下面给全波矢证书。

特别令 \(\epsilon=q-2\)。临界斥力幂发散：
\[
       p_c(2+\epsilon)=\frac{8A}{3E_2\,\epsilon}+C_0+O(\epsilon),
       \qquad A=2\pi\rho_\Lambda=\frac{4\pi}{\sqrt3},\quad
       \frac{8A}{3E_2}\simeq 2.82261458 .
\]
模型在这个极限需要异常大的斥力幂（例如 \(\epsilon=10^{-4}\) 时约 \(p_c=28228.239\)），不是某个具体材料的推荐势或变形阈值。

## 1. 为什么接近长程维数时，声学测试能控制全波矢

本节先取 \(p\ge6\) 且 \(0<\epsilon\le10^{-4}\)。归一面内符号写 \(N_\tau=R_p-\tau A_q\)，其中 \(R_p,A_q\) 分别用
\(|v|^{-d-2}[(d+2)P_v-I]\) 求带 \(1-\cos(k\cdot v)\) 的和，\(d=p,q\)。此处 \(P_v=vv^T/|v|^2\)。长波纵/横矩阵为原[三角 Mie 面内](../triangular-mie-inplane-window/)公式：在 \(\tau_c\)，纵向二阶恰为 0，横向是
\((p-q)Z_{p/2}/[2(3q+2)]>3p/22\)（端点的弱等号亦足用）。超过 \(\tau_c\) 有纵向负长波。

以 \(\kappa=|k|\) 为单位晶格的物理波数。对 \(\kappa\le1/20\)，截断吸引声学和于 \(|v|\le R=1/\kappa\)。因径向截断保留六重旋转，**截断**声学矩阵仍精确用两系数
\((3q+2)Z^{\le R}_{q/2}/16\) 与 \((q-2)Z^{\le R}_{q/2}/16\)。把真实吸引与这个二阶矩阵比较：
\[
 \|A_q(k)-\kappa^2 P_q^{\le R}(k/\kappa)\|\le 170\,\kappa^{2+\epsilon}.
\]
内部分用余弦四阶余项，外部用 \(1-\cos\le2\)。确切粗常数：六边形层 \(j\) 的半径在 \(\sqrt3 j/2\) 与 \(j\) 间，有 \(6j\) 点。内侧 \(\sum_{|v|\le R}|v|^{-\epsilon}\le48R^{2-\epsilon}\)，外侧 \(\sum_{|v|>R}|v|^{-4-\epsilon}\le (81/4)R^{-2-\epsilon}\)（用 \(\sum_{j>R}j^{-3-\epsilon}\le(3/2)R^{-2-\epsilon}\)）；键矩阵范数至多 4，得 \(8+162\)。斥力完整四阶余量 \(\le (p+1)Z_{(p-2)/2}\kappa^4/24<p\kappa^4\)，因 \(Z_2<16\)。

关键是丢出去的吸引**长波**尾并不小：
\[
 \frac{Z_{q/2}^{>R}}{Z_{q/2}}>\frac1{10}\,\kappa^\epsilon .
\]
用层计数和 \(3R>2R/\sqrt3+1\)，分子至少 \(6(\kappa/3)^\epsilon/\epsilon\)，分母小于 \(6(8/5)(1+1/\epsilon)\)。因此在 \(\tau_c\)，纵向从真正色散中省下的吸引尾至少 \(p\kappa^{2+\epsilon}/10\)，横向已有 \(3p\kappa^2/22\) 的声学余量，截断吸引还只会减少它。另一方面 \(\tau_c\le(5/4)p\epsilon\)（\(Z_{q/2}\ge6/\epsilon,\ Z_{p/2}<18\)）。两侧误差加起来，在 \(0<\kappa\le1/20\) 不到
\((1/20+170\cdot5\epsilon/4)p\kappa^{2+\epsilon}\)。故正余量严格，**即使在声学阈值，非零极长波仍正**。

对其余波矢，取居中的六角 Brillouin 区，最近邻权 \(W=\sum_i|e^{ik\cdot e_i}-1|^2\ge\kappa^2/4\)（用 \(|k\cdot e_i|\le4\pi/3\)、\(\sin z/z\) 的弦下界及六重二阶矩）。[壳极化界](../phonon-stability/)使纯斥力 \(R_p\succeq(p-2)WI/4\succeq p\kappa^2 I/24\)。\(1/20\le\kappa\le1\) 的吸引绝对范数以同一内外截断控制：内侧 \(\le 20\kappa^2[1+\log(2/\kappa)]<100\kappa^2\)，外侧 \(\le162\kappa^{q}\le162\kappa^2\)；使用内侧实际系数 \(2\cdot 6\cdot(8/5)<19.2\) 可取两者总和 \(<260\kappa^2\)。\(\kappa\ge1\) 时绝对和 \(\le8Z_2<128\kappa^2\)。故在 \(\tau_c\)，吸引绝对范数最多 \(325\epsilon p\kappa^2 < p\kappa^2/24\)。临界符号全域正，纯斥力亦正，仿射插值给 \(0\le\tau\le\tau_c\)。

还能认出上端纵软色散是**正的 \(\kappa^q\)** 而非四阶。对截断以外大半径把吸引的“余弦减二阶”按 \(\kappa v\) 作格点 Riemann 和，径向大尾和小尾像[零压长波稿](../triangular-heat-longwave/)一样分别可积（\(2<q<4\)）。角度权为 \(|\cos\theta|^q\)，
\(\int |\cos|^{q+2}/\int |\cos|^q=(q+1)/(q+2)\)。角平均 \( (q+2)P-I\) 因此只留下纵向系数 \(q\)，横向的一阶非解析项恰为零。若 \(C_s>0\) 是零压稿首式中去除 \(\tau_*\) 的常数，则 \(\lambda_{\rm soft}\sim q\tau_c C_s\kappa^q\)。斥力余量 \(O(\kappa^4)\) 和横向二阶间隙使这个首项不受极化调整影响。

## 2. 从两个端点得到精确的幂相线

[全幂域面外角点稿](../triangular-heat-ratio/)要求 \(\tau\ge\tau_z\)。对任意 \(p>q>2\)，至少必须有 \(\tau_z\le\tau_c\)，即 \(H(p)\ge H(q)\)。在 \(p\ge6\) 的这条长程带，第一节已将必要条件变为充分，且判定包含等号。

判别较小 \(p\) 无需要证明它们的面内充分性。\(H(q)>3/\epsilon\)（\(Z_{q/2}\ge6/\epsilon,E_s<16\)）；对 \(2.01\le p\le6\)，\(H(p)\le20(4/3)^3(101)<3/\epsilon\)。对 \(2<x\le2.01\)，\(H\) 严格下降：令 \(\delta=x-2\)，
\(\mathbb E_{Z_{x/2}}\log Q\ge 5/(32\delta)\)，用 \(Q\le j^2\)、\(Q\ge j\)（\(j\ge3\)）和 \(\int_3^\infty y^{-1-\delta}\log y\,dy\) 下界分子；分母用 \(6(8/5)(1+1/\delta)\)。另一方面 \(\mathbb E_{E_{(x+2)/2}}\log Q\le Z_{3/2}/6<16/5\)（\(\log Q\le\sqrt Q\)）。于是
\[
       (\log H)'=\frac3{3x+2}
       -\frac12\mathbb E_{Z_{x/2}}\log Q
       +\frac12\mathbb E_{E_{(x+2)/2}}\log Q<0.
\]
在 \(x\ge6\)，[前一 Mie 面内稿](../triangular-mie-inplane-window/)已经证明 \(H\) 严格上升，且 \(H(x)=3x+2+O(x3^{-x/2})\to\infty\)。所以恰一个 \(p_c(q)>6\)，所有 \(p\) 的分类随之得到。

最后由圆盘格点计数 \(N(R)=\pi\rho_\Lambda R^2+O(R)\) 分部求和，
\(Z_{1+\epsilon/2}=A/\epsilon+B_Z+O(\epsilon)\)（\(B_Z=\pi\rho_\Lambda+2\int_1^\infty[N(R)-\pi\rho_\Lambda R^2]R^{-3}dR\)）。\(E_{2+\epsilon/2}=E_2+(\epsilon/2)E_2'+O(\epsilon^2)\)；代入 \(H(p_c)=H(q)\) 得常数项
\[
 C_0=\frac{8B_Z+3A-4A E_2'/E_2}{3E_2}-\frac23 \simeq 2.09312066 .
\]
数值可用 Eisenstein 计数的 \(Z_u=6\zeta(u)L(u,\chi_{-3})\) 复算；该显示数字不承担边界证明。

## 3. 复算

~~~
python -B marginal_bounds.py
OPENBLAS_NUM_THREADS=1 python -B marginal_numeric.py
~~~

前者纯有理核验统一常数；后者用 mpmath 核验相线的数值与主要渐近，并用 NumPy 截断原始符号抽点。完整声学与波矢比较来自解析不等式。没有对 \(2+10^{-4}<q<6\) 或真实材料的稳定性给结论。
