# 有限 Ginzburg 温标的真实 cap 必须蚀缩：原 Γ 率函数不可能原样成立

沿用原无截断三角 Mie 固定水平投影、非退化谐波窗、真实 A/N 三维 cap、\(\sqrt{\epsilon_N}N\log(2+N)\to\Theta>0\)。在上稿安全盆下界的另一侧，本文证明存在**粗但严格**常数 \(c_*>0\)（随平层谱/晶格，可统一对截断之外的固定模型）使未归一 Gibbs 形貌上界可限制于
\[
                  |\mathcal C_j(x)|\le A-c_*\Theta
                 \quad\text{a.e., every colour }j .
\]
离开该盆的固定小强 \(L^2\) 邻域的质量压到 \(s_N=(\epsilon_NN^2)^{-1}\) 速度上的超指数（无穷率）；参数条件使安全盆保有一有限率形状时，归一后也成立。与前稿的充分行程余量构成**非锐**上下夹逼，不说真实侵蚀量就是这里的 c_*\(\Theta\) 或上篇高斯椭球。特别就算原盆中平态稳定，有限 \(\Theta\) 的 LDP 也不能把**未经蚀缩的**确定性 Γ 率原样搬来。

## 1. 构造能被真实高 Gaussian 支配的独立块噪声

取 T_N→∞、\(T_N\le\sqrt{\log N}\) 的高谱正投影 \(P_H\)（与临界真实平层 H 交换），其补包括低秩 O(T_N) 和真正零模。对任一固定单位位移方向 v，把格点铺成边长 \(b\asymp\sqrt N\) 的小盒（末端整余可丢），取盒上独立的标量近邻 Dirichlet Gaussian Z 沿 v，协方差 \(c_d\epsilon_N L_{\rm blk}^{-1}\)。有整个平层二次 \(H\preceq C L_{\rm lat}\)（无截断真二次权具二阶矩，横/竖符号在全 BZ 由声学近邻梯度上界），对盒内支撑的 w 有 \( \langle w,L_{\rm lat}w\rangle\le2\langle w,L_{\rm blk}w\rangle\)（共享边两端平方界）。于是取 c_d 足够小，在高子空间比较
\[
 \epsilon_N H_H^{-1}\succeq P_H\operatorname{Cov}(Z)P_H.
\]
不能将低谱删掉后仍假定盒独立；正确证明用逆二次变分，在 \( \sup_{y\in H}(2f\cdot y-y^THy)\) 取 \(y=P_H w\)，\(H\) 与 \(P_H\) 交换使能量不增，对 w 变分得式。故原高 Gaussian \(Y=P_H Z+R\)，R 与**整块场 Z**独立，R 支持高谱，协方差不大于原高 Gaussian。

任固定盒内距边 ≥ηb 的探点，Dirichlet \(L_{\rm blk}^{-1}\) 的该点对角 ≥c log b：变分取距探点 r 的截尾 \(\log(\eta b/(1+r))_+\)，顶点值 \(\sim\log b\)、近邻能 \(O(\sum_{r\le b}(1+r)^{-1})=O(\log b)\)，常数可取独立于固定 η（N 足够大依 η），无需精确 DGFF 极值定理。并且 PI 给 \(\|\operatorname{Cov} Z\|\le C\epsilon_N b^2\)。于是存在 \(\sigma_0>0\) 使这些探点上 \(\operatorname{Var}(Nv\cdot Z)\ge \sigma_0^2\Theta^2/\log N\)（充分大 N）。取例如 \(d=(\sigma_0/4)\Theta=c_*\Theta\)。

## 2. 不把罕异常数偏移藏进剩余场

若固定高纤维极小 x* 在至少 \(\mu N^2\) 个站点有 \(N v\cdot x_*>A-d\)（\(\mu>0\) 固定），证整个高 Gaussian 满足真实三维 cap 的概率超指数小。选择 η 足够小，使盒内可探区域丢掉的站点总量 \(<\mu N^2/8\)。高支 R 的 \(\|R\|_2\) Gaussian 最大方差 \(O(\epsilon_N N^2/T_N)\)，平均范数 \(o(1)\)：故若阈 \(\delta=d\sqrt\mu/8\)，\(\|R\|\le\delta\) 的失败为 speed 上超指数 \(e^{-c\delta^2 T_N s_N}\)。此事件下 \(Nv\cdot R<-d\) 的站点最多 \(\delta^2N^2/d^2\)，所以至少 \(c\mu N^2\) 个原近墙位点在盒深处且 R 不下移过多；至少 \(c\mu N^2/b^2\) 个不同盒可在条件于 R 后各选一个探点。其选择不读 Z，故盒独立仍可用。

投掉的低谱 \(P_L Z=(1-P_H)Z\) 的最大 variance \(O(\epsilon_N b^2)\)，平方范数期望 \(O(\epsilon_N b^2 T_N)\)。位移逐点投影 norm 由 \(O(\sqrt{T_N}/N)\|P_LZ\|_2\) 界（有限数的规范化平面波谱向量），所以 \(N\|P_L Z\|_\infty>d\) 的概率 ≤\(\exp[-c d^2 N^2s_N/(T_N b^2)]\)，也是超指数。这一事件依赖 Z，不去错误条件化；直接事后 union bound。

在上述两个良好事件上，真实 cap 要求每个选中的独立 Z 探点 \(Nv\cdot Z\le3d\)（x* 不足 d、R 向下最多 d、删掉低投影最多 d）。正常尾及方差下界给每个失败概率≥\(c(\log N)^{-1/2}N^{-9/32}\)（允许略放宽常数亦不影响指数）。盒数 \(\gtrsim\mu N\)，故全部合格 ≤\(\exp[-c_\mu N^{1-9/32}/\sqrt{\log N}]\)。加两个超指数事件，结论在任意固定 μ、v、Θ 下统一。这里没有把稀疏探点上的 R 值默认小：R 的全 ℓ² 小配合每盒**事后按 R 选探点**是关键。

## 3. 进入真实 Gibbs 上界，不能以 logZ 均值抵消罕事

在前稿高纤维 T2 估计中仍取中心对称大盒 ν；真实 cap 差集合为 D。变分只考虑支撑在 D 的 \(\mu\)，其相对熵相对 ν ≥\(-\log\nu(D)\)。保留一半熵：若半谱曲率 \(\delta_N<1/4\)，Cauchy+运输拟合给
\[
 \log E_\nu[e^g{\bf1}_D]\le E_\nu g+2E_\nu|\nabla g|^2+\tfrac12\log\nu(D).
\]
乘原 Gaussian 盒概率后其罕事因子≤\(\gamma(D)^{1/2}\)（D 在盒中），所以同样超指数。前篇的梯度迹平方估计保证其他项在 bounded scaled-energy 中只有 o(1) 的速率贡献；任意更高能中心仍由原 Γ 强制和低 Gaussian 切片保留固定比例给指数惩罚，最后可令能量截 K→∞。不能把无耗热噪声与确定形貌极小值相加后忽略 cap 罕事。

对有有限能的中心序列，窄低谱抽取与原三色强 L² 抽取相同极限（省去的高范数≤C/\(\sqrt{T_N}\)）。如果某色的极限场在正测度集满足欧氏大小 >A−d，有限方向网中取一固定 v 在一正测度集严格 \(v\cdot\mathcal C_j>A-d\)；强 L² 与逐色采样重建给实际至少 \(\mu N^2\) 个对应站点 \(Nv\cdot x_*>A-d\)。在有界能的 Γ 紧集上，对闭事件逐个极限/子列用此判定，得到加蚀缩约束的上界；大能用前述截断。宽抽取指数等价的未归一上界同前稿，若参考配分有可用有限速率下界，可直接归一。没有得到介于此必要帽和前稿充分安全帽之间的精确边界。

一个明确反驳未蚀缩 Γ 率的例子：A 充分大使平态严格安全、取 \(\lambda\le1,t\ge0\)；零均值 U=Z=0，令常 \(W=(A-d/2)e_0/\sqrt2\)。三色位移都严格小于 A，有限 Γ 能，原盆 LDP 会给其附近开集有限速率；但色0投影 \(A-d/2>A-d\)，故在足够小的同一 L² 邻域，真实归一概率超指数小。该反例不移植到严格次 Ginzburg（Θ=0）或固定实材料。

复验：python -B check_ginzburg_necessary_erosion.py。核 Dirichlet 块变分方向、正态幂与低秩删投影/熵常数。
