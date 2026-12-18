# 真原子彩墙窗口补全到 \(\mathfrak m_N=o(N^2)\)：原三色胞配帽、光学质量导项消去

仍固定真零热无截断三角 Mie、严格非退化幂域、固定水平投影、\(6\mid N\)、各点三维帽 \(B/N\)、去平移。真角点质量 \(\mathfrak m_N=-N^2\Lambda_{\tau_N}(K)/2\to\infty\)，\(\tau_N<\tau_z\)，只需 \(\mathfrak m_N=o(N^2)\)。则 #193 上界与本下界匹配：
\[
 \min\mathscr E_N=-R^2\mathfrak m_N+
          (2\hat\sigma/\Omega)\sqrt{\mathfrak m_N}
          +o(\sqrt{\mathfrak m_N}) .
\]
近最小原子态的三色胞图（归一 L²）到 #178 的相邻双色、三最短方向条带族距离趋零。这消除 #194 的 \(o(N^{4/3})\) 条件，**质量必须用真 \(\Lambda_{\tau_N}\)**。仍不判微观联合第三项、壁不可被格点分辨的 \(\mathfrak m_N\asymp N^2\)、实验或热态。

## 1. 改用精确内胞变量，不从松的 L² 盒投影付质量平方

取指数3同色子格 \(\Lambda_0\) 与其三个平移的代表 \(\delta_j\)（共同平移可使质心零，无需它们都在同一普通原胞）；每个超格胞定真正高度
\(q_j(X)=Nz_{NX+\delta_j}\)，这里 X 为超格胞中心在单位宏观环面的位置。每个 q 都真在 \([-B,B]^3\)，平均 \(\langle Z\rangle=0\)；\(Z=\frac13\sum q_j,\ q_j=Z+\sqrt2 e_j\cdot W\) 是颜色等距 DFT。原超胞平移群被该折叠完整覆盖。以 k 为**物理单位参考格波矢**在折叠 BZ 的代表（宏观波矢 \(\xi=Nk\)），原真实 Γ、K、K′ Fourier 向量是先逐分量乘 \(\exp(-ik\cdot\delta_j)\)，再固定颜色 DFT；这是指数3 Bloch 折叠的精确恒等（对 coset 向量展开 \(e^{i(k+\nu K)\cdot\delta_j}\)）。物理选口袋的光学强度与胞中心 W 因此会差一个线性 k 项，不能直接漠视。

在三个折叠本征支上，把两个光学支的统一负质量移去，得到正二次 \(\mathcal H_+\)。全折叠 BZ 上
\(\mathcal H_+(q)\ge cN^2\sum_k |k|^2|\hat q(k)|^2\)：
小 k 用 Γ 与两个 K 正曲率一致控制，远处用真唯一软点以外正隙（\(\tau_N\to\tau_z\)），光学移去负质量不降太多。按 #194，原水平能付全部非二次余项只损 O(1)，故
\[
 \mathscr E_N+\mathfrak m_N R^2
  \ge \mathcal H_+(q)+\mathfrak m_N\langle R^2-|W|^2\rangle_{\rm cells}
      -\mathfrak m_N\big(\|W_{\rm Bloch}\|^2-\|W\|^2\big)-C.
\]
这一步没用原 q 的任何光滑性。

## 2. 正核分辨率、能预算及线性质量项

取 \(w(k/\rho)\in[0,1]\)、实偶、平滑紧 Fourier 支撑、\(w(0)=1,\ 1-w^2\le C\min(1,|k|^2/\rho^2)\)。例如取光滑非负实偶频核的自卷积归一，反变换是非负 Schwartz 平方。将其在宏观环面周期化并以**原超格胞样本**求和，给连续滤场 \(Q\)（波矢乘 N）；取小 \(\rho\) 使核支撑不含任何非零采样别名，于是全部权恰和1，\(Q\) 每点仍在原色立方体，平均 Z 精确保住，不使用非正 Fourier 截断转帽。Parseval 给
\[
 \big\langle|W|^2\big\rangle_{\rm cells}-\big\langle|W_Q|^2\big\rangle
        \le C(N\rho)^{-2}\mathcal H_+(q).
\]
只损相对 \(C\mathfrak m_N/(N\rho)^2\) 的正能。

质量差在 \((1-w^2)\) 部分的每频算子范数 \(\le C(1-w^2)|k|\le C|k|^2/\rho\)，总损相对 \(C\mathfrak m_N/(N^2\rho)\) 的正能。在所滤低频部分一阶展开 Bloch 相位，二阶余同理仅损 \(C\mathfrak m_N/N^2\)。线性项有形式 \((\mathfrak m_N/N)\sum_{\ell=1,2}\int A_\ell(Q)\cdot\partial_\ell Q\)（取其实部/符号均可，\(A_\ell\) 是固定的实线性场）：可由
\(Z_{\rm Bloch}=Z-i k\cdot(\sum_j\delta_j q_j/3)+O(|k|^2)\)、\(\|W_{\rm Bloch}\|^2=\|q\|^2-\|Z_{\rm Bloch}\|^2\)
及 Fourier 分部直接得，零频无常项。取每一 \(A_\ell\) 在六阱 \(v_i\) 的值，以不相交光滑 bump 造 \(\Psi_\ell(Q)=\sum_i\chi_i(Q)A_\ell(v_i)\cdot(Q-v_i)\)，其梯度在阱恰匹配。故 \(A_\ell-\nabla\Psi_\ell=O(\operatorname{dist}(Q,\{v_i\}))\le C\sqrt{R^2-|W_Q|^2}\) 在整立方体（近井势线性，余处紧）。周期总导积分0，剩项受
\[
 C\frac{\mathfrak m_N}{N}
      \sqrt{\langle R^2-|W_Q|^2\rangle}\sqrt{\langle|\nabla Q|_G^2\rangle}
 \le C\frac{\sqrt{\mathfrak m_N}}N
      \left[\mathfrak m_N\langle R^2-|W_Q|^2\rangle+
            \langle|\nabla Q|_G^2\rangle\right].
\]
关键是减去六阱梯度场之后才付质量一阶导项；直接用 \(\|Q\|_2\) 会退回较窄窗。

## 3. 匹配与原胞 L² 图

置 \(t_N=\sqrt{\mathfrak m_N}/N\to0,\ \rho^2=t_N\)。低频的 \(\mathcal H_+\) 与连续 G 导数项相对误 \(O(\rho^\eta+\mathfrak m_N/N^2+\rho)\)（色投影展开在正 \(k^2\) 前系数的 O(ρ)，真实 Hessian \(2+\eta\) 键矩）。保留比例 \(C_0t_N\) 的全正能前述高部、Jensen 与余项，选 C₀ 大另留同阶正预算。因所滤 part 的正能≤全正能（频率乘子标量），综合得
\[
 \mathscr E_N+\mathfrak m_NR^2
 \ge (1-o(1))\big[
    \langle|\nabla Q|_G^2\rangle+\mathfrak m_N\langle R^2-|W_Q|^2\rangle
    \big] + c t_N \mathcal H_+(q)-C .
\]
非负色势、严约束和均值整齐；与 #193 上界除 \(\sqrt{\mathfrak m_N}\)，#173/#178 的校准和 BV 等号给两项匹配、滤后形貌。因此真胞样本相对滤后样本的 L² 差平方
\(\le C(N\rho)^{-2}\mathcal H_+(q)\le C/\sqrt{\mathfrak m_N}\)（用 \(\mathcal H_+\le C\sqrt{\mathfrak m_N}/t_N\)）。滤图与其分片常值同胞插值差 \(\le C N^{-1}\|\nabla Q\|_2\)（子格离散正交同 #194）。所以原胞颜色形貌也收敛到所述族，不只某个代理。海量 detuning 的微观质量若换 \(c_zs_N\)，条件仍须另按 #193 算，不能靠此下界去改术语。

复验：python -B check_microscopic_full_wall_window.py。真折叠谱相位、正样本核的凸性与量纲账；证明的质量消去用真实六阱和周期总导，非数据拟合。
