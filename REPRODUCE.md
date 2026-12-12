# 复算入口与跨编译器检查

在项目根目录运行。第一条命令编译并执行区间验证程序。第二条使用 Arb 球算术重算关键常数，核对相图的临界值截面，运行路径计算器测试。两条命令的工作互补。

```sh
python -B verify_phase.py --jobs 6
uv run --no-project --with python-flint python -B verify_points.py
```

第一条只需要 Python 3、C++17 和标准库。Windows 请在 Visual Studio 的 x64 开发者命令提示符运行。Linux 默认使用 `c++`，也可用 `--cxx g++`。核对时请用全新编译，避免 `--reuse` 使用已有的二进制文件。第二条如已安装 python-flint，可直接执行 `python -B verify_points.py`。项目根目录的图片与 `barrier_paths.csv` 不参与证明。

## 补充小角定理的 19 项复算

从 [2597cab](https://github.com/SHIN09-git/lj-two-site-phase-diagram/tree/2597cab9a42a81b3b3d13bca5bc589d63c6b83ef) 再次用 `git archive --format=tar` 生成归档，SHA-256 为 `b365b59bee627c5bdbfe3c79cb10a876a1ae25dc109ddf100a1219867c92c571`，分别解压到两个空目录。在同一台 x86-64 机器的 Windows（Python 3.11.15）和 Ubuntu 24.04 / WSL（Python 3.12.3）中分别执行 `python -B verify_points.py`，均使用 python-flint 0.9.0。两个进程成功退出。

两套环境各产生 201 行。移除首行 Python 和 python-flint 版本，将换行统一为 LF，保留第一行空行与最后一个换行，其余 200 行相同。[共同输出](verification-2597cab.txt)的 SHA-256 为 `5df4c13cb8b4c1f4ec01e122f0a6dbad4addb0a927972a44be5adb27bd301206`。这次包括相界复延伸和曲率、两个循环的直接交点计算、反复转变最小上极限以及无违规片段的连接检查。两个环境使用相同的数学方法与同一版本的球算术接口。

经 `git diff` 检查，该提交的 C++ 源码和头文件、`verify_phase.py` 及下节所列 19 份输入输出文件与 a8167f6 相同。C++ 复算记录仍对应下节的提交。这里单独复算了 Python 新增部分及其余入选脚本。

## 加入小角极限后的整套复算

重新对 [a8167f6](https://github.com/SHIN09-git/lj-two-site-phase-diagram/tree/a8167f6a1305a0e8e6ab2cf7ad488482929d5df8) 执行 `git archive --format=tar`，解包到两个空目录。该次 TAR 的 SHA-256 为 `83234d7a26c1fea170ff0d216bdf63469ae8e03289abfcb6ea67ce2746aec24e`。在同一台 x86-64 机器上，Windows 用 MSVC 19.44、Python 3.12.10、5 个并行任务，Ubuntu 24.04（WSL）用 GCC 13.3、Python 3.12.3、4 个并行任务。均重新编译，未传 `--reuse`。

两边独立跑完当前的 **17 个 C++ 程序，各 1,067 次调用**。比较每个程序在两个平台生成的输出及各自解包副本中保存的文件，17 组各自逐字节相同。[完整 SHA-256 表](verification-a8167f6.csv)给出每份文件的哈希、C++ 调用次数及名称。末两行是两个 Python 输入表，调用次数栏记 0，哈希取自归档文件。

Windows 解包目录中又以 Python 3.11.15、python-flint 0.9.0 跑完 `verify_points.py` 现有的 15 个脚本。这包括验证 98 段相界的函数值及斜率误差、复算面积和长度、推导 7,732 条禁用片段与保存表比对、核对 86 位反例，以及逐状态检查维数界。还在同一目录中以 Python 3.12.10、SymPy 1.14.0 单独运行 `python -B test_loop_words.py`，其中 10 项测试通过。两平台复算针对 C++ 证书，Python 部分只在 Windows 上执行。

## 2026-12-12 的首轮复算

首轮检查以 [11c971f 的源代码](https://github.com/SHIN09-git/lj-two-site-phase-diagram/tree/11c971f3b9726535d14cd0070c99763d6091ebcf) 为准。由同一份 `git archive` 分别解压到空目录。在同一台 x86-64 机器上使用以下环境。

| 环境 | 编译器 | 浮点相关选项 | Python | 并行数 |
|---|---|---|---|---:|
| Windows x64 | MSVC 19.44.35226 | `/O2 /fp:strict` | 3.12.10 | 7 |
| Ubuntu 24.04，WSL | GCC 13.3.0 | `-O2 -fno-fast-math -ffp-contract=off` | 3.12.3 | 5 |

两次完整执行都成功退出。下表的 13 份输出在脚本统一行尾后逐字节相同。其中 11 个 CSV 也与该提交保存的表格逐行相同。现在补入高晶胞两份 TXT 记录，方便核对。表中给出原始输出文件 SHA-256 的前 12 位，作为快速比对依据。

| 程序 | 独立调用次数 | 输出行数（不含首行） | SHA-256 前缀 |
|---|---:|---:|---|
| [height_global](height_global.txt) | 1 | 18 | `1c3c7068423e` |
| [height_center](height_center.txt) | 1 | 8 | `8f62c32fd430` |
| [phase_curve](phase_curve.csv) | 1 | 21 | `7d31271af272` |
| [phase_exterior](phase_exterior.csv) | 144 | 144 | `a86e5376b9c2` |
| [phase_radial](phase_radial.csv) | 105 | 105 | `9d35d170b8ec` |
| [gap_global](gap_global.csv) | 1 | 20 | `71449eb25eb9` |
| [gap_curve](gap_curve.csv) | 1 | 31 | `c924f206df39` |
| [inverse](inverse.csv) | 1 | 18 | `8dec1a13b29c` |
| [stacking](stacking.csv) | 11 | 11 | `e96e6afad931` |
| [stacking_low](stacking_low.csv) | 224 | 224 | `bdf7772c4f5b` |
| [wells](wells.csv) | 400 | 400 | `fdade7b03c5e` |
| [shape_axes](shape_axes.csv) | 1 | 19 | `cab3f1e32cda` |
| [barrier](barrier.csv) | 1 | 8 | `7feab4979c19` |
| 合计 | 892 | 1027 | |

在 Windows 解压副本中另用 Python 3.11.15、python-flint 0.9.0 执行 [verify_points.py](verify_points.py) 的十项计算。全部成功退出，包括 317 个相图临界值开区间的端点异号检查、2,772 个整数换基和端点案例，以及与独立排和算法的 8 次能量比对。球算术通过级数及其尾界给出关键值的区间，独立于 C++ 二分的盒数。

对 11 个 CSV，新版 [verify_phase.py](verify_phase.py) 额外核对表头、参数分区标识、重复行与完成计数。把两组实际输出传给新检查器都通过。对每张表各试删行、增行及用下一分区覆盖第一分区，66 个有误的副本均被拒绝。将来若新增证书，以脚本的 `SOURCES` 为准。以上统计只对应列出的提交与程序。

## 新增的四变量分类

[完整驻点分类](CRITICAL.md)的 [critical.cpp](critical.cpp) 另在上述两个环境复算。Windows 将任务拆成 144 组，Linux 运行 18 组、每组连续验证 8 个分区。两份 [critical.csv](critical.csv) 逐字节相同，SHA-256 为 `316839507500d4997fb9f244c2870aa7b2f112bdf55e6fafba48bdb0ebf917c1`。加入这个程序后，默认运行 14 个 C++ 程序，共 1,036 次调用。

## 闭路收缩

为[两类闭路](CYCLES.md)提取共用的 [force_blocks.hpp](force_blocks.hpp) 后，在两个环境重新编译 [critical.cpp](critical.cpp) 和 [cycles.cpp](cycles.cpp)。驻点覆盖表不变，[闭路覆盖表](cycles.csv) 的 SHA-256 均为 `c5dc4b1edd5d5c7445b3684a2db5e41618ce124ede58bb3ff59d95e0c63c6212`。这一步后默认执行 15 个 C++ 程序，共 1,037 次调用。

## 怎样理解这些检查

- C++ 程序需要 IEEE 754 binary64，最近舍入，保留次正规数，不允许快速数学优化或浮点收缩。基本运算逐次向外扩展。每个分区都必须独立通过，程序遇到无法判定的盒子会报错退出。
- 相同输出可以排查部分编译、环境和遗漏分区问题。两套编译器共用源代码，不能检出各自都照做的数学错误。审查证明还应检查域的覆盖、导数公式、尾和界与从局部判据过渡到全局分类的推理。
- 复算入口覆盖本项目的全形状定理及所列后续结果。早期针对特定角度或矩形的计算保留各自的说明。以上记录不代表独立同行评审。
