# 问题重述

设矩阵
\[
A = \begin{bmatrix}
1 & 1 & 1 & 1 \\
\varepsilon & 0 & 0 & 0 \\
0 & \varepsilon & 0 & 0 \\
0 & 0 & \varepsilon & 0 \\
0 & 0 & 0 & \varepsilon
\end{bmatrix},
\]
取 $\varepsilon = 10^{-4}, 10^{-8}, 10^{-12}, 10^{-16}$, 试用经典的 Gram-Schmidt 正交化、改进的 Gram-Schmidt 正交化、Householder 变换和 Givens 变换对矩阵 $A$ 进行 QR 分解, 给出程序的计算结果并分析方法的稳定性等. 

