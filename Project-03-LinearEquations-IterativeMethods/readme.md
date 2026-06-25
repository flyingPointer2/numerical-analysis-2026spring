# 问题1

考虑方程组 $\boldsymbol{H}\boldsymbol{x}=\boldsymbol{b}$，其中系数矩阵为 Hilbert 矩阵：
\[
\boldsymbol{H} = \bigl[\,h_{ij}\,\bigr] \in \mathbb{R}^{n \times n}, \quad h_{ij} = \frac{1}{i+j-1}, \quad i,j = 1,2,\cdots,n.
\]
设由准确解 $\boldsymbol{x}^{*} = (1,1,\cdots,1)^{\top} \in \mathbb{R}^{n}$ 确定向量 $\boldsymbol{b}$。

1. 选择 $n=6$，分别用 Jacobi 法和 SOR 法（$\omega=1,1.25,1.5$ 等）求解，将计算结果与准确解比较。
2. 逐步增大 $n$（$n=8,10,\cdots$），重复 (1) 的计算，比较结果，结果说明什么？



# 问题2

Poisson 方程边值问题
\[
\begin{cases}
-\left(\dfrac{\partial^{2} u}{\partial x^{2}} + \dfrac{\partial^{2} u}{\partial y^{2}}\right) = 2\pi^{2}\sin\pi x\sin\pi y, & (x,y) \in \Omega, \\[8pt]
u(x,y) = 0, & (x,y) \in \partial\Omega,
\end{cases}
\]
其中 $\Omega=\{(x,y)\mid 0<x,y<1\}$，$\partial\Omega$ 是 $\Omega$ 的边界。边值问题的解是 $u(x,y)=\sin\pi x\sin\pi y$。

1. 取 $N=5,10,20$，列出五点差分格式的线性代数方程组。
2. 取初始向量 $\boldsymbol{u}^{(0)}$ 各分量均为 $1$。分别用 SOR 法（$\omega=1,1.25,1.5$ 等）和 CG 方法和预处理共轭梯度方法解方程组，迭代至 $\bigl\|\boldsymbol{u}^{(k+1)}-\boldsymbol{u}^{(k)}\bigr\|_{\infty} < 10^{-6}$ 时结束。给出各种情形的迭代次数和 $\bigl\|\boldsymbol{u}^{(k)}-\boldsymbol{u}^{*}\bigr\|_{\infty}$，其中 $k$ 为总迭代的次数，$\boldsymbol{u}^{*}$ 是解函数 $u(x,y)$ 在节点 $(x_{i},y_{j})$ 的值作为分量的向量。分析计算结果。