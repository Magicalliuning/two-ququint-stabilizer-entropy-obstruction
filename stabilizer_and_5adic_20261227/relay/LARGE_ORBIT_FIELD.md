# 二百五十万个矩阵的无序轨道仍有三进一次素位障碍

## 1　变换群

取位置平面上的十六个线性变换
\[
   \mathcal H=\left\{
     \begin{pmatrix}a&0\\0&b\end{pmatrix},
     \begin{pmatrix}0&a\\b&0\end{pmatrix}
      :\ a,b\in\mathbb F_5^\times,\ ab\in\{1,4\}\right\}.
\]
这是行列式为平方的可逆单项矩阵群。定义
\[
   \mathcal B_*=\{\,{\rm Ad}(Z_Q P_f)\,T^e:
       f(p)=Rp+u,\ R\in\mathcal H,\ e=0,1\,\},
\]
其中 \(Z_Q\) 的对角为 \(\omega^{Q(p)}\)，\(Q\) 遍历次数至多二的多项式模常数，\(u\in\mathbb F_5^2\)，\(P_f\) 是位置置换矩阵。该群包含[全变号轨道群](PARITY_ORBIT_FIELD.md)及两个位置的独立变号和互换。位置置换、对角相位模常数及是否转置均能由矩阵代数上的作用区分。故
\[
        |\mathcal B_*|=16\cdot25\cdot5^5\cdot2=2\,500\,000 .
\]

**定理。** 若 \(M\) 是代数双五维平坦投影，则 \(\mathcal B_* M\) 有 \(2\,500\,000\) 个不同矩阵，
\(F_*=k(\mathcal B_* M)\) 为实数域，在 3 上没有一次剩余素位。它满足
\[
       k(\mathcal E M)\subset F_*\subset F_{\mathcal B}
                       \subset L^+\subset Y^+\subset\mathbb Q(\operatorname{Re}M).
\]
结论允许分歧，也可对任意 Clifford 换基后的投影重新应用。对全扩展轨道，只得到子群轨道的这个结论。全群与该子群的指数为 4,680。

## 2　线性部分的四次幂

自由性给轨道大小，转置和 Galois 正规化给实性及各域包含，与[全变号情形 §2](PARITY_ORBIT_FIELD.md)相同。若 \(F_*\) 有一次剩余素位，取其三进完备化之上包含 \(M,\omega\) 的有限 Galois 扩张及诱导立方的 \(\sigma\)。无序轨道多项式给出
\[
                   \sigma M=C M,\qquad C={\rm Ad}(Z_Q P_f)T^e.
\]
置 \(\epsilon=(-1)^e\)。在标号 \((x,v)\) 上，域作用为 \((x,3v)\)，转置为 \((-x,v)\)，而 \(P_f\) 的标号为 \((Rx,R^{-T}v)\)。二次相位只在下三角块增加一个映射 \(x\mapsto Lx\)，平移和一次相位不改变标号。因此 \(J=C^{-1}\Sigma\) 的标号矩阵为
\[
                  A=\begin{pmatrix}\epsilon R^{-1}&0\\
                                     *&3 R^T\end{pmatrix}.
\]

\(\mathcal H\) 中每一个 \(R\) 在五元域可对角化，两个本征值 \(r_1,r_2\) 属于同一平方类。对角型由定义即得，反对角型的本征值是 \(\pm\sqrt{ab}\)，而 \(-1\) 是平方。故每个 \(r_i r_j\) 都是平方，绝不等于非平方 \(\epsilon/3\)。这表明两个对角块的本征值集合不交。两块自身可对角化，整个 \(A\) 也可对角化。具体地，上块任一本征向量能通过解下块减去该本征值的可逆方程提升为本征向量，再添加纯下块本征基。于是 \(A^4=I\)。

## 3　应用局部自由轨道定理

\(J^4\Sigma^{-4}\) 是标号恒等的普通 Clifford 作用，故只差位移。由 \(J^4 M=M\)，即有 \(\sigma^4 M\in WM\)，与[自由轨道的 Frobenius 障碍](FREE_ORBIT_FROBENIUS.md)矛盾。这里没有直接把仿射作用也设成四阶。剩下的非零位移由该定理中的五循环及反射加五循环分支排除。

这证明 \(F_*\) 无三元剩余素位，特别地 \(F_*\ne\mathbb Q\)。若全扩展轨道域恰是有理数域，便必有多个 \(\mathcal B_*\) 子轨道受到 Galois 置换。这不意味着已有多个不等价的扩展 Clifford 轨道。
