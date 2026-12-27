# 三进 Frobenius 不可能在二十次后回到一个位移轨道

## 1　局部结论

在[自由轨道 Frobenius 定理](FREE_ORBIT_FROBENIUS.md) §1 的局部假设下，若 \(\sigma M\in\mathcal E M\)，则
\[
                            \sigma^{20} M\notin W M .              \tag{1}
\]
这里 \(W\) 为 Weyl 位移共轭群，\(\mathcal E\) 为扩展 Clifford 矩阵作用。允许分歧和任意分母。

仍写 \(\Sigma M=C M,\ J=C^{-1}\Sigma,\ J(M)=M\)，在 Weyl 基上 \(J(D_a)=\omega^{[z,Aa]}D_{Aa}\)，且 \(B=\epsilon A\) 的乘子为 \(m=3\epsilon\)，\(\epsilon=\pm1\)。二十为四的倍数，故 \(J^{20}\Sigma^{-20}\) 是普通 Clifford 共轭。若 (1) 不成立，由平凡酉稳定子即得 \(B^{20}=A^{20}=I\)。乘子有阶四。阶四已由[四次回返排除](FREE_ORBIT_FROBENIUS.md)证明不可能，因为此时 \(J^4\Sigma^{-4}\) 只差位移。只余线性阶二十。

## 2　两个互为对偶的 Jordan 块

在五元域有 \(x^{20}-1=(x^4-1)^5\)。全部本征值都在五元域中，且至少有一个非平凡 Jordan 块。非平方乘子使 \(\lambda\mapsto m/\lambda\) 没有不动点，两个广义本征空间彼此非退化配对且分别全迷向。由辛伴随 \(mB^{-1}\) 知对应的 Jordan 块大小相同。四维迫使恰有一对二阶块。两本征值中恰有一项在 \(\{1,-1\}\)，记为 \(r\)。取相应广义本征空间为位置，再取对偶基，得
\[
 R=r\begin{pmatrix}1&0\\1&1\end{pmatrix},\qquad
 B=\operatorname{diag}(R,m R^{-T}),\qquad
 A=\operatorname{diag}(\epsilon R,3R^{-T}).
\]
如[标准形中的换基公式](FROBENIUS_NORMAL_FORMS.md)，这些辛换基可用无相位 Weyl 重标实现。位移换基使 \(z\) 模 \({\rm im}(I-B)\) 改变。调制块没有本征值 1，可以完全消去。\(r=-1\) 时位置也全部消去。\(r=1\) 时位置可消去第二分量。若剩下第一分量非零，同时缩放两个位置并逆向缩放调制即可将它置 1。

因此在新坐标 \(N\) 上
\[
            J={\rm Ad}(P_f)T^{(1-\epsilon)/2}\Sigma,\quad J(N)=N .
\]
这正给 \(\sigma N_{p,q}=N_{f(p),f(q)}\) 或 \(\sigma N_{p,q}=N_{f(q),f(p)}\)。三种 \(f\) 和两种符号的排除如下。

| \(f(i,s)\) | 整性与分类 | 普通及转置的排除 |
|---|---|---|
| \((i,s+i)\) | [五主块与正负剪切](SHEAR_DIAGONAL.md) | [有不动点的正剪切](SHEAR_POSITIVE.md) |
| \((-i,-s-i)\) | [五主块与正负剪切](SHEAR_DIAGONAL.md) | [全变号剪切](SHEAR_NEGATIVE.md) |
| \((i+1,s+i)\) | [整性](AFFINE_INTEGRAL.md)与[23,620 个对角](AFFINE_DIAGONAL.md) | [普通含零](AFFINE_MISSING_ORDINARY.md)、[转置含零](AFFINE_MISSING_TRANSPOSE.md)、[两种满支撑](AFFINE_FULL.md) |

三行穷尽。最末行保留不可消去的平移，故没有把线性部分的幂等同于仿射部分的幂。由 \(\sigma\) 正规化 \(W\)，(1) 也给出 \(\sigma^{20}(WM)\cap WM=\varnothing\)。

## 3　全轨道域上的新周期

若 \(M\) 代数且 \(F=k(\mathcal E M)\) 在 3 上有一次剩余素位，取[轨道域定理](ORBIT_GALOIS.md)的 \(K=\mathbb Q(M,\omega)\) 及任意诱导立方的分解群元素 \(g\)。[阶列表](MULTIPLIER_ORDERS.md)与 (1) 给出
\[
 \begin{split}
 {\rm ord}(B_g)&\in\{8,12,24,40,104,120\},\\
 \min\{r\ge1:g^{4r}M\in WM\}&\in\{2,3,6,10,26,30\}.
 \end{split}
\]
因为仿射阶只可能等于线性阶或其五倍，且附加的二元符号不再增加阶，\({\rm ord}(g)\) 也属于第一行列表。更一般地，若正整数 \(r\) 与 \(78=2\cdot3\cdot13\) 互素，则 \(g^{4r}M\notin WM\)。这些均为必要条件。
