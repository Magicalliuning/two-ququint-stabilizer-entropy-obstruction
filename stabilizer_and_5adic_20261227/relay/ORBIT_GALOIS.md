# 两套酉轨道、实轨道域与仿射辛相似群

## 1　两个无需选代表的数域

固定代数的双五维平坦投影 \(M=zz^\dagger\) 和五次本原根 \(\omega\)。取
\(K=\mathbb Q(M_{s,t},\omega)\)，\(R=K\cap\mathbb R\)。记 \(\mathcal C\) 为酉 Clifford 共轭群，\(T\) 为转置，\(\mathcal E=\mathcal C\cup\mathcal C T\)。它们是矩阵空间上的线性作用，见[标准形 §2](FROBENIUS_NORMAL_FORMS.md)。由[对称性章节](PAPER_SECTION_SYMMETRY.md)，\(\mathcal E\) 对 \(M\) 的作用自由。

任给有限矩阵集 \(X\)，记 \(k(X)\) 为下列多项式所有系数在有理数上生成的域。变量 \(Z,Y_{s,t}\) 彼此独立。
\[
              P_X=\prod_{N\in X}\left(Z+\sum_{s,t}Y_{s,t}N_{s,t}\right).
\]
每个因子关于 \(Z\) 首一，因此唯一分解表明 \(P_X\) 恰好确定无序集 \(X\)。这里只用这一性质，不需要展开高次多项式。置
\[
                 F=k(\mathcal E M),\qquad U=k(\mathcal C M).
\]

**定理。** \(F\subset R\)，\(F\subset U\subset K\)。扩张 \(K/F\)、\(R/F\) 均 Galois。\(U/F\) 为二次扩张，\(U\cap\mathbb R=F\)。复共轭 \(c\) 给出直积分解
\[
       K=RU,\qquad
       {\rm Gal}(K/F)={\rm Gal}(K/U)\times\langle c\rangle,\qquad
       {\rm Gal}(R/F)\simeq{\rm Gal}(K/U)\ \hookrightarrow\
                 \mathbb F_5^4\rtimes{\rm GSp}_4(5).                 \tag{1}
\]
最后一个嵌入的线性部分的辛乘子正是 \(g(\omega)=\omega^{\chi(g)}\) 给出的 \(\chi(g)\)，其中 \(g\) 取在 \({\rm Gal}(K/U)\)。这些陈述只相对于 \(F\)，未要求 \(K/\mathbb Q\) 正规或 \(R\) 全实。

## 2　轨道上的 Galois 作用

Weyl 基矩阵 \(D_{u,v}\) 在任意数域嵌入 \(\Sigma_g\) 下变成 \(D_{u,\chi(g)v}\)。所以嵌入共轭 \(\mathcal C\) 到自身，也与转置对易。Clifford 作用的矩阵系数都在 \(\mathbb Q(\omega)\)，可直接由对 Weyl 基带字符的置换看出。两个轨道都在 \(K\) 内。

若嵌入固定 \(F\)，它保 \(\mathcal E M\) 的无序集。因此它把 \(M\) 和 \(\omega\) 送回 \(K\)，证明 \(K/F\) 正规。反过来，若嵌入把 \(M\) 送入 \(\mathcal E M\)，便保持全轨道，故固定 \(F\)。对 \(U\) 和 \(\mathcal C M\) 也一样。特别地，固定 \(U\) 的嵌入都固定 \(F\)，故 \(F\subset U\)。复共轭将每个厄米矩阵变为其转置，故保持全轨道并交换两个互不相交的酉轨道。这说明 \(F\subset R\)，而 \(c\) 不固定 \(U\)。

记 \(\Gamma={\rm Gal}(K/F)\)。在每个 \(g\in\Gamma\) 上唯一写成
\[
       \Sigma_g M=C_g M,\qquad C_g\in\mathcal E,\qquad
       J_g=C_g^{-1}\Sigma_g .
\]
这里 \(C_g M\) 表示作用的结果。\(J_gJ_h\) 固定 \(M\)，且具有同 \(J_{gh}\) 相同的域作用。两者相差固定 \(M\) 的 \(\mathcal E\) 元，必相等。令 \(\epsilon_g=1\) 当 \(C_g\in\mathcal C\)，否则为 \(-1\)。这是满同态，因为 \(J_c=T\Sigma_c\) 给出负号，核恰为 \({\rm Gal}(K/U)\)。故 \([U:F]=2\)。

## 3　仿射作用与直积分解

采用辛型 \([(u,v),(x,y)]=v(x)-y(u)\)。由 Weyl 乘法，存在唯一 \(z_g\in\mathbb F_5^4\)、\(A_g\in{\rm GL}_4(5)\) 满足
\[
   J_g(D_a)=\omega^{[z_g,A_ga]}D_{A_ga},\qquad
             [A_ga,A_gb]=\chi(g)\epsilon_g[a,b].
\]
这里负号来自反自同构反转乘法顺序。比较 \(J_gJ_h\) 的标号和相位给
\[
 A_{gh}=A_gA_h,\qquad
 z_{gh}=z_g+\epsilon_g A_g z_h.
\]
因此 \(g\mapsto(z_g,B_g)\)，\(B_g=\epsilon_g A_g\)，是到仿射辛相似群的同态。\(J_c\) 将 \(D_{u,v}\) 先变成 \(D_{u,-v}\)，再变成 \(D_{-u,-v}\)，故 \(z_c=0\)、\(B_c=I\)。

若同态核中 \(g\) 满足 \(\epsilon_g=1\)，则 \(A_g=I,\chi(g)=1\)，\(J_g\) 在 Weyl 基上逐一固定。因为 \(\Sigma_g\) 也逐一固定基，\(C_g\) 为恒等。故 \(g\) 固定 \(M,\omega\)，即 \(g=1\)。核中负号元乘 \(c\) 化到前一情形。核恰为 \(\{1,c\}\)，所以 \(c\) 在 \(\Gamma\) 中心。符号核与此二元群交平凡，得到 (1)。\(R\) 是中心二元群的不动域，\(R\cap U=F\)，故 \(U\cap\mathbb R=F\)。

## 4　一个可直接检查的次数条件

若 \(F\) 在 3 上有奇数剩余次数的素位 \(v\)，则 \(F\) 不含 \(\sqrt5\)，因为 5 在相应剩余域中是非平方。因而 \(F\cap\mathbb Q(\omega)=\mathbb Q\)，\(\chi(\Gamma)\) 有阶 4。由于 \(\chi(c)=-1\)，\(\chi(\ker\epsilon)\) 也必须有阶 4。于是
\[
                        4\mid[R:F],\qquad 8\mid[K:F].
\]
更具体地，\(\Gamma\) 中任何在 \(\omega\) 上作用为本原四阶的元 \(g\) 的阶均被 4 整除，\(\langle g\rangle\) 不含 \(c\)，因为其唯一二阶元是偶次幂，符号为正。故 \(\Gamma\) 含 \(\langle g\rangle\times\langle c\rangle\)。特别地，不可能是循环群。

该次数条件只用自由作用。要把三元剩余域的更强局部障碍用于 \(F\)，还需限制局部 Frobenius 的仿射作用，不能由 \(v\) 的剩余次数一直接假设 \(M\) 定义在 \(F_v(\omega)\) 上。
