# 自由轨道的三进 Frobenius 不能在四次后回到同一套位移线

## 1　局部结论

设 \(K\) 是含五次本原根的离散赋值域，剩余特征三，\(\sigma\) 为保赋值自同构，在剩余域上诱导立方且 \(\sigma\omega=\omega^3\)。设 \(M\) 是迹一秩一矩阵，满足[双向平坦配对](FROBENIUS_NORMAL_FORMS.md)，在酉 Clifford 共轭群 \(\mathcal C\) 中稳定子平凡。记 \(\mathcal E=\mathcal C\cup\mathcal C T\)，\(W\) 为位移共轭群。为直接应用离散赋值域上的结论，假设 \(\sigma\) 的固定域上赋值非平凡；对数域的三进完备化自动成立。

**定理。** 下列两式不能同时成立，
\[
                \sigma M\in\mathcal E M,\qquad
                         \sigma^4 M\in W M .                     \tag{1}
\]
若第一式成立，则四次后整个无序位移轨道与原位移轨道不交。这里未假定 \(M\) 只在固定域加五次根上定义，允许分歧、极点和非零位移相位。

## 2　标准化时保留不可消去的位移

设 \(\sigma M=C M\)，\(C\in\mathcal E\)，记 \(\epsilon=1\) 于普通分支、\(\epsilon=-1\) 于转置分支。写
\[
    J=C^{-1}\Sigma=\tau_z J_A,\quad J(M)=M,\quad
    J_A(D_x)=D_{Ax},\quad [Ax,Ay]=3\epsilon[x,y].
\]
这里 \(\Sigma\) 是逐条目域作用，\(\tau_z={\rm Ad}(D_z)\)，\(J_A\) 在系数上作 \(\sigma\)。\(J^4\Sigma^{-4}\) 是标号为 \(A^4\) 的普通 Clifford 共轭。若 \(\sigma^4 M\in WM\)，将相应位移复合到它的右边，就得到固定 \(M\) 的普通 Clifford 共轭。自由性给 \(A^4=I\)。不能据此直接断言 \(J^4=1\)。

用[标准形 §3](FROBENIUS_NORMAL_FORMS.md)中的本征值配对，辛换基后
\[
              A=\operatorname{diag}(\epsilon R,3R),\qquad
              R=I,\ \operatorname{diag}(-1,1),\ -I.
\]
置 \(B=\epsilon A\)。位移换基 \(\tau_{-b}J\tau_b\) 把 \(z\) 改为 \(z-(I-B)b\)。因 \(B^4=I\)，空间为 \(\ker(I-B)\oplus{\rm im}(I-B)\)，故可消掉第二项的分量。又 \(3\epsilon R\) 没有本征值 1，剩下的 \(z\) 一定为 \((u,0)\)，且 \(Ru=u\)。设 \(N\) 为同时换基后的矩阵。此时 \(J\) 是
\[
            {\rm Ad}(P_f)\ T^{(1-\epsilon)/2}\ \Sigma ,
                      \qquad f(p)=Rp+u .
\]
故 \(\sigma N_{p,q}=N_{f(p),f(q)}\) 或 \(\sigma N_{p,q}=N_{f(q),f(p)}\)。

## 3　十个分支

若 \(u=0\)，有 \(\sigma^2 N=N\)。设 \(K_0=K^{\langle\sigma\rangle}\)，其剩余域为三元域。令 \(L\) 为 \(K_0\) 内添加 \(N\) 的条目及 \(\omega\) 后的域。其上 \(\sigma\) 的限制阶恰为四，固定域正是 \(K_0\)，有限自同构群的不动域定理给 \([L:K_0]=4\)，故 \(L=K_0(\omega)\)。这样即使原域上 \(\sigma\) 没有有限阶，也可应用[六个无平移标准形](SIX_FORMS.md)。

若 \(u\ne0\)，则 \(R\ne-I\)。可在 \(R\) 的正本征空间内重标，使 \(u=(0,1)\)。\(R=I\) 的普通及转置分支由[五循环定理](CYCLE3.md)排除。\(R=\operatorname{diag}(-1,1)\) 的普通及转置分支由[五循环叠加反射](CYCLE_REFLECTION.md)排除。十个分支全部矛盾。最后 \(\sigma\) 正规化 \(W\)，无序位移轨道之间要么相同要么不交，第一节的陈述随之成立。

## 4　全扩展轨道域上的周期和次数

取代数平坦投影及[轨道域记号](ORBIT_GALOIS.md)。若 \(F=k(\mathcal E M)\) 在 3 上有一次剩余素位，则在 \(K=\mathbb Q(M,\omega)\) 的任一上方素位，任一 Frobenius 提升 \(g\) 都满足第一式。由上一定理及[本原乘子的阶](MULTIPLIER_ORDERS.md)，
\[
    n={\rm ord}(B_g)\in\{8,12,20,24,40,104,120\},\qquad
    \min\{r\ge1:g^{4r}M\in WM\}=n/4\in\{2,3,5,6,10,26,30\}.
\]
这里不用挑选最小阶的提升，惯性陪集中的每一个提升都受限制。

[位移三次矩](WEYL_MOMENT.md)所生成的实域 \(Y^+\) 满足更具体的整除式，
\[
             \begin{cases}
                n\mid [Y^+:F],&8\mid n,\\
                (n/4)\mid [Y^+:F],&n=12,20 .
             \end{cases}                                          \tag{2}
\]
事实上该次数为 \(G_0=\{B_h:h\in{\rm Gal}(K/F)\}\) 对 \(G_0\cap D\) 的指数，\(D=\{\operatorname{diag}(I_2,bI_2)\}\)。后者阶至多四且整除四，先得到第二个整除式。若 \(8\mid n\)，对左陪集上 \(B_g\) 的任一长度 \(j\) 的循环，\(B_g^j\) 共轭于 \(D\) 内元素。因此 \(n\mid 4j\)，\(j\) 为偶数。其乘子为 \(1\) 或 \(-1\)，于是对应的 \(D\) 元阶至多二，从而 \(n\mid2j\) 且 \(4\mid j\)。此时乘子是 1，只有恒等元。所以 \(n\mid j\)，各循环等长 \(n\)，得第一式。特别地 \([Y^+:F]\ge3\)。

条件 (1) 的第一项至关重要。定理既没有断言全部数域的 Frobenius 都保持扩展轨道，也没有断言扩展轨道域本身没有三元剩余素位。
