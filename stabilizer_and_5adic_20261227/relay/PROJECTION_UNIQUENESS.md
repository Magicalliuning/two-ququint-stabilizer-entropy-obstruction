# 低纯度双五维态的中心像至多有一个四维 Weyl 交

## 1　命题及范围

在 \(G_0=\mathbb F_5^2\) 上令
\[
 D_{u,v}|x\rangle=\omega^{v(x+u/2)}|x+u\rangle,\qquad
 P=25^{-1}\sum_a|z^\dagger D_a z|^4,\qquad B(x,y)=z_{x+y}z_{x-y}.
\]
\(z\) 为任意复单位向量，\(\omega=\exp(2\pi i/5)\)。中心槽中，非恒等 Weyl 算子的 156 个方向各给出五个秩五谱投影。以下同一符号可表投影或其像，交维一律为复维。

**定理。** 若 \(P\le49/625\)，则 \(J={\rm proj}_{\operatorname{im}B}\) 的秩为 13，所有 780 个谱投影 \(E\) 都满足
\[
      \dim(J\cap E)\le4,\qquad
      \#\{E:\dim(J\cap E)=4\}\le1.                       \tag{1}
\]
等价地，任意两个不同的四维交就能证明 \(P>49/625\)。没有平坦、驻点、对称、代数性或坐标非零的假设。

**增量。** 既有内部第五十六轮《低纯度时双副本中心像不能集中在多个 Weyl 本征空间》排除了同方向及不对易方向的两次四维交，留下对易不同方向。下文复述所需基础。新增论证为第 4–7 节，处理这最后一类。平坦端点有更强的既有交维上界 2。本定理针对整个闭区间，未证明所有态都满足 \(P\ge49/625\)，也未证明能实现一次四维交。

## 2　双副本及迹约束

列 \(y,-y\) 相同，将 \(B\) 限制在相对槽的偶子空间 \(\mathcal H_+\)，保留标准内积。它有维数 13。记 \(K=B^\dagger B\)，\(T=BB^\dagger\)。双副本换元后 \(D_{u,v}\otimes D_{-u,-v}\) 只在相对槽作用 \(D_{u,2v}\)，读数为 \(|z^\dagger D_{u,v}z|^2\)。相对约化矩阵是未限制时的 \(K^T\)。Weyl 正交性给
\[
     \operatorname{tr}K=1,\qquad \operatorname{tr}K^2=P .
\]
因 \(P<1/12\)，Cauchy 不等式迫使 \(K\) 秩为 13。作极分解 \(B=U\sqrt K\)，则 \(U^\dagger U=I,\ UU^\dagger=J\)。设
\[
 k=1/13,\quad d=12/8125,\quad
 \|K-kI\|_F^2=P-k\le d .
\]
任意厄米 \(L\) 若 \(\operatorname{tr}KL\le0\) 且 \(\operatorname{tr}L>0\)，则在 Hilbert–Schmidt 内积中与 \(I-K/P\) 比较可得
\[
     (\operatorname{tr}L)^2\le (13-1/P)\operatorname{tr}L^2
                          \le (12/49)\operatorname{tr}L^2 .     \tag{2}
\]

令 \(a=(u,v)\ne0,\ b=(u,2v)\)。中心投影 \(E\) 取 \(D_b\) 的本征值 \(\omega^{2t}\)。令 \(F\) 为 \(D_b\) 的本征值 1 谱投影的**转置**在 \(\mathcal H_+\) 上的限制。后者与宇称对易，迹为 3，因为未限制时迹为 5 且每个 Weyl 算子与宇称乘积的迹均为 1。设 \(m(j)\) 是 \(z\) 对 \(D_a\) 测得 \(\omega^j\) 的概率。由 \(D_a\otimes D_{\pm a}\) 的作用，
\[
 C=\operatorname{tr}KF=\sum_j m(j)^2,\quad
 \alpha=\operatorname{tr}TE=\sum_j m(j)m(2t-j),\quad
 \delta=C-\alpha\ge0 .                                    \tag{3}
\]
若 \(Y\le E,\ Y\le J\) 是投影，则 \(G=U^\dagger YU\) 是同秩投影，且 \(\operatorname{tr}KG\le\alpha\)。若交维为 5，取 \(L=G-F\) 有迹 2、平方迹至多 8，违反 (2)。这已排除五维交。

## 3　平行或不对易的一对

以下设 \(Y_i\) 为两个四维交的投影，\(G_i=U^\dagger Y_i U\)，并记 \(G=G_1+G_2,\ F=F_1+F_2\)。下标 \(F_i\) 对应 (3)。

若两结果在同一方向，取相同生成元，则 \(F_1=F_2=F_0\)，\(G\) 是秩八投影。在五点均值零空间，两反射 \(j\mapsto2t_i-j\) 之和的最大本征值是 \(2\cos(\pi/5)=(1+\sqrt5)/2<13/8\)。在正负频率对上的非对角元为两个不同五次根之和，故有此界。于是
\[
  \alpha_1+\alpha_2\le 2/5+(13/8)(C-1/5) .
\]
取 \(L=G-(13/8)F_0-(3/40)I\)。其迹为 \(43/20\)，平方迹至多
\(8+3(13/8)^2+13(3/40)^2-2(3/40)(8-39/8)\)，忽略交叉迹时使用了 \(\operatorname{tr}GF_0\ge0\)。代入 (2) 矛盾。

若两方向不对易，则 \(E_1E_2E_1=E_1/5\)，因为 \(E_2\) 的五项展开除恒等项外都会移动第一个本征空间。同理 \(F_1F_2F_1=F_1/5\)，并有 \(G_1G_2G_1\le G_1/5\)。各对内的像重叠算子范数至多 \(1/\sqrt5\)。两像外直和到总空间的加法映射的 Gram 矩阵对角块是恒等，故 \(G,F\) 的秩分别为 8、6，且其正谱至少 \(1-1/\sqrt5>1/2\)。在 13 维内两像必交，故 \(\operatorname{tr}GF>1/4\)。取 \(L=G-F\)，其迹为 2 而
\[
 \operatorname{tr}L^2 <8+8/5+6+6/5-1/2=163/10<49/3,
\]
再次违反 (2)。

## 4　对易情形迫使公共点落在中心像中

设两不同方向对易。经辛换基与平移，可将 \(E_i\) 放在中心坐标 \(x_i=0\) 上，\(i=1,2\)。相对槽 \(F_i\) 在 \(y_i=0\) 上，限制到偶空间。说明换基的相容性如下。变换 \(S:(u,v)\mapsto(u,2v)\) 将辛型乘 2，故先在物理槽将 \(S^{-1}\) 拉回的两方向同时化成调制。在双副本上，两个物理槽同步作辛变换 \(M\)，会将中心、相对两族 Weyl 基分别重标为 \(SMS^{-1}\)。因此换元后的实现等于两个单槽实现的张量积乘标量，因两族基张成全矩阵代数。相对槽交换对称性保留，物理同步平移只改变中心结果。可在新坐标中重建 \(B\) 而保持全部有关交维。

若 \(\dim(J\cap(E_1+E_2))\ge8\)，取该交中秩八投影，拉回为相对槽投影 \(Z\)。这里 \(E_1+E_2\) 在交维表达式中指两个像的线性和。由 (3) 有 \(\operatorname{tr}KZ\le\alpha_1+\alpha_2\le\operatorname{tr}KF\)。\(F_i\) 交于一个共同坐标且对易，故 \(\operatorname{tr}F^2=8\)。于是 \(Z-F\) 的迹为 2，平方迹至多 16，违反 (2)。

这两个四维交的线性和维数因此至多 7。它们必共有唯一的公共坐标 \(e=|0,0\rangle\)，特别是 \(e\in J\)。垂直于该点的两轴互相正交。定义相对槽秩一投影
\[
    R=U^\dagger ee^\dagger U,\qquad Q=|0,0\rangle\langle0,0| .
\]
则 \(G_1G_2=G_2G_1=R,\ F_1F_2=F_2F_1=Q\)，从而
\[
  G^2=G+2R,\qquad F^2=F+2Q,\qquad
  \operatorname{tr}G=8,\quad\operatorname{tr}F=6.
\]
设
\[
 D=G-F,\quad \eta=\operatorname{tr}GF,\quad
 h=\sum_i\operatorname{tr}T(E_i-Y_i)\ge0,\quad
 \Delta=-\operatorname{tr}KD=\delta_1+\delta_2+h\ge0 .
\]
代入 (2) 有 \(4\le(12/49)(18-2\eta)\)，即 \(0\le\eta\le5/6\)。

## 5　用共同基的联合概率控制交叉项

令 \(p(a)=|z_a|^2\)，\(\rho_i\) 反射第 \(i\) 个坐标。\(p_{++}=(I+\rho_1)(I+\rho_2)p/4\)。记 \(m_i\) 为第 \(i\) 坐标边缘概率，\(m_i^+\) 为偶部。把 \(p_{++}\) 投影到常数与两个单坐标均值零空间的正交和，得到
\[
 \|p_{++}\|^2\ge \tfrac15\sum_i\|m_i^+\|^2-\tfrac1{25}
    =\tfrac15\sum_i(C_i-\delta_i/2)-\tfrac1{25}.              \tag{4}
\]
又 \(\|p\|^2=\operatorname{tr}KQ\)，\(\langle p,\rho_1\rho_2p\rangle=\operatorname{tr}KR\)。第二式使用 \(e\in J\)。

考虑 \(M=\sum_{i,j}\|E_i B F_j\|_F^2\)。可回到未限制的相对槽计算，因为 \(B\) 在奇部为零。换元 \(a=x+y,\ b=x-y\)。当 \(i=j\) 时约束 \(x_i=y_i=0\) 等价于 \(a_i=b_i=0\)。当 \(i\ne j\) 时 \(x_i=y_j=0\) 等价于 \(b=\rho_i a\)。故
\[
 M=\sum_i m_i(0)^2+\langle p,(\rho_1+\rho_2)p\rangle
  =\sum_i m_i(0)^2+4\|p_{++}\|^2-\operatorname{tr}K(Q+R).
\]
将 \(E_i\) 换成 \(Y_i\) 时，因 \(0\le F\le2I\)，总损失至多 \(2h\)。由 (4) 和 \(\Delta=\delta_1+\delta_2+h\)，得到
\[
 M_G=\operatorname{tr}G\sqrt K F\sqrt K
 \ \ge\ \operatorname{tr}K\!\left(\tfrac25(G+F)-Q-R\right)-\tfrac4{25}-\tfrac85 h .   \tag{5}
\]
这里保留了两个不同槽之间的交叉概率。仅把 \(\operatorname{tr}GF\) 估为非负不能关闭该分支。

## 6　由平方根控制非交换误差

令 \(C_*=(GF+FG)/2,\ A=\tfrac25(G+F)-Q-R-C_*,\ Z=\sqrt K-\sqrt k I\)。展开可得
\[
 M_G-\operatorname{tr}KC_*=
 -\tfrac12\langle [G,Z],[F,Z]\rangle_{\rm HS}.
\]
\(G,F\) 的谱在 \([0,2]\)，对角化任一个即可见相应交换子的 Frobenius 范数至多 \(2\|Z\|_F\)。由 \(\lambda_{\min}(K)\ge k-\sqrt d> (19/100)^2\)，\(\sqrt k>27/100\)，所以
\[
 |M_G-\operatorname{tr}KC_*|\le 2\|Z\|_F^2
 \le 2d/(23/50)^2 < 7/500 .
\]
结合 (5)，
\[
               \operatorname{tr}KA < 4/25+7/500+(8/5)\Delta .  \tag{6}
\]

## 7　迹下界及精确分离

记 \(u=\operatorname{tr}GQ,\ v=\operatorname{tr}FR,\ w=\operatorname{tr}RQ\)。\(G-2R,F-2Q\) 均为投影。将两和的迹积展开，所有投影交叉迹非负，故
\[
  u+v\le\eta,\quad 2u,2v\le\eta,\quad 4w\le\eta.
\]
由循环迹及 \(G^2=G+2R,F^2=F+2Q\) 直接得到
\[
\begin{aligned}
 \operatorname{tr}A &=18/5-\eta,\\
 \operatorname{tr}AD&=4/5+u-v<5/4,\\
 \operatorname{tr}A^2
 &=42/25-(39/50)\eta+(13/5)(u+v)+4w+\tfrac12\operatorname{tr}GFGF\\
 &\le42/25+(141/50)\eta+\eta^2/2 < (9/4)^2.
\end{aligned}
\]
末项利用 \(\operatorname{tr}GFGF=\operatorname{tr}(\sqrt G F\sqrt G)^2\le\eta^2\)。

设 \(a=1/110,\ V=18-4k-2\eta=\|D-2kI\|_F^2\)，\(L_0=K-kI+a(D-2kI)\)。Cauchy 不等式及 \(\operatorname{tr}KD=-\Delta\) 给
\[
 \Delta\le\sqrt{dV}-2k,\quad
 \|L_0\|_F^2\le d-4ka+a^2 V,\quad
 \operatorname{tr}KA\ge k(18/5-\eta)-5a/4-(9/4)\|L_0\|_F .    \tag{7}
\]
第二式舍去了 \(-2a\Delta\)，第三式舍去了 \(2ka\operatorname{tr}A>0\)。在每段左端给 \(V\) 上界，在右端给 \(18/5-\eta\) 下界，平方比较即可核对全表。

| \(\eta\) | \(\|L_0\|_F\) 上界 | \(\Delta\) 上界 | (7) 下界 | (6) 上界 | 矛盾余量 |
|---|---:|---:|---:|---:|---:|
| \([0,1/2]\) | \(1/80\) | \(1/125\) | \(1821/9152\) | \(467/2500\) | \(69629/5720000\) |
| \([1/2,5/6]\) | \(1/125\) | \(1/250\) | \(78703/429000\) | \(451/2500\) | \(6557/2145000\) |

两段均矛盾，故对易不同方向也不能有两次四维交，证明 (1)。

## 验算边界

[projection_check.py](projection_check.py) 配合 [projection.json](projection.json) 复算上述分数、625 个坐标对的收缩、四条循环迹公式及负对照。[回执](projection.log) 供比对。程序使用标准库，命令为 `python3 -B projection_check.py`。投影像的几何、极分解、范数比较及 (4)–(7) 的逻辑由本证明给出。脚本没有形式化这些解析步骤。
