# 双五维平坦态在两方向情形下的同中心双步长拼接秩

## 命题与证明思路

在 $\mathbb C^5\otimes\mathbb C^5$ 上用乘积 Weyl 系统，记 $\omega=e^{2\pi i/5}$。在标准坐标中，$D_{u,v}|x\rangle=\omega^{v\cdot(x+u/2)}|x+u\rangle$，其中 $u,v,x\in\mathbb F_5^2$。设单位态 $z$ 满足

$$
|\langle z,D_bz\rangle|^2=1/26\qquad (0\ne b\in\mathbb F_5^4).
$$

任取非零纵向调制方向，将它扩充为辛基。在相应的 Weyl 坐标中，将 $z$ 按纵向调制的本征值 $\omega^j$ 分为五行 $z_j\in\mathbb C^5$，用 $U_a$ 表示横向 Weyl 算子。对 $a\in\mathbb F_5^2\setminus\{0\}$ 和 $d\in\mathbb F_5^\times$，置

$$
A_j(a)=z_j^*U_a z_j,\qquad
G_d(j,a)=\overline{A_j(a)}A_{j+d}(a),\qquad
K_d(j,a)=G_{2d}(j+2d,a).
$$

**定理。** 对每一个这样的 $z$、方向和 $d$，若 $G_d$ 和 $K_d$ **各自恰有两个非零复射影列方向**，则

$$
\operatorname{rank}_{\mathbb C}[G_d,K_d]\ge 3 .
$$

每张表在横向拼接中只出现一次。每张表内按非零复比例分别计数，允许两张表的方向集合不同。本文处理 [前稿第 5 节](https://github.com/Magicalliuning/two-ququint-stabilizer-entropy-obstruction/blob/95369e3f07fd5cea25f4f1f6a0dcade27a396c4e/stabilizer_and_5adic_20261227/5adic/CENTERED.md#L78-L102) 保留的分支，不假定态的实性、对称性、支撑或任意两行的独立性。

证明先从同一横向标签和它的反标签提取四个乘积。它们共处一个平面会迫使一列的 Fourier 相位比具有反射对称性。去掉整体相位和线性调制后，问题化为比较两个实序列产生的平面。一般情形中平面唯一决定实序列。例外情形允许多解，但只要出现多解，全部列的模平方就落在 $\mathbb Q(\omega)$，与行概率的算术条件冲突。

## 1　从共同中心得到实序列

每张表有两个不同的非零列方向，故各自的秩都是二。若定理不成立，拼接秩只能等于二，两张表便张成同一个复平面 $W$。按 $j\mapsto jd$ 同时重排行，以下取 $d=1$。固定 $a\ne0$，写

$$
f_j=\sqrt{26}\,A_j(a),\qquad
C_t=\widehat f(t)=\sum_j f_j\omega^{-tj}.
$$

$C_t/\sqrt{26}$ 是横向 $U_a$ 与纵向调制 $\operatorname{diag}(\omega^{-tj})$ 的乘积读数。行重排只重标调制频率。由于 $a\ne0$，五个联合标签均非零，故 $|C_t|=1$。对 $|C_t|^2$ 反演得

$$
\sum_j\overline{f_j}f_{j+r}=\frac15\sum_t |C_t|^2\omega^{tr}
=\begin{cases}1&r=0,\\0&r\ne0.\end{cases}
$$

以后下标和下标中的分数均按模五解释。

用 $s=j+1/2$ 作为两张表的共同行标，仍记重排后的平面为 $W$。令

$$
M_\delta(s)=\overline{f_{s-\delta}} f_{s+\delta}.
$$

$\delta=1/2,1$ 依次给出 $G_1,K_1$ 的对应列乘以 $26$，因为 $s-1=j+2,\ s+1=j-1$。另两个非零 $\delta$ 给出它们的共轭，来自标签 $-a$。因此四列都在 $W$ 中。对 $s$ 作 Fourier 变换得到

$$
\widehat M_\delta(r)=\frac15\sum_t h_r(t)\omega^{2\delta t},\qquad
h_r(t)=\overline{C_{t-r/2}}C_{t+r/2}.
\tag{1}
$$

事实上在 Fourier 反演的两因子中，求和留下的频率差为 $r$，均值为 $t$。式 (1) 右边取遍 $\delta\ne0$ 的线性映射在五维函数空间上的核恰为常数。左边以 $r$ 为行、$\delta\ne0$ 为列的矩阵秩至多二，故

$$
\dim_{\mathbb C}\operatorname{span}\{1,h_1,\overline{h_1},h_2,\overline{h_2}\}\le3 .
\tag{2}
$$

这里用到 $h_0=1$ 和 $h_{-r}=\overline{h_r}$。

**相位比的反射。** 令 $b_i=h_1(i/2)$，则 $|b_i|=1$ 且 $h_2(i/2)=b_{i-1}b_{i+1}$。我们证明 $b$ 关于某个指标反射对称。

- 若 $b$ 至多取两个值，常数情形显然。两值情形取出现较少的一类，它只有一个或两个位置。绕该点或两点的中点反射即可。
- 若至少有三个值，$1,b,\bar b$ 线性无关。因为若有线性关系，乘以 $b$ 就得到一个有至少三个不同根、次数至多二的多项式，系数只能全零。由 (2)，存在 $\alpha,\beta,\gamma\in\mathbb C$ 使

$$
b_{i-1}b_{i+1}=\alpha+\beta b_i+\gamma/b_i .
\tag{3}
$$

若有相邻两值相同，比较这两处的邻项乘积，外侧两值也相同，这就给出反射。若 $b_i=b_{i+2}$，消去共同的非零邻项得 $b_{i-1}=b_{i+3}$，这是相邻相等。五环上已涵盖所有重复情形。

若五值互异，$|\alpha+\beta z+\gamma/z|^2-1$ 在单位圆上用 $\bar z=z^{-1}$ 改写，再乘 $z^2$，得到次数至多四且有五个根的多项式。故它恒零。比较最高的两个非恒定频率，$\beta\bar\gamma=0$ 和 $\beta\bar\alpha+\alpha\bar\gamma=0$ 迫使右端只有一项。于是 $b_{i-1}b_{i+1}=\kappa b_i^e$，其中 $e=-1,0,1$。三种情形分别有周期 $3,4,6$。前两种由连续三项乘积恒定、隔项乘积恒定得到，最后一种由 $b_{i+3}=\kappa^2/b_i$ 得到。每种周期与五互素，只能为常数，矛盾。

因此 $h_1(t)=h_1(2r_0-t)$ 对某个 $r_0$ 成立。将 $t=j+1/2$ 代入得

$$
\frac{C_{j+1}}{C_j}=\frac{C_{2r_0-j}}{C_{2r_0-j-1}} .
$$

故 $C_j C_{2r_0-j}$ 与 $j$ 无关，取 $j=r_0$ 得其值为 $C_{r_0}^2$。置

$$
F_t=C_{r_0+t}/C_{r_0},\qquad
c_s=\frac15\sum_t F_t\omega^{ts}.
$$

得到 $F_0=1,\ F_{-t}=\overline{F_t}$，从而

$$
f_s=C_{r_0}\omega^{r_0s} c_s,\qquad
c_s\in\mathbb R,\qquad
(F_0,F_1,F_2,F_3,F_4)=(1,u,v,\bar v,\bar u),\quad |u|=|v|=1 .
\tag{4}
$$

参数可随标签改变。$c$ 的范数为一，非平凡循环自相关均为零。把实矩阵

$$
N(c)_s=(m_s,n_s)=(c_{s-1}c_{s+1},c_{s-2}c_{s+2})
$$

的两列记作 $m,n$。因为 $1/2=-2$，在中心行标下有

$$
26G_1(\cdot,a)=\omega^{r_0}n,\qquad
26K_1(\cdot,a)=\omega^{2r_0}m .
$$

因此 $N(c)$ 的两列都在 $W$ 内。下文称同一标签的这两列为一对，至少一列非零时称为非零列对。若所有非零列对都来自同一组 $(u,v)$，则两张表各至多一个方向，违反题设。

## 2　用四个子式比较实序列

对 $N(c)$ 的行做 Fourier 变换，将频率写成 $2t$。定义行向量

$$
R_t=(F_t^2-F_{t-1}F_{t+1},\ F_{t-2}F_{t+2}-F_{t-1}F_{t+1}).
$$

设 $\ell_k=\omega^k+\omega^{-k}$。例如 $5\widehat m(2t)=\sum_j F_{t-j}F_{t+j}\omega^{2j}$，对 $n$ 则把 $2j$ 换为 $4j$。按 $j=0,\pm1,\pm2$ 配对，用 $1+\ell_2+\ell_4=0$ 得

$$
5(\widehat m(2t),\widehat n(2t))
=R_t\begin{pmatrix}1&1\\ \ell_4&\ell_2\end{pmatrix}.
\tag{5}
$$

记右边的固定矩阵为 $D$，由 $\ell_2\ne\ell_4$ 可知它可逆。$R_0=0$，$R_{-t}=\overline{R_t}$。置

$$
A=u^2/v,\qquad B=uv^2,\qquad P=A-1,\qquad Q=B-1 .
$$

这里 $A,B$ 是相位参数。直接代入 (4) 得

$$
R_1=v(P,\bar Q),\qquad R_2=\bar u(Q-P,-P).
\tag{6}
$$

记 $\Delta_{i,j}=\det(R_i,R_j)$。若两个标签的 $N$ 均为秩二，其列空间就都等于 $W$。写 $N'=NH$，其中 $H$ 可逆，由 (5) 得 $R'=R D H D^{-1}$。因此所有二阶子式同乘 $\det H$。特别地，是否有

$$
\Delta_{1,-1}=\Delta_{2,-2}=0
\tag{7}
$$

只由平面决定。

若 $A=B=1$，则 $u^5=1,\ v=u^2$，$F_t=u^t$，所以 $c$ 为标准单位向量，两列均零。若 $A,B$ 中恰有一个为 $1$，由 (6) 可见 $R_1,R_2$ 独立且 (7) 成立。

以下设 $A,B\ne1$。用实数 $x,y$ 唯一表示

$$
A=\frac{x+i}{x-i},\qquad B=\frac{y+i}{y-i}.
$$

定义

$$
h=y^2+xy-x^2,\qquad T=1+h+i(x-y),\qquad U=1-h-i(x+y),\qquad
L=|P|^2|Q|^2/4.
$$

四个子式为

$$
\begin{aligned}
\Delta_{1,-1}/L&=-2i(x+y), & \Delta_{2,-2}/L&=2i(y-x),\\
\Delta_{1,2}/L&=uT,        & \Delta_{1,-2}/L&=\bar v U .
\end{aligned}
\tag{8}
$$

为核对后两式，记 $p=|P|^2,\ q=|Q|^2$。由 (6) 得 $\Delta_{1,2}=(v/u)(Ap-q+P\bar Q)$、$\Delta_{1,-2}=uv(-p+\bar Bq+\bar P\bar Q)$。利用 $4/p=1+x^2$、$2P/p=-1+ix$ 以及 $Q$ 的对应公式，两个括号除以 $L$ 分别为 $AT,\bar B U$，即得 (8)。

$T,U$ 均非零。若 $T=0$ 则 $x=y$ 使 $h=x^2$，与 $h=-1$ 矛盾。若 $U=0$ 则 $x=-y$ 使 $h=-x^2$，与 $h=1$ 矛盾。因此除标准单位向量外，所有 $N(c)$ 都有秩二，两列都非零并构成 $W$ 的一组基。在 $A,B\ne1$ 时，(7) 等价于 $x=y=0$，也即 $A=B=-1$。

## 3　非退化情形下平面唯一决定实序列

设 (7) 不成立。取两个非零列对，用撇号表示第二对的参数。由 (8) 第一行，存在实数 $\lambda\ne0$ 使 $(x',y')=\lambda(x,y)$。确实，两个归一化子式组的公比例为 $\lambda=(\det H)L/L'$。第一行至少一项非零且两项均为纯虚数或零，故此比例为实。比较 $x+y$ 和 $y-x$ 即得上述关系。故 $h'=\lambda^2h$，并且

$$
u'T'=\lambda uT,\qquad \overline{v'}U'=\lambda\bar v U .
\tag{9}
$$

由 $|u|=|u'|=1$，第一式给出 $|T'|^2=\lambda^2 |T|^2$。消去两边的 $\lambda^2(x-y)^2$，得到

$$
(1+\lambda^2h)^2-\lambda^2(1+h)^2
=(1-\lambda^2)(1-\lambda^2h^2)=0.
\tag{10}
$$

若 $\lambda=1$，由 (9) 立即得 $u'=u,\ v'=v$。下面排除其余可能。

### 3.1　检验 $\lambda h=\pm1$

同时把两个序列换成 $s\mapsto c_{2s}$ 和 $s\mapsto c'_{2s}$，只会共同置换行并交换两列，仍有相同列空间。此时 $(u,v)$ 变为 $(\bar v,u)$，$(A,B)$ 变为 $(\bar B,A)$，$(x,y)$ 变为 $(-y,x)$，故 $h$ 变号而 $\lambda$ 不变。于是只需处理 $\lambda h=1$。

此时 $T'=\lambda T,\ U'=-\lambda\bar U$，从 (9) 得

$$
u'=u,\qquad v'=-v\bar U/U,\qquad A'/A=-U/\bar U .
$$

另一方面，由 $x'=x/h$，

$$
A'/A=Z/\bar Z,\qquad
Z=(x+ih)(x-i)=y(x+y)-ix(1-h).
$$

$Z$ 非零，因为 $h\ne0$。两式对照给出

$$
0=\operatorname{Re}(Z\bar U)=(1-h)(x+y)^2.
$$

若 $h=1$ 就有 $\lambda=1$。若 $x+y=0$，则 $U$ 为实数，$v'=-v$，从而 $A'=-A,\ B'=B$。但 $y=-x$ 和 $y'=-x'$ 同时要求 $B=\bar A,\ B'=\overline{A'}$，矛盾。

### 3.2　反射不能在这个平面上有行列式 $-1$

剩下 $\lambda=-1$。此时 $A'=\bar A,\ B'=\bar B$。由 $A=u^2/v,\ B=uv^2$ 得

$$
u'=\eta\bar u,\qquad v'=\eta^2\bar v,\qquad \eta^5=1 .
$$

写 $\eta=\omega^k$，则 $F'_t=\omega^{kt}\overline{F_t}$，故 $c'_s=c_{-s-k}$。反射 $J(s)=-s-k$ 只置换 $N(c)$ 的行，不交换两列。其在 $W$ 上的行列式等于 $-1$。事实上，写 $N(c')=N(c)H$，则 $H$ 表示此反射在列基上的作用。由 (5)，$R'=R D H D^{-1}$，子式的公比例为 $\det H$。由 $L'=L$ 及 (8) 第一行至少一项非零，此比例正是 $-1$。

平移原点到反射的不动点，记此时的序列为 $(a,b,c,d,e)$，局部字母仅表示五个实数。反射为 $s\mapsto-s$。因它是行列式 $-1$ 的对合，平面中偶、奇部分各一维。把 $N$ 的行按 $0,1,-1,2,-2$ 列出为

$$
(be,cd),\quad (ac,de),\quad(ad,bc),\quad (bd,ae),\quad(ce,ab).
$$

令

$$
\begin{aligned}
B_1&=be, & S_1&=b+e, & Q_1&=b^2+e^2, & P_1&=bc+de,\\
B_2&=cd, & S_2&=c+d, & Q_2&=c^2+d^2, & P_2&=bd+ce .
\end{aligned}
$$

两列的坐标和都是非平凡循环自相关，故

$$
P_1=-B_2-aS_1,\qquad P_2=-B_1-aS_2 .
\tag{11}
$$

偶部的一维性使不动行 $(B_1,B_2)$ 与两对行的和 $(aS_2,P_1),(P_2,aS_1)$ 的行列式都为零。于是

$$
B_1P_1=aS_2B_2,\qquad B_2P_2=aS_1B_1,\qquad
B_1B_2+a(B_1S_1+B_2S_2)=0,
\tag{12}
$$

最后一个等式由 (11) 中 $P_1$ 的表达式代入 (12) 第一式得到。奇部的一维性给出

$$
\det\begin{pmatrix}
a(c-d)&de-bc\\
bd-ce&a(e-b)
\end{pmatrix}=0,
$$

也就是

$$
B_2 Q_1-B_1 Q_2=(bc-de)(bd-ce)=a^2(P_1-P_2).
$$

另一方面，展开乘积并用 (11)、(12) 得

$$
B_2 Q_1+B_1 Q_2=P_1P_2
=(B_2+aS_1)(B_1+aS_2)=a^2 S_1 S_2=a^2(P_1+P_2).
$$

相加相减给出 $B_2Q_1=a^2 P_1,\ B_1Q_2=a^2P_2$。分别乘 $B_1,B_2$ 后相加，用 (12) 得

$$
B_1B_2(Q_1+Q_2)=a^2(B_1P_1+B_2P_2)=-a^2B_1B_2 .
$$

由于 $a^2+Q_1+Q_2=1$，必有 $B_1B_2=0$。

这里不能直接约去可能为零的分量。非零列对的序列至少有四个非零项。事实上若两个位置为零，经仿射重排可取为 $0,1$，零自相关在这种重排下保持。步长二的自相关只剩位置 $2,4$ 的乘积，故至多剩两项。两项非零也会在其差对应的自相关中只出现一个非零乘积。因此只剩单点，给出零列对。现在若 $B_1=0$，就有 $B_2\ne0$ 且 $b,e$ 恰有一个零，故 $P_2\ne0$，与 (12) 第二式冲突。若 $B_2=0$，同理由 $P_1\ne0$ 与 (12) 第一式冲突。

这排除了 $\lambda=-1$。由 (10) 可知，非退化情形下所有非零列对的 $(u,v)$ 都相同。根据 (4)，两表各至多一个非零方向，与题设不符。

## 4　退化情形的全部多解都受分圆域约束

设 (7) 成立。对每一非零列对，$R_1,R_2$ 都非零且各与自身的共轭成比例。定义 $\rho_t$ 使 $R_t=\rho_t R_{-t}$，其中 $t=1,2$。可逆右乘保持这个等式，所以 $(\rho_1,\rho_2)$ 对所有非零列对相同。由 (6) 以及 $P/\bar P=-A$、$Q/\bar Q=-B$（只对非零分母使用），全部可能如下。

$$
\begin{array}{c|c|cc}
\text{条件} & \text{参数限制} & \rho_1 & \rho_2 \\ \hline
A=1,\ B\ne1 & v=u^2,\ u^5\ne1 & -u^{-1} & -u^3\\
B=1,\ A\ne1 & u=v^{-2},\ v^5\ne1 & -v^{-3} & -v^{-1}\\
A=B=-1 & v=-u^2,\ u^5=-1 & v^2 & u^{-2}
\end{array}
\tag{13}
$$

例如第一行中，$R_1=v(0,\bar Q)$、$R_2=\bar u(Q,0)$，故 $\rho_1=-v^2/B=-u^{-1}$、$\rho_2=-B/u^2=-u^3$。表中头两行各自至多给出一组 $(u,v)$，分别由 $\rho_1$ 和 $\rho_2$ 确定。按题设，必须有至少两组不同的 $(u,v)$。

若出现第三行，$\rho_1^5=\rho_2^5=1$。若没有第三行，则头两行同时出现。记第一行的参数为 $u$、第二行的参数为 $v'$，有 $u=(v')^3,\ v'=u^{-3}$，故 $u^{10}=1$。由于 $u^5\ne1$，得到 $u^5=-1$，仍有 $\rho_1^5=\rho_2^5=1$。

因此 (13) 中所有实际的 $u,v$ 都是带符号的五次单位根。由 (4) 的反演，实序列的每个分量都属于 $E=\mathbb Q(\omega)$。两列均零的标签对应标准单位向量，结论也成立。去掉的相位不影响模，故对每个 $j$ 和 $a\ne0$ 都有

$$
26|A_j(a)|^2\in E .
\tag{14}
$$

## 5　行概率给出的矛盾

最后一步复用[行恒等式及算术排除引理](https://github.com/Magicalliuning/two-ququint-stabilizer-entropy-obstruction/blob/22eff26b794ebc527913e045044daa4a4093d4f1/paper/main.tex#L311-L369)。为明确依赖，给出直接推导。令 $p_j=\|z_j\|^2$。在正交矩阵基 $U_a/\sqrt5$ 下对 $z_j z_j^*$ 使用 Parseval 等式，再去掉恒等坐标，有

$$
4p_j^2=\sum_{a\ne0}|A_j(a)|^2 .
$$

由 (14) 得所有 $p_j^2\in E$。扩张 $E(p_0,\ldots,p_4)/E$ 是若干二次多项式的分裂域，任一自同构只能改变各根的符号。因 $p_j\ge0$ 且 $\sum p_j=1$，没有一个正项能变号，故 $p_j\in E$。

于是 $X=\sum_j\omega^j p_j\in E$ 满足 $X\bar X=1/26$，这里用到沿纵向的非零调制。写 $X=Y/m$，其中 $m>0$ 为整数，$Y\in\mathbb Z[\omega]$，分母与 $Y$ 在基 $1,\omega,\omega^2,\omega^3$ 下的整数系数无公因子。模二时，$\Phi_5(X)=X^4+X^3+X^2+X+1$ 的根都是非平凡五次单位根。它们在平方映射下的轨道长度为四，因为二模五的乘法阶为四。因此 $\Phi_5$ 模二不可约，$\mathbb Z[\omega]/(2)$ 是域。等式 $26Y\bar Y=m^2$ 迫使 $m$ 为偶数。再由 $13Y\bar Y=m^2/2$ 知 $Y\bar Y$ 模二为零，故 $Y$ 模二也为零，因共轭保持理想 $(2)$。这与约分后的表示矛盾。定理得证。

## 边界与一个对照

仅凭逐列 Fourier 等模，退化平面确实可以有多个方向。取两列的 Fourier 数据分别为 $(1,-1,-1,-1,-1)$ 与 $(1,-1,1,1,-1)$。两者都给出偶实序列，且由 (6) 各自的两列独立，因而都张成同一个二维的偶零和空间。两序列在位置零的模平方分别为 $9/25$ 和 $1/25$。在 $j\ne0$ 处，反演所得分量分别是 $2/5$ 和 $-2(\omega^j+\omega^{-j})/5$，均非零。对任一步长，若乘积列成比例，两序列各位置的模之比就有恒定的相邻乘积。奇环与归一化迫使该比恒为一，矛盾。所以每张表确有两个方向。这个例子说明第 5 节使用整态的行条件是实质步骤。它没有给出平坦单位态。

本结论只判定两张同中心表各有两个方向时的拼接秩。单表能否有秩二、平坦态本身是否存在，均不在结论内。

**来源与贡献。** 问题、步长对齐与先前的必要条件见 [CENTERED 第 1、5 节](https://github.com/Magicalliuning/two-ququint-stabilizer-entropy-obstruction/blob/95369e3f07fd5cea25f4f1f6a0dcade27a396c4e/stabilizer_and_5adic_20261227/5adic/CENTERED.md#L5-L12)。逐列自相关和方向约定分别见 [HARMONIC 第 2 节](https://github.com/Magicalliuning/two-ququint-stabilizer-entropy-obstruction/blob/95369e3f07fd5cea25f4f1f6a0dcade27a396c4e/stabilizer_and_5adic_20261227/5adic/HARMONIC.md#L31-L47) 与 [TWO_LAGS 第 1、2 节](https://github.com/Magicalliuning/two-ququint-stabilizer-entropy-obstruction/blob/95369e3f07fd5cea25f4f1f6a0dcade27a396c4e/stabilizer_and_5adic_20261227/5adic/TWO_LAGS.md#L5-L36)。以上证明自足，不使用三方向插值、单表秩下界或数值枚举。本文的相位比反射、实序列平面比较、退化分类和文字由 OpenAI Codex 基于所列材料推导、撰写。
