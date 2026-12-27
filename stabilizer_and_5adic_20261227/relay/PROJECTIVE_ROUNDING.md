# 156 个方向给出的反酉间隔与十三维投影尾能量

## 1　主张

令 \(G=\mathbb F_5^2\)，\(z\in\mathbb C^G\) 为任意单位向量。取
\[
 H_a=z^\dagger D_a z,\quad P=\tfrac1{25}\sum_a |H_a|^4,\quad
 \Delta=P-1/13,\qquad A|s\rangle=|2s\rangle
\]
并把 \(A\) 反线性延拓。则对每个 Weyl 位移 \(D_b\) 都有
\[
 \boxed{\quad |\langle z,D_b A z\rangle|^2
                   <\frac{38}{39}+4\sqrt{\Delta} .\quad}          \tag{1}
\]
所以若任一 \(D_bA\) 射影固定 \(z\)，则 \(P>1/13+1/24336\)。平坦时 (1) 与[反射能量恒等式](REFLECTION_ENERGY.md)给
\[
    \boxed{\quad \|(I-\Pi_g)C\|_F^2>1/78,\quad
     C_{s,t}=(zz^\dagger)_{2s+t,s+2t},\quad
     \Pi_g=D_gJ^TD_g^\dagger .\quad}                              \tag{2}
\]
这里 \(J\) 是矩阵 \((z_{x+y}z_{x-y})_{x,y}\) 的像投影。(2) 只针对这 625 个秩十三投影，改进了原先的 \(1/500\)。任意秩十三投影仍用[通用界](REALIGNMENT_RANK.md)。不假设坐标代数或存在对称性。

## 2　方向平均

因 \(AD_aA^{-1}=D_{2a}\)，用 \(y=D_b z\) 可把左端写作
\(q=|\langle y,Ay\rangle|^2\)，纯度不变。以下 \(H\) 改记 \(y\) 的读数，\(N=yy^\dagger\)，\(P_0=A^2\) 为位置变号，\(m=\langle y,P_0 y\rangle\)，\(x=1-m\)。由变号奇部上 \(A^2=-I\)，该部对反酉重叠贡献为零，故
\[
                         q\le(1-x/2)^2 .                          \tag{3}
\]
取标号空间的 156 条射影直线，每条选一个非零点 \(a_i\)，写
\[
 u_i=\sqrt{26}\operatorname{Re}H_{a_i},\quad
 v_i=\sqrt{26}\operatorname{Re}H_{2a_i},\quad
 r_i=(u_i+v_i)/2,\quad R=\sum_i r_i .
\]
由于 \(25P_0=\sum_a D_a\)，且 \(25q=\sum_a H_{2a}H_a\)，将每条直线上的四项合并即得
\[
 R=\frac{\sqrt{26}}4(25m-1),\qquad
 \sum_i(1-r_i^2)\le\sum_i(1-u_iv_i)=\frac{650}{4}(1-q).            \tag{4}
\]
此处没有用平坦性。为允许 \(|r_i|>1\)，令 \(W_i=13(|H_{a_i}|^2+|H_{2a_i}|^2)\)，则 \(r_i^2\le W_i\)。Weyl 正交性及纯度偏差公式给
\[
 \sum_i(W_i-1)=0,\qquad
 \sum_i(W_i-1)^2\le \frac{26^2}4\sum_{a\ne0}(|H_a|^2-1/26)^2
                  =65^2\Delta .
\]
所以
\[
                \sum_i(r_i^2-1)_+
       \le\tfrac12\sum_i|W_i-1|\le\tfrac{25}{4}\cdot65\sqrt\Delta. \tag{5}
\]

## 3　逐方向的变号 Fourier 等式

对任一读数表 \(h_N(a)=\operatorname{tr}(ND_a)\) 定义
\[
        (\mathcal T h_N)(b)=25^{-1}\sum_a\omega^{[a,b]/2}h_N(a).
\]
展开 \(P_0D_b\) 即得 \(\mathcal T h_N=h_{NP_0}\)。把标号乘以四个非零五元标量再平均，记此正交投影为 \(\mathcal L\)。\(\mathcal T\) 将标量作用变为逆标量作用，故与 \(\mathcal L\) 对易。先对 \(a,-a\) 平均，相当于把 \(N\) 换为
\[
   N_0=(N+P_0NP_0)/2=y_+y_+^\dagger+y_-y_-^\dagger,
                 \qquad y_\pm=(I\pm P_0)y/2 .
\]
于是 \(N_0 P_0-N_0=-2y_-y_-^\dagger\)，其 Frobenius 范数为 \(x\)。在读数空间取二范数，Weyl 正交性给
\[
 \|(\mathcal T-I)\mathcal L(\sqrt{26}\,h_N)\|_2^2\le650 x^2.
\]
零标号自身贡献 \(26x^2\)。在非零直线 \(i\) 上，平均读数为 \(r_i\)，变换核对另一条线 \(j\) 的四个非零点求和，正交时为 4，否则为 \(-1\)。置
\[
        E_i=\sqrt{26}-R+5\sum_{j\perp i}r_j-25r_i .
\]
则每条线的四个误差都为 \(E_i/25\)，故
\[
                 \frac1{156}\sum_i |E_i|\le25x .                  \tag{6}
\]

## 4　模十取整

把 \(r_i\) 换为同号的 \(s_i=\pm1\)，零时任取，记 \(e_i=s_i-r_i\)。每条线与含自身的 31 条线正交，因此
\(5\sum_{j\perp i}s_j-25s_i\in10\mathbb Z\)。记 \(d(t)\) 为 \(t\) 到 \(10\mathbb Z\) 的距离。保留 (4) 的精确总和 \(R\)，不把它也取整。由三角不等式及 (6)，沿列求和得
\[
 d(\sqrt{26}-R)\le25x+
             \tfrac1{156}\sum_i\big(150|e_i|+d(20e_i)\big).        \tag{7}
\]
确实每列有 30 个非对角系数 5，自身系数为 \(-20\)。

若 \(t=|r_i|\le1\)，则 \(d(20e_i)\le20\min(t,1-t)\le150t(1-t)\)，故括号不超过 \(150(1-t^2)\)。若 \(t>1\)，括号不超过 \(170(t-1)\le85(t^2-1)\)。两者统一为 \(150(1-t^2)+235(t^2-1)_+\)。由 (4)、(5)，
\[
 d(\sqrt{26}-R)\le25x+
  \frac{150}{156}\frac{650}4(1-q)
          +\frac{235}{156}\frac{25}4\,65\sqrt\Delta.               \tag{8}
\]

## 5　严格余量

反设 (1) 不成立。则 (3) 给 \(0\le x<13/500\)，因为
\((1-13/1000)^2<38/39\)。在 (8) 右端代入 \(q\) 的假设下界，常数项为 \(625/156\)，根号项系数为 \(-625/48\)，故
\[
               d(\sqrt{26}-R)\le25x+625/156 .
\]
但 \(\sqrt{26}-R=-(5-25x/4)\sqrt{26}\)。由 \(5099/1000<\sqrt{26}<51/10\) 得
\[
        20+25x+625/156 <(5-25x/4)\sqrt{26}
                         <30-25x-625/156 .
\]
左侧最小余量大于 \(31207/3120000\)，右侧大于 \(77/156\)。这与距离上界矛盾，证明 (1)。平坦时由 \(2\|(I-\Pi_g)C\|_F^2=1-q\) 得到 (2)。

[核验程序](projective_rounding.py)直接重建五元辛正交关系、角色和、每列系数、有理常数和严格余量。见[证书](projective_rounding.json)、[回执](projective_rounding.log)。解析证明不依赖浮点近似。

~~~sh
python3 -B projective_rounding.py --tamper
~~~

