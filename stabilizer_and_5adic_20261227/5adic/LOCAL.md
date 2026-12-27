# 两条等号轨道在全体纯态中的严格局部极小性

令 c 为 [ORDER5.md](ORDER5.md) 两条三次相位轨道之一的任意单位代表。给定任意单位向量 z，取
\[
 r=\frac{\sqrt{1-|\langle c,z\rangle|^2}}{|\langle c,z\rangle|}.
\]
**定理。** 若 \(0<r\le1/15\)，则
\[
                      P(z)>\frac{49}{625}+\frac{r^2}{1250}.
\]
等价的邻域条件是保真度 \(|\langle c,z\rangle|^2\ge225/226\)。z 可以没有任何非平凡对称性。证明还给出在两轨道上共用的最优二阶系数下界 \(56/625\)，二阶系数指单位切向量的泰勒展开中 \(r^2\) 前的系数。

## 1　精确展开

由 Clifford 不变性，只需取 \(c_x=\omega^{F(x)}/5\)，其中 \(F(x,y)=x^3+xy^2+d y^3,\ d=0,1\)。除去整体相位，写 \(z=(c+v)/\sqrt{1+r^2}\)，其中 \(v\perp c,\ \|v\|=r\)。置 \(w=c+v,\ N=1+r^2\)。把两个相反列合并，取 \(R\) 为 u 和 \(-u\) 中字典序小者的集合，\(m_u=1+1_{u\ne0}\)。
\[
 B(w)_{x,u}=\sqrt{m_u}\,w_{x+u}w_{x-u},\qquad C(w)=B(w)^\dagger B(w).
\]
用中心和相对坐标的置换得到 \(\|B(w)\|_F=N,\ P(w)={\rm tr}(C(w)^2)\)，参见 [SYMMETRY.md](SYMMETRY.md) §1。立方差分给
\[
 F(x+u)+F(x-u)-2F(x)=\lambda_u\cdot x,\qquad
 \lambda_{(h,k)}=(6h^2+2k^2,\,4hk+6dk^2).
\]
13 个 \(\lambda_u\) 互异，所以 \(C_*:=C(c)=(2I-e_0 e_0^\dagger)/25\)，\(P(c)=49/625\)。记
\[
 L=C(w)-N^2 C_*,\qquad a_x=|w_x|^2-N/25.
\]
由于 \({\rm tr} L=0,\ L_{00}=\sum_x a_x^2\)，有精确恒等式
\[
                P(w)-N^4 P(c)=\|L\|_F^2-\frac{2}{25}N^2\|a\|^2.       \tag{1}
\]
下标 1 表示关于 v 的一次项。

## 2　二阶项的 24 个实对称小块

写 \(v_x=c_x\sum_{k\ne0}\nu_k\omega^{k\cdot x}\)，则 \(\sum|\nu_k|^2=r^2\)。令 \(h(k,u)=\omega^{k\cdot u}+\omega^{-k\cdot u}\)。对 \(u\ne u'\)，设 \(k=\lambda_u-\lambda_{u'}\)，逐项求一次项得到
\[
 (L_1)_{u,u'}=\frac{\sqrt{m_u m_{u'}}}{25}
              \left(h(k,u')\nu_k+h(k,u)\bar\nu_{-k}\right).
\]
对角项为零。同时 \(\|a_1\|^2=(2/25)\sum_{k\in R\setminus0}|\nu_k+\bar\nu_{-k}|^2\)。于是 \(625(\|L_1\|_F^2-\frac{2}{25}\|a_1\|^2)\) 是作用在 \((\nu_k,\bar\nu_{-k})\) 上的 Hermitian 二次型之和，各块矩阵为
\[
  2\sum_{\lambda_u-\lambda_{u'}=k}m_u m_{u'}
    \binom{h(k,u')}{h(k,u)}
          \begin{pmatrix}h(k,u')&h(k,u)\end{pmatrix}
      -4\begin{pmatrix}1&1\\1&1\end{pmatrix}.
\]
[check_local.py](check_local.py) 在 \(\mathbb Z[\sigma],\ \sigma^2=1-\sigma,\ 2\sigma=\sqrt5-1\) 中逐块减去 \(56I\)，检查两个对角元及行列式非负。两种 d 各有 12 块。d=0 有块为 \(\left(\begin{smallmatrix}68&-12\\-12&68\end{smallmatrix}\right)\)，确实取得 56。

## 3　显式余项

记 \(B=B_0+B_1+B_2\) 按 v 次数分组。由 \(v\perp c\)，交叉张量 \(c\otimes v+v\otimes c\) 的范数为 \(\sqrt2r\)，故 \(\|B_1\|_F=\sqrt2r,\ \|B_2\|_F=r^2,\ \|B_0\|_{\rm op}=\sqrt{2/25}\)。有
\[
 \|B_1^\dagger B_1-2r^2 C_*\|_F^2
 \le r^4(4+4P(c)-8/25)\le4r^4 .
\]
这使用 \(C_*\succeq I/25\) 和正矩阵的平方迹不超过迹平方。同理 \(\|B_2^\dagger B_2-r^4 C_*\|_F\le r^4\)，因 \(P(c)\le2/25\)。加上两对交叉项可得
\[
 \|L-L_1\|_F\le r E(r),\qquad E(r)=(2+0.566+2.83r+r^2)r.
\]
而 \(\|a-a_1\|\le\sqrt{24/25}\,r^2<0.98r^2\) 对非零 r 成立，这使用 \(\sum |v_x|^4\le r^4\)。设 \(s=\|a_1\|/r\in[0,2/5]\)。由 §2，式 (1) 除以 \(r^2\) 至少为
\[
 (\sqrt{56/625+(2/25)s^2}-E(r))^2
      -\tfrac2{25}(1+r^2)^2(s+0.98r)^2 .
\]
第一括号为正。展开后 \(s^2\) 的净系数非正，根式和一次项也都使该式随 s 不增，故可代 \(s=2/5\)。随 r 也不增，代 \(r=1/15\) 后下界为 \(184206062/177978515625>(1+(1/15)^2)^4/1250\)。恢复归一化即得。

[local_check.txt](local_check.txt) 给出全部不同块及重数、精确余量与三项错误对照。把 56 改成 57、漏掉反向的一半或将半径扩大到 1/14，当前验算均未通过。最后一项只说明这套余项估计不支持更大的半径。
