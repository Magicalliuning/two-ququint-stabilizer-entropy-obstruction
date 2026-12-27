# 无不动点仿射剪切的满支撑排除

## 1　从秩一条件选取坐标

沿用[仿射对角参数](AFFINE_DIAGONAL.md)及其中的域 \(D=\mathbb F_{243}\subset E_{10}\subset E_{20}\)，下标为三元域上的次数。设 \(p_j=x_jy_j\) 全非零。置
\[
 z_j=x_jy_{j+1},\qquad b_j=y_jx_{j+1},\qquad A=\sum_j z_j,\quad B=\sum_j b_j .
\]
普通情形所有参数在 \(D\) 中。带转置时 \(z,b\in E_{10}^5,\ b=z^*\)，星号为 \(3^5\) 次幂。写 \(U_i=i(i-1)/2\)，\(\tau\) 为 \(3^6\) 次幂，
\[
 Z(i,s)=\tau^i z_{s-U_i},\qquad W(i,s)=\tau^i b_{s-U_i}.
\]
反向在同一个起点配准。必要的水平步长一配对是
\[
      \sum_{i,s} Z(i,s)W(i+e,s+t)=2\mathbf1_{e=t=0}
                    \quad (e,t\in\mathbb F_5).                     \tag{1}
\]
它来自对正反读数乘积的 Fourier 反演。两个半步长相位互消，且 \(25=1\) 于特征三。步长二有相同形式，需换用 \(x_j y_{j+2}\) 及 \(y_j x_{j+2}\)。

先取横频零。写 \(q(a)\) 为 \(a\) 在 \(\delta_{-j}\) 下的正规基系数，\(\widehat q(t)=\sum_j q_jw^{jt}\)，\(w=\bar\omega\)。纵向两读数的公共因子 \(L_t L_{-t}=1\) 消去，得
\[
               \widehat{q(A)}(t)\widehat{q(B)}(-t)=2\qquad(t\in\mathbb F_5).     \tag{2}
\]
普通时遍历 \(D^\times\)，排除任一频率为零的 \(A\)，对余者逐频取倒数乘二再反演，得到唯一的 \(B\in D\)，共 160 对。转置时遍历 \(E_{10}\)，要求 \(B=A^*\)，共 320 对。两个列表都在同时变号下封闭。

## 2　一对读数决定两条斜对角

设
\[
 h=\sum_{i,s}Z(i,s)w^s,\qquad \ell=\sum_{i,s}W(i,s)w^s,\qquad
                      \bar u=u^{3^{10}}\quad(u\in E_{20}).
\]
因横频负一对应 \(\bar\ell\)，有 \(h\bar\ell=2\)。此处 \(h\) 可遍历 \(E_{20}^{\times}\)，没有附加 \(h\bar h=2\)。

对 \(a\in D^5\)，令 \(H(a)=\sum_{i,s}\tau^i(a_{s-U_i})w^s\)。由[二次相位反演](AFFINE_DIAGONAL.md) §2，\((\sum a_j,H(a))\) 唯一恢复 \(a\)。记 \(Q(h)\) 为和为零且 \(H(Q(h))=h\) 的五元组。该反演是三元线性的，常数五元组的横频一为零，故普通时
\[
               z=Q(h)+2A\mathbf1,\qquad b=Q(\ell)+2B\mathbf1 .
\]
带转置时写 \(z=x'+\eta y'\)，其中 \(x',y'\in D^5\)，\(\eta=1-w-w^{-1}\)，\(\eta^2=-1\)。由 \(\tau\eta=\eta,\ \eta^*=-\eta\) 得
\[
           z=Q((h+\ell)/2)+\eta Q((h-\ell)/(2\eta))+2A\mathbf1,
                             \qquad b=z^* .
\]
以上只用了 (1) 的部分频率。对所有候选仍直接检验完整的 (1)。

## 3　等价归约与计数口径

取 \(r=h/\bar h\)，则 \(r\bar r=1\)，共有 59,050 种，由[范数参数化](SHEAR_DIAGONAL.md) §3 对 \(\eta r\) 完整列举。水平平移使 \(h\) 乘五次根，故使 \(r\) 乘任意五次根。拉回 \(f(i,s)=(i+1,s+i)\) 将五元组逐项作用 \(\tau\)。它在 \(E_{20}\) 上固定 \(w\) 的延拓是 \(3^{16}\) 次幂，因此在 \(r\) 上生成与 \(81\) 次幂相同的五阶群。这两个坐标置换都保持物理配对和仿射关系。写 \(\eta r=\sum_j L_j q_j\)，\(L_j^{81}=w^j L_j\)，于是逐项穷举
\[
                        q_j\longmapsto w^{u+vj}q_j
                         \quad(u,v\in\mathbb F_5)
\]
得到 10 个大小 5 和 2,360 个大小 25 的轨道，全覆盖且不重叠。每个代表取
\[
 \theta=1+r\ (r\ne-1),\qquad \theta=w-w^{-1}\ (r=-1),\qquad
 \kappa=2/(\theta\bar\theta).
\]
于是 \(\theta/\bar\theta=r\)，且
\(h=\theta t,\ \ell=\theta\kappa/t,\ t\in E_{10}^\times\)。
该群有 59,048 个元素。对 \((t,A,B)\mapsto(-t,-A,-B)\)，\(z,b\) 同时变号。只取本原元的前 29,524 个幂，同时保留所有 (2) 的配对。两种符号在下一步用五项乘积恢复。这里没有把同时变号当作秩一矩阵的对称。

## 4　闭合乘积及唯一的符号

非零的 \(z,b\) 必须满足
\[
 \prod_j z_j=\prod_j b_j,\qquad n_j=z_j b_j=p_jp_{j+1}.
\]
将 23,136 个满支撑对角代表各展开成 25 张表，用五个 \(n_j\) 作键。共有 578,400 个互异的键。事实上同一键的两组 \(p\) 的逐点比值按相邻取逆交替，五为奇数迫使比值恒为 \(1\) 或 \(-1\)，总迹为 1 唯一选定符号。若键命中，则 \((\prod z_j)^2=(\prod p_j)^2\)，唯一一种同时变号的选择满足 \(\prod z_j=\prod p_j\)。

由 \(x_{j+1}=x_jp_{j+1}/z_j,\ y_j=p_j/x_j\) 重建并检查循环闭合。普通分支取 \(x_0=1\)。转置分支取任一个范数为 \(p_0\) 的 \(x_0\)，于是 \(x_j x_j^*=p_j\) 在递推下保持，且 \(y=x^*\)。任何固定的首项选择都给同一行内相同的斜对角，因为乘在因子上的常数与其逆在同一行消去。跨行条目可能依赖首项，这里在测试跨行条目之前就已排尽。

## 5　复算与结果

[程序](affine_full.py)只用本槽的有限域构造重新生成对角，未从上游证书读取候选。满支撑第一道筛在普通情形加十个 \(D^\times\) 中的指数，反向五项用负指数，取模 242。转置情形要求 \(\prod z_j\in D^\times\)，故在 \(E_{10}^\times\) 中加五个指数并取模 244。零项的临时指数为零，筛后由实际域值单独拒绝。对应指数和上界为 2410 和 1215。

两种实现都逐个整数核对余数判别。对 \(d=2^s a\) 取奇部 \(a\) 在模 \(2^{16}\) 下的逆。指数和乘该逆后截低 16 位，结果须为 \(2^s\) 的倍数且不超过 \(2^s\lfloor\text{上界}/d\rfloor\)。标准库版使用不进位的 32 位分道整数。[可选汇编源](affine_full.s)以 16 位无符号运算和循环右移实现同一判别，哈希查找比较完整五字节键。每侧在四个代表上以显式域乘法核对正例全表和空表，另用物理 25 点求和抽查反演。

| 作用 | 符号归约后参数 | 非零且乘积相同 | 兼容对角并通过步长一 | 步长二后 |
|---|---:|---:|---:|---:|
| 普通 | 11,195,500,800 | 44,394,956 | 188 | 0 |
| 转置 | 22,391,001,600 | 91,759,742 | 422 | 0 |

每个轨道等权只计一次，首列为 \(2370\cdot29524\) 乘相应配对数。另存的 weighted 计数将每行乘以两倍轨道大小，展开了反演参数中的两种符号，不是矩阵数。逐行证书保留全部 610 组末轮因子、首项符号、原始指数和对角码。见[普通](affine_full.json)、[转置](affine_full_transpose.json)及[普通回执](affine_full.log)、[转置回执](affine_full_transpose.log)。每份另做十一类负例。

标准库命令如下，完整复算比向量化版慢。

~~~sh
python3 -B affine_full.py --tamper
python3 -B affine_full.py --transpose --tamper
~~~

在带 AVX2 的 x86-64 Linux 上，可选以下同一入口。只使用本地构建的动态库。

~~~sh
as --64 -o affine_full.o affine_full.s
ld -shared -z noexecstack -o affine_full.so affine_full.o
python3 -B affine_full.py --fast --tamper
python3 -B affine_full.py --fast --transpose --tamper
~~~

故两种作用的满支撑分支都不可能。含零的情形需另证。
