# 全变号叠加剪切在三进素位的排除

## 1　命题与五个主块

沿用[剪切对角定理](SHEAR_DIAGONAL.md)的离散赋值与平坦条件，令
\(f(i,s)=(-i,-s-i)\)。在 \(\sigma\omega=\omega^3\) 且剩余作用为立方时，
\[
         \sigma M_{p,q}=M_{f(p),f(q)}
         \qquad\text{或}\qquad \sigma M_{p,q}=M_{f(q),f(p)}
\]
均无迹一秩一解，允许任意分母。

由对角定理，五个行主块均整，只需 29,546 个对角代表。第零行约化分别满足
\[
       N_0(s,t)^3=N_0(-s,-t),\qquad N_0(s,t)^3=N_0(-t,-s).
\]
普通目录由[变号主块](NEGATION_LIFT.md)的因子规一给出。非零块的两因子同时作变号立方后等于原因子乘互逆标量，该标量范数一，乘法群的 \(b\mapsto b^2\) 覆盖九元域中范数一的四元子群。规一后仅余共同正负，故有 \((243-1)^2/2+1=29\,283\) 项。转置目录是[变号厄米块](TRANSPOSE_NEGATIVE.md)，有 14,763 项。两者都包括零块。

对 \(i=1,2\)，在 \(E_{10}=\mathbb F_{3^{10}}\) 内由[五循环的范数规一](CYCLE3.md)得到
\[
          N_i(s,t)=\tau^{s/i}(x)\tau^{t/i}(y),\qquad
          xy=p=\sum_j q_{i,0}(ij)\delta_{-j},\quad\tau(z)=z^{3^6}.
\]
若 \(p=0\)，只有零块。若 \(p\ne0\)，取经全周期验证的本原元 \(g\)，写 \(p=g^e,\ x=p g^l,\ y=g^{-l}\)，其中 \(0\le l<7381\)。这恰按非零九元标量取商。斜对角首元为
\[
             x\tau^{d/i}y=g^{e+(1-729^{d/i})l},
\]
指数模 59,048，\(d/i\) 取模五代表。把该首元在 \(\delta_{-j}\) 下的系数放到 \(ij\) 位置，得到 \(q_{i,d}\)。第五次作用将相反行分别确定为
\[
 \begin{array}{ll}
 q_{-i,d}(t)=q_{i,-d}(-t)^3 &\text{普通},\\
 q_{-i,d}(t)=q_{i,d}(-t-d)^3 &\text{转置}.
 \end{array}                                                        \tag{1}
\]
这是在物理坐标中将位置同时取负、必要时再交换行列所得，正规基的下标随 \(i\) 一起取负。

## 2　水平配对

横频零时 \(L_0=1\)。由 (1) 的行和，普通情形按[双变号](NEGATION_LIFT.md)的 102,400 张表，转置情形按[转置双变号](TRANSPOSE_NEGATIVE.md)的 25,600 张表。只需保留第零行及第 1、2 行的取值。

横频一用[正剪切的公式 (1)](SHEAR_POSITIVE.md)，完全相同的正规基常数 \(c_{ij}\) 和幅度 \(U_i(d),V_i(d)\) 适用于这里。对 \(i=1,2\) 定义
\[
     P_i(d)=U_i(d)V_i(d)+U_{-i}(d)V_{-i}(d),\qquad P_0(d)=U_0(d)V_0(d).
\]
先按行和读取第 1、2 行的可行列表，组合后用
\[
                  P_0(d)=2-P_1(d)-P_2(d)\qquad (d=1,2)
\]
反查共同的第零行，保留重数。对每个命中再检验全部 \(\ell\ne0\) 的 (1) 式。这里的 (1) 式指正剪切文中的纵频系数方程。两步长所用的块必须相同。

| 阶段 | 普通 | 转置 |
|---|---:|---:|
| 各代表可用的行和表合计 | 874,505,156 | 142,730,764 |
| 对应五块组合总数 | 5,692,951,824 | 714,114,704 |
| 两步长常数项均成立 | 70,305,212 | 8,814,982 |
| 再加全部交叉项 | 0 | 0 |

这已经是必要条件的空集，不需要跨行的秩一条件。

## 3　独立复算和加速版的区别

[标准库程序](shear_negative.py)可从头复算[普通](shear_negative.json)与[转置](shear_negative_transpose.json)证书。默认不加载汇编模块。它检查每个代表的权重与计数，含重复键及非法数等 16 种负例。

~~~sh
python3 -B shear_negative.py --tamper
python3 -B shear_negative.py --transpose --tamper
~~~

以下 x86-64 选项只用来缩短时间。每一个原生表的下标均来自内建循环及重建的域数据，不把输入证书当作地址。原生表溢出时回到标准库组合。用同一证书复算的命令为

~~~sh
as --64 -o cycle_tables.o cycle_tables.s
as --64 -o shear_tables.o shear_tables.s
ld -shared -z noexecstack -o shear_tables.so cycle_tables.o shear_tables.o
as --64 -o shear_screen.o shear_screen.s
ld -shared -z noexecstack -o shear_screen.so shear_screen.o
python3 -B shear_screen.py --tamper
python3 -B shear_screen.py --transpose --tamper
~~~

[预筛程序](shear_screen.py)只提前测试 \(d=1,\ell=1\) 的系数。按五元域标签顺序，它的常数 \(c_{i,i-1}\) 在本次八十一元域编码中为 \(1,1,3,9,3\)。**3 和 9 为域内幂基编码**。若某一第零行完成该式，就保留整对非零行，随后用标准库重新测试所有相容的第零行和全部交叉项。两次各比较 1,914 个直接因子样本，原生两表各 59,050 条，抽查 16 个代表的完整组合，并逐对核实抽查中首次交叉项通过的列表。见[普通日志](shear_negative.screen.log)与[转置日志](shear_negative_transpose.screen.log)。

初版转置日志的通用负例误用了六列表的下标，出错发生在证书与重建结果已经比对之后。四列专用的[补测](shear_negative_transpose.reject.log)及上面的转置全复算均使用修正后的程序。结论以完整重建为依据。
