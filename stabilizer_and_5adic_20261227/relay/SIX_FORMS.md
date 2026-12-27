# 三元剩余域加五次根时，自由扩展 Clifford 轨道不能被 Frobenius 保持

## 定理

令 \(K_0\) 为剩余域恰为 \(\mathbb F_3\) 的离散赋值域，\(K=K_0(\omega)\)。令 \(\sigma\) 固定 \(K_0\)、把五次本原根 \(\omega\) 送到 \(\omega^3\)。给定 \(K\) 上的迹一秩一矩阵 \(M\) 满足
\[
                  H_a={\rm tr}(M D_a),\qquad
                  H_a H_{-a}=1/26\quad(a\ne0).
\]
若其在酉 Clifford 共轭群 \(\mathcal C\) 下的稳定子平凡，则
\[
                       \sigma M\notin\mathcal E M,\qquad
          \mathcal E=\mathcal C\cup \mathcal C T,\quad T(M)=M^T.
\]
等价地，\(\sigma\) 把该扩展轨道送到一个与原轨道不交的扩展轨道。对代数平坦投影的局部像，自由性已由[对称性章节](PAPER_SECTION_SYMMETRY.md)给出。定理不需要分母界或非分歧假设。

## 证明和各环节的依赖

若 \(\sigma M\in\mathcal E M\)，由[局部标准形定理](FROBENIUS_NORMAL_FORMS.md)，在 \(\mathcal C M\) 中存在 \(N\) 满足
\[
 \sigma N_{p,q}=N_{Rp,Rq}\quad\text{或}\quad
 \sigma N_{p,q}=N_{Rq,Rp},\qquad
 R=I,\ \operatorname{diag}(1,-1),\ -I .
\]
\(K/K_0\) 是四次非分歧扩张，剩余域上 \(\sigma\) 作用为三次幂。六种情况的排除入口如下。所有极点论证先于有限域枚举，不能只由整约化枚举得到任意分母结论。

| 位置作用 | 转置 | 极点处理 | 整约化检查的具体五块数 | 末项 |
|---|---|---|---:|---:|
| 恒等 | 否 | 条目在 \(K_0\)，用[任意分母定理](F3_OBSTRUCTION.md) | [109,004,646](LOCAL3.md) | 0 |
| 单坐标反射 | 否 | [反射整性](REFLECTION3.md) | [600,553,244](REFLECTION_LIFT.md) | 0 |
| 全变号 | 否 | [变号整性](NEGATION3.md) | [428,032,712](NEGATION_LIFT.md) | 0 |
| 恒等 | 是 | [对角整性与正反条目等赋值](TRANSPOSE_FIXED.md) | [11,697,776](TRANSPOSE_FIXED.md) | 0 |
| 单坐标反射 | 是 | [支撑与行列反演](TRANSPOSE_MIXED.md) | [82,579,982](TRANSPOSE_MIXED.md) | 0 |
| 全变号 | 是 | [反向条目求和](TRANSPOSE_POLES.md) | [62,003,176](TRANSPOSE_NEGATIVE.md) | 0 |

这些数都在各自的对角代表下计算，不乘轨道权重。各行使用的行方向可能不同。最后由 \(\sigma\) 正规化 \(\mathcal E\)，一个像点不在原轨道即推出两个轨道不交。

## 对复数问题的推论

设 \(M\) 为代数复平坦投影，\(K'=\mathbb Q(M_{p,q},\omega)\)。若在某个三进嵌入下 \(K'\) 落入上述 \(K_0(\omega)\)，则 \(\sigma M\) 仍满足代数配对，但不在原扩展轨道。若把该共轭像嵌回复数时仍为厄米矩阵，就得到第二个不交的复平坦扩展轨道，共至少 \(23\,400\,000\,000\) 条射线。这里两次比较使用相容的数域嵌入和五次根，换本原根不改变整套 Clifford 作用。

例如，若 \(K'/\mathbb Q\) 为阿贝尔扩张，且有上述局部嵌入，则 \(\sigma\) 在 \(K'\) 上诱导的嵌入把它送回自身，并与复共轭对易，故厄米条件成立。一般数域上的域嵌入未必保持厄米性，原轨道下界不能无条件加倍。若只假定轨道域有一次剩余素位，还不能假定条目已经落入 \(K_0(\omega)\)。
