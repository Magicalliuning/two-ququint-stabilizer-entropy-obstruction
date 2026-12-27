# 双五维自由轨道接力成果与复核索引

适用对象是初等阿贝尔位移标号 \(V=\mathbb F_5^4\)，物理空间为 \(\mathbb C^{25}\)。以下 \(P=\sum_a |z^\dagger D_a z|^4/25\)，\(\|z\|=1\)，平坦指 \(P=1/13\)。文中“若平坦”是条件。**本包没有证明自由平坦射线存在或不存在，也没有证明全局 \(P\ge49/625\)。**

## 先读三条主线

| 问题 | 可用结论 | 正文 |
|---|---|---|
| 一条平坦射线允许哪些对称 | 扩展 Clifford 射影稳定子平凡，轨道恰有 11,700,000,000 条射线 | [六道门禁章节](PAPER_SECTION_SYMMETRY.md) |
| 整套 625 条等角线能否有额外对称 | 所有射影酉、反酉集合对称恰为 625 个位移。扩展轨道分成 18,720,000 套互不相交的集合 | [完整群证明](FULL_SYMMETRY.md) |
| 自由轨道的三进局部行为 | 若无序全轨道域在 3 上某处剩余域为三元域，则补入矩阵条目和五次根给相对非分歧循环扩张，局部次数只能是 8、12、24、40、104、120 | [相对非分歧](RAMIFICATION3.md)及[十四种分解表](FLAG_SPLITTING.md) |

十三阶对称扇区极值的区间宽度为 \(10^{-100}\)。无不动标号的三阶对称归为九、八、八维扇区。九维下界 \(1539/20000\) 尚低于 \(49/625\)。[三阶验算说明](ORDER3_CHECKS.md)与[有向整数区间](interval13.py)把代数目标、证书误差与严格不等式分开。

## 连续量与投影

- [中心像](PROJECTION_UNIQUENESS.md)在 \(P\le49/625\) 时秩为 13。780 个 Weyl 秩五谱空间中，与该像交维为四的至多一个。
- [厄米重排](REALIGNMENT_RANK.md) \(C_{s,t}=(zz^\dagger)_{2s+t,s+2t}\) 在 \(P<(1247-72\sqrt{30})/10985\) 时秩至少 14。在 \(P\le1/13+1/60000\) 时，任意秩至多十三的正交投影外保留严格大于 \(1/2500\) 的平方 Frobenius 范数。
- [位移反射恒等式](REFLECTION_ENERGY.md)把平坦端点的 625 个特定投影与反酉重叠对应。[射影方向取整](PROJECTIVE_ROUNDING.md)给出对任意向量的重叠平方上界 \(38/39+4\sqrt{P-1/13}\)，从而把这些特定投影外的平坦尾能量下界提高到 \(1/78\)。此处反酉为位置倍乘二、复共轭及任意位移。

## 代数投影与数域

对代数平坦投影 \(M\)，取 \(K=\mathbb Q(M,\omega)\)，\(F=k(\mathcal E M)\) 为无序扩展轨道定义域。先读[轨道域与仿射表示](ORBIT_GALOIS.md)。

1. [十三进障碍](ORBIT_FIELD_EVEN.md)证明 \(F\) 在 13 上每个素位的分歧指数与剩余次数至少一个为偶数，故 \([F:\mathbb Q]\) 为偶数。更细条件见[读数刚性](WEYL_RIGIDITY.md)和[二乘奇数剩余次数](INERTIA13_SECOND.md)。[早期次数估计](ORBIT_DEGREES.md)与[早期加强](TWELVE_EXCLUDED.md)的奇次假设现已排除。
2. [64,792 个带标号的实三重积](REAL_TRIPLES.md)给实数域 \(L\)，\(L/F\) 是线性标号像对应的 Galois 扩张。[物理嵌入](PHYSICAL_EMBEDDINGS.md)区分任意共轭与保持厄米的共轭。所有代数共轭连同扩展群像至少有 23,400,000,000 个矩阵，不能据此断言有两套物理上不等价的解。
3. 在[良剩余特征](GOOD_PRIME_PROPAGATION.md)下，一个三维超平面整便推出整个 Weyl 表为单位。若矩阵条目本身定义于剩余域恰为三元域的离散赋值域，则[允许任意分母仍无解](F3_OBSTRUCTION.md)。这两个前提都不同于仅知道 \(F\) 有一次剩余素位。
4. 三进局部论证依次使用[四次回返](FREE_ORBIT_FROBENIUS.md)、[二十次回返](ORDER20.md)、[精确提升阶](FROBENIUS_EXACT.md)、[野惯性](WILD_INERTIA.md)、[对合与十三阶惯性](TAME_INVOLUTION.md)、[五阶惯性](RAMIFICATION3.md)。所证非分歧是 \(K_w/F_v\) 的相对性质，不保证 \(F_v/\mathbb Q_3\) 非分歧，也不保证 \(M\) 整。
5. [完整旗的无序子轨道](FLAG_FIELD.md)有 12,500,000 个矩阵，其定义域在 3 上无一次剩余素位。[旗分解表](FLAG_SPLITTING.md)按 Galois 轨道解释各局部次数，不能默认全部 936 面旗都来自同一个数域。

## 归档与复算

交付物是中文论证、精确算术代码、原始证书与回执，未交付 Lean 内核证明。六道门禁的人工终审仍须由作者完成。独立审计状态以工作区的 VERDICTS 为准，详见交接目录内的 PROGRESS.md。归档中上级目录的三个出处链接只作出处索引，内部已审输入在 base/，不需要外部下载。

在获授权的隔离 Linux 复核机上，以 Python 3.10 或更高版本运行。不要启用优化模式。先在未改动的解包目录中核对清单，再作计算。当前冲刺机需从本槽根目录用 guard.sh 串行调度并遵守截止时间，不能把原机路径和截止时间移作他机要求。

~~~sh
sha256sum -c SHA256SUMS.relay
python3 -B archive_check.py
bash replay_core.sh
python3 -B projective_rounding.py --tamper
python3 -B flag_cycles.py --tamper
python3 -B norm_shell.py --tamper
~~~

- 归档检查只读全树清单、49 项核心哈希、JSON 语法与整数数值、Python 语法及固定导入、本地稿件链接。文件完整性核对与数学复算分别记录。也可在解包前执行 python3 -B archive_check.py --archive QUQUINT04_RELAY_20261227.tar.gz。
- replay_core.sh 从头执行十个核心标准库检查并逐字节比较回执。base/purity13.py 是留作追溯的原始 Arb 版本，需额外 python-flint。当前核心复算使用 interval13.py，无此依赖。
- 按需沿各章末尾的命令重建长枚举。inertia_normalizer_v2.py 统一覆盖四种模式。初版 inertia_normalizer.py 只用于追溯 direct、transpose 两个已核的分支，勿用于 plain、twist。
- 五份可选 x86-64 汇编源支撑长枚举。构建说明见[反射五循环](CYCLE_REFLECTION.md)、[负剪切](SHEAR_NEGATIVE.md)、[仿射含零](AFFINE_MISSING_ORDINARY.md)与[仿射满支撑](AFFINE_FULL.md)。可执行文件和动态库均不入包。fast_trial 两个回执用于核对汇编表，完整枚举另有回执。affine_replay.py 抽查完整切片并直接重验末轮 610 个候选，不能代替全部输入的遍历。
- 原始审查日志、账号环境、试验性搜索、未定稿和其他槽位代码均不在本次归档范围。base/ 内仅保存接力任务指定的已审材料。
