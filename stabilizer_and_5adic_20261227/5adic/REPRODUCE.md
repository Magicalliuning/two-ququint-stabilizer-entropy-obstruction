# 复验证据与复现方法

所有时间均为 2026-12-27 东八区。本次所有计算都在 <worker-node> 的授权槽内完成。Mac 文件夹只用作编辑、交付与传输。先读 [结果](RESULT.md) 中的量词和限制，下面的程序记录仅覆盖各篇标明的机器检查部分。

## 终验记录

| 复验项 | 结束时间 | 输入清单 | 记录 |
|---|---|---|---|
| 完整主包，quick=0 | 07:35:39 | [95 项](replay_all_0723.sha256) | [07:23 联合日志](replay_all_0723.log) 的前段 |
| 单分解秩证书 | 07:36:06 | [13 项](replay_rank_0723.sha256) | 同一联合日志后段，另有 [独立日志](replay_rank_0723.log) |
| 行间乘积和双步长的五个短检查 | 07:40:09 | [7 项](replay_lags_full_0740.sha256) | [完整补充日志](replay_lags_full_0740.log) |
| 同中心双步长共面及最后的两列方向 | 07:46:17 | [3 项](centered_full_0746.sha256) | [同中心复验](centered_full_0746.log) |

主包和单分解清单有重叠。联合复验退出码 0，结尾是 `BOTH REPLAY PARTS PASSED`。单分解的独立回放和联合回放清单相同。行间乘积的补充复验结尾是 `LAGS_FULL REPLAY ALL PASS`。此后独立补入的 [行对齐论证](CENTERED.md) 对应 `CENTERED FULL PASS`。程序中的反测故意输入错误目标、系数、相位、子式或样例等，`REJECT` 表示验算器按预期识别了错误。各脚本测试的具体改变见其代码。早于终验的回放和清单是历史记录，个别源码随后有过更新，不能用旧清单代替本表。

主包采用 Python 3.14.4、python-flint 0.9.0、NumPy 2.5.5、SciPy 1.18.1、SymPy 1.14.0 和 GCC 15.2.0，版本与 CPU 亲和性见联合日志开头。主包中使用 `-march=native` 和浮点优化器，逐字节重复低维数值表的结论限于本次机器和环境。整数、Fraction 及球算术核验不以优化器成功为前提。

## 隔离回放

仅适用于 <worker-node> 上的授权槽 `/home/jizuo/build/math-sprint-20261227/ququint04_5adic`，使用槽内现存 `.env`。以下命令供以后在有计算授权且允许启动长任务的时段复验。本次冲刺已完成表中四项，07:30 之后没有重启长任务。所有操作都应留在该槽的独立子目录，旧参考目录无需参与。

[输入准备脚本](prepare_inputs.sh) 只按上述四份清单在槽内创建全新的两个输入目录，并复核每一项哈希。这样主包收集 `check*.py` 时不会把后来增加的独立脚本计入原始清单。它还拷贝 [联合入口](verify_all.sh)，该入口仅负责串行调用两个已列入清单的脚本。所有命令都以交付副本所在目录为起点，第一次设置 src 后不需要切换目录。

```bash
set -euo pipefail
src=$(pwd -P)
export QUQUINT_CORE=8
report=$(bash "$src/guard.sh" taskset -c "$QUQUINT_CORE" bash "$src/prepare_inputs.sh")
printf '%s\n' "$report"
run=$(printf '%s\n' "$report" | awk '/^STAGED /{print $2}')
test -n "$run"
bash "$src/guard.sh" taskset -c "$QUQUINT_CORE" bash "$run/lags/verify_lags_full.sh"
bash "$src/guard.sh" taskset -c "$QUQUINT_CORE" .env/bin/python "$run/lags/centered_tail.py" --tamper
bash "$src/guard.sh" taskset -c "$QUQUINT_CORE" bash "$run/joint/verify_all.sh"
```

[资源保护](guard.sh) 先检查 MemAvailable 至少 12 GiB，设线程环境变量为 1、nice 为 19，限定 CPU 7–9。上述命令进一步取单核。复验脚本在每个子任务前重新检查内存，自动创建全新目录并复核输入未变。若只复核单分解秩证书，可在准备输入后单独调用 [verify_rank.sh](verify_rank.sh)。主包的 `--quick` 会缩小部分穷举、跳过数值重跑和若干早期证书，不能代替本次完整回放。

## 核验范围

- 对称性证明、轨道计数推导、五进变换及赋值截断、一般射影和插值论证需按各篇数学证明阅读。未作 Lean 形式化。
- 分裂素数子式只在相应特征零秩上界已论证时才用于升维排除。对五进一般分歧的秩十五分支、无对称性平坦态，以及无条件的全空间猜想均未给出证明。
- 四初值低维表在完整主包重跑。19 个高维扇区的搜索没有在终验中重跑，所保存的近阈值向量与精确轨道的距离在终验中重核。早期失败的数值尝试只作探索记录。第 60 轮旧区间程序未重跑。
- [进度记录](PROGRESS.md) 记载中途修正与时间。交付根目录的 `DELIVERY.sha256` 锁定本槽生成的各项成果，排除其自身、原有控制文件和另行打包的归档。
