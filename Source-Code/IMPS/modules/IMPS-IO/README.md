# IMPS-IO

从 IMPS 目录执行。每条命令只生成新文件或目录，既不启动求解器，也不在原地改写输入。以下例子复用 `runs/fixed`；常规运行见 [IMPS](../../README.md)。

## 1. 平衡 → T3D

```sh
python3 modules/IMPS-IO/convert.py geometry --equilibrium runs/fixed/equilibrium_initial/wout_imps.nc --template examples/t3d_fixed.in --out stage/next.in
PYTHONPATH=modules/T3D-lyh python3 -m t3d stage/next.in
```

也可使用 `--equilibrium modules/DESC/desc/examples/W7-X_output.h5 --desc-index -1`。平衡族默认使用模板索引或最后一项。DESC 需安装相容的 desc-opt，转换只检查 HDF5 类型和索引，实际几何由 T3D 求值。VMEC 输入须满足 IMPS 的 WOUT 检查。使用 `torflux`，保持其余物理表；导出的几何绝对路径指向原文件。若模板另含相对路径请核对运行目录。此命令不把 DESC 转成 VMEC。

## 2. T3D → VMEC

```sh
python3 modules/IMPS-IO/convert.py pressure --transport stage/next.nc --equilibrium runs/fixed/equilibrium_initial/wout_imps.nc --case examples/w7x_fixed.toml --out stage/input.next
```

输入必须是上述同一几何与已达到稳态的原生 T3D 输出，使用原始 case 的模板与边界策略，限自动耦合支持的模型。所有热组分相加，返回未松弛的目标热压强，不改电流或边界。若使用欠松弛，交给自动循环处理。自由边界运行要按模板准备 MGRID_FILE。本步骤不是逆向求源。

## 3. 内层收敛结果 → 外部优化器

```sh
python3 modules/IMPS-IO/convert.py handoff --run runs/fixed --out stage/export
```

读取原运行目录内的 `result.json`、压强策略与实际末轮几何和剖面，拒绝固定几何对照、失败运行和被改动的状态。交给外部设计脚本前先按 `manifest.json` 的文件摘要验收；缺清单视为未完成。

- `input.imps`、`wout.nc`：末次平衡原生输入输出。自由边界另备 `coils.nc`，按清单核对 SHA-256。
- `state.nc`：同步的组分密度、温度和全域热压强。文件内原几何路径仅作来源记录；跨机器用清单中的相对文件和摘要。
- `pressure.csv`：s、ρ、实际 VMEC 输入压强和目标压强，单位 Pa。两条曲线不必逐点相等。
- `manifest.json`：状态与来源；`optimization_status=not_evaluated` 表示尚未评估外部目标，不能宣称联合最优。外部脚本按原生 API 自行读取数据，不直接把该 JSON 传给求解器。
