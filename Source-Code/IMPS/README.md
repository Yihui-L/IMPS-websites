# IMPS — Integrated Modeling Program for Stellarators

IMPS（仿星器集成建模程序）面向仿星器稳态运行方案设计。每个模块使用自己的输入和输出文件，人工或 Agent 在模块间完成交接。独立运行不需要统一的顶层输入文件。

## 使用手册

[IMPS框架流程图](https://yihui-l.github.io/IMPS-websites/Source-Code/workflow.html) · [程序下载与编译](https://yihui-l.github.io/IMPS-websites/Source-Code/install.html) · [模块间数据交接](https://yihui-l.github.io/IMPS-websites/Source-Code/ipo.html) · [离线运行与维护协议](AGENTS.md)

## 功能介绍

| 计算路径 | 给定条件 | 计算与交付 |
| --- | --- | --- |
| [正向平衡-输运迭代](https://yihui-l.github.io/IMPS-websites/Source-Code/coupling.html) | 初始剖面、边界条件、供料和加热模型 | 求平衡 → T3D 演化剖面 → 重建热压强 → 重算平衡。在新几何上复算输运，直到平衡与剖面自洽。 |
| [逆向平衡-输运求源](https://yihui-l.github.io/IMPS-websites/Source-Code/inverse.html) | 目标密度、温度、通量模型及已知源 | 由目标压强求匹配平衡，冻结剖面，用 T3D 计算维持稳态所需的外源及调整量，不推进时间。 |
| [外嵌优化](https://yihui-l.github.io/IMPS-websites/Source-Code/optimization.html) | 设计变量、目标函数和物理或工程约束 | DESC 或 SIMSOPT 评估候选、更新边界或线圈，再按选定路径复算平衡与输运。 |

优化和输运可以异步推进。最终须在同一设计上复核平衡、剖面或源需求，以及指定的稳定性、磁岛、自举电流和工程约束。IMPS 不内置优化器。

## 程序模块

- [VMEC](modules/VMEC/) / [DESC](modules/DESC/)：同一层级的三维平衡程序，均可求固定或自由边界平衡。向 T3D 传递 WOUT 或选定的 DESC HDF5 平衡。
- [T3D](modules/T3D-lyh/)：采用改进版 T3D-lyh。正向输出剖面、通量和源项；逆向输出所需粒子源或能量源。
- [SFINCS](modules/SFINCS/)：按磁面求新经典输运与电流。T3D 内置 SFINCS 接口需要未缩放的 VMEC 格式 WOUT，不能直接使用 DESC 原生 HDF5。
- [IMPS-IO](modules/IMPS-IO/README.md)：准备几何输入、将正向稳态热压强写回 VMEC、导出已收敛候选。压强返回 DESC 或将逆向需求交给优化器时需另外组织输入。

[模块版本与许可](modules/README.md) · [验证记录](tests/VALIDATION.md)

## 独立逆向示例

[T3D 原生 W7-X 输入](modules/T3D-lyh/tests/regression/inverse-w7x-relu.in) 引用[随附平衡](modules/T3D-lyh/tests/data/wout_w7x.nc)，仅反求氢离子能量源。在安装依赖后，从本目录执行：

```sh
(
  set -eu
  cd modules/T3D-lyh
  mkdir -p ../../runs
  inv_dir=$(mktemp -d ../../runs/inverse-XXXXXXXX)
  cp tests/regression/inverse-w7x-relu.in "$inv_dir/w7x.in"
  python3 -m t3d "$inv_dir/w7x.in"
)
```

从新建目录的 `w7x.inverse.nc` 或 `w7x.inverse.csv` 读取所需外源 `required_external` 和扣除已有外源后的调整量 `additional`。此例演示给定几何上的收支反演，不证明目标剖面与该几何自洽，也不证明工程可达性。

## 可选：自动运行 VMEC–T3D 正向示例

以下示例从本目录运行，使用已有驱动和配置。Linux 下使用 Python ≥ 3.11（建议 3.12 的独立环境），按 [构建说明](modules/VMEC/IMPS-BUILD.md) 准备兼容的 `xvmec2000` 并加入 PATH。先跑固定边界，示例中的 W7-X 自由边界真空场需另外提供。

```sh
python3 -m pip install -r requirements.txt
python3 -m unittest discover -s tests
./run-imps examples/w7x_fixed.toml --out runs/fixed
python3 tools/verify_run.py runs/fixed
python3 modules/IMPS-IO/convert.py handoff --run runs/fixed --out stage/export
```

不指定 `--out` 时自动创建 `runs/<UTC时间戳>/`。默认使用 python3 及随附的 T3D，可用 `IMPS_PYTHON`、`IMPS_EXTRA_PACKAGES` 或 TOML 中的 `transport.python`、`transport.dependency_path` 调整。含斜杠的程序路径及模板、源码路径相对于原始 TOML；不含斜杠的程序名从 PATH 解析。独立命令见 [IMPS-IO](modules/IMPS-IO/README.md)。

### 正向驱动的输入与输出

- **输入**：顶层 TOML 负责后端、资源、反馈与容差；相对于 TOML 路径引用原生 VMEC 和 T3D 输入。模板里的物理设置是各自模块的输入；驱动负责几何路径和下一轮剖面初猜。VMEC 必须有完整的 `input.*`（自由边界另需配套 MGRID 与 EXTCUR），不能只给 `wout.nc`。
- **过程**：先运行模板得到平衡。每轮在唯一的 `G[k]` 上求稳态输运。总热压强 `p[Pa]=1.602176634e-16 Σ n_s[m^-3] T_s[keV]` 包含所有组分（包括被固定的电子）。从 T3D 节点坐标 `rho=sqrt(s)` 映射至全域 `s`。第一版用平坦轴区及全域形状保持插值连接给定 LCFS 压强；外区非输运预测。可选欠松弛后送 VMEC，只替换热压强，保留模板的边界和电流或旋转变换约束。
- **停止**：必须达到输运稳态，并同时满足未松弛压强缺陷、各组分剖面差和新旧几何差。对各比较数组取最大绝对差除以两边的最大绝对幅度（带量纲下限），再在各物种/几何量间取最大。未松弛热压强与实际送入 VMEC 的压强控制量比较，不把粗网格 wout 重构压强当作精确输入。最终剖面在最终引用的平衡上实算；达到迭代上限或未达稳态时返回失败，不发布收敛结果。`k` 不是物理时间；映射的剖面是初猜，不续接上轮 BDF 时间历史。
- **输出**：`inputs.json` 和实际原生输入记录来源；`convergence.csv` 每行一轮；`iter_*/state.nc` 保存几何文件及哈希、物种列表、T3D 原始 rho 节点、SI 密度、keV 温度、全域 s 及输入/目标压强；`transport_metrics.json` 为验收诊断。原生 `wout*.nc`、输运结果和日志按阶段原样保留。最终 `result.json` 指明经过复核的几何和剖面文件。失败时看最后一轮原生日志和 JSON；运行不覆盖已有结果。当前尚无跨作业自动恢复。
- **对照模式**：`--fixed-geometry` 只跑初始平衡上的一次输运，不反馈压力；结果标为 `fixed_geometry_only`，不是集成自洽解。

### 正向驱动的适配器

`imps/workflow.py` 管理调用顺序和收敛；`imps/coupling.py` 负责物理量转换；`imps/records.py` 负责通用输出；`imps/t3d.py` 为输运适配器，`imps/vmec.py` 和 `imps/vmec_free.py` 分别对接固定边界和自由边界 VMEC。新增后端只需实现同样的状态接口并登记于 `modules()`。平衡适配器提供 initial_equilibrium / run_equilibrium / read_geometry；输运提供 run_transport，接收平衡工件与初猜并返回 rho、物种、n、T 和稳态诊断。目前登记的后端为 `t3d`、`vmec_fixed` 和 `vmec_free`。

### 示例的物理边界

W7-X 固定边界验证模板与 T3D 官方回归用的已发布 wout 不等价。固定密度、只演化离子温度、电子温度作为给定热库的例子并非电子与离子两条能量方程同时闭合。几何变化后通量与体积积分重新计算；首版没有求解真实瞬态中的压缩功或移动网格守恒问题。

## 参考

- [T3D 官方 W7-X ReLU 教程](https://t3d.readthedocs.io/en/latest/QuickReLU.html)
- [VMEC 的输入与输出区别](https://simsopt.readthedocs.io/v1.8.1/simsopt_user.mhd.html)

## 已验收的范围

本版接受具仿星器对称性的固定边界或给定线圈的自由边界（LASYM=F）、标准环向磁通、通常的零 gamma 压强定义；拒绝未支持的几何。验证的 T3D 适配器支持固定密度、确定性 ReLU、内置碰撞/加热、单温或双温演化；不支持外部闭合后端和密度演化。替换后端不要求改物理驱动，但新后端必须通过状态和守恒接口。

示例原生设置：W7-X 标准构型派生输入，零总环向电流，MPOL=NTOR=6、末级 NS=25，初始压强为 40000(1−s) Pa。在此基础上用 IMPS 反馈热压强，而非重现原 W7-X 回归几何。示例中的 W7-X 固定边界和输运输入出处分别见 SIMSOPT、T3D 原始注释及 examples/ 中的许可证。

[只读独立验收脚本](tools/verify_run.py) 会从文件内容重建每轮平衡传递链，核查剖面与半网格压强，比对首末边界系数。请在原运行位置使用普通 Python 模式（不加 -O）。官方短时算例的原生/适配器一致性检查为 `python3 tests/t3d_parity.py`，不是稳态验收。

## W7-X EIM 自由边界算例

`examples/w7x_eim_free.toml` 与固定边界演示共用同一个 T3D 原生模板、65 点全域热压强映射、同一组收敛容差。输入中 `vmec_free` 指定自由边界 VMEC；每次原生求解都使用 LFREEB=T。初始边界谱只是形状初猜。固定的是七组外线圈电流、磁通 PHIEDGE 和零净等离子体电流，不是 LCFS 的几何形状。自由边界平衡和输运之间仍为稳态交替迭代，不能把 k 当作物理时间。

- **线圈**：仓库只提供 TOML。请自行在 `examples/w7x_eim_free/` 配置 `input.w7x_eim` 和 `mgrid_w7x_bmw.nc`，算例 TOML 锁定 MGRID 的 SHA-256。组电流、NFP、NZETA、MGRID 归一化及其权重必须相容。示例七组 EXTCUR = (13470,13470,13470,13470,13470,0,0) A，不要再次乘匝数；总边界环向磁通约 −2.205 Wb。
- **接口**：每轮保留原生输入、输出及真空场记录；自由边界后端同时检查 WOUT 的自由边界标志、线圈分组、真空表面场及求解力残差。平衡后 T3D 读取新的 WOUT 并重新计算面、壳体积和源/通量。几何变化后传入上一轮温度作为稳态初猜，不跨轮接续物理时间。
- **附加停止条件**：对每一对相邻 WOUT，在一场周期内采样外层曲面，取相同 VMEC 角标签的最大 R–Z 位移，除以上轮参考小半径。此量也须小于 `geometry_rtol`（默认 3e-4）；它包含切向重标记，并非等离子体法向运动。交付结果中的独立截面曲线距离另见审计。
- **复现**：备齐输入后执行 `./run-imps examples/w7x_eim_free.toml --out runs/free`，再用 `python3 tools/verify_free_run.py runs/free` 独立核查。
- **限制**：本例为演示分辨率 MPOL=NTOR=6、末级 NS=25，并非实验重建或空间分辨率收敛研究。固定边界参考与这一 EIM 例子的外部约束并不完全相同，不应把两者的全部差异单独归因于边界条件。

原生输入参数语义：[STELLOPT VMEC input namelist](https://princetonuniversity.github.io/STELLOPT/Tutorial%20VMEC%20Input%20Namelist.html)。
