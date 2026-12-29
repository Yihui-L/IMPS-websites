const impsIndex = [
  [
    "../index.html",
    "IMPS",
    "",
    "IMPS（Integrated modeling program for stellarators）面向仿星器稳态运行方案设计。对于一组给定的边界或线圈条件，IMPS 在三维平衡上求解径向输运，再将总热压强反馈给平衡求解器。设计者可以把这组自洽结果交给外部优化程序，选择下一组设计参数。"
  ],
  [
    "../index.html#manual",
    "IMPS",
    "使用手册",
    "IMPS框架流程图 从设计候选出发，按文件交接顺序运行各模块。适用于人工执行和 Agent 接管。 运行与输入参考 准备程序、原生输入和 TOML 配置，运行固定边界示例并检查结果。 平衡–输运迭代 核算各组分热压强，处理未演化的边缘区域，判断几何与剖面是否同时收敛。 外部优化与联合复核 由 DESC 或 SIMSOPT 脚本提出设计更新，核对最终候选的物理约束和收敛证据。"
  ],
  [
    "../index.html#modules",
    "IMPS",
    "独立程序模块",
    "从 模块输入输出表 选择起点。当前驱动自动串联的是 VMEC 、 T3D-lyh 和热压强转换。 DESC 与 SFINCS 可独立运行， IMPS-IO 提供已实现的文件转换。优化策略由外部脚本控制。"
  ],
  [
    "index.html",
    "使用手册",
    "",
    "IMPS 的调用单元是一个具有原生输入和明确输出的程序。使用者可以独立执行单个程序，也可以让驱动重复调用已适配的模块。先看 IMPS框架流程图 ，再按已有文件选择入口。"
  ],
  [
    "index.html#modules",
    "使用手册",
    "模块输入输出表",
    "模块 输入 过程与输出 调用方式 VMEC input.* ；自由边界另需 MGRID 和线圈电流 求解三维平衡，生成 wout_*.nc 独立或驱动调用 T3D-lyh 原生 .in 、平衡文件、初始剖面 计算各组分径向剖面、源和通量，输出诊断 独立或受限配置下驱动调用 DESC 平衡输入或已有 DESC 状态 求解或优化平衡，保存原生 HDF5 状态 原生程序或 Python 脚本 SFINCS input.namelist 、磁面几何和局域组分参数 求解漂移动力学方程，输出 sfincsOutput.h5 等诊断 独立；不在默认迭代内 IMPS-IO 平衡与输运模板，或 IMPS 运行目录 准备输运输入或导出设计评估所需状态 独立转换命令"
  ],
  [
    "index.html#entry",
    "使用手册",
    "按已有文件选择入口",
    "只有 VMEC 平衡输出： 用 geometry 生成 T3D-lyh 输入。没有原生平衡模板时只能在给定几何上求输运，不能按原约束重算 VMEC。 有完整的平衡和输运模板： 按 运行与输入参考 准备环境，先验证单轮输运，再启动稳态反馈。 有一轮或多轮的迭代结果： 读 result.json 与 convergence.csv ，确认可用状态，再按 外部优化与联合复核 交接。"
  ],
  [
    "index.html#scope",
    "使用手册",
    "源码与运行边界",
    "公开源码位于 Source-Code/IMPS 。其中 modules/ 保存程序源码， imps/ 管理自动调用、热压强计算与结果记录。模块目录存在不等于已有自动调用接口，也不表示已经安装可执行程序。各程序的许可及引用以相应源码随附说明为准。"
  ],
  [
    "workflow.html",
    "IMPS框架流程图",
    "",
    "以一个设计候选为起点。输运迭代在给定设计下寻找平衡与剖面的自洽解；优化迭代由外部脚本改变设计。两者可以分别推进，通过平衡和剖面文件交换状态。点击图中的程序名可查看输入与输出。 径向输运 T3D-lyh 密度、温度和功率平衡 独立诊断： SFINCS 平衡传给输运： 磁面几何 输运返回平衡： 热压强剖面 三维平衡 VMEC 固定边界或自由边界 独立求解： DESC 平衡传给优化： 平衡与剖面 优化返回平衡： 新设计参数 外部优化 DESC / SIMSOPT 用户的 Python 设计脚本 目标函数与约束 同一候选联合复核 平衡残差 · 输运稳态 · 剖面反馈 · 设计约束 实线框：现有 VMEC–T3D-lyh 驱动。虚线框：外部设计脚本。文件交接见 IMPS-IO 。"
  ],
  [
    "workflow.html#handoff",
    "IMPS框架流程图",
    "人工或 Agent 操作顺序",
    "按研究者指定的任务执行以下步骤；单模块任务完成即停，不默认提交优化作业。离线操作见源码中的 AGENTS.md 。 锁定候选。 为一组设计变量分配唯一编号。记录边界或线圈输入、原生剖面、模块版本和验收阈值。每个候选使用新的运行目录，不覆盖已有结果。 求初始平衡。 用 VMEC 读取 input.* ，自由边界补齐 MGRID 与线圈电流。检查平衡状态后，才把本次的 wout_*.nc 传给输运模块。若已有可信的平衡文件，可直接做单次输运。 在该几何上求稳态输运。 手工运行时用 geometry 指定平衡；自动运行时由驱动写入 transport.in 。检查 功率与剖面变化率 ，保留 transport.nc 。失败时先查原生日志，不把未验收结果当作稳态。 重建压强并更新平衡。 将所有组分的密度和温度转换为全域热压强，仅更新 VMEC 的压强输入。手工运行时可用 pressure 生成未松弛的目标。重算后回到第 3 步，在新几何上复核。 一次驱动调用 负责第 2–4 步。 交给外部优化器。 按 handoff 导出收敛状态；使用者或 Agent 运行已指定的 DESC 或 SIMSOPT 脚本计算目标与约束。若设计发生变化，建立新候选，更新配置中的 equilibrium.template 及相关路径，返回第 2 步。 决定是否交付。 将最终设计固定，复核其平衡、输运、压强反馈和全部设计指标。只有 同一候选的全部检查 通过才能报告稳态设计。否则按失败项重新计算或调整设计。"
  ],
  [
    "workflow.html#independent",
    "IMPS框架流程图",
    "独立模块如何接入",
    "DESC 平衡： 可单独求解，或在外部设计脚本中使用。与 T3D-lyh 串联前，要选择两端都支持的几何格式并核对坐标；当前 IMPS 驱动不能直接切换到 DESC。 SFINCS 新经典诊断： 从同一候选的几何和剖面选取磁面，给出局域梯度和径向电场方案。若结果要参与输运或电流反馈，还需要明确归一化和闭合方式。默认示例不执行此分支。 这里的“异步”指设计更新和输运更新的频率可以不同。IMPS 不会监听外部程序、调度并行优化作业，也不会自动在每个输运时间步更新磁面。"
  ],
  [
    "ipo.html",
    "运行与输入参考",
    "",
    "本页按输入、计算、输出（IPO）说明如何运行已接通的 VMEC–T3D-lyh 稳态反馈。以下命令在源码目录 IMPS/ 中执行。网站仓库对应 Source-Code/IMPS/ 。"
  ],
  [
    "ipo.html#environment",
    "运行与输入参考",
    "准备运行环境",
    "驱动： 使用 Python 3.11 或更高的兼容版本和独立环境，按 requirements.txt 安装驱动与 ReLU 算例依赖。确认实际环境中可导入 adios2 。启动器默认调用 python3 ，可用 IMPS_PYTHON 指定解释器。 VMEC： 将兼容的 xvmec2000 放入 PATH ，或指定可执行文件路径。若需自行编译，请按 IMPS-BUILD.md 提供三份有权使用的 LIBSTELL 例程，并设置 IMPS_LIBSTELL_SRC 。源码副本未分发这三份文件。 独立计算： 使用 DESC、SFINCS 或外部优化时，按对应模块的环境要求另行准备。默认 ReLU 示例不调用这些程序。 python3 -m pip install -r requirements.txt python3 -m unittest discover -s tests"
  ],
  [
    "ipo.html#inputs",
    "运行与输入参考",
    "输入：一份 TOML，两个原生模板",
    "examples/w7x_fixed.toml 负责流程控制。 input.w7x_imps 定义平衡， t3d_fixed.in 定义物种、源项、通量和时间推进。此示例借用 W7-X ReLU 的物理设置，平衡与停止条件不等同于官方原算例。 表 参数与示例值 物理或计算含义 workflow max_iterations=12 最多更新平衡 12 次；不计初始求解。最后一次更新后仍需复算输运。 workflow pressure_relaxation=1.0 压强松弛因子，范围 (0, 1]。取 1 使用完整反馈。 workflow pressure_rtol 、 profile_rtol 、 geometry_rtol 均为 3e-4 未松弛压强、相邻轮剖面和几何变化的相对容差。自由边界还检查 LCFS 位移。 equilibrium backend 、 template 、 executable 选择 vmec_fixed 或 vmec_free ，提供原生模板与可执行程序。自由边界可附 mgrid_sha256 。 equilibrium threads=1 、 timeout_s=300 单次 VMEC 调用的线程数与超时秒数。 transport backend=\"t3d\" 、 template 、 source_tree 原生输运输入和代码树。默认沿用驱动的解释器，可用 python 和 dependency_path 指定解释器与附加依赖目录。 transport balance_rtol=1e-5 、 balance_atol_W=0.01 各演化组分逐壳层和全域的相对及绝对功率容差。 transport rate_atol_per_s=1e-3 、 timeout_s=300 相对热能变化率上限（s −1 ）与单次输运调用超时（s）。 pressure grid_points=65 、 edge_pressure_pa=0.0 全域控制点数（整数 9–100）与 LCFS 压强（Pa）。 pressure axis=\"flat_to_first_node\" 、 outer=\"pchip_to_edge\" 轴心常压补齐，边缘通过保形插值连接给定端点。见 压强映射 。 模板、源码目录及附加依赖的相对路径从顶层 TOML 所在目录解析。可执行文件名不含斜杠时搜索 PATH ，相对文件路径则按 TOML 所在目录解析。 --out 相对于启动位置，必须指向尚不存在的目录。"
  ],
  [
    "ipo.html#run",
    "运行与输入参考",
    "计算：对照运行与反馈运行",
    "先检查入口。按需要运行固定几何对照或完整反馈，二者互不依赖。 ./run-imps --help ./run-imps examples/w7x_fixed.toml --fixed-geometry --out runs/frozen ./run-imps examples/w7x_fixed.toml --out runs/fixed python3 tools/verify_run.py runs/fixed --fixed-geometry 仅在初始平衡上运行一次输运。固定边界与固定几何不同：指定 LCFS 形状不妨碍热压强改变内部磁面。 自由边界仅提供顶层 TOML，须自行在 examples/w7x_eim_free/ 准备 input.w7x_eim 与匹配的 mgrid_w7x_bmw.nc 。核对 线圈条件 、路径与文件校验值后再执行。自由边界不能套用固定边界的谱系数不变检查。 ./run-imps examples/w7x_eim_free.toml --out runs/free python3 tools/verify_free_run.py runs/free 在原始运行位置执行验收，勿用 python -O 禁用检查。实际运行结果依赖外部可执行程序、输入与容差。"
  ],
  [
    "ipo.html#outputs",
    "运行与输入参考",
    "输出：先看状态，再取数据",
    "运行目录： case.toml 、 inputs.json 和 software.json 记录配置及来源。 convergence.csv 每行对应一轮输运及反馈检查。 原生文件： equilibrium_initial/ 保存初始求解； iter_*/transport/ 保存输入、日志及 transport.nc 。若该轮需要重算平衡，输出在该轮的 equilibrium_update/ 。 交换状态： iter_*/state.nc 记录几何标识、组分剖面和两种压强， transport_metrics.json 记录功率验收。几何文件可能来自上一轮的更新目录。 结论： result.json 的 converged 表示内层已通过； fixed_geometry_only 仅为对照； failed 或无完整结果时检查原生日志。下一步见 候选导出 。"
  ],
  [
    "coupling.html",
    "平衡–输运迭代",
    "",
    "每一轮先固定三维几何，求一维稳态输运，再由输运剖面更新三维平衡。迭代编号 k 记录稳态反馈次数，不是物理时间。新一轮可沿用上一轮演化温度作为初猜，不继承时间积分历史。"
  ],
  [
    "coupling.html#pressure",
    "平衡–输运迭代",
    "从组分剖面重建热压强",
    "令 s 为归一化环向磁通， ρ = √ s 。在 T3D 节点上，按各向同性热压强计算所有组分的贡献： p th ( ρ ) = 1.602176634 × 10 − 16 ∑ a n a ( ρ ) T a ( ρ ) 密度 n a 的单位为 m −3 ，温度 T a 以能量计，单位为 keV，结果为 Pa。固定不演化的电子同样贡献压强。这里没有自动添加快粒子压强，也没有从压强推断自举电流。 从输运节点到整个磁通区间 将节点映射到 s = ρ ²。如果最内节点不在轴上，则从轴到最内节点补成常压区。 若输运域未到达 LCFS，将 edge_pressure_pa 作为 s = 1 的端点。在 s 空间做保形分段三次插值（PCHIP），采样到全域控制网格。若输运域已覆盖 LCFS，则两端的边界压强约定必须一致。 在固定边界示例中， ρ = 0.7 对应 s = 0.49。外侧区间随最外输运节点及其邻点变化，不是保持原平衡压强不动，也不是输运方程在外区的预测。"
  ],
  [
    "coupling.html#relax",
    "平衡–输运迭代",
    "反馈与欠松弛",
    "设本轮平衡输入为 p k ，由剖面重建的目标为 p * k 。若需更新，按下式生成下一轮控制点，交给 VMEC 重算： p k + 1 = ( 1 − λ ) p k + λ p k ∗ , 0 < λ ≤ 1 λ 对应 pressure_relaxation 。只松弛压强输入，不对两份平衡几何做线性混合。即使 λ 很小，收敛检查仍使用未松弛的目标与当前输入之差。"
  ],
  [
    "coupling.html#stop",
    "平衡–输运迭代",
    "什么时候算自洽",
    "对同一网格上的两组量，取最大绝对差，除以两组量的最大绝对值和量纲下限三者中的最大值。每项均须通过，不能用一项改善抵消另一项失败。 输运： 每个演化组分均通过 逐壳层和全域功率检验 。 压强： pressure_defect 比较未松弛目标与当前平衡压强控制值。初始轮从 presf 重采样，更新后使用实际传入 VMEC 的控制点。 剖面： profile_change 取各组分密度和温度相邻轮相对变化的最大值。 几何： incoming_geometry_change 检查体积、旋转变换和磁面傅里叶系数。自由边界还检查 lcfs_label_shift_over_a ，即相同 VMEC 角标签的 LCFS 最大位移相对于上一轮小半径的比值。该位移包含切向重标记，不等于法向运动。 若更新了两次平衡，就需要在三个几何状态上各求一次输运。最后一次用于确认新平衡和对应剖面相容。这个结论只涉及既定模型和容差下的稳态，不保证解唯一，也不等同于包含磁面运动和压缩功的瞬态耦合。"
  ],
  [
    "optimization.html",
    "外部优化与联合复核",
    "",
    "优化由使用者编写或指定的 DESC 或 SIMSOPT Python 脚本控制。IMPS 提供平衡–输运计算及文件交接，不提供新的优化器、默认目标权重或自动化的设计迭代。"
  ],
  [
    "optimization.html#exchange",
    "外部优化与联合复核",
    "设计脚本的输入与返回值",
    "输入： 记录候选编号、设计变量与范围，读取 IMPS-IO 导出 的平衡和剖面。对照原始输入，确认它们来自同一设计。 处理： 用外部脚本构造目标和约束。设计变量可选固定边界傅里叶系数，也可选自由边界线圈参数，但不能把给定线圈下求出的边界同时当作独立可调量。 输出： 保存该候选的目标、约束值、求解状态和新设计参数。按更新后的设计生成下一份原生平衡输入。线圈几何改变时重新生成相应的真空场表；只有组电流改变时须核对原表的归一化及分组。"
  ],
  [
    "optimization.html#pace",
    "外部优化与联合复核",
    "优化与输运不必逐步同步",
    "一次优化试探可以沿用上一候选的压强作为初猜，先筛除不合适的构型。对保留的候选，使用其自身平衡重新演化剖面，再用新剖面更新目标和约束。使用旧压强得到的排序是初筛，不能作为最终物理结论。 建议在外部记录设计编号、平衡文件哈希、剖面来源、迭代序号和目标函数版本。若批量作业乱序返回，以候选编号和文件哈希匹配，不按目录修改时间挑选最新文件。"
  ],
  [
    "optimization.html#constraints",
    "外部优化与联合复核",
    "按设计任务选取物理约束",
    "自举电流： 明确采用的模型、径向坐标和电流定义，比较平衡所用电流与自举、外部驱动等分量构成的总电流。仅保留 VMEC 原有电流约束并不构成自洽自举电流闭合。 磁岛： 可先检查旋转变换与关注的有理面的关系。嵌套磁面平衡不能单独给出磁岛宽度；若任务要求限制岛宽，还应采用能分辨相应磁场拓扑的独立诊断。 稳定性： 写明检验的模态、判据、符号、采样范围与分辨率。MHD 平衡力残差小不表示稳定；单一稳定性指标通过也不代表全部模态稳定。"
  ],
  [
    "optimization.html#accept",
    "外部优化与联合复核",
    "同一候选联合验收",
    "锁定同一套最终设计参数和运行条件，停止改变设计，再进行一次完整复核。 在这套参数下取得 status = converged 的 平衡–输运结果 ，核对最终剖面对应的平衡文件哈希。 用该平衡和剖面重算全部约束及目标，按外部脚本规定的收敛条件验收。若其中某项改变了电流、边界或压力，再次更新平衡并复核输运。 保留求解日志、约束阈值与实际值。任何必需诊断缺失、求解失败或候选不匹配时，只标注已完成的环节，不报告设计已收敛。"
  ],
  [
    "vmec.html",
    "VMEC · 磁流体平衡",
    "",
    "VMEC 在嵌套磁面假设下求三维理想 MHD 平衡。对于标量压强，平衡要求电流密度与磁场的叉乘抵消压强梯度对应的力，即 J × B = ∇ p 。IMPS 反馈的是径向热压强，不是温度剖面本身。"
  ],
  [
    "vmec.html#input",
    "VMEC · 磁流体平衡",
    "输入：边界条件与径向约束",
    "准备含一个 &INDATA 组的原生 input.* 文件，终止符 / 单独成行。除了初始压强，还要给定总环向磁通、边界信息和电流或旋转变换约束。 固定边界： backend = \"vmec_fixed\" ，用 LFREEB=F 和边界傅里叶谱指定最外闭合磁面（LCFS）。 自由边界： backend = \"vmec_free\" ，用 LFREEB=T 、 MGRID_FILE 和 EXTCUR 指定真空场与线圈组权重。平衡求解给出 LCFS；原边界谱仅作初猜。 现有适配器要求仿星器对称、标准环向磁通以及 GAMMA=0 、 BLOAT=1 、 SPRES_PED=1 对应的压强约定。原生参数见 VMEC 输入手册 。"
  ],
  [
    "vmec.html#run",
    "VMEC · 磁流体平衡",
    "计算：一次平衡求解",
    "若已有可执行程序，在空白工作目录中放入名为 input.imps 的原生输入及其所需文件，然后运行： xvmec2000 input.imps 自动驱动以单进程启动 VMEC，按 threads 设置 OpenMP 线程数。进行反馈时，驱动在本轮输入副本中覆盖 PMASS_TYPE='line_segment' 、 PRES_SCALE=1.0 、 AM_AUX_S 和 AM_AUX_F 。横坐标为归一化环向磁通 s ，纵坐标为 Pa，平衡程序在控制点间线性插值。"
  ],
  [
    "vmec.html#output",
    "VMEC · 磁流体平衡",
    "输出：几何与验收",
    "核对退出状态及 wout_imps.nc 中的 ier_flag 、边界类型、有限的几何量和力残差。不要只凭文件存在判断收敛。 自由边界还要核对线圈组顺序、归一化、表面真空磁场与 external_field.json 。TOML 可用 mgrid_sha256 锁定文件。相对的 MGRID_FILE 按原生平衡模板所在目录解析。 将通过检查的平衡交给 IMPS-IO 或 T3D-lyh 。保留原生模板：现有 wout 不能代替下一轮所需的完整约束。 源码： modules/VMEC 。固定与自由边界适配逻辑分别在 imps/vmec.py 和 imps/vmec_free.py 。"
  ],
  [
    "desc.html",
    "DESC · 平衡与设计",
    "",
    "DESC 可用于独立求解三维 MHD 平衡，也可在外部 Python 设计脚本中组织目标、约束和优化。两种用法需要分别验收。当前 IMPS 的自动平衡–输运迭代使用 VMEC，不能将顶层 backend 改为 desc 来替换。"
  ],
  [
    "desc.html#equilibrium",
    "DESC · 平衡与设计",
    "独立平衡：原生输入到 HDF5",
    "输入： 按 DESC 手册 准备原生平衡输入，包括边界、磁通、压强、电流或旋转变换，以及径向和角向分辨率。 求解： 在装有对应版本的独立环境中运行原生程序。以下文件名仅作示意，使用前准备 case.desc 并选择空的输出目录。 desc --help desc case.desc --output equilibrium.h5 未指定 --output 时，命令行默认在输入路径后追加 _output.h5 。使用延拓序列时要确认选取的是已完成的目标阶段。检查力平衡残差、磁面嵌套性和分辨率敏感性，不能仅依据检查点文件选取结果。"
  ],
  [
    "desc.html#design",
    "DESC · 平衡与设计",
    "外部设计：目标与约束",
    "在外部脚本中载入平衡，指定可变参数、约束、目标和停止准则。若目标使用输运计算得到的压强，须在对应的归一化磁通坐标上重建剖面，并注明电子、离子及其他压强分量的处理。设计改变后，按照 交接流程 复核。"
  ],
  [
    "desc.html#compatibility",
    "DESC · 平衡与设计",
    "与其他模块衔接",
    "原生 .h5 平衡不是 VMEC wout 。可用 IMPS-IO 的 geometry 命令 选择平衡序列中的一项，再调用 T3D-lyh 的原生 DESC 几何接口。不能只改扩展名。 若返回 VMEC 自动链路，需要一份表达新设计的原生 input.* 。逐项核对场周期数、坐标手性、傅里叶约定、磁通方向、压强及电流约束。 源码： modules/DESC 。原生命令行入口为 desc/__main__.py ，输入解析位于 desc/input_reader.py 。"
  ],
  [
    "t3d.html",
    "T3D-lyh · 剖面演化",
    "",
    "T3D-lyh 在给定磁面几何上计算一维剖面。守恒方程中的源项描述壳层内部的产生或损失，通量描述跨越壳层边界的输运。示例用内置碰撞模型和确定性 ReLU 闭合，几何在一次输运运行中固定。"
  ],
  [
    "t3d.html#input",
    "T3D-lyh · 剖面演化",
    "输入：原生模板与自动驱动的范围",
    "原生 .in 或 .toml 文件决定组分、源项和通量。适配器调用 T3D-lyh 的 input_modules.resolve_input() 解析平铺或模块化 TOML，再检查是否属于支持范围。固定边界配置引用 examples/t3d_fixed.in ： 网格： N_radial=9 ， rho_edge=0.7 ， flux_label=\"torflux\" 。最外节点为边界，内侧为演化区域。 组分： 氢离子和电子密度均固定，电子温度固定。只演化离子温度，初始核心值 1.0 keV，边界 0.8 keV。固定电子温度意味着电子在能量交换中起热库作用。 热通量： 离子 pressure_relu_flux 的 critical_gradient=0.1 、 slope=1.2 ，模型 noise=0 、 D_neo=0 。给定的是模型参数，不是固定的穿面功率；剖面或几何改变后需重算。 源项： 外加粒子源与热源高度均为零，开启碰撞交换，关闭 α 加热、辐射和湍流交换。电子更热时碰撞向离子传能；温差反号时能量交换方向也改变。 当前 IMPS 驱动允许固定密度下的单温或多组分温度演化，要求使用内置源、无噪声的单一 ReLU 模型和固定 VMEC 几何。外部文件通道、逆向求源、SFINCS 通量或原生 DESC 几何应在独立 T3D-lyh 流程中处理。"
  ],
  [
    "t3d.html#run",
    "T3D-lyh · 剖面演化",
    "计算：一次固定几何运行",
    "使用 geometry 生成 stage/next.in 后，确认 stage/ 中没有同名结果。在已配置 T3D-lyh 依赖的环境中，从 IMPS/ 目录运行： PYTHONPATH=modules/T3D-lyh python3 -m t3d stage/next.in -l stage/next.out 自动驱动则为每轮写入 transport.in 和当前平衡文件路径，运行后读取 transport.nc 。只接受最后一行已接受、诊断完整且使用指定几何的结果，不回退挑选更早的时间点。"
  ],
  [
    "t3d.html#balance",
    "T3D-lyh · 剖面演化",
    "输出：功率与变化率",
    "对每个演化温度的组分，在有效壳层 j 上比较体积积分后的净热源和净流出功率。以向外为正，轴侧穿面功率为零： R j = P src , j − ( Q j + 1 / 2 − Q j − 1 / 2 ) 这里的 Q 是穿过整个磁面的功率（W），不是热流密度。 R j 是稳态功率残差；在演化过程中它还对应壳层热能变化，不能直接当作数值误差。 source_W 和 out_W 分别是有效区域总净源与外侧穿面功率。 net_W 是它们的带符号差值。 max_shell_imbalance_W 是各有效壳层残差绝对值的最大值。全域残差小，局部仍可能因正负抵消而超限。 max_relative_rate_s 是最大壳层相对热能变化率，单位 s −1 。同时检验逐壳层、全域功率和该变化率后，才接受该组分的稳态。 这些数据保存在 transport_metrics.json 的 species_power 中。固定温度组分仍参与 总热压强 ，但不作为已求解的能量方程验收。详见 T3D 手册 和 对应源码 。"
  ],
  [
    "sfincs.html",
    "SFINCS · 新经典输运",
    "",
    "SFINCS 在指定磁面上求解漂移动力学方程。可根据分布函数计算新经典粒子通量、能量输运和电流等矩。一次局域求解对应给定的几何、剖面、梯度及径向电场，不能直接代替一条全径向输运剖面。"
  ],
  [
    "sfincs.html#inputs",
    "SFINCS · 新经典输运",
    "输入：为每个磁面准备原生文件",
    "几何： 在 input.namelist 中指定 geometryScheme 、相应平衡文件、磁面位置及坐标约定。使用 VMEC 文件前确认编译时已启用所需的 NetCDF 支持。 组分： 依次检查 Zs 、 mHats 、 nHats 、 THats 和梯度的归一化。若从 state.nc 取值，需要先计算所需坐标上的梯度，不能照抄带单位的数组。 电场与碰撞： 明确是给定径向电场，还是按双极性条件寻找电场根。设置碰撞算符与相空间分辨率。多根时记录所选分支与选根依据。"
  ],
  [
    "sfincs.html#run",
    "SFINCS · 新经典输运",
    "计算：单个磁面",
    "本仓库包含 modules/SFINCS/fortran/version3 。按运行环境配置 PETSc、HDF5 及编译选项。将可执行文件加入搜索路径后，在仅含本次输入和配套数据的工作目录中运行，例如： mpiexec -n 4 sfincs 进程数只作示例。分配资源时同时考虑磁面数、电场扫描点数和每次求解的 MPI 进程数。不同作业使用不同目录，以免互相覆盖 sfincsOutput.h5 。"
  ],
  [
    "sfincs.html#moments",
    "SFINCS · 新经典输运",
    "输出：先核实矩的定义，再做径向拼接",
    "finished 表示程序执行到了结束位置。还需分别检查方程求解是否收敛、电场根是否符合约束、结果是否随网格加密趋稳。 particleFlux_vm_psiHat 和 heatFlux_vm_psiHat 是特定径向坐标和漂移分量下的归一化输出。确认所需分量、符号、归一化和磁面几何后，才能与输运的粒子流率或穿面功率比较。 FSABjHat 对应归一化的磁面平均电流矩。须区分自举贡献与其他驱动，不能直接当作 VMEC 的环向电流输入。 若需要径向剖面，按各磁面实际位置收集通过检查的结果。默认 IMPS 驱动不执行该扫描，也不把结果自动加到 ReLU 通量上。相关文件见 源码及原生手册 。"
  ],
  [
    "io.html",
    "IMPS-IO · 数据转换",
    "",
    "IMPS-IO 提供独立文件转换命令。它不启动求解器，也不改变已有的物理结果。以下命令在 IMPS/ 下执行，假设已完成 固定边界反馈运行 ，输出使用新路径。"
  ],
  [
    "io.html#geometry",
    "IMPS-IO · 数据转换",
    "geometry：平衡文件 → 输运输入",
    "python3 modules/IMPS-IO/convert.py geometry \\ --equilibrium runs/fixed/equilibrium_initial/wout_imps.nc \\ --template examples/t3d_fixed.in --out stage/next.in 命令在原生 T3D 模板中写入平衡路径与几何选择，并固定本次运行的几何。模板须显式使用 flux_label=\"torflux\" 。转换结果是新的 .in 或 .toml ，不是几何数据副本。运行前须保证引用的原文件仍在且可读。 若已有 DESC 原生平衡 ，可改用以下形式。这里选用随 DESC 源码附带的 W7-X 文件，不能把它与前面的 VMEC 结果视为同一候选。 --desc-index -1 选取序列最后一项，省略参数则优先采用模板设置。转换时检查文件结构与索引，平衡的物理收敛仍须单独核实。 python3 modules/IMPS-IO/convert.py geometry \\ --equilibrium modules/DESC/desc/examples/W7-X_output.h5 --desc-index -1 \\ --template examples/t3d_fixed.in --out stage/from_desc.in 准备好输入后，在已安装对应依赖的环境中 独立运行 T3D-lyh 。DESC 路径不经过 VMEC，也不会让自动反馈驱动切换到 DESC。"
  ],
  [
    "io.html#pressure",
    "IMPS-IO · 数据转换",
    "pressure：稳态剖面 → VMEC 输入",
    "python3 modules/IMPS-IO/convert.py pressure \\ --transport runs/fixed/iter_000/transport/transport.nc \\ --equilibrium runs/fixed/equilibrium_initial/wout_imps.nc \\ --case examples/w7x_fixed.toml --out stage/input.next 示例选取第 0 轮输运与实际生成它的初始平衡。命令核对原生输运输入、平衡标识和输运稳态，再按 TOML 的网格及边缘策略 重建热压强 。输出保留 VMEC 原有边界和电流约束，写入 未松弛 的目标压强。它不执行下一轮求解，也不是逆向求源。 该路径面向自动驱动支持的 VMEC 与 T3D 稳态配置。不能把来自另一构型的 wout 与旧的 transport.nc 拼接。自由边界另需确保新工作目录中原生模板引用的 MGRID 仍可用。"
  ],
  [
    "io.html#handoff",
    "IMPS-IO · 数据转换",
    "handoff：已收敛的平衡与剖面 → 设计候选",
    "python3 modules/IMPS-IO/convert.py handoff \\ --run runs/fixed --out stage/export 只导出内层收敛的结果。固定几何对照、失败或未收敛的运行不能作为该命令的输入。将以下文件作为同一份候选交给 外部优化脚本 ： manifest.json ：导出完成标志。核对 files_sha256 中的每个文件及 external_sha256 中的外部依赖。正常导出时 inner_status=\"converged\" ， optimization_status=\"not_evaluated\" 。 wout.nc 、 state.nc ：最终平衡及在其上复核的剖面。 density 和 temperature 采用组分 × ρ 的维序，单位分别为 m −3 和 keV。跨机器读取时依据清单中的相对文件与摘要，不依赖原运行路径。 pressure.csv ：列名为 s,rho,p_input_Pa,p_target_Pa ，比较全域 s 上的平衡输入压强与输运目标压强，单位 Pa。 input.imps ：相应 VMEC 输入。自由边界还需另配原生输入引用的 coils.nc ，导出目录不是可独立运行的完整线圈包。 导出只表示通过平衡–输运验收。最终设计是否可接受，取决于同一候选上的优化目标和约束复核。"
  ]
];
