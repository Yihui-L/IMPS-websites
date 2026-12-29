<p>每个程序按自己的输入文件运行。上游任务结束后，人工或 Agent 在<a href="workflow.html">总图</a>的橙色连线处核对输出，将需要的物理量写入下游输入。程序可以直接读取文件的地方，只需指定正确的文件与数据集。</p>
<h2 id="inputs">先固定计算条件</h2>
<ul>
<li><strong>设计与轮次：</strong>给每个候选分配独立目录。记录边界或线圈、环向磁通、电流或旋转变换约束、平衡文件和迭代编号。保留能重算平衡的原始输入。</li>
<li><strong>坐标与单位：</strong>对本手册中的环向磁通坐标，<i>s</i> = Φ / Φ<sub>边界</sub>，<i>ρ</i> = √<i>s</i>。区分剖面节点、通量面与体积壳层。区分穿面总功率、局域热流密度与体积功率密度。</li>
<li><strong>计算方向：</strong>正向准备初值、边界条件和供给模型；逆向准备目标剖面和已经存在的源项。两者均需明确通量模型。</li>
</ul>
<h2 id="run">交接清单</h2>
<div class="table-wrap" tabindex="0" role="region" aria-label="模块文件与人工交接">
<table>
<thead><tr><th scope="col">上游 → 下游</th><th scope="col">读取</th><th scope="col">核对后写入</th></tr></thead>
<tbody>
<tr><th scope="row"><a href="vmec.html">VMEC</a> / <a href="desc.html">DESC</a> → <a href="t3d.html">T3D</a></th><td>已收敛的 <code>wout_*.nc</code> 或 DESC <code>.h5</code></td><td>在 T3D 原生输入中指定几何类型、文件与平衡序号。确认磁通、坐标及边界模式。可用 <a href="io.html#geometry">geometry</a>。</td></tr>
<tr><th scope="row">T3D ↔ <a href="sfincs.html">SFINCS</a></th><td>几何、局域密度与温度、梯度、电场条件</td><td>按磁面准备 <code>input.namelist</code>。核对 <code>sfincsOutput.h5</code> 的归一化与电场根，再返回新经典通量。内置接口要求未缩放的 VMEC 格式 WOUT 和 <code>torflux</code>，不能直接读取 DESC 原生 HDF5。已返回的通量不要再手工叠加。</td></tr>
<tr><th scope="row">正向 T3D → 平衡</th><td>同一末态的各组分 <i>n</i>、<i>T</i> 和稳态诊断</td><td>重建全域压强。VMEC 在 <i>s</i> 上写入 <code>input.*</code>；DESC 按其剖面坐标更新压力对象。保持既定电流或旋转变换约束。</td></tr>
<tr><th scope="row">平衡与输运 → 优化</th><td>正向的自洽剖面，或逆向的 <code>*.inverse.nc</code> / <code>*.inverse.csv</code></td><td>把同一设计的平衡、目标值、约束、单位与剖面或源需求交给设计脚本。<a href="io.html#handoff">handoff</a> 仅用于已验收的正向运行。</td></tr>
<tr><th scope="row">优化 → 平衡</th><td>候选边界系数、线圈几何或组电流</td><td>生成新的平衡输入。若线圈几何变化，重建相应外场；若只改电流，核对权重及线圈分组。新设计需重新计算。</td></tr>
</tbody></table></div>
<h2 id="outputs">交接完成的判据</h2>
<p>在新目录保存上游原始输出、转换方法、下游输入及验收记录。检查下游日志，确认实际读取的是对应候选的文件。平衡失败、诊断缺失或文件不匹配时，停在该步，不能沿用上一轮结果冒充新结果。</p>
<p>各模块的入口命令见<a href="install.html" id="environment">程序下载与编译</a>。已实现的转换和适用范围见 <a href="io.html">IMPS-IO</a>。</p>
