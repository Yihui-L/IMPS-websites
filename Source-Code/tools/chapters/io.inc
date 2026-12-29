<p>IMPS-IO 负责把上游输出整理成下游可读的文件，不调用物理求解器。人工或 Agent 先核对设计编号、平衡版本、径向坐标和单位，再选择以下转换。所有输出均使用新路径。</p>
<h2 id="geometry">平衡文件 → T3D 输入</h2>
<p><code>geometry</code> 读取 <a href="vmec.html">VMEC</a> 的 <code>wout_*.nc</code> 或 <a href="desc.html">DESC</a> 的 <code>.h5</code> 和 T3D 模板。核对几何格式，必要时指定平衡序列中的一项，生成引用原平衡文件的 <code>.in</code>。原文件需保持可读。</p>
<h2 id="pressure">正向稳态剖面 → VMEC 输入</h2>
<p><code>pressure</code> 核对 <a href="t3d.html">T3D</a> 输出与对应的 VMEC 平衡，检查输运稳态。按原算例的模板和边缘处理方式，将各组分热压强之和映射至 <i>s</i> = <i>ρ</i>²，生成写入未松弛目标压强的 <code>input.*</code>。返回 DESC 时需另行更新其原生剖面。</p>
<h2 id="handoff">正向收敛结果 → 优化候选</h2>
<p><code>handoff</code> 读取已收敛的 VMEC–T3D 运行目录，核对同一轮的平衡、剖面与收敛记录，导出 <code>input.imps</code>、<code>wout.nc</code>、<code>state.nc</code> 和 <code>pressure.csv</code>。按 <code>manifest.json</code> 校验文件后交给<a href="optimization.html">外嵌优化</a>。自由边界的真空场表需另备。</p>
<p>逆向求源结果按<a href="inverse.html">逆向流程</a>直接交给设计脚本，不使用正向收敛包。</p>
<p><a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/IMPS-IO">IMPS-IO 源码</a> · <a href="ipo.html">模块间数据交接</a></p>
