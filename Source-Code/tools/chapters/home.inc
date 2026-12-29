<p>IMPS（Integrated modeling program for stellarators）面向仿星器稳态运行方案设计。对于一组给定的边界或线圈条件，IMPS 在三维平衡上求解径向输运，再将总热压强反馈给平衡求解器。设计者可以把这组自洽结果交给外部优化程序，选择下一组设计参数。</p>
<h2 id="manual">使用手册</h2>
<dl class="reading-list">
  <div><dt><a href="Source-Code/workflow.html">IMPS框架流程图</a></dt>
  <dd>从设计候选出发，按文件交接顺序运行各模块。适用于人工执行和 Agent 接管。</dd></div>
  <div><dt><a href="Source-Code/ipo.html">运行与输入参考</a></dt>
  <dd>准备程序、原生输入和 TOML 配置，运行固定边界示例并检查结果。</dd></div>
  <div><dt><a href="Source-Code/coupling.html">平衡–输运迭代</a></dt>
  <dd>核算各组分热压强，处理未演化的边缘区域，判断几何与剖面是否同时收敛。</dd></div>
  <div><dt><a href="Source-Code/optimization.html">外部优化与联合复核</a></dt>
  <dd>由 DESC 或 SIMSOPT 脚本提出设计更新，核对最终候选的物理约束和收敛证据。</dd></div>
</dl>
<h2 id="modules">独立程序模块</h2>
<p>从<a href="Source-Code/index.html#modules">模块输入输出表</a>选择起点。当前驱动自动串联的是 <a href="Source-Code/vmec.html">VMEC</a>、<a href="Source-Code/t3d.html">T3D-lyh</a> 和热压强转换。<a href="Source-Code/desc.html">DESC</a> 与 <a href="Source-Code/sfincs.html">SFINCS</a> 可独立运行，<a href="Source-Code/io.html">IMPS-IO</a> 提供已实现的文件转换。优化策略由外部脚本控制。</p>
