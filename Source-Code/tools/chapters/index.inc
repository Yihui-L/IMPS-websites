<p>每个模块都能按原生输入、计算和输出（IPO）独立使用。先根据已知量选一条计算路径，再按模块间的数据关系准备输入。</p>
<h2 id="entry">使用顺序</h2>
<ol>
<li>查看<a href="workflow.html">IMPS框架流程图</a>，选择平衡程序、边界模式和输运方向。</li>
<li>按<a href="install.html">程序下载与编译</a>配置本次需要的模块。采用已有结果接续计算时，从对应的输出文件开始。</li>
<li>参照<a href="ipo.html">模块间数据交接</a>整理下游输入，按设计编号和迭代轮次保存原始文件、转换结果和验收记录。</li>
</ol>
<h2 id="functions">功能介绍</h2>
<ul>
<li><a href="coupling.html">正向平衡-输运迭代</a>：已知源项和输运模型，预测稳态剖面并反馈压强。</li>
<li><a href="inverse.html">逆向平衡-输运求源</a>：已知目标剖面和输运模型，计算维持该剖面所需的外源分布。</li>
<li><a href="optimization.html">外嵌优化</a>：由 DESC 或 SIMSOPT 调整设计，并在同一候选上复核约束。</li>
</ul>
<h2 id="modules">程序模块</h2>
<dl class="reading-list">
<div><dt><a href="vmec.html">VMEC</a> / <a href="desc.html">DESC</a></dt><dd>三维平衡。两者均可计算固定边界或自由边界平衡，原生文件格式不同。</dd></div>
<div><dt><a href="t3d.html">T3D</a></dt><dd>一维径向输运。选择正向演化或逆向求源。</dd></div>
<div><dt><a href="sfincs.html">SFINCS</a></dt><dd>局域新经典计算。提供选定磁面的输运量和电流诊断。</dd></div>
<div><dt><a href="io.html">IMPS-IO</a></dt><dd>连接平衡与输运文件，重建热压强或导出候选。</dd></div>
</dl>
<h2 id="scope">使用范围</h2>
<p>按模块运行不要求一份统一的顶层输入文件。程序接口的适用范围和已验证路径见<a href="workflow.html#independent">模块接入说明</a>；各模块许可证和版本见<a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/modules/README.md">源码清单</a>。</p>
