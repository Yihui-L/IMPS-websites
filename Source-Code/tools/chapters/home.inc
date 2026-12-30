<p lang="en"><strong>{{program_name}}</strong></p>
<p>IMPS 面向仿星器稳态运行方案设计。可从已知加热与供料出发预测剖面，也可从目标剖面反求外源，再把结果用于边界或线圈优化。</p>
<h2 id="manual">使用手册</h2>
<p><a href="Source-Code/workflow.html">IMPS框架流程图</a> 展示平衡、输运与优化之间的数据流。初次使用请先查看<a href="Source-Code/install.html">程序下载与编译</a>，已有计算文件时可直接查阅<a href="Source-Code/ipo.html">模块间数据交接</a>。</p>
<h2 id="functions">功能介绍</h2>
<dl class="reading-list">
<div><dt><a href="Source-Code/coupling.html">正向平衡-输运迭代</a></dt><dd>给定供料和加热，平衡与密度、温度剖面如何达到稳态？</dd></div>
<div><dt><a href="Source-Code/inverse.html">逆向平衡-输运求源</a></dt><dd>要维持指定剖面，每个磁面内需要多少粒子和能量输入？</dd></div>
<div><dt><a href="Source-Code/optimization.html">外嵌优化</a></dt><dd>改变边界或线圈后，如何同时满足输运、稳定性和工程约束？</dd></div>
</dl>
<h2 id="modules">程序模块</h2>
<p>三维平衡：<a href="Source-Code/vmec.html">VMEC</a> 或 <a href="Source-Code/desc.html">DESC</a>　·　径向输运：<a href="Source-Code/t3d.html">T3D</a>　·　新经典计算：<a href="Source-Code/sfincs.html">SFINCS</a>　·　数据转换：<a href="Source-Code/io.html">IMPS-IO</a></p>
