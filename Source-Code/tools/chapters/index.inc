<p>IMPS 的调用单元是一个具有原生输入和明确输出的程序。使用者可以独立执行单个程序，也可以让驱动重复调用已适配的模块。先看<a href="workflow.html">IMPS框架流程图</a>，再按已有文件选择入口。</p>
<h2 id="modules">模块输入输出表</h2>
<div class="table-wrap" tabindex="0" role="region" aria-label="程序模块与输入输出">
<table>
<thead><tr><th scope="col">模块</th><th scope="col">输入</th><th scope="col">过程与输出</th><th scope="col">调用方式</th></tr></thead>
<tbody>
<tr><th scope="row"><a href="vmec.html">VMEC</a></th><td><code>input.*</code>；自由边界另需 MGRID 和线圈电流</td><td>求解三维平衡，生成 <code>wout_*.nc</code></td><td>独立或驱动调用</td></tr>
<tr><th scope="row"><a href="t3d.html">T3D-lyh</a></th><td>原生 <code>.in</code>、平衡文件、初始剖面</td><td>计算各组分径向剖面、源和通量，输出诊断</td><td>独立或受限配置下驱动调用</td></tr>
<tr><th scope="row"><a href="desc.html">DESC</a></th><td>平衡输入或已有 DESC 状态</td><td>求解或优化平衡，保存原生 HDF5 状态</td><td>原生程序或 Python 脚本</td></tr>
<tr><th scope="row"><a href="sfincs.html">SFINCS</a></th><td><code>input.namelist</code>、磁面几何和局域组分参数</td><td>求解漂移动力学方程，输出 <code>sfincsOutput.h5</code> 等诊断</td><td>独立；不在默认迭代内</td></tr>
<tr><th scope="row"><a href="io.html">IMPS-IO</a></th><td>平衡与输运模板，或 IMPS 运行目录</td><td>准备输运输入或导出设计评估所需状态</td><td>独立转换命令</td></tr>
</tbody></table>
</div>
<h2 id="entry">按已有文件选择入口</h2>
<ul>
<li><strong>只有 VMEC 平衡输出：</strong>用 <a href="io.html#geometry">geometry</a> 生成 T3D-lyh 输入。没有原生平衡模板时只能在给定几何上求输运，不能按原约束重算 VMEC。</li>
<li><strong>有完整的平衡和输运模板：</strong>按<a href="ipo.html">运行与输入参考</a>准备环境，先验证单轮输运，再启动稳态反馈。</li>
<li><strong>有一轮或多轮的迭代结果：</strong>读 <code>result.json</code> 与 <code>convergence.csv</code>，确认可用状态，再按<a href="optimization.html">外部优化与联合复核</a>交接。</li>
</ul>
<h2 id="scope">源码与运行边界</h2>
<p>公开源码位于 <a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS">Source-Code/IMPS</a>。其中 <code>modules/</code> 保存程序源码，<code>imps/</code> 管理自动调用、热压强计算与结果记录。模块目录存在不等于已有自动调用接口，也不表示已经安装可执行程序。各程序的许可及引用以相应源码随附说明为准。</p>
