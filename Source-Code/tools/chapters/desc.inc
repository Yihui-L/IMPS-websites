<p>DESC 与 <a href="vmec.html">VMEC</a> 可任选其一求解三维磁流体平衡。DESC 用谱方法表示磁面和磁场，也可在<a href="optimization.html">外嵌优化</a>中调整设计参数。</p>
<h2 id="equilibrium">输入：平衡约束</h2>
<p>通过原生输入文件或 Python 脚本指定环向磁通、压强、电流或旋转变换剖面以及谱分辨率。</p>
<ul>
<li><strong>固定边界：</strong>指定最外闭合磁面的形状，求内部平衡。</li>
<li><strong>自由边界：</strong>提供外部磁场或线圈模型与边界初猜，允许边界形状改变。</li>
</ul>
<h2 id="design">计算：求解平衡或更新设计</h2>
<p>固定边界求解时保持边界不变。<a href="https://desc-docs.readthedocs.io/en/stable/notebooks/tutorials/free_boundary_equilibrium.html">自由边界求解</a>时，在 Python 脚本中同时约束内部力平衡、边界法向磁场和内外总压强平衡。若用于优化，还需指定设计变量、目标和约束。</p>
<h2 id="compatibility">输出：平衡文件与设计参数</h2>
<p>在 <code>.h5</code> 中选取已收敛的平衡，核对力残差、磁面嵌套性和边界条件。由 <a href="io.html#geometry">IMPS-IO</a> 指定所选平衡，供 <a href="t3d.html">T3D</a> 直接读取。输运后返回 DESC 时，由人工或 Agent 将新压强写入下一轮平衡输入。</p>
<p><a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/DESC">DESC 源码</a> · <a href="https://desc-docs.readthedocs.io/en/stable/">原生手册</a></p>
