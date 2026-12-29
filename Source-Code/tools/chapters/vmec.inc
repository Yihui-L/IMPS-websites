<p>VMEC 在嵌套磁面假设下求三维理想 MHD 平衡。对于标量压强，平衡要求电流密度与磁场的叉乘抵消压强梯度对应的力，即 <i>J</i> × <i>B</i> = ∇<i>p</i>。IMPS 反馈的是径向热压强，不是温度剖面本身。</p>
<h2 id="input">输入：边界条件与径向约束</h2>
<p>准备含一个 <code>&amp;INDATA</code> 组的原生 <code>input.*</code> 文件，终止符 <code>/</code> 单独成行。除了初始压强，还要给定总环向磁通、边界信息和电流或旋转变换约束。</p>
<ul>
<li><strong>固定边界：</strong><code>backend = "vmec_fixed"</code>，用 <code>LFREEB=F</code> 和边界傅里叶谱指定最外闭合磁面（LCFS）。</li>
<li><strong>自由边界：</strong><code>backend = "vmec_free"</code>，用 <code>LFREEB=T</code>、<code>MGRID_FILE</code> 和 <code>EXTCUR</code> 指定真空场与线圈组权重。平衡求解给出 LCFS；原边界谱仅作初猜。</li>
</ul>
<p>现有适配器要求仿星器对称、标准环向磁通以及 <code>GAMMA=0</code>、<code>BLOAT=1</code>、<code>SPRES_PED=1</code> 对应的压强约定。原生参数见 <a href="https://princetonuniversity.github.io/STELLOPT/Tutorial%20VMEC%20Input%20Namelist.html">VMEC 输入手册</a>。</p>
<h2 id="run">计算：一次平衡求解</h2>
<p>若已有可执行程序，在空白工作目录中放入名为 <code>input.imps</code> 的原生输入及其所需文件，然后运行：</p>
<pre><code>xvmec2000 input.imps</code></pre>
<p>自动驱动以单进程启动 VMEC，按 <code>threads</code> 设置 OpenMP 线程数。进行反馈时，驱动在本轮输入副本中覆盖 <code>PMASS_TYPE='line_segment'</code>、<code>PRES_SCALE=1.0</code>、<code>AM_AUX_S</code> 和 <code>AM_AUX_F</code>。横坐标为归一化环向磁通 <i>s</i>，纵坐标为 Pa，平衡程序在控制点间线性插值。</p>
<h2 id="output">输出：几何与验收</h2>
<ul>
<li>核对退出状态及 <code>wout_imps.nc</code> 中的 <code>ier_flag</code>、边界类型、有限的几何量和力残差。不要只凭文件存在判断收敛。</li>
<li>自由边界还要核对线圈组顺序、归一化、表面真空磁场与 <code>external_field.json</code>。TOML 可用 <code>mgrid_sha256</code> 锁定文件。相对的 <code>MGRID_FILE</code> 按原生平衡模板所在目录解析。</li>
<li>将通过检查的平衡交给 <a href="io.html#geometry">IMPS-IO</a> 或 <a href="t3d.html">T3D-lyh</a>。保留原生模板：现有 <code>wout</code> 不能代替下一轮所需的完整约束。</li>
</ul>
<p>源码：<a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/VMEC">modules/VMEC</a>。固定与自由边界适配逻辑分别在 <code>imps/vmec.py</code> 和 <code>imps/vmec_free.py</code>。</p>
