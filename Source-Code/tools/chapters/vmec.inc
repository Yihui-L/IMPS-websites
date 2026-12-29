<p>VMEC 与 <a href="desc.html">DESC</a> 是同一环节的两种平衡求解器。VMEC 假设磁面相互嵌套，通过能量变分求解三维理想磁流体平衡。在标量压强模型下，力平衡条件为 <i>J</i> × <i>B</i> = ∇<i>p</i>。</p>
<h2 id="input">输入：平衡约束</h2>
<p>在 <code>input.*</code> 的 <code>&amp;INDATA</code> 中给定环向磁通、压强剖面、电流或旋转变换剖面，并选择边界条件。</p>
<ul>
<li><strong>固定边界：</strong><code>LFREEB=F</code>，给定最外闭合磁面的傅里叶系数。</li>
<li><strong>自由边界：</strong><code>LFREEB=T</code>，用 <code>MGRID_FILE</code> 和 <code>EXTCUR</code> 指定真空场表及线圈组权重，边界形状由求解确定。</li>
</ul>
<h2 id="run">计算：求解磁面几何</h2>
<p>运行 <code>xvmec2000 input.imps</code> 求解本轮平衡。接受输运反馈时，更新归一化环向磁通 <i>s</i> 上的热压强，保留本轮设计规定的边界及电流或旋转变换约束。</p>
<h2 id="output">输出：平衡文件</h2>
<p>检查 <code>wout_imps.nc</code> 中的 <code>ier_flag</code>、力残差和边界模式。自由边界还要核对真空场与线圈组顺序。将合格的文件交给 <a href="io.html#geometry">IMPS-IO</a> 或 <a href="t3d.html">T3D</a>；保留原生输入供下轮重算。</p>
<p><a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/VMEC">VMEC 源码</a> · <a href="https://princetonuniversity.github.io/STELLOPT/Tutorial%20VMEC%20Input%20Namelist.html">原生输入说明</a></p>
