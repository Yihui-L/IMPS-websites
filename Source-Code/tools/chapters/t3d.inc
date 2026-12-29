<p>IMPS 采用改进版 <strong>T3D-lyh</strong> 作为核心输运程序，手册中简称 T3D。它通过一维粒子与能量守恒方程，将各壳层内的净源、穿过壳层边界的通量和剖面变化联系起来。</p>
<h2 id="input">输入：平衡、剖面与输运模型</h2>
<p>在 T3D 原生 <code>.in</code> 文件中引用 <a href="vmec.html">VMEC</a> 的 <code>wout_*.nc</code> 或 <a href="desc.html">DESC</a> 的 <code>.h5</code>，指定径向网格、组分、密度与温度、边界条件、通量模型和源项。通量可由内置模型计算，也可按配置调用 <a href="sfincs.html">SFINCS</a> 等外部程序。</p>
<h2 id="run">计算：正向演化或逆向求源</h2>
<ul>
<li><a href="coupling.html"><strong>正向：</strong></a>给定初始剖面和源项模型，在当前平衡上推进输运方程，求随时间变化的剖面。</li>
<li><a href="inverse.html"><strong>逆向：</strong></a>固定目标剖面与平衡，用各壳层的净流出量及已知源项反推所需外源，不推进时间。</li>
</ul>
<h2 id="balance">输出：剖面或所需外源</h2>
<ul>
<li><strong>正向：</strong>从 <code>.nc</code> 读取剖面、通量和源项。核对末态的逐壳层及全域收支、剖面变化率，再将稳态剖面交回平衡模块。</li>
<li><strong>逆向：</strong>从 <code>*.inverse.nc</code> 或 <code>*.inverse.csv</code> 读取所需外源 <code>required_external</code> 和扣除已有外源后仍需补充的部分 <code>additional</code>，交给工程可行性评估或<a href="optimization.html">外嵌优化</a>。</li>
</ul>
<p><a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/T3D-lyh">T3D 源码</a> · <a href="https://yihui-l.github.io/T3D-websites/">T3D 手册</a></p>
