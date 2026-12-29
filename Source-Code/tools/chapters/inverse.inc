<p>给定各组分的目标密度和温度，维持这些剖面需要怎样的供料、加热或排出分布？对每个设计，先求与目标剖面相容的平衡，再从稳态守恒方程反求源项。</p>
<figure class="scheme route">
  <figcaption>逆向路径：目标剖面保持不变，不执行正向输运的时间推进。</figcaption>
  <div class="steps">
    <div class="box transfer"><b>01</b><strong><a href="#target">指定目标剖面</a></strong><small>各组分密度和温度</small></div>
    <span class="arrow manual" aria-label="交接输入"></span>
    <div class="box equilibrium"><b>02</b><strong><a href="#target">求匹配平衡</a></strong><small>VMEC 或 DESC</small></div>
    <span class="arrow" aria-label="传递结果"></span>
    <div class="box transport"><b>03</b><strong><a href="#balance">T3D 逆向求源</a></strong><small>通量与已知源项</small></div>
    <span class="arrow manual" aria-label="交接输入"></span>
    <div class="box design"><b>04</b><strong><a href="#engineering">检验可达性</a></strong><small>源分布与设备限值</small></div>
  </div>
  <div class="key"><span>计算顺序</span><span class="manual">人工或 Agent 交接</span></div>
</figure>
<h2 id="target">目标剖面与平衡</h2>
<ol>
<li>确认目标剖面满足准中性和边界条件。按<a href="coupling.html#pressure">全组分热压强</a>重建平衡所需的全域压强，另给电流或旋转变换约束。用 VMEC 或 DESC 求解并检验平衡。</li>
<li>把该平衡和同一组目标剖面交给 <a href="t3d.html">T3D</a>，选择要反求的粒子或能量通道。给定独立于待求源的通量模型；不能用从源项反推通量的 <code>PowerBalance</code> 模型。</li>
<li>冻结平衡与剖面，计算各磁面上的通量和已知源。按壳层求解收支，不迭代更新目标剖面。外接程序仍可能需要多磁面求解或内部迭代。</li>
</ol>
<h2 id="balance">由穿面输运量求源项</h2>
<p>令 <i>F</i> 为穿过整个磁面的粒子流率或功率，向外为正。第 <i>j</i> 个壳层的体积为 Δ<i>V</i><sub>j</sub>。稳态时，维持该剖面所需的总源密度为</p>
<div class="formula" tabindex="0"><math display="block" xmlns="http://www.w3.org/1998/Math/MathML">
<mrow><msub><mi>S</mi><mrow><mtext>req</mtext><mo>,</mo><mi>j</mi></mrow></msub><mo>=</mo>
<mfrac><mrow><msub><mi>F</mi><mrow><mi>j</mi><mo>+</mo><mn>1</mn><mo>/</mo><mn>2</mn></mrow></msub>
<mo>−</mo><msub><mi>F</mi><mrow><mi>j</mi><mo>−</mo><mn>1</mn><mo>/</mo><mn>2</mn></mrow></msub></mrow>
<mrow><mi>Δ</mi><msub><mi>V</mi><mi>j</mi></msub></mrow></mfrac></mrow>
</math></div>
<p>轴处穿面总流率取零。<i>N</i> 个剖面节点对应 <i>N</i> − 1 个活动壳层，最外节点给定边界值。输出的功率密度以 MW/m³ 计，粒子源密度以 10<sup>20</sup> m<sup>−3</sup> s<sup>−1</sup> 计。</p>
<ul>
<li><strong>总源需求</strong> <code>required_total</code>：上式的净流出量除以壳层体积。</li>
<li><strong>所需外源</strong> <code>required_external</code>：总源需求减去带符号的内部源汇，如碰撞交换、α 加热和辐射损失。</li>
<li><strong>需调整的外源</strong> <code>additional</code>：所需外源再减去已给定的辅助源和外部程序计算的已知源。</li>
</ul>
<p>例如某壳层需外部加热 2 MW/m³，已有加热 3 MW/m³，则增量为 −1 MW/m³，表示应减少已有加热。只有所需外源本身为负，才表示该通道需要净外部损失。</p>
<h2 id="engineering">工程可达性与正向复核</h2>
<p>从 <code>*.inverse.nc</code> 或 <code>*.inverse.csv</code> 提取所需外源的径向分布和体积分。核对设备可提供的沉积位置、宽度、功率或粒子供给能力。可将超限量及分布偏差交给<a href="optimization.html">外嵌优化</a>，每次设计改变后重算平衡与源需求。</p>
<p>若要验证真实装置能否实现目标，使用可实现的沉积或供料模型做<a href="coupling.html">正向复算</a>，比较预测剖面与目标。直接回填反求得到的源项仅能检验模型内部一致性。</p>
