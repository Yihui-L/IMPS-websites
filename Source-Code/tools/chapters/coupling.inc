<p>给定边界或线圈、加热和供料模型，求相互匹配的平衡与稳态剖面。每轮输运都使用固定几何；压强更新后，必须在新平衡上重新计算输运。</p>
<figure class="scheme route cyclic">
  <figcaption>正向路径：给定源项模型，求密度、温度和相容的平衡。</figcaption>
  <div class="steps">
    <div class="box equilibrium"><b>01</b><strong><a href="workflow.html">求解平衡</a></strong><small>VMEC 或 DESC</small></div>
    <span class="arrow" aria-label="传递结果"></span>
    <div class="box transport"><b>02</b><strong><a href="t3d.html">演化剖面</a></strong><small>T3D 正向输运</small></div>
    <span class="arrow manual" aria-label="交接输入"></span>
    <div class="box transfer"><b>03</b><strong><a href="#pressure">重建热压强</a></strong><small>全组分 · 全磁通域</small></div>
    <span class="arrow" aria-label="传递结果"></span>
    <div class="box design"><b>04</b><strong><a href="#stop">检验自洽性</a></strong><small>压强、剖面与几何</small></div>
  </div>
  <div class="feedback manual"><span>未收敛：更新压强，重算平衡</span></div>
  <div class="key"><span>计算顺序</span><span class="manual">人工或 Agent 交接</span></div>
</figure>
<h2 id="sequence">每轮如何计算</h2>
<ol>
<li>选用 <a href="vmec.html">VMEC</a> 或 <a href="desc.html">DESC</a>。固定边界时保持边界形状不变；自由边界时保持给定的线圈条件，让边界随平衡响应。</li>
<li>将磁面几何交给 T3D，选择演化组分。在当前几何上按剖面更新通量和源项，求到输运稳态。若输运未达稳态，先处理该轮失败，不用未验收的剖面更新平衡。</li>
<li>把所有组分的末态重建为热压强，检验反馈误差。若需继续，更换平衡输入并返回第 1 步。上一轮剖面可作新初猜，但不续接时间积分历史。</li>
<li>所有判据满足后，保存同一轮平衡和剖面，作为稳态结果或交给<a href="optimization.html">外嵌优化</a>。</li>
</ol>
<h2 id="pressure">从组分剖面重建热压强</h2>
<p>令 <i>s</i> 为归一化环向磁通，<i>ρ</i> = √<i>s</i>。在 T3D 节点上，按各向同性热压强计算所有组分的贡献：</p>
<div class="formula" tabindex="0">
<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">
  <mrow><msub><mi>p</mi><mtext>th</mtext></msub><mo>(</mo><mi>ρ</mi><mo>)</mo>
  <mo>=</mo><mn>1.602176634</mn><mo>×</mo><msup><mn>10</mn><mrow><mo>−</mo><mn>16</mn></mrow></msup>
  <munder><mo>∑</mo><mi>a</mi></munder><msub><mi>n</mi><mi>a</mi></msub><mo>(</mo><mi>ρ</mi><mo>)</mo>
  <msub><mi>T</mi><mi>a</mi></msub><mo>(</mo><mi>ρ</mi><mo>)</mo></mrow>
</math>
</div>
<p>密度 <i>n</i><sub>a</sub> 的单位为 m<sup>−3</sup>，温度 <i>T</i><sub>a</sub> 以能量计，单位为 keV，结果为 Pa。固定不演化的电子同样贡献压强。这里没有自动添加快粒子压强，也没有从压强推断自举电流。</p>
<h3 id="extension">从输运节点到整个磁通区间</h3>
<ol>
<li>将节点映射到 <i>s</i> = <i>ρ</i>²。如果最内节点不在轴上，则从轴到最内节点补成常压区。</li>
<li>若输运域未到达 LCFS，将指定的边界压强作为 <i>s</i> = 1 的端点。在 <i>s</i> 空间做保形分段三次插值（PCHIP），采样到全域控制网格。若输运域已覆盖 LCFS，则两端的边界压强约定必须一致。</li>
<li>在固定边界示例中，<i>ρ</i> = 0.7 对应 <i>s</i> = 0.49。外侧区间随最外输运节点及其邻点变化，不是保持原平衡压强不动，也不是输运方程在外区的预测。</li>
</ol>
<h2 id="relax">反馈与欠松弛</h2>
<p>设本轮平衡输入为 <i>p</i><sub>k</sub>，由剖面重建的目标为 <i>p</i><sup>*</sup><sub>k</sub>。若需更新，按下式生成下一轮控制点，交给所选平衡程序重算：</p>
<div class="formula" tabindex="0">
<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">
  <mrow><msub><mi>p</mi><mrow><mi>k</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>=</mo>
  <mo>(</mo><mn>1</mn><mo>−</mo><mi>λ</mi><mo>)</mo><msub><mi>p</mi><mi>k</mi></msub>
  <mo>+</mo><mi>λ</mi><msubsup><mi>p</mi><mi>k</mi><mo>∗</mo></msubsup>
  <mo>,</mo><mspace width="1em"/><mn>0</mn><mo>&lt;</mo><mi>λ</mi><mo>≤</mo><mn>1</mn></mrow>
</math>
</div>
<p><i>λ</i> 是欠松弛因子。只松弛压强输入，不对两份平衡几何做线性混合。即使 <i>λ</i> 很小，收敛检查仍使用未松弛的目标与当前输入之差。</p>
<h2 id="stop">什么时候算自洽</h2>
<p>当前自动验证的 VMEC–T3D 路径固定密度，使用确定性 ReLU 通量和内置源。对同一网格上的两组量，取最大绝对差，除以两组量的最大绝对值和量纲下限三者中的最大值。每项均须通过，不能用一项改善抵消另一项失败。</p>
<ul>
<li><strong>输运：</strong>每个演化温度的组分须通过<a href="t3d.html#balance">逐壳层与全域功率检验</a>，并检查相对变化率。若另行演化密度，须同时检验粒子收支。</li>
<li><strong>压强：</strong><code>pressure_defect</code> 比较未松弛目标与当前平衡压强控制值。初始轮从 <code>presf</code> 重采样，更新后使用实际传入 VMEC 的控制点。</li>
<li><strong>剖面：</strong><code>profile_change</code> 取各组分密度和温度相邻轮相对变化的最大值。</li>
<li><strong>几何：</strong><code>incoming_geometry_change</code> 检查体积、旋转变换和磁面傅里叶系数。自由边界还检查 <code>lcfs_label_shift_over_a</code>，即相同 VMEC 角标签的 LCFS 最大位移相对于上一轮小半径的比值。该位移包含切向重标记，不等于法向运动。</li>
</ul>
<p>若更新了两次平衡，就需要在三个几何状态上各求一次输运。最后一次用于确认新平衡和对应剖面相容。这个结论只涉及既定模型和容差下的稳态，不保证解唯一，也不等同于包含磁面运动和压缩功的瞬态耦合。</p>
