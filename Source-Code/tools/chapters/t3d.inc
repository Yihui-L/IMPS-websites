<p>T3D-lyh 在给定磁面几何上计算一维剖面。守恒方程中的源项描述壳层内部的产生或损失，通量描述跨越壳层边界的输运。示例用内置碰撞模型和确定性 ReLU 闭合，几何在一次输运运行中固定。</p>
<h2 id="input">输入：原生模板与自动驱动的范围</h2>
<p>原生 <code>.in</code> 或 <code>.toml</code> 文件决定组分、源项和通量。适配器调用 T3D-lyh 的 <code>input_modules.resolve_input()</code> 解析平铺或模块化 TOML，再检查是否属于支持范围。固定边界配置引用 <code>examples/t3d_fixed.in</code>：</p>
<ul>
<li><strong>网格：</strong><code>N_radial=9</code>，<code>rho_edge=0.7</code>，<code>flux_label="torflux"</code>。最外节点为边界，内侧为演化区域。</li>
<li><strong>组分：</strong>氢离子和电子密度均固定，电子温度固定。只演化离子温度，初始核心值 1.0 keV，边界 0.8 keV。固定电子温度意味着电子在能量交换中起热库作用。</li>
<li><strong>热通量：</strong>离子 <code>pressure_relu_flux</code> 的 <code>critical_gradient=0.1</code>、<code>slope=1.2</code>，模型 <code>noise=0</code>、<code>D_neo=0</code>。给定的是模型参数，不是固定的穿面功率；剖面或几何改变后需重算。</li>
<li><strong>源项：</strong>外加粒子源与热源高度均为零，开启碰撞交换，关闭 α 加热、辐射和湍流交换。电子更热时碰撞向离子传能；温差反号时能量交换方向也改变。</li>
</ul>
<p>当前 IMPS 驱动允许固定密度下的单温或多组分温度演化，要求使用内置源、无噪声的单一 ReLU 模型和固定 VMEC 几何。外部文件通道、逆向求源、SFINCS 通量或原生 DESC 几何应在独立 T3D-lyh 流程中处理。</p>
<h2 id="run">计算：一次固定几何运行</h2>
<p>使用 <a href="io.html#geometry">geometry</a> 生成 <code>stage/next.in</code> 后，确认 <code>stage/</code> 中没有同名结果。在已配置 T3D-lyh 依赖的环境中，从 <code>IMPS/</code> 目录运行：</p>
<pre><code>PYTHONPATH=modules/T3D-lyh python3 -m t3d stage/next.in -l stage/next.out</code></pre>
<p>自动驱动则为每轮写入 <code>transport.in</code> 和当前平衡文件路径，运行后读取 <code>transport.nc</code>。只接受最后一行已接受、诊断完整且使用指定几何的结果，不回退挑选更早的时间点。</p>
<h2 id="balance">输出：功率与变化率</h2>
<p>对每个演化温度的组分，在有效壳层 <i>j</i> 上比较体积积分后的净热源和净流出功率。以向外为正，轴侧穿面功率为零：</p>
<div class="formula" tabindex="0">
<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">
  <mrow><msub><mi>R</mi><mi>j</mi></msub><mo>=</mo>
  <msub><mi>P</mi><mrow><mtext>src</mtext><mo>,</mo><mi>j</mi></mrow></msub><mo>−</mo>
  <mo>(</mo><msub><mi>Q</mi><mrow><mi>j</mi><mo>+</mo><mn>1</mn><mo>/</mo><mn>2</mn></mrow></msub>
  <mo>−</mo><msub><mi>Q</mi><mrow><mi>j</mi><mo>−</mo><mn>1</mn><mo>/</mo><mn>2</mn></mrow></msub><mo>)</mo></mrow>
</math>
</div>
<p>这里的 <i>Q</i> 是穿过整个磁面的功率（W），不是热流密度。<i>R</i><sub>j</sub> 是稳态功率残差；在演化过程中它还对应壳层热能变化，不能直接当作数值误差。</p>
<ul>
<li><code>source_W</code> 和 <code>out_W</code> 分别是有效区域总净源与外侧穿面功率。<code>net_W</code> 是它们的带符号差值。</li>
<li><code>max_shell_imbalance_W</code> 是各有效壳层残差绝对值的最大值。全域残差小，局部仍可能因正负抵消而超限。</li>
<li><code>max_relative_rate_s</code> 是最大壳层相对热能变化率，单位 s<sup>−1</sup>。同时检验逐壳层、全域功率和该变化率后，才接受该组分的稳态。</li>
</ul>
<p>这些数据保存在 <code>transport_metrics.json</code> 的 <code>species_power</code> 中。固定温度组分仍参与<a href="coupling.html#pressure">总热压强</a>，但不作为已求解的能量方程验收。详见<a href="https://yihui-l.github.io/T3D-websites/">T3D 手册</a>和<a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/T3D-lyh">对应源码</a>。</p>
