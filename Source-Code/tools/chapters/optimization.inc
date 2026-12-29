<p>外层改变设计，内层求该设计的运行状态。优化器选用 <a href="https://desc-docs.readthedocs.io/en/stable/">DESC</a> 或 <a href="https://simsopt.readthedocs.io/en/stable/">SIMSOPT</a>，由设计者指定可变参数、目标、约束及停止条件。</p>
<figure class="scheme route cyclic">
  <figcaption>外层路径：改变设计参数，在新平衡上重算运行状态和优化指标。</figcaption>
  <div class="steps">
    <div class="box equilibrium"><b>01</b><strong><a href="workflow.html">计算平衡</a></strong><small>VMEC 或 DESC</small></div>
    <span class="arrow" aria-label="传递结果"></span>
    <div class="box transport"><b>02</b><strong><a href="#exchange">评估运行状态</a></strong><small>正向迭代或逆向求源</small></div>
    <span class="arrow manual" aria-label="交接输入"></span>
    <div class="box transfer"><b>03</b><strong><a href="#constraints">计算设计指标</a></strong><small>可调用外部程序</small></div>
    <span class="arrow" aria-label="传递结果"></span>
    <div class="box design"><b>04</b><strong><a href="#accept">优化决策</a></strong><small>DESC 或 SIMSOPT</small></div>
  </div>
  <div class="feedback manual"><span>设计有变：更新边界或线圈，返回平衡求解</span></div>
  <div class="key"><span>计算顺序</span><span class="manual">人工或 Agent 交接</span></div>
</figure>
<h2 id="exchange">设计脚本的输入与返回值</h2>
<ol>
<li><strong>输入：</strong>记录候选编号、设计变量及其范围。正向使用<a href="coupling.html">自洽平衡与剖面</a>；逆向使用目标剖面对应的平衡和<a href="inverse.html">所需外源</a>。</li>
<li><strong>处理：</strong>用外部脚本构造目标和约束。设计变量可选固定边界傅里叶系数，也可选自由边界线圈参数，但不能把给定线圈下求出的边界同时当作独立可调量。</li>
<li><strong>输出：</strong>保存该候选的目标、约束值、求解状态和新设计参数。按更新后的设计生成下一份原生平衡输入。线圈几何改变时更新外场模型；使用 MGRID 时须重建真空场表。若只改组电流，核对原表的归一化及分组。</li>
</ol>
<h2 id="pace">优化与输运不必逐步同步</h2>
<p>一次优化试探可以沿用上一候选的压强作为初猜，先筛除不合适的构型。对保留的候选，正向须在新的平衡上复算剖面；逆向须用当前几何和目标剖面重新求源。使用旧压强得到的排序是初筛，不能作为最终物理结论。</p>
<p>建议在外部记录设计编号、平衡文件哈希、剖面来源、迭代序号和目标函数版本。若批量作业乱序返回，以候选编号和文件哈希匹配，不按目录修改时间挑选最新文件。</p>
<h2 id="constraints">按设计任务选取物理约束</h2>
<ul>
<li><strong>源项可达性：</strong>比较可用的加热、供料和排出能力与逆向需求。区分沉积到等离子体的功率与设备输入功率，可将超限量或沉积分布偏差作为约束。</li>
<li><strong>自举电流：</strong>明确采用的模型、径向坐标和电流定义，比较平衡所用电流与自举、外部驱动等分量构成的总电流。仅保留 VMEC 原有电流约束并不构成自洽自举电流闭合。</li>
<li><strong>磁岛：</strong>可先检查旋转变换与关注的有理面的关系。嵌套磁面平衡不能单独给出磁岛宽度；若任务要求限制岛宽，还应采用能分辨相应磁场拓扑的独立诊断。</li>
<li><strong>稳定性：</strong>写明检验的模态、判据、符号、采样范围与分辨率。MHD 平衡力残差小不表示稳定；单一稳定性指标通过也不代表全部模态稳定。</li>
</ul>
<h2 id="accept">同一候选联合验收</h2>
<p>锁定同一套最终设计参数和运行条件，停止改变设计，再进行一次完整复核。</p>
<ol>
<li>正向要在最终几何上通过<a href="coupling.html#stop">平衡–输运收敛判据</a>；逆向要复算外源需求并核查源形及功率是否可达。若要证明目标剖面能够由实际供给维持，需进一步正向复核。</li>
<li>用该平衡和剖面重算全部约束及目标，按外部脚本规定的收敛条件验收。若其中某项改变了电流、边界或压力，再次更新平衡并复核输运。</li>
<li>保留求解日志、约束阈值与实际值。任何必需诊断缺失、求解失败或候选不匹配时，只标注已完成的环节，不报告设计已收敛。</li>
</ol>
