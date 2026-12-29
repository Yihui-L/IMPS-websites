<p>内层迭代求自洽剖面，外层迭代优化设计。若已知目标剖面，可用逆向求源替代内层演化。</p>
<figure class="scheme overview" aria-label="IMPS 双回路总图">
  <figcaption class="key"><span>模块间数据传递</span><span class="manual">人工或 Agent 核对、改写输入</span><span class="optional">可选外部调用</span></figcaption>
  <div class="assembly">
    <div class="box transport">
      <b>核心输运</b>
      <strong><a href="t3d.html">T3D</a></strong>
      <small><a href="coupling.html">正向演化</a>　<a href="inverse.html">逆向求源</a></small>
    </div>
    <div class="box equilibrium">
      <b>三维平衡</b>
      <strong><a href="vmec.html">VMEC</a> <em>或</em> <a href="desc.html">DESC</a></strong>
      <small>固定边界 / 自由边界</small>
    </div>
    <div class="box design">
      <b>优化</b>
      <strong><a href="optimization.html">DESC <em>或</em> SIMSOPT</a></strong>
      <small>设计变量、目标与约束</small>
    </div>
    <a class="loopname inner" href="coupling.html">内层<br>输运迭代</a>
    <a class="loopname outer" href="optimization.html">外层<br>设计迭代</a>
    <div class="wire over left" aria-label="平衡到输运"><span>磁面几何</span></div>
    <div class="wire under left manual" aria-label="正向输运返回平衡"><span>热压强剖面 · 仅正向</span></div>
    <div class="wire over right manual" aria-label="平衡与输运结果交给优化"><span>平衡与输运结果</span></div>
    <div class="wire under right manual" aria-label="优化返回平衡"><span>更新边界或线圈参数</span></div>
    <div class="extension physics">
      <b>T3D 可调用</b>
      <span>通量：<a href="sfincs.html">SFINCS</a>、GX 等</span>
      <span>源项：BEAMS3D 等</span>
    </div>
    <div class="bypass">
      <b>逆向交接 · 不回写压强</b>
      <span><a href="inverse.html">T3D 求源</a> → 所需外源 → <a href="optimization.html">优化评估</a></span>
    </div>
    <div class="extension measures">
      <b>优化器可调用</b>
      <span>稳定性、磁岛诊断程序</span>
      <span>自举电流计算程序</span>
    </div>
  </div>
</figure>
<h2 id="handoff">正向与逆向的计算顺序</h2>
<dl class="reading-list">
  <div><dt><a href="coupling.html">正向平衡-输运迭代</a></dt><dd>给定源项模型和初始剖面。求平衡 → T3D 演化剖面 → 重建热压强 → 重算平衡。在更新后的几何上重复输运，直到平衡与剖面相容。</dd></div>
  <div><dt><a href="inverse.html">逆向平衡-输运求源</a></dt><dd>给定目标密度和温度。由目标压强求平衡 → T3D 在固定剖面上计算通量和已知源 → 反求所需外源。该设计下不走热压强反馈线。</dd></div>
  <div><dt><a href="optimization.html">外嵌优化</a></dt><dd>将正向自洽剖面或逆向外源需求与平衡一起交给设计脚本。优化器更新边界或线圈后，返回平衡求解器，按所选路径复算。最终在同一设计上检验全部约束。</dd></div>
</dl>
<h2 id="independent">模块接入与交接点</h2>
<ul>
<li><strong>平衡求解器二选一。</strong>VMEC 和 DESC 均可求固定或自由边界平衡。DESC 在优化框中还可扮演另一种角色：调整设计变量，而非只求给定设计的平衡。</li>
<li><strong>橙色连线是交接点。</strong>人工或 Agent 读取上游结果，核对候选、坐标和单位，再写下游原生输入。已有转换可交给 <a href="io.html">IMPS-IO</a>；逐项要求见<a href="ipo.html">模块间数据交接</a>。</li>
<li><strong>虚线框按需接入。</strong>外部求解器需要相容的几何和归一化。选用 T3D 内置模型时，不必调用外部通量或源项程序。</li>
<li><strong>已验证范围。</strong>固定和自由边界下均已验证 VMEC 与 T3D 的正向热压强迭代。DESC 原生平衡可交给 T3D；压强返回 DESC、逆向结果接入优化及外部指标调用由用户或 Agent 组织。</li>
</ul>
