<p>以一个设计候选为起点。输运迭代在给定设计下寻找平衡与剖面的自洽解；优化迭代由外部脚本改变设计。两者可以分别推进，通过平衡和剖面文件交换状态。点击图中的程序名可查看输入与输出。</p>
<figure class="loop-map" aria-label="平衡、输运和优化的两个反馈过程">
  <div class="loops">
    <div class="stage">
      <b>径向输运</b>
      <strong><a href="t3d.html">T3D-lyh</a></strong>
      <small>密度、温度和功率平衡<br>独立诊断：<a href="sfincs.html">SFINCS</a></small>
    </div>
    <div class="exchange">
      <span><span class="visually-hidden">平衡传给输运：</span>磁面几何<i aria-hidden="true"></i></span>
      <span class="forward"><span class="visually-hidden">输运返回平衡：</span>热压强剖面<i aria-hidden="true"></i></span>
    </div>
    <div class="stage eq">
      <b>三维平衡</b>
      <strong><a href="vmec.html">VMEC</a></strong>
      <small>固定边界或自由边界<br>独立求解：<a href="desc.html">DESC</a></small>
    </div>
    <div class="exchange">
      <span class="forward"><span class="visually-hidden">平衡传给优化：</span>平衡与剖面<i aria-hidden="true"></i></span>
      <span><span class="visually-hidden">优化返回平衡：</span>新设计参数<i aria-hidden="true"></i></span>
    </div>
    <div class="stage opt">
      <b>外部优化</b>
      <strong><a href="optimization.html">DESC / SIMSOPT</a></strong>
      <small>用户的 Python 设计脚本<br>目标函数与约束</small>
    </div>
  </div>
  <div class="review"><strong>同一候选联合复核</strong>　平衡残差 · 输运稳态 · 剖面反馈 · 设计约束</div>
  <figcaption>实线框：现有 VMEC–T3D-lyh 驱动。虚线框：外部设计脚本。文件交接见 <a href="io.html">IMPS-IO</a>。</figcaption>
</figure>
<h2 id="handoff">人工或 Agent 操作顺序</h2>
<p>按研究者指定的任务执行以下步骤；单模块任务完成即停，不默认提交优化作业。离线操作见源码中的 <a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/AGENTS.md">AGENTS.md</a>。</p>
<ol>
<li><strong>锁定候选。</strong>为一组设计变量分配唯一编号。记录边界或线圈输入、原生剖面、模块版本和验收阈值。每个候选使用新的运行目录，不覆盖已有结果。</li>
<li><strong>求初始平衡。</strong>用 <a href="vmec.html">VMEC</a> 读取 <code>input.*</code>，自由边界补齐 MGRID 与线圈电流。检查平衡状态后，才把本次的 <code>wout_*.nc</code> 传给输运模块。若已有可信的平衡文件，可直接做单次输运。</li>
<li><strong>在该几何上求稳态输运。</strong>手工运行时用 <a href="io.html#geometry">geometry</a> 指定平衡；自动运行时由驱动写入 <code>transport.in</code>。检查 <a href="t3d.html#balance">功率与剖面变化率</a>，保留 <code>transport.nc</code>。失败时先查原生日志，不把未验收结果当作稳态。</li>
<li><strong>重建压强并更新平衡。</strong>将所有组分的密度和温度转换为全域热压强，仅更新 VMEC 的压强输入。手工运行时可用 <a href="io.html#pressure">pressure</a> 生成未松弛的目标。重算后回到第 3 步，在新几何上复核。<a href="ipo.html#run">一次驱动调用</a>负责第 2–4 步。</li>
<li><strong>交给外部优化器。</strong>按 <a href="io.html#handoff">handoff</a> 导出收敛状态；使用者或 Agent 运行已指定的 DESC 或 SIMSOPT 脚本计算目标与约束。若设计发生变化，建立新候选，更新配置中的 <code>equilibrium.template</code> 及相关路径，返回第 2 步。</li>
<li><strong>决定是否交付。</strong>将最终设计固定，复核其平衡、输运、压强反馈和全部设计指标。只有<a href="optimization.html#accept">同一候选的全部检查</a>通过才能报告稳态设计。否则按失败项重新计算或调整设计。</li>
</ol>
<h2 id="independent">独立模块如何接入</h2>
<ul>
<li><strong>DESC 平衡：</strong>可单独求解，或在外部设计脚本中使用。与 T3D-lyh 串联前，要选择两端都支持的几何格式并核对坐标；当前 IMPS 驱动不能直接切换到 DESC。</li>
<li><strong>SFINCS 新经典诊断：</strong>从同一候选的几何和剖面选取磁面，给出局域梯度和径向电场方案。若结果要参与输运或电流反馈，还需要明确归一化和闭合方式。默认示例不执行此分支。</li>
</ul>
<p>这里的“异步”指设计更新和输运更新的频率可以不同。IMPS 不会监听外部程序、调度并行优化作业，也不会自动在每个输运时间步更新磁面。</p>
