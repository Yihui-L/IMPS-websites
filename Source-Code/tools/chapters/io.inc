<p><a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/IMPS-IO">IMPS-IO</a> 提供独立文件转换命令。它不启动求解器，也不改变已有的物理结果。以下命令在 <code>IMPS/</code> 下执行，假设已完成<a href="ipo.html#run">固定边界反馈运行</a>，输出使用新路径。</p>
<h2 id="geometry">geometry：平衡文件 → 输运输入</h2>
<pre><code>python3 modules/IMPS-IO/convert.py geometry \
  --equilibrium runs/fixed/equilibrium_initial/wout_imps.nc \
  --template examples/t3d_fixed.in --out stage/next.in</code></pre>
<p>命令在原生 T3D 模板中写入平衡路径与几何选择，并固定本次运行的几何。模板须显式使用 <code>flux_label="torflux"</code>。转换结果是新的 <code>.in</code> 或 <code>.toml</code>，不是几何数据副本。运行前须保证引用的原文件仍在且可读。</p>
<p>若已有 <a href="desc.html">DESC 原生平衡</a>，可改用以下形式。这里选用随 DESC 源码附带的 W7-X 文件，不能把它与前面的 VMEC 结果视为同一候选。<code>--desc-index -1</code> 选取序列最后一项，省略参数则优先采用模板设置。转换时检查文件结构与索引，平衡的物理收敛仍须单独核实。</p>
<pre><code>python3 modules/IMPS-IO/convert.py geometry \
  --equilibrium modules/DESC/desc/examples/W7-X_output.h5 --desc-index -1 \
  --template examples/t3d_fixed.in --out stage/from_desc.in</code></pre>
<p>准备好输入后，在已安装对应依赖的环境中<a href="t3d.html#run">独立运行 T3D-lyh</a>。DESC 路径不经过 VMEC，也不会让自动反馈驱动切换到 DESC。</p>
<h2 id="pressure">pressure：稳态剖面 → VMEC 输入</h2>
<pre><code>python3 modules/IMPS-IO/convert.py pressure \
  --transport runs/fixed/iter_000/transport/transport.nc \
  --equilibrium runs/fixed/equilibrium_initial/wout_imps.nc \
  --case examples/w7x_fixed.toml --out stage/input.next</code></pre>
<p>示例选取第 0 轮输运与实际生成它的初始平衡。命令核对原生输运输入、平衡标识和输运稳态，再按 TOML 的网格及边缘策略<a href="coupling.html#pressure">重建热压强</a>。输出保留 VMEC 原有边界和电流约束，写入<strong>未松弛</strong>的目标压强。它不执行下一轮求解，也不是逆向求源。</p>
<p>该路径面向自动驱动支持的 VMEC 与 T3D 稳态配置。不能把来自另一构型的 <code>wout</code> 与旧的 <code>transport.nc</code> 拼接。自由边界另需确保新工作目录中原生模板引用的 MGRID 仍可用。</p>
<h2 id="handoff">handoff：已收敛的平衡与剖面 → 设计候选</h2>
<pre><code>python3 modules/IMPS-IO/convert.py handoff \
  --run runs/fixed --out stage/export</code></pre>
<p>只导出内层收敛的结果。固定几何对照、失败或未收敛的运行不能作为该命令的输入。将以下文件作为同一份候选交给<a href="optimization.html">外部优化脚本</a>：</p>
<ul>
<li><code>manifest.json</code>：导出完成标志。核对 <code>files_sha256</code> 中的每个文件及 <code>external_sha256</code> 中的外部依赖。正常导出时 <code>inner_status="converged"</code>，<code>optimization_status="not_evaluated"</code>。</li>
<li><code>wout.nc</code>、<code>state.nc</code>：最终平衡及在其上复核的剖面。<code>density</code> 和 <code>temperature</code> 采用组分 × <i>ρ</i> 的维序，单位分别为 m<sup>−3</sup> 和 keV。跨机器读取时依据清单中的相对文件与摘要，不依赖原运行路径。</li>
<li><code>pressure.csv</code>：列名为 <code>s,rho,p_input_Pa,p_target_Pa</code>，比较全域 <i>s</i> 上的平衡输入压强与输运目标压强，单位 Pa。</li>
<li><code>input.imps</code>：相应 VMEC 输入。自由边界还需另配原生输入引用的 <code>coils.nc</code>，导出目录不是可独立运行的完整线圈包。</li>
</ul>
<p>导出只表示通过平衡–输运验收。最终设计是否可接受，取决于同一候选上的优化目标和约束复核。</p>
