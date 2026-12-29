<p>本页按输入、计算、输出（IPO）说明如何运行已接通的 VMEC–T3D-lyh 稳态反馈。以下命令在源码目录 <code>IMPS/</code> 中执行。网站仓库对应 <code>Source-Code/IMPS/</code>。</p>
<h2 id="environment">准备运行环境</h2>
<ul>
<li><strong>驱动：</strong>使用 Python 3.11 或更高的兼容版本和独立环境，按 <a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/requirements.txt">requirements.txt</a> 安装驱动与 ReLU 算例依赖。确认实际环境中可导入 <code>adios2</code>。启动器默认调用 <code>python3</code>，可用 <code>IMPS_PYTHON</code> 指定解释器。</li>
<li><strong>VMEC：</strong>将兼容的 <code>xvmec2000</code> 放入 <code>PATH</code>，或指定可执行文件路径。若需自行编译，请按 <a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/modules/VMEC/IMPS-BUILD.md">IMPS-BUILD.md</a> 提供三份有权使用的 LIBSTELL 例程，并设置 <code>IMPS_LIBSTELL_SRC</code>。源码副本未分发这三份文件。</li>
<li><strong>独立计算：</strong>使用 DESC、SFINCS 或外部优化时，按对应模块的环境要求另行准备。默认 ReLU 示例不调用这些程序。</li>
</ul>
<pre><code>python3 -m pip install -r requirements.txt
python3 -m unittest discover -s tests</code></pre>
<h2 id="inputs">输入：一份 TOML，两个原生模板</h2>
<p><a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/examples/w7x_fixed.toml">examples/w7x_fixed.toml</a> 负责流程控制。<code>input.w7x_imps</code> 定义平衡，<code>t3d_fixed.in</code> 定义物种、源项、通量和时间推进。此示例借用 W7-X ReLU 的物理设置，平衡与停止条件不等同于官方原算例。</p>
<div class="table-wrap" role="region" tabindex="0" aria-label="顶层 TOML 参数">
<table>
<thead><tr><th scope="col">表</th><th scope="col">参数与示例值</th><th scope="col">物理或计算含义</th></tr></thead>
<tbody>
<tr><th scope="row">workflow</th><td><code>max_iterations=12</code></td><td>最多更新平衡 12 次；不计初始求解。最后一次更新后仍需复算输运。</td></tr>
<tr><th scope="row">workflow</th><td><code>pressure_relaxation=1.0</code></td><td>压强松弛因子，范围 (0, 1]。取 1 使用完整反馈。</td></tr>
<tr><th scope="row">workflow</th><td><code>pressure_rtol</code>、<code>profile_rtol</code>、<code>geometry_rtol</code> 均为 <code>3e-4</code></td><td>未松弛压强、相邻轮剖面和几何变化的相对容差。自由边界还检查 LCFS 位移。</td></tr>
<tr><th scope="row">equilibrium</th><td><code>backend</code>、<code>template</code>、<code>executable</code></td><td>选择 <code>vmec_fixed</code> 或 <code>vmec_free</code>，提供原生模板与可执行程序。自由边界可附 <code>mgrid_sha256</code>。</td></tr>
<tr><th scope="row">equilibrium</th><td><code>threads=1</code>、<code>timeout_s=300</code></td><td>单次 VMEC 调用的线程数与超时秒数。</td></tr>
<tr><th scope="row">transport</th><td><code>backend="t3d"</code>、<code>template</code>、<code>source_tree</code></td><td>原生输运输入和代码树。默认沿用驱动的解释器，可用 <code>python</code> 和 <code>dependency_path</code> 指定解释器与附加依赖目录。</td></tr>
<tr><th scope="row">transport</th><td><code>balance_rtol=1e-5</code>、<code>balance_atol_W=0.01</code></td><td>各演化组分逐壳层和全域的相对及绝对功率容差。</td></tr>
<tr><th scope="row">transport</th><td><code>rate_atol_per_s=1e-3</code>、<code>timeout_s=300</code></td><td>相对热能变化率上限（s<sup>−1</sup>）与单次输运调用超时（s）。</td></tr>
<tr><th scope="row">pressure</th><td><code>grid_points=65</code>、<code>edge_pressure_pa=0.0</code></td><td>全域控制点数（整数 9–100）与 LCFS 压强（Pa）。</td></tr>
<tr><th scope="row">pressure</th><td><code>axis="flat_to_first_node"</code>、<code>outer="pchip_to_edge"</code></td><td>轴心常压补齐，边缘通过保形插值连接给定端点。见<a href="coupling.html#extension">压强映射</a>。</td></tr>
</tbody></table>
</div>
<p>模板、源码目录及附加依赖的相对路径从顶层 TOML 所在目录解析。可执行文件名不含斜杠时搜索 <code>PATH</code>，相对文件路径则按 TOML 所在目录解析。<code>--out</code> 相对于启动位置，必须指向尚不存在的目录。</p>
<h2 id="run">计算：对照运行与反馈运行</h2>
<p>先检查入口。按需要运行固定几何对照或完整反馈，二者互不依赖。</p>
<pre><code>./run-imps --help
./run-imps examples/w7x_fixed.toml --fixed-geometry --out runs/frozen
./run-imps examples/w7x_fixed.toml --out runs/fixed
python3 tools/verify_run.py runs/fixed</code></pre>
<p><code>--fixed-geometry</code> 仅在初始平衡上运行一次输运。固定边界与固定几何不同：指定 LCFS 形状不妨碍热压强改变内部磁面。</p>
<p>自由边界仅提供顶层 TOML，须自行在 <code>examples/w7x_eim_free/</code> 准备 <code>input.w7x_eim</code> 与匹配的 <code>mgrid_w7x_bmw.nc</code>。核对 <a href="vmec.html#input">线圈条件</a>、路径与文件校验值后再执行。自由边界不能套用固定边界的谱系数不变检查。</p>
<pre><code>./run-imps examples/w7x_eim_free.toml --out runs/free
python3 tools/verify_free_run.py runs/free</code></pre>
<p>在原始运行位置执行验收，勿用 <code>python -O</code> 禁用检查。实际运行结果依赖外部可执行程序、输入与容差。</p>
<h2 id="outputs">输出：先看状态，再取数据</h2>
<ul>
<li><strong>运行目录：</strong><code>case.toml</code>、<code>inputs.json</code> 和 <code>software.json</code> 记录配置及来源。<code>convergence.csv</code> 每行对应一轮输运及反馈检查。</li>
<li><strong>原生文件：</strong><code>equilibrium_initial/</code> 保存初始求解；<code>iter_*/transport/</code> 保存输入、日志及 <code>transport.nc</code>。若该轮需要重算平衡，输出在该轮的 <code>equilibrium_update/</code>。</li>
<li><strong>交换状态：</strong><code>iter_*/state.nc</code> 记录几何标识、组分剖面和两种压强，<code>transport_metrics.json</code> 记录功率验收。几何文件可能来自上一轮的更新目录。</li>
<li><strong>结论：</strong><code>result.json</code> 的 <code>converged</code> 表示内层已通过；<code>fixed_geometry_only</code> 仅为对照；<code>failed</code> 或无完整结果时检查原生日志。下一步见<a href="io.html#handoff">候选导出</a>。</li>
</ul>
