<p>DESC 可用于独立求解三维 MHD 平衡，也可在外部 Python 设计脚本中组织目标、约束和优化。两种用法需要分别验收。当前 IMPS 的自动平衡–输运迭代使用 VMEC，不能将顶层 <code>backend</code> 改为 <code>desc</code> 来替换。</p>
<h2 id="equilibrium">独立平衡：原生输入到 HDF5</h2>
<ol>
<li><strong>输入：</strong>按 <a href="https://desc-docs.readthedocs.io/en/stable/">DESC 手册</a> 准备原生平衡输入，包括边界、磁通、压强、电流或旋转变换，以及径向和角向分辨率。</li>
<li><strong>求解：</strong>在装有对应版本的独立环境中运行原生程序。以下文件名仅作示意，使用前准备 <code>case.desc</code> 并选择空的输出目录。</li>
</ol>
<pre><code>desc --help
desc case.desc --output equilibrium.h5</code></pre>
<p>未指定 <code>--output</code> 时，命令行默认在输入路径后追加 <code>_output.h5</code>。使用延拓序列时要确认选取的是已完成的目标阶段。检查力平衡残差、磁面嵌套性和分辨率敏感性，不能仅依据检查点文件选取结果。</p>
<h2 id="design">外部设计：目标与约束</h2>
<p>在外部脚本中载入平衡，指定可变参数、约束、目标和停止准则。若目标使用输运计算得到的压强，须在对应的归一化磁通坐标上重建剖面，并注明电子、离子及其他压强分量的处理。设计改变后，按照<a href="optimization.html#exchange">交接流程</a>复核。</p>
<h2 id="compatibility">与其他模块衔接</h2>
<ul>
<li>原生 <code>.h5</code> 平衡不是 VMEC <code>wout</code>。可用 <a href="io.html#geometry">IMPS-IO 的 geometry 命令</a>选择平衡序列中的一项，再调用 T3D-lyh 的原生 DESC 几何接口。不能只改扩展名。</li>
<li>若返回 VMEC 自动链路，需要一份表达新设计的原生 <code>input.*</code>。逐项核对场周期数、坐标手性、傅里叶约定、磁通方向、压强及电流约束。</li>
</ul>
<p>源码：<a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/DESC">modules/DESC</a>。原生命令行入口为 <code>desc/__main__.py</code>，输入解析位于 <code>desc/input_reader.py</code>。</p>
