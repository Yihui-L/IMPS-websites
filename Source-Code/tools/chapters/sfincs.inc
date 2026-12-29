<p>SFINCS 在指定磁面上求解漂移动力学方程。可根据分布函数计算新经典粒子通量、能量输运和电流等矩。一次局域求解对应给定的几何、剖面、梯度及径向电场，不能直接代替一条全径向输运剖面。</p>
<h2 id="inputs">输入：为每个磁面准备原生文件</h2>
<ul>
<li><strong>几何：</strong>在 <code>input.namelist</code> 中指定 <code>geometryScheme</code>、相应平衡文件、磁面位置及坐标约定。使用 VMEC 文件前确认编译时已启用所需的 NetCDF 支持。</li>
<li><strong>组分：</strong>依次检查 <code>Zs</code>、<code>mHats</code>、<code>nHats</code>、<code>THats</code> 和梯度的归一化。若从 <code>state.nc</code> 取值，需要先计算所需坐标上的梯度，不能照抄带单位的数组。</li>
<li><strong>电场与碰撞：</strong>明确是给定径向电场，还是按双极性条件寻找电场根。设置碰撞算符与相空间分辨率。多根时记录所选分支与选根依据。</li>
</ul>
<h2 id="run">计算：单个磁面</h2>
<p>本仓库包含 <code>modules/SFINCS/fortran/version3</code>。按运行环境配置 PETSc、HDF5 及编译选项。将可执行文件加入搜索路径后，在仅含本次输入和配套数据的工作目录中运行，例如：</p>
<pre><code>mpiexec -n 4 sfincs</code></pre>
<p>进程数只作示例。分配资源时同时考虑磁面数、电场扫描点数和每次求解的 MPI 进程数。不同作业使用不同目录，以免互相覆盖 <code>sfincsOutput.h5</code>。</p>
<h2 id="moments">输出：先核实矩的定义，再做径向拼接</h2>
<ul>
<li><code>finished</code> 表示程序执行到了结束位置。还需分别检查方程求解是否收敛、电场根是否符合约束、结果是否随网格加密趋稳。</li>
<li><code>particleFlux_vm_psiHat</code> 和 <code>heatFlux_vm_psiHat</code> 是特定径向坐标和漂移分量下的归一化输出。确认所需分量、符号、归一化和磁面几何后，才能与输运的粒子流率或穿面功率比较。</li>
<li><code>FSABjHat</code> 对应归一化的磁面平均电流矩。须区分自举贡献与其他驱动，不能直接当作 VMEC 的环向电流输入。</li>
</ul>
<p>若需要径向剖面，按各磁面实际位置收集通过检查的结果。默认 IMPS 驱动不执行该扫描，也不把结果自动加到 ReLU 通量上。相关文件见<a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/SFINCS">源码及原生手册</a>。</p>
