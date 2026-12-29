<p>SFINCS 在指定磁面上求解漂移动力学方程，从粒子分布函数计算新经典粒子通量、能量通量和电流。要获得径向剖面，需在多个磁面上分别求解。</p>
<h2 id="inputs">输入：磁面与局域剖面参数</h2>
<p>在 <code>input.namelist</code> 中指定磁场几何文件、磁面位置、各组分的电荷与质量、密度和温度及其径向梯度。将这些量转换为所选坐标下的归一化输入，设置碰撞算符与速度空间分辨率。</p>
<h2 id="run">计算：单磁面新经典输运</h2>
<p>给定径向电场求解，或按双极性条件寻找电场根。若存在多个根，记录所选分支和依据。分别检查方程残差、电场根与网格收敛。</p>
<h2 id="moments">输出：通量和电流矩</h2>
<p>从 <code>sfincsOutput.h5</code> 提取各磁面结果，按物理用途分别处理：</p>
<ul>
<li><strong>输运：</strong>核对通量分量、径向坐标、正方向和单位后，将新经典贡献交给 <a href="t3d.html">T3D</a>，避免重复计入。</li>
<li><strong>平衡与优化：</strong>区分自举与其他驱动的电流，转换为所需电流定义。归一化磁面平均量 <code>FSABjHat</code> 不能直接作为 VMEC 环向电流剖面。</li>
</ul>
<p><a href="https://github.com/Yihui-L/IMPS-websites/tree/main/Source-Code/IMPS/modules/SFINCS">SFINCS 源码与原生手册</a></p>
