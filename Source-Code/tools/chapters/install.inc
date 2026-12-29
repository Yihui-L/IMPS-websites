<p>各模块独立安装，按计算任务选用。已有兼容的 VMEC 或 SFINCS 可执行文件时，直接检查其路径即可。以下命令适用于 Linux 和 Bash。</p>
<h2 id="download">下载源码</h2>
<pre><code>git clone --depth 1 https://github.com/Yihui-L/IMPS-websites.git
cd IMPS-websites/Source-Code/IMPS</code></pre>
<p>以下各节均从此目录开始。运行前请将 <code>/path/to/…</code> 替换为本机路径。各模块的版本、来源和许可证见<a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/modules/README.md">源码清单</a>。</p>
<h2 id="python">T3D 与 IMPS-IO</h2>
<p>推荐 Python 3.12。创建独立环境，安装无图形界面的输运与数据转换依赖。<a href="t3d.html">T3D</a> 直接从源码加载，<a href="io.html">IMPS-IO</a> 无需单独编译。</p>
<pre><code>python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
PYTHONPATH="$PWD/modules/T3D-lyh" python -m t3d --help
python modules/IMPS-IO/convert.py --help</code></pre>
<p>两条帮助命令分别列出 T3D 的输入参数和 IMPS-IO 的转换命令。新开终端后，先重新激活环境。</p>
<h2 id="desc">DESC</h2>
<p>需要求解 <a href="desc.html">DESC</a> 平衡、读取其原生平衡或运行 DESC 优化脚本时，在对应的 Python 环境中安装随附源码。T3D 若直接读取 DESC 平衡，两者应安装在同一环境中。</p>
<pre><code>python -m pip install ./modules/DESC
python -m pip check
python -c "import desc, jax; print(desc.__version__, jax.devices())"</code></pre>
<p>核对 DESC 版本为 <code>0.17.4</code>，并确认 JAX 识别的计算设备。GPU 环境需另行配置相容的驱动和 JAX 后端。</p>
<h2 id="vmec">VMEC</h2>
<p><a href="vmec.html">VMEC</a> 的 CPU 构建需要 GNU Make、GCC/gfortran、Open MPI、OpenBLAS、ScaLAPACK 和 NetCDF-Fortran。按<a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/modules/VMEC/IMPS-BUILD.md">构建说明</a>另备三份有权使用的同版 LIBSTELL 例程。脚本会核对文件摘要，构建目录必须是仓库外尚不存在的新路径。</p>
<pre><code>export IMPS_LIBSTELL_SRC=/path/to/VMEC-lyh/LIBSTELL/Sources
vmec_build=/path/to/new-vmec-build
./modules/VMEC/build_cpu.sh "$vmec_build" release
export PATH="$vmec_build/bin:$PATH"
command -v xvmec2000</code></pre>
<h2 id="sfincs">SFINCS</h2>
<p><a href="sfincs.html">SFINCS</a> 使用 Fortran v3。以下采用随附的 <a href="https://github.com/Yihui-L/IMPS-websites/blob/main/Source-Code/IMPS/modules/SFINCS/fortran/version3/makefiles/makefile.lyh_art">lyh_art 编译配置</a>，要求 <code>mpifort</code> 可用，PETSc、HDF5、NetCDF 及其 Fortran 接口可在同一安装前缀下找到，并能链接 LAPACK 和 BLAS。若库路径不同，先调整构建副本中的编译配置。</p>
<pre><code>export PETSC_DIR=/path/to/dependency-prefix
export SFINCS_SYSTEM=lyh_art
sfincs_build=$(mktemp -d)
cp -a modules/SFINCS/fortran/version3 "$sfincs_build/"
make -C "$sfincs_build/version3"
export PATH="$sfincs_build/version3:$PATH"
command -v sfincs</code></pre>
<p>此例在临时目录编译。长期使用时请保留可执行文件及其动态库。路径和导入检查只确认程序入口可用；正式计算前还需用对应模块的原生输入检查输出和收敛状态。</p>
