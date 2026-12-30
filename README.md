# IMPS · 仿星器集成建模程序

**Integrated Modeling Program for Stellarators**

[进入 IMPS 手册](https://yihui-l.github.io/IMPS-websites/)

| 栏目 | 内容 |
| --- | --- |
| [使用手册](https://yihui-l.github.io/IMPS-websites/Source-Code/index.html) | [IMPS框架流程图](https://yihui-l.github.io/IMPS-websites/Source-Code/workflow.html) · [程序下载与编译](https://yihui-l.github.io/IMPS-websites/Source-Code/install.html) · [模块间数据交接](https://yihui-l.github.io/IMPS-websites/Source-Code/ipo.html) |
| [功能介绍](https://yihui-l.github.io/IMPS-websites/Source-Code/index.html#functions) | [正向平衡-输运迭代](https://yihui-l.github.io/IMPS-websites/Source-Code/coupling.html) · [逆向平衡-输运求源](https://yihui-l.github.io/IMPS-websites/Source-Code/inverse.html) · [外嵌优化](https://yihui-l.github.io/IMPS-websites/Source-Code/optimization.html) |
| [程序模块](https://yihui-l.github.io/IMPS-websites/Source-Code/index.html#modules) | [VMEC](https://yihui-l.github.io/IMPS-websites/Source-Code/vmec.html) · [DESC](https://yihui-l.github.io/IMPS-websites/Source-Code/desc.html) · [T3D](https://yihui-l.github.io/IMPS-websites/Source-Code/t3d.html) · [SFINCS](https://yihui-l.github.io/IMPS-websites/Source-Code/sfincs.html) · [IMPS-IO](https://yihui-l.github.io/IMPS-websites/Source-Code/io.html) |

VMEC 与 DESC 是同一层级的平衡求解器。已验证的自动热压强反馈采用 VMEC 与 T3D。逆向求源不推进剖面，外层由 DESC 或 SIMSOPT 设计脚本组织；各分支在同一设计上分别验收。

根目录 `index.html` 是 GitHub Pages 总入口。[Source-Code/](Source-Code/) 存放手册、生成工具和 [IMPS 源码副本](Source-Code/IMPS/)，版本见 [SOURCE_VERSION.md](Source-Code/SOURCE_VERSION.md)。网站和私人源码仓库按[双仓库同步维护说明](Source-Code/IMPS/AGENTS.md)共同更新。

在仓库根目录运行 `python3 -m http.server 8000` 后访问 [本机首页](http://localhost:8000/)。
