# IMPS 仿星器集成建模

[进入 IMPS 手册](https://yihui-l.github.io/IMPS-websites/)

| 栏目 | 内容 |
| --- | --- |
| [使用手册](https://yihui-l.github.io/IMPS-websites/Source-Code/index.html) | 求解器分工、模型范围与独立运行 |
| [IMPS框架流程图](https://yihui-l.github.io/IMPS-websites/Source-Code/workflow.html) | 从设计候选到平衡、输运、优化及联合复核，供人工或 Agent 交接 |
| [运行与输入参考](https://yihui-l.github.io/IMPS-websites/Source-Code/ipo.html) | TOML、原生输入、文件路径与验收记录 |
| [平衡–输运迭代](https://yihui-l.github.io/IMPS-websites/Source-Code/coupling.html) | 热压强反馈、剖面映射与稳态判据 |
| [外部优化与联合复核](https://yihui-l.github.io/IMPS-websites/Source-Code/optimization.html) | DESC 或 SIMSOPT 更新设计后的复算要求 |
| [IMPS-IO · 数据转换](https://yihui-l.github.io/IMPS-websites/Source-Code/io.html) | 几何传递、压强重建及优化候选导出 |

当前自动闭环覆盖 VMEC 与 T3D-lyh 的稳态热压强反馈。外层优化、稳定性、磁岛与自举电流约束需由用户选择并验证；本网站未发布优化后的装置方案。自由边界算例所需线圈场另备。

根目录 `index.html` 是 GitHub Pages 总入口。[Source-Code/](Source-Code/) 存放手册、生成工具和 [IMPS 源码副本](Source-Code/IMPS/)，版本见 [SOURCE_VERSION.md](Source-Code/SOURCE_VERSION.md)。在仓库根目录运行 `python3 -m http.server 8000` 后访问 [本机首页](http://localhost:8000/)。
