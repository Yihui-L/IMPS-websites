# IMPS 源码版本

[IMPS/](IMPS/) 是开发仓库 `Yihui-L/IMPS-docs` 的实际源码副本，无需访问私有仓库即可阅读。本文档和演示输入面向本页锁定的模块版本，非上游的滚动开发版。

| 项目 | 版本 |
| --- | --- |
| 来源 | `IMPS-docs` · `main` · `IMPS/` |
| 来源提交 | `2860624abead71b7ea5faffa697be30fd67b054a` |
| Git 源码树 | `8bb883f62ac8fb932372a95182c42cedbd550fec` |
| 本仓库 | `IMPS-websites` · `main` · `Source-Code/IMPS/` |

[模块来源、许可证与上游版本](IMPS/modules/README.md) · [构建说明](IMPS/modules/VMEC/IMPS-BUILD.md) · [验证记录](IMPS/tests/VALIDATION.md) · [离线交接](IMPS/AGENTS.md)。

VMEC-lyh 基于 a435182，三份需另行授权核实的 LIBSTELL 例程不在两仓库中；构建脚本只从用户提供的匹配源码复制到独立的构建目录。T3D-lyh 与 SFINCS-lyh 分别对应其已公开的源码树；DESC 来自 0.17.4 官方源码发行包。MGRID、运行目录与外部设计脚本不属于此副本。

维护时先更新源码库，再导出同一提交的源码目录；核对 `git rev-parse HEAD:IMPS` 与网站仓库 `git rev-parse HEAD:Source-Code/IMPS` 完全相同。文档源文件在 [tools/chapters/](tools/chapters/)；从网站根目录运行：

```sh
python3 Source-Code/tools/build_book.py
python3 Source-Code/tools/build_book.py --check
```
