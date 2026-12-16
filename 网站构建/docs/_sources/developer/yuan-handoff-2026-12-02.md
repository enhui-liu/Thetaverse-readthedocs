# ThetaVerse yuan 分支交接说明

更新日期 2026-12-02。本分支用于内部 review、 tutorial 准备和后续开发，不是公开发布分支。当前没有推送 tag、发布 package index、部署网站或修改 DNS。

## 这个项目是什么

ThetaVerse 是一个 relation-aware、provenance-preserving 的宏基因组分析框架。核心不是堆叠工具数量，而是用统一对象表达 sample、MAG、contig、gene、taxon、function、ARG、MGE 等实体，以及它们之间的关系、证据、单位、数据库版本和分析来源。

当前主要对象：

- `ThetaData`：sample × feature 表。
- `SparseThetaData`：稀疏矩阵与 backed 访问。
- `MuThetaData`：多 assay、实体、关系、证据和 provenance 的项目级对象。
- ThetaSpec 1.0：已冻结的语义契约，已知 draft 版本通过注册链迁移。

## 本轮新增内容

### Package 与发布工程

- 修复 `full` extra 的 Zarr 2/3 依赖冲突。
- 补齐 Windows、clean wheel、clean sdist 和 source-tree-external 测试。
- 固定 PEP 517 构建依赖。
- 新增 release verifier，检查 wheel/sdist、干净安装、smoke、`pip check`、CycloneDX 1.6 SBOM、`pip-audit`、SHA256 和 source identity。
- package index workflow 拆成 read-only build 与 OIDC publish 两个 job。
- sdist 不再包含缺少支撑文件的测试目录；evidence harness、模板和 E5 fixtures 保留。

### 文档与 tutorial

- 首页、API、安装、ThetaSpec、evidence 和 changelog 已重整。
- 任务型 tutorial 入口见 `docs/tutorials/index.md` 和 `tutorials/README.md`。
- Notebook 统一了 cell ID、因果表述和跨页链接。
- 增加 Windows PowerShell 安装示例。
- 本地链接检查现在覆盖 `{doc}`、toctree 和普通 Markdown links。

### 可执行证据工具

- E4：synthetic fastp 三路 contract harness，覆盖 direct CLI、`FastpRunner` 和独立 baseline。
- E5：synthetic CAMI profile evaluator parity，覆盖 precision、recall、F1、L1、UniFrac 和异常输入。
- E9：外部用户 study pack 与 fail-closed preflight。
- Wastewater：metadata readiness checker 与 H1–H4 preregistration 模板。

这些工具只提供软件合同或研究准备证据，不是生物学验证。

## 建议的 tutorial 顺序

如果同学要从这里开始写 tutorial，建议按任务推进，不要从完整 API 列表开始：

1. `docs/get_started/introduction.md`：项目定位和第一个分析。
2. `docs/tutorials/quickstart.ipynb`：安装、导入、 diversity 和基础作图。
3. `docs/tutorials/objects.ipynb`：`ThetaData`、`SparseThetaData`、`MuThetaData` 的区别。
4. `docs/tutorials/io.ipynb`：外部表格和工具输出导入。
5. `docs/tutorials/diversity.ipynb`：alpha/beta diversity 与组间检验。
6. `docs/tutorials/integrate.ipynb`：跨 assay 关联与关系查询。
7. `docs/tutorials/project.ipynb`：项目级关系、证据和 provenance。
8. `docs/tutorials/end_to_end.ipynb`：把多个模块串成完整任务。

写 tutorial 时应优先使用仓库内 synthetic fixtures。真实外部工具和数据库单独安装，不要把 reader test 或 synthetic harness 写成真实工具验证。

## 本地验证摘要

- 完整测试：3797 passed，22 skipped。
- 文档测试：210 passed。
- Evidence harness：93 passed。
- Release/constraint helper：24 passed。
- Wheel：212 files；sdist：245 files，0 个测试文件。
- `pip-audit`：wheel 环境 5 个依赖已审计，ThetaVerse 因未上 package index 允许 skip；69 个发布工具包无已知漏洞。
- 统一 website build、Ruff、actionlint、本地链接和稳定约束漂移检查均通过。

## 当前明确未完成

- `pixi.lock` 仍是旧版本，必须在 Linux 上重新生成。
- source repository 公共仓库、documentation hosting 和 package index 尚未由 owner 激活。
- E4 真实工具等价、E5 CAMI 真值评估、E9 外部用户测试仍未完成。
- Wastewater 主案例尚无满足条件的真实队列。
- 本分支不代表 0.4.0 已公开发布。

## 从 yuan 分支安装

需要先由 owner 给阅读者仓库权限。拿到权限后：

```bash
git clone --branch yuan https://github.com/PKU-EMBL/ThetaVerse.git
cd ThetaVerse
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -c constraints/python312-stable.txt -e '.[plot]'
```

Windows 建议把仓库放在纯 ASCII 路径。完整科学栈使用 `.[full]`，开发环境使用 `.[dev]`。
