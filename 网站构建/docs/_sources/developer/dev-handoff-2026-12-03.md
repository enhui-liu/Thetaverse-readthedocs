# ThetaVerse dev 分支交接说明

更新日期 2026-12-03。当前工作树在本地 `dev` 分支，基于 `yuan` 的 `bede78f`。本轮没有提交、推送、打 tag、发布 package index 或部署网站。

## 当前定位

项目进入 `dev` preliminary 阶段。第一版不再把全部模块并列展示，而是先完成 MAG 分析主线。包元数据暂时仍为 `0.4.0`，在 owner 授权 release tag 前不改变公开版本号。

ThetaVerse 的核心仍是 relation-aware、provenance-preserving 的宏基因组数据与分析框架。当前教程从成熟的 MAG 报告开始，不声称已经完成从 raw reads 到 MAG 的真实工具流水线。

## 同学写 tutorial 时从哪里开始

推荐先读 `docs/tutorials/mag/index.md`，再按下面顺序使用 notebook。

| 顺序 | Notebook | 要讲清楚的问题 |
| --- | --- | --- |
| 1 | `01-quality-taxonomy.ipynb` | 质量分筛选、high screen、MIMAG evidence 和 pairwise ANI 不是同一个判断 |
| 2 | `02-abundance-comparison.ipynb` | MAG 行如何变成样本行，筛选后分母如何改变相对丰度 |
| 3 | `03-annotation-relations.ipynb` | gene、contig、MAG、function 如何通过 typed relation 连接 |
| 4 | `04-end-to-end.ipynb` | 全链如何导出 evidence bundle、重载 assay 与 artifacts，并核对输入 hash |

四个 notebook 使用同一套合成数据，已真实执行并嵌入输出。图、表、run manifest、retained-MAG abundance assay 和 evidence bundle 都由代码生成。CI 会用 fresh kernel 重跑，并比较提交输出与新输出，不能只改文字不改代码。

## 本轮逻辑变化

旧 tutorial 按 quickstart、objects、diversity、ml 等模块排列，读者需要自己拼出分析路径。新入口按任务推进，先给问题、输入合同、最小代码、输出解读和科学边界。

第一版保留 MAG 主线，把 community、interop、ML、longitudinal 和 public cohort 放到后续路径。SAG、strain、agent、GPU 和 Web 仍是后续扩展。

## 一个必须注意的 API 语义

`tv.pp.filter_features(data, keep=...)` 不是列选择。它会让指定特征无条件保留，但不会删除其他特征。原 `examples/mag.py` 用它筛选高质量 MAG，实际会把所有 MAG 留在丰度表中。

本轮已改成显式列选择 `coverm[:, retained_ids].copy()`。写 tutorial 时不要再次把 `keep` 当成筛选列表。

## 2026-12-04 P0 语义修订

- ANI/AF screening 不再把 aligned fraction 当 gene fraction；`min_gene_frac` 需要显式独立列。
- `examples/mag.py` 统一使用 `docs/tutorials/data/mag`，并检查跨报告 MAG 标识一致。
- tutorial 增加 sample–assembly–contig 链接，MAG trace 可追回 coassembly 和 sample。
- end-to-end bundle 包含 retained-MAG abundance assay、注册 analysis artifacts 和 manifest。
- 丰度输出统一为 percent of retained-MAG TPM。
- MIMAG path-based 限制按 ADR 0089 文档化，并增加回归。
- abundance tutorial 和 manifest 增加最小 statistical contract。

## 2026-12-04 P0.1 与 P1a preflight

- bundle portability 已完成。portable manifest 不含绝对路径，原始路径写入本地 `local_provenance.json` sidecar。
- ANI API naming 已完成。新增 `screen_ani_hits`，旧名保留为 deprecated alias。
- example output-level coherence 已完成。导出表按 retained MAG 对齐，并检查百分比、阈值和 orphan keys。
- 新增 `tools/evidence/mag_preflight.py`，对 short-read single-sample 与 multi-sample profile matrix 做 fail-closed 工具和数据库盘点。
- 本机 P1a preflight 为 `blocked`；八种工具和两个数据库均未发现，没有运行真实 workflow。
- 协议见 `docs/developer/mag-p1a-preflight.md`。

## 数据与输出

合成数据位于 `docs/tutorials/data/mag/`，包括六个 MAG、八个样本、一个 coassembly、十二个 contig、三十六个 CDS、六条 ANI pair 和十二条 CAZyme evidence。数据生成器记录 seed 和 SHA256。

notebook 只读 `data/`，只写 `docs/tutorials/output/mag/`。输出目录已被 gitignore。渲染页面不保留本机绝对路径。

## 当前验证

- 四个 MAG notebook 已执行，代码格全部有 execution count，无 error output。
- fresh-kernel nbmake：4 passed。
- committed output 与新执行输出比较：4 passed。
- 文档快速契约：206 passed；严格 Sphinx build 0 warning。
- P0.1 相关回归：bundle/project 40 passed；ANI/MIMAG/MAG reader 39 passed，1 skipped；example、preflight 与 evidence register 20 passed；I/O 与 core project 286 passed。
- MAG preflight contract：6 passed；本机真实 preflight 为 blocked。
- 本地链接检查：通过。
- 桌面和手机宽度检查：无横向溢出，手机端 axe 无 violations。
- 完整测试套件：P0 前基线 3813 passed，22 skipped。P0 后聚合运行受 Windows legacy subprocess hang 影响；SRA 29 passed、fastp 19 passed、fault recovery 26 passed 已单独复跑，不声称新的完整总数。

## 不能写成已完成的内容

- 真实 assembly、binning、dereplication、classification 和 annotation search。
- 真实工具等价、CAMI 真值评估、外部用户测试和 wastewater 主案例。
- same-MAG membership 等于 confirmed host。
- CAZyme annotation 等于 enzyme activity。
- 合成样本标签支持环境或处理效应。

## 视觉方向

网站已从 teal/navy 改为用户提供设计参考派生的 wine red 技术风格。只使用颜色、字体角色、边框、圆角、阴影和交互 token，没有复制参考项目的 markup、class、logo、插画或字体文件。

修改 `docs/_static/custom.css` 后，除了严格构建，还要检查浅色、深色和手机宽度。当前主色为 `#711e24`，深色模式使用 `#e6a5ad` 与 dark plum 文本。
