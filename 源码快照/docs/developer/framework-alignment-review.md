# Framework 方案对齐审查与返工记录

本报告以用户提供的 [ThetaVerse Framework 完整研究与实施方案](../design/ThetaVerse_Framework_Complete_Plan_CN.md)
为主。原文件保留不动，项目内保存了逐字副本；本地审查目录记录 SHA256 和返工前快照。
**所有改动仅在本地；没有 push、PR、发布、上传服务器或修改服务器工作区。**
方案中的 release、DOI、开放 benchmark 等是未来交付物，不构成本次发布授权。

> 状态更新 2026-11-26。本报告保留冻结前的审计事实，因此下文仍会出现 draft 表述。ThetaSpec 现已冻结为 1.0，已知 draft 通过注册链迁移；决策与证据见 {doc}`thetaspec-freeze-decision`。当前成熟度以 {doc}`maturity-inventory` 为准。

## 核对结论

上一轮工作不是整体方向相反，但存在实质性的优先级和架构偏离，不能只改宣传文字。
尤其是把“增加 GCMeta/注释 reader”放在前面，没有先建立 ThetaSpec 和显式关系层；
此前交付应定位为局部 L1 导入原型，不能等同于方案 Phase 1–4 已完成。

与方案一致、保留的部分：

- 不复制 GCMeta 的数据库和公共服务，不宣称覆盖全部宏基因组；
- 复用成熟工具，保留 taxonomy/enzyme 等既有 API；
- 区分完整阴性和未测量，保留跨目录冲突与原始分数；
- 稀疏多对多功能投影、来源 hash、父事件保留和五环境 metadata 案例仍有价值；
- 没有新增 ARG–MGE–host 预测模型或模型训练。

需要返工的内容：

| 方案要求 | 上一轮事实与偏差 | 本轮处理 | 当前边界 |
| --- | --- | --- | --- |
| §0、§3.2 ThetaSpec 是第一贡献 | 没有正式 entity/relation/evidence 契约，主要是 reader 与自由表格 | 新增 draft schema、Measurement、EntityStore、RelationStore、EvidenceStore、LossReport | `1.0-draft.1`，不是已冻结 ThetaSpec 1.0 |
| §3.3–3.5 宏基因组原生关系对象 | Catalogue 是平行对象，关系主要放 project tables | 将关系组合接入 MuThetaData 的构造、复制、JSON 和原生保存/重读 | 并非所有既有 reader 自动产生 typed entities/relations |
| §1.1、§3.4 Sample 与 MAG 不混同 | Catalogue 把 MAG metadata 写进 sample_metadata；MAG assay 行也参与 samples | typed observation entity；MAG 独立 EntityStore；样本索引排除 MAG | 未声明类型的历史 assay 保持兼容，但不能据此通过严格语义验证 |
| §3.8 ID/外键/坐标 | 只有局部 reader 检查，无统一 endpoint/contig 约束 | 统一检查 canonical ID、entity/evidence/provenance 引用、contig 边界和 assembly scope | 完整命名空间映射、全部 ontology 与适配器覆盖仍需完成 |
| §1.1、§3.5 证据语义 | 简单区间关系已有限定，但没有通用 evidence store | 显式 evidence_type/status；保留工具分数；禁止 predicted_host→observed | 不推断 confirmed host、mobility、HGT 或因果 |
| §3.8 subset/merge | 一般 subset 不理解生物实体关系；var merge 会丢弃冲突字段 | sample/MAG subset 级联；矩阵 merge 拒绝不兼容单位/版本；项目 merge 保留命名空间与冲突 | opaque project tables 是归档输入，不当作活动关系；未自动协调冲突概念 |
| §1.1、§3.8 单位与转换 | unit 主要是自由 uns，转换后可能没有跟随更新 | 显式 entity/type/unit；常用 pp 转换记录 input/output 单位、layer 与 history | 全部既有统计/导出/桥接接口的语义传播尚未审计完成 |
| §3.6 provenance graph | 父事件拼接只是 log，不是关系级依赖图 | 增加独立依赖 DAG、原始输入/DB 节点、祖先查询和 contextual RO-Crate JSON-LD | 不把旧日志猜成依赖；不是 certified Workflow Run RO-Crate 或 exact replay |
| §2.2、§4.3 禁止静默丢字段 | reader 测试主要关注投影后的标准列 | 新接口记录未知版本、未规范字段；dbCAN native table 随项目保存；loss report 可重读 | 尚未完成所有 G0 格式的 100% 字段/round-trip 门槛 |
| §3.9 核心/扩展 | BGC/defense/VF 被优先扩展，容易成为首篇范围 | 保留兼容接口，明确归为 extension；新增机器可读首篇 scope/maturity | 不把命名空间存在写成 L3/L4 支持 |
| §3.10 两条完整 workflows | 14 个局部 recipes 不等于 A/B 完整工作流 | 重置完整 workflow A/B 为 L0；列出缺失链路和正式 profile | 本轮没有假造完整 FASTQ→多层对象或真实外部工具执行 |
| §5 主案例 | 五类极端环境 GCMeta 被放到主要案例位置 | 主案例改回 ≥30 样本的污水处理—受纳水体；GCMeta 为互操作案例 | 尚未确认满足 metadata 条件的主队列，不编造 accession 或样本量 |
| §4.10 成熟度 | 584/52 项测试不能证明生物学与 workflow fidelity | 新增 `framework_inventory()`，完整组件保守分级 | 单元测试、L3 等价验证、L4 真实端到端证据分开 |
| §5.7 GCMeta 目标 API | `core_genes` 名称不完全一致；只输出 species overlap | 增加 `core_prevalent_genes` 兼容入口和 shared/unique MAG 集合 | 五环境 KEGG/ARG/CAZyme 与跨模块真实联合案例仍未完成 |

## 方案逐项约束的落实程度

| §3.8 约束 | 本轮状态 |
| --- | --- |
| 1 实体 ID 唯一 | draft store 强制 (entity_type, canonical ID) 唯一；自然 ID 另存并显式 namespace |
| 2 source/target 存在 | 强制检查，拒绝未报告的 dangling endpoints |
| 3 坐标不超 contig | locus 采用 0-based half-open，并检查边界、所在 contig 与 assembly 一致性 |
| 4 annotation database/version | 未知值进入报告；严格验证不通过；同库冲突版本明确报告 |
| 5 measurement unit | 新 typed assay 必须同时声明实体、测量类型和单位；旧数据不伪造声明 |
| 6 per-sample/coassembly | 明确策略、输入 Sample 关系；共享 coassembly subset 不变成单样本重新组装 |
| 7 subset 级联 | 已覆盖主 subset、subset_samples、MAG subset 的已建模 owner/path；opaque 表不自动猜 scope |
| 8 merge 保留冲突 | 项目级命名空间保留两侧；矩阵级不静默混合单位或数据库概念 |
| 9 prediction 原分数/evidence | 保留原分数与 score_type，不转换为统一概率 |
| 10 loss_report | 已有机器可读结构及新接口传播；旧适配器全覆盖未完成 |
| 11 数据库升级新 lineage | 图节点 ID 不可覆盖，可建立新 DB/run/output 分支；自动执行集成未完成 |
| 12 prediction≠observed | predicted_host 与 external_host_prediction 有显式禁止规则 |
| 13 abundance conversion | 常用 pp 和多对多投影有单位历史；全部转换接口尚未审计 |
| 14 migration 可测可回滚 | 目前拒绝未知 schema 版本；完整 semantic migration registry/rollback **未实现** |

这些验证覆盖的是草案中的明确约束，不等于所有 schema competence questions 或投稿条件已通过。

## 对两条 reference workflows 的重新定位

**A 的正式 profile** 是 manifest→FASTQ validation→fastp→host removal→MetaPhlAn→HUMAnN→
样本对齐→MuThetaData→分析。已有各组件不能替代完整 typed pipeline、DB/container 固定、
原生输出比对、关系构建、provenance 与公开真实数据教程。

**B 的正式 profile** 是 QC→MEGAHIT→mapping/coverage→选定 binner→DAS Tool→CheckM2/GUNC→
GTDB-Tk→Prodigal→ARG/MGE/CAZyme/function→关系对象。
CONCOCT/DAS Tool/MOB-suite 等路径、版本化 typed 输出、完整链路与运行证据仍需补齐。
本轮不把旧 recipes 或服务器历史局部记录升级成这两条 L4 reference workflows。

Docker/Apptainer、Slurm、包含 container/database/schema digest 的完整 cache key、
exact/current-database replay 和 25/50/75% 故障注入也仍是待实现/待验证项目。
旧 runner、统计和绘图操作尚未全部自动接入新 DAG；显式图接口的存在不能证明
“任意主图已自动追溯到原始数据和数据库”。本轮也未完成全部开放 bundle 或 schema rollback。

## 数据和科学案例

G0：已有小型原生格式与本轮关系语义用例，尚未形成方案要求的全部 fixture 目录、
expected entities/relations、loss report、checksums 和跨格式 conformance corpus。

G1：已有数值单元测试，不能替代统一设置下的 scikit-bio/external artifact framework/vegan/official R method implementations
参考比较与预设容差、Procrustes、Monte Carlo、FDR/power 门槛。

G2/G3：至少三类 CAMI 和两套 mock 验证仍待执行。本轮没有启动服务器任务、
下载大规模数据或把未知真值当作基准。

G4：尚未证明 10^5×10^5 稀疏矩阵及大规模 relation 查询的性能。
新增项目 merge 的测试禁止稀疏矩阵意外 densification；关系层目前仍在内存 pandas 上执行。
JSON convenience export 仍会物化稀疏矩阵，不能用作大规模交换路径；原生保存维持 CSR。

G5：主科学故事必须按 sample 作为统计单位，控制 site/season/batch/depth/treatment，
处理 coassembly 与采样依赖，加入 housekeeping 和随机关系负对照，并报告 effect size/CI。
本轮尚未建立满足这些条件的真实城市水系统队列。

GCMeta 的五环境 metadata 案例保留为输入/计数/冲突检查证据。
46,228 条成员记录、40,487 个 MAG 与 54 个冲突 MAG 的旧结果属于历史运行；
不把它描述为本轮已完成 KEGG/ARG/CAZyme 全功能案例。新版对象另有本地输出和 scope 标记。

## 返工后的开发顺序

1. 冻结首篇范围与 L0–L4 证据规则，本地审查通过后再决定发布。
2. 扩展并审查 ThetaSpec draft：字段字典、ontology、version、scope、migration、conformance。
3. 将正式 readers 统一接入 typed stores 与 loss report，完成 relation-aware 对象的开放交换。
4. 完成 A/B 两条参考工作流及 container/database registry、cache/replay。
5. 按 E1–E9 分别交付 schema、I/O、数值、CLI fidelity、CAMI/mock、性能、恢复与可用性证据。
6. 建立主污水—受纳环境样本案例，再完成 GCMeta/MGnify 外部互操作。

不是用新增 API 数量替代上述步骤。原有扩展接口保留兼容，不再驱动首篇的核心开发。

## 本地审查入口

本轮选定源码回归：**974 passed、4 skipped、1 deselected**。
排除项是开发前已有的 Windows `HOME`/`USERPROFILE` fixture 差异；没有修改该不相关测试以求全绿。
API 文档覆盖：**69 passed**（其余文档测试未在这一命令中执行）。
本地未发布 wheel 构建、隔离安装后，关系与原子保存用例 **34 passed**。
Ruff 和 whitespace 检查通过。完整 Sphinx 站点未构建，也未执行任何服务器/容器/HPC benchmark。
保存测试暴露的 Windows 临时 directory access/sharing lock 加入有限重试；
另外验证持续失败仍抛错并恢复旧结果。这只覆盖原子保存，不代替完整 E8 故障注入。

- 权威方案：`docs/design/ThetaVerse_Framework_Complete_Plan_CN.md`。
- 实现：`core/spec.py`、`core/relations.py`、`core/lineage.py`，对象与 persistence 集成。
- 跨层查询/合并：`integrate/_relations.py`、`integrate/_project_merge.py`。
- 用例：`tests/test_thetaspec_relations.py`；它只覆盖一部分 E1/E2/E7，不等于完整 conformance suite。
- 首篇范围：`capabilities.framework_inventory()`；旧 40 行 external reference workflow 对照是补充接口清单。
- 返工前 snapshot、权威文档 hash、最新测试和本地演示输出：项目旁的审查目录。

所有旧实现结果保留可追溯性。报告不会把后续尚未完成的工作写成已经完成，也不会从文档中的发布清单推断上传授权。
