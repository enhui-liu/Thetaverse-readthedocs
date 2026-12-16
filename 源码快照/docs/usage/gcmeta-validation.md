# GCMeta development and validation record (2026-11-05)

> **English summary.** This is a historical stage record for the GCMeta import
> prototype, not a completion report for the Framework plan. The detailed record
> below is retained in Chinese for traceability. Current priorities, Sample/MAG
> semantics, L0–L4 status and remaining work are in
> {doc}`../developer/maturity-inventory` and
> {doc}`../developer/thetaspec-freeze-decision`. VF/BGC/defense are not
> first-paper core claims, and GCMeta does not replace the wastewater and
> receiving-water main case.
>
> The stage delivered offline GCMeta import, catalogue objects, several native
> annotation readers and comparison analyses. It did not rebuild the GCMeta
> database, execute every functional layer with real tools or establish complete
> metagenomic coverage. See {doc}`gcmeta-catalogues` for the interface and
> {doc}`../api/catalogue` for the API.

> **历史阶段记录。** 此页的运行结果对应 GCMeta 导入原型，不是 Framework 方案完成报告。
> 最新优先级、Sample/MAG 语义返工、L0–L4 与剩余工作见
> {doc}`../developer/maturity-inventory` 和
> {doc}`../developer/thetaspec-freeze-decision`。VF/BGC/defense 不作为首篇核心主张；
> GCMeta 不替代污水处理—受纳水体主案例。

本次完成的是 **GCMeta 离线连接、目录对象、若干原生注释读取器和比较分析的第一阶段实现**。
它扩展 external reference workflow 所提供的分析骨架，用统一对象连接公共资源与已有专业工具。
它没有重建 GCMeta 数据库，没有完成全部功能层的真实工具运行，也不支持“覆盖整个宏基因组领域”的结论。

接口说明见 {doc}`gcmeta-catalogues`，API 见 {doc}`../api/catalogue`。

## 已实现的内容与边界

| 模块 | 本次实际交付 | 仍缺少的验证或能力 |
| --- | --- | --- |
| `tv.catalogue` | 独立 MAG 身份、多目录归属、全局/目录内物种簇分离、共享/特有物种和 Jaccard；给定基因簇的 core/prevalent/参考集合外基因；功能携带率与可选 Fisher/BH | 不自动做 ANI 或基因序列聚类；不推断抽样独立性；不把目录频率等同于生态环境丰度 |
| `tv.io` | 官方 metadata、单 MAG FASTA/gzip、流式 tar、MD5 和 SHA256；contig 以 MAG 为作用域；保存/重载目录 | 本次真实案例未下载 MAG 归档；只有测试中的小归档执行了 MD5 核验 |
| `tv.metadata` | 明确 ID 对齐、单位验证、缺失值保留、跨目录冲突保留 | 不自动补全/人工整理温度、盐度、pH、压力、BioSample 独立性 |
| `tv.function` | 保留 `tv.enzyme` API；新增 native eggNOG gene/KO/module/pathway/EC/CAZy/COG evidence；稀疏多对多 MAG/基因→功能加权投影 | KO 标签不等于 module completeness；加权 MAG TPM 不自动成为 gene TPM；未新建完整 KEGG 重构引擎 |
| `tv.taxon` | 兼容已有 `tv.taxonomy`；修正 MetaPhlAn/SGB 被归为 strain 的语义 | 未新增分类算法；跨 reference catalogue 的数值验证仍需完成 |
| `tv.mag` | 沿用已有质量、分类、覆盖度工具接口，本次未修改这一主流程 | 尚需固定数据和 reference version 的完整真实 reference workflow |
| `tv.arg` | 沿用既有 reader、adapter、harmonization | 本次没有完成 ARO/drug class/mechanism 的统一证据 schema 或真实 ARG 准确度实验 |
| `tv.cazyme` | dbCAN overview 的 family/subfamily/domain/method 分离，CGC 和 substrate 原生表；修复域坐标误入 family ID 及同一基因在 class 层重复计数 | 当前明确支持 legacy 布局，不能宣称所有 dbCAN 版本；未证明底物利用活性或完成 MAG–CGC–substrate 真实案例 |
| `tv.mge` | 复用 geNomad/PlasmidFinder；IntegronFinder 原生表；标准 IS/ICE/transposon 等区间交换表；同 MAG/contig 的基因–元件区间共定位 | 标准表不是 IS/ICE/transposon 预测器；未新增这些工具的自动执行；共定位不等于转移事件或 Hi-C host linkage |
| `tv.vf` | 独立任务入口，复用 VFDB reader | 未新增 VF caller；尚缺完整的基因/MAG 层标准化和真实验证 |
| `tv.bgc` | antiSMASH `records[].areas` 与 GECCO `clusters.tsv`，一个 region 可有多个产品标签 | 本次新增的是读取器，尚未新增或实测完整 BGC 执行工作流；不代表化合物实际表达 |
| `tv.defense` | DefenseFinder systems 和 PADLOC gene/system CSV；系统与组成基因分开计数 | 尚缺不同工具/model version 的真实执行、交叉一致性和真值验证 |
| `tv.integrate` | 合并时保留全部父事件历史并深复制；保存/重载检查 | 不是完整 provenance DAG、自动重放或外部手动修改的自动追踪 |

`tv.keystone`、`tv.gene_catalogue` 独立工作流、`tv.ai_dataset`、完整 virome、
strain/pangenome、long-read/hybrid、Hi-C、真核 MAG 与多组学扩展均未在本次实现。
目录对象可接收基因簇成员表，不等于已经交付独立的序列级 gene catalogue 建库系统。

## 输入、输出和外部工具

| 输入 | 输出 | 工具与数据的职责 |
| --- | --- | --- |
| GCMeta `*_all_MAGs.metainfo.txt`、可选 FASTA/归档及 MD5 | `Catalogue`；MAG、membership、contig、原始 metadata、冲突记录、完整性状态和 provenance | GCMeta 提供资产；ThetaVerse 校验、组织、组合；不依赖 undocumented API 或网页抓取 |
| antiSMASH JSON / GECCO clusters TSV | BGC region-level evidence | 工具预测；ThetaVerse 保留坐标、产品、概率和计数实体 |
| DefenseFinder systems TSV / PADLOC CSV | defense-system evidence，保留组成基因 | 工具/model 负责检测；ThetaVerse 避免把多个基因重复计成多个系统 |
| dbCAN overview / CGC / substrate | gene-family、gene-CGC 和 substrate-prediction 关系 | 方法分歧保留；不自动把多个预测方法的票数当丰度 |
| native eggNOG annotations + 显式 gene→MAG | 带来源和原生列的标准 evidence | 不从 gene ID 字符串猜 MAG 身份 |
| observation×MAG/基因丰度 + 多对多功能权重 | observation×function，保留稀疏存储和声明单位 | 实现可组合矩阵投影；具体测量单位由研究设计决定 |
| 完整注释覆盖声明 + evidence | genome×feature 携带率/实体计数及比较表 | 无 hits 的完整阴性与未测量分开；正证据本身不能证明完整覆盖 |

## 五类极端环境真实目录案例

输入来自 [GCMeta 官方下载页](https://gcmeta.wdcm.org/download) 的 Acid、Cold、Hot、
Pressure、Saline-alkaline Habitat 五个 all-MAG metadata 文件，共 46,228 条目录归属记录。
按 MAG ID 合并后有 **40,487 个不同 MAG**，4,853 个 MAG 同时出现在多个目录中。
目录不能直接视为互不重叠的独立样本组。

下载页的 metadata 和 MAG 归档 MD5 sidecar 分开提供。
本次保存了五份 metadata 和五份 sidecar，计算了来源 SHA256；未下载归档，
所以 `sequence_archives_verified=false`。sidecar 的存在不代表实际 MAG 文件通过 MD5 检查。
具体 release 未由文件明确给出，保留 unknown，不从 `OTUv1.0` 字符串推断数据库完整版本。

| 目录 | MAG 归属数 | 本地物种簇 | 论文 Fig.4A | 因全局簇冲突排除的 MAG 归属 | 排除后的全局物种簇 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Acid Habitat | 8,428 | 2,680 | 2,680 | 5 | 2,673 |
| Cold Habitat | 12,169 | 4,375 | 4,375 | 46 | 4,369 |
| Hot Habitat | 7,716 | 4,003 | 4,003 | 8 | 3,996 |
| Pressure Habitat | 9,870 | 5,342 | 5,342 | 40 | 5,333 |
| Saline-alkaline Habitat | 8,045 | 3,487 | 3,487 | 14 | 3,484 |

五个 **目录内** 物种簇计数与 [gcMeta 论文 Figure 4A](https://doi.org/10.1093/nar/gkaf1115) 一致。
这验证了字段解释和指定下载快照的目录计数，不能证明功能分析全部复现。

### 真实输入暴露的冲突

54 个 MAG 的 `Total_OTU_id` 和 GTDB taxonomy 在不同目录导出中存在冲突，
其中 9 个的 `Total_OTU_status` 也不一致。例如 `GCMeta_00780069`：

| 字段 | Acid 导出 | Cold 导出 |
| --- | --- | --- |
| `Total_OTU_id` | `gcMeta_totalOTUv1.0_071007` | `gcMeta_totalOTUv1.0_071001` |
| `Total_OTU_status` | representative | member |
| GTDB order | `o__CF-121` | 未分类 `o__` |

这些差异说明当前下载快照不能直接当作全局注释完全一致的单一表。
本次不判断哪一个目录的注释更正确：保留全部原始行和冲突，争议共享字段记为缺失；
比较时显式使用 `missing="exclude"`。每组排除数相加为 113 条目录归属，
对应 54 个不同 MAG。五环境的全局物种比较均限定于这一排除策略。

在一致记录子集中，Hot–Pressure 的全局物种 Jaccard 为 0.2100（共享 1,619，
并集 7,710）。这只是下载目录的描述性重叠，不是显著性、生态因果或算法优越性证据。
各环境的采样量、BioSample 重叠和参考版本仍需控制。

### 可复现输出

`examples/gcmeta_extremes.py` 从离线文件生成：

- `catalogue_summary.tsv`、`global_species_presence.tsv`、`pairwise_species_overlap.tsv`；
- `genomes.tsv`、`metadata_records.tsv`、`metadata_conflicts.tsv`；
- `annotation_status.tsv`、`catalogue.tvmtdata`、`analysis_scope.json`。

项目保存后重新读取并检查 MAG ID 集合不变。metadata-only 案例没有已导入功能层，
`annotation_status.tsv` 因而只有表头；`analysis_scope.json` 对所有目标功能层明确标为
`not_imported`，不把缺失功能填成全零。

## 软件验证与生物学验证的区别

新增测试覆盖 global/local ID、目录重叠与冲突、覆盖分母、完整阴性、实体去重、
Fisher 的独立性/重叠单位限制、MD5 压缩字节、安全流式归档、环境单位、
原生格式、坐标作用域、可手算的多对多投影、dense/sparse 一致性和父来源保留。

eggNOG-mapper、GECCO、DefenseFinder 使用作者仓库中的原生小样例，记录 Git blob identity，
见 `tests/data/annotations/README.md`。这些是文件格式兼容验证，不是本次执行了三个工具。
antiSMASH、PADLOC、dbCAN 和 IntegronFinder 的新增布局目前主要由针对性构造输入验证，
不能宣称所有版本已兼容。详见交付目录中的 JUnit 和验证环境记录。

最终选定回归为 **584 passed、2 skipped、1 deselected**，不是全仓库测试结果。
被排除的是既有 `test_artifact_expands_user_home`：它只修改 `HOME`，
而 Windows 的 `Path.expanduser()` 使用 `USERPROFILE`，同一失败在开发前已观察到。
本次没有修改这段不相关的行为。构建未发布的纯 Python wheel 并隔离安装后，
新增模块的 **52 项测试全部通过**。检查了本次 Python 改动的 Ruff、格式和 diff whitespace。
本机未安装 Sphinx，未执行完整文档站点构建；本次也未修改服务器工作目录。

## 下一步实验及完成标准

| 优先级 | 实验 | 完成标准 |
| --- | --- | --- |
| P0 | external reference workflow reference workflow | 固定真实数据、reads/MAG/gene ID、工具及 reference version；完整跑通；核对中间与最终表；记录失败、资源和重跑行为 |
| P0 | 注释工具实际执行 | 在隔离环境运行 BGC/defense/CGC/MGE 代表工具；记录 executable/model/database version、stdout/stderr、阴性与失败输出；核对原生结果和标准 evidence |
| P0 | 统一语义审计 | ARG 的 ARO/drug class/mechanism、KO/module/pathway、实体单位和 host 关系均有明确 schema、映射来源与歧义策略 |
| P1 | GCMeta 功能案例 | 选择规模可控且有可用序列的代表 MAG；实际下载并核验 MD5；重新统一注释版本；导入 ARG/MGE/CAZyme/BGC/defense；不由 metadata 推断功能 |
| P1 | 环境与抽样设计 | 整理真实温度/pH/盐度/压力及单位；按 BioSample、来源研究和 phylogeny 处理相关性；重叠目录不直接用于独立 Fisher 检验 |
| P1 | 跨工具正确性/可复用性 | 独立脚本或原工具结果作 reference；报告对齐成功率、损失/冲突数量、dense/sparse 误差、保存/重载及参数/reference 变更后的行为 |
| P2 | 新科学扩展 | 完成 ARG–MGE–host 或 CAZyme–substrate 的真实问题和独立验证，再决定是否扩展 keystone、AI-ready dataset 或其他领域 |

iMeta 正式支持清单应依据上述实际证据分级：**已有接口、格式已测、工具已跑、
真实案例已验证**是不同状态。当前新增功能不能直接写成 GCMeta 的完整替代品。
