# ThetaVerse Framework 完整研究与实施方案

> **版本定位：Framework-only**
>
> 本方案仅包含统一数据对象、关系语义、参考工作流、分析模块、互操作性与 provenance。
> **不包含模型训练、ARG–MGE–host 概率预测或任何新的机器学习模型。**

---

## 0. 项目总览

### 0.1 推荐论文题目

**iMeta 版本**

> **ThetaVerse: A relation-aware and provenance-preserving Python framework for unified metagenomic analysis**

**Genome Biology / Cell Genomics 冲刺版本**

> **ThetaVerse establishes a metagenomics-native relational data framework for interoperable and reproducible analysis**

### 0.2 一句话定位

> **ThetaVerse 是一个面向宏基因组数据的关系感知、模块化、可追溯 Python 框架，用统一数据对象连接上游工作流、异构工具输出、下游统计分析和真实生物学解释。**

### 0.3 论文边界

ThetaVerse 不应被描述为：

- 完成整个宏基因组领域所有任务的万能平台；
- 现有平台或公共数据资源的替代品；
- 新的 assembler、binner、ARG annotation model 或 host-prediction model；
- 仅依靠“支持工具更多”形成创新的软件集合；
- 把 reader、adapter 或外部工具调用等同于生物学方法学验证。

项目长期愿景可以描述为“面向宏基因组的关系感知分析框架”，但论文科学定位应使用“metagenomics-native relational data and analysis framework”。

### 0.4 五项核心贡献

1. **ThetaSpec**：定义宏基因组实体、关系、证据、测量单位和数据库版本语义；
2. **ThetaData / SparseThetaData / MuThetaData**：统一组织 taxonomy、function、MAG、ARG、MGE 和 CAZyme；
3. **两条 reference workflows**：read-based taxonomy/function 与 assembly–binning–MAG；
4. **模块化分析体系**：从预处理、统计到跨层关系查询和可视化；
5. **可复现基础设施**：版本、参数、checksum、缓存、恢复、容器和结果 lineage。

---

# 1. 科学问题是什么

## 1.1 核心痛点

### 痛点一：工具输出碎片化

MetaPhlAn、Kraken2/Bracken、HUMAnN、GTDB-Tk、CheckM2、GUNC、RGI、AMRFinderPlus、geNomad、MOB-suite、dbCAN 等工具分别产生 TSV、CSV、BIOM、QZA、GFF、FASTA、JSON 或数据库特异格式。

一个项目通常需要维护 sample abundance、taxonomy、contig FASTA、gene coordinates、MAG membership、ARG/MGE/CAZyme annotation、环境 metadata，以及工具日志和参数。

### 痛点二：多层生物实体关系容易丢失

传统 sample×feature table 不能稳定表达：

~~~text
Sample → Assembly → Contig → Gene
Contig → MAG
MAG → Taxon
Gene → Function
Gene → ARG
ARG → MGE region
MGE/Contig → Candidate host MAG
~~~

这些关系通常依赖字符串 ID 和多个 TSV 临时连接，容易产生 ID 不一致、重复、悬空关系和错误聚合。

### 痛点三：证据语义被混淆

以下结论并不等价：

- ARG 和 MGE 位于同一 contig；
- ARG 和 MGE 被分到同一 MAG；
- ARG 与某个宿主在多个样本中共丰度；
- 外部工具预测了 MGE host；
- long-read 或 Hi-C 提供了物理连接证据。

ThetaVerse 必须保留这些证据类型，不能将其统一写成未经限定的“ARG–MGE–host association”。

### 痛点四：测量单位和数据库版本缺少约束

read count、coverage、TPM、CPM、relative abundance 和 presence/absence 经常被混合。每个 feature 和 relation 因此需要记录 measurement type、unit、tool/version、database/version、parameters、checksum、evidence type 和 provenance。

### 痛点五：工作流可运行不等于结果可复用

ThetaVerse 要同时回答：

1. 工作流是否成功运行；
2. 结果是否无损进入统一对象；
3. 实体关系是否仍然有效；
4. 任意结果能否追溯到原始文件、参数和数据库版本；
5. 分析能否在新环境中重放。

## 1.2 核心科学问题

> **如何构建一个宏基因组原生、关系感知且可追溯的数据与分析框架，使异构工具产生的 sample–contig–MAG–gene–function–MGE 结果能够被统一表示、验证、联合分析和完整重放？**

## 1.3 研究假设

- **H1：** 统一语义对象能够无损表达多种宏基因组工具输出。
- **H2：** 显式实体—关系结构比多个松散表格更适合跨层查询、subset、merge 和跨队列分析。
- **H3：** 标准化 adapter 不改变底层工具结果，并能降低人工整理成本。
- **H4：** 关系级 provenance 能让结论追溯到 sample、MAG、contig、gene、工具和数据库版本。

## 1.4 与现有能力类别的边界

| 能力类别 | 主要证据 | ThetaVerse 的关系 |
| --- | --- | --- |
| AnnData/MuData | 通用单模态/多模态容器 | 数据对象基线；ThetaVerse增加宏基因组实体、关系和证据 |
| 外部 artifact 格式 | 公开 archive/schema 规范与 round-trip 测试 | 格式互操作边界，不宣称复制外部框架运行时 |
| 公共数据资源 | 官方 metadata、成员关系和版本记录 | 数据输入与案例，不比较数据库规模 |
| 统计方法实现 | 固定数据、预设容差和独立参考输出 | 数值正确性验证，不宣称方法独创性 |
| 工作流执行 | 直接 CLI、固定参考工作流和资源记录 | 参数与输出忠实性验证，不宣称替代上游平台 |

---

# 2. 数据搜集和整理

## 2.1 基本原则

ThetaVerse Framework **不训练模型**，因此本节不建立 train/validation/test 数据集，而是构建系统验证语料和 benchmark corpus。

| 层级 | 数据 | 用途 |
| --- | --- | --- |
| G0 | Golden I/O fixtures | reader、schema、round-trip、异常输入 |
| G1 | 数值正确性数据 | diversity、ordination、statistics、DA |
| G2 | CAMI/模拟真值 | taxonomy、assembly、binning、workflow fidelity |
| G3 | Mock community | 测序误差、菌株混淆、低丰度恢复 |
| G4 | 性能模拟数据 | 稀疏矩阵、关系表、out-of-core、查询 |
| G5 | 真实环境和公共资源 | 科学案例、互操作、跨生态应用 |

## 2.2 G0：Golden I/O fixtures

正式覆盖 BIOM、QZA、MetaPhlAn、Kraken2/Bracken、HUMAnN、GTDB-Tk、CheckM2、GUNC、RGI、AMRFinderPlus、geNomad、MOB-suite、dbCAN、h5ad、h5mu、Zarr 和 GCMeta。

每个 fixture 包含：

~~~text
raw_input/
expected_matrix/
expected_entities.parquet
expected_relations.parquet
expected_metadata.yaml
expected_loss_report.json
checksums.tsv
~~~

测试 ID、顺序、shape、稀疏类型、taxonomy hierarchy、单位、缺失值、数据库版本、provenance 和不可转换字段。

任何字段不能静默丢失；无法无损转换的字段必须进入机器可读 loss_report。

## 2.3 G1：数值正确性数据

验证：

- richness、Shannon、Simpson、Faith PD；
- Bray–Curtis、Jaccard、weighted/unweighted UniFrac；
- PCA、PCoA、NMDS；
- PERMANOVA、ANOSIM、PERMDISP、Mantel、Procrustes；
- Wilcoxon、t/Welch、Kruskal、CLR-GLM、ANCOM/ANCOM-BC；
- pathway enrichment 和 taxonomy/function aggregation。

参考实现包括 scikit-bio、vegan 和对应方法官方实现；外部 artifact 格式按公开规范单独验证。

## 2.4 G2：CAMI 和模拟真值

CAMI 用于验证 read-based taxonomy/function 和 assembly–binning–MAG 两条工作流。至少选择三个不同复杂度或菌株相似度的场景，保存 raw reads、reference genomes、gold-standard assembly、taxonomy/binning truth、manifest、数据库快照和 expected metrics。

必须区分底层工具准确性、wrapper 参数忠实性、parser 保真度和对象组织正确性。

## 2.5 G3：Mock community

至少选用两套已知菌株和参考基因组组成的 mock community，评估测序误差、strain ambiguity、plasmid copy number、低丰度恢复、read length 和 short/long-read 差异。

Mock community 只用于独立验证，不用于训练。

## 2.6 G4：性能数据

构造：

- \(10^3\times10^4\)；
- \(10^4\times5\times10^4\)；
- \(10^5\times10^5\) 高稀疏矩阵；
- 1、3、6个 modalities；
- 不同密度的 gene–contig–MAG–MGE relations。

测试 read/write、subset、aggregate、merge、sample alignment、relation join、MAG×ARG query 和 backed/Zarr 模式。

不要求所有任务都优于 AnnData/MuData，只声明真实优势区间。

## 2.7 G5：真实队列和公共资源

主案例选择不少于30个样本、metadata 完整的城市水系统队列：

~~~text
WWTP influent
→ activated sludge / biological treatment
→ effluent
→ receiving river
→ downstream water body
~~~

保存 location、treatment stage、time/season、batch/platform、environmental variables、raw accession 和 sample covariates。

外部案例：

- GCMeta：导入 MAG catalogue、metadata 和功能结果；
- MGnify：独立队列或跨生态复现；
- 可选 long-read/Hi-C：作为关系证据展示。

## 2.8 Benchmark 目录

~~~text
benchmark/
├── manifest.tsv
├── raw/
├── fixtures/
├── references/
│   ├── genomes/
│   ├── databases/
│   └── checksums/
├── truth/
│   ├── entities.parquet
│   ├── relations.parquet
│   └── expected_metrics.tsv
├── standardized/
├── outputs/
├── metrics/
└── provenance/
~~~

manifest.tsv 至少包括 sample_id、study_accession、biome、assay、platform、read_type、truth_type、license、raw_checksum、database_snapshot 和 workflow_profile。

---

# 3. Framework 核心架构

## 3.1 总体架构

~~~mermaid
flowchart TD
    A["FASTQ、工具输出、公共目录"] --> B["Reference workflows 与 I/O adapters"]
    B --> C["ThetaSpec 验证与语义协调"]
    C --> D["ThetaData / SparseThetaData / MuThetaData"]
    D --> E["Entity、Relation、Evidence 与 Provenance"]
    D --> F["Taxon、Function、MAG、ARG、MGE、CAZyme"]
    E --> G["跨层查询、统计和可视化"]
    F --> G
    G --> H["开放导出、报告和可重放结果"]
~~~

### 分层设计

~~~text
Layer 6  Applications
Layer 5  Analysis modules
Layer 4  Relational query layer
Layer 3  Semantic data layer
Layer 2  I/O and interoperability
Layer 1  Reference workflows
Layer 0  Execution and provenance
~~~

## 3.2 ThetaSpec

ThetaSpec 是最重要的论文贡献。它不是新的封闭文件格式，而是定义 entity type、relation type、字段、measurement unit、ontology、database version、evidence、provenance、subset/merge/serialization 和 schema migration 的语义契约。

## 3.3 核心对象

### ThetaData

~~~python
ThetaData(
    X,
    obs,
    var,
    layers,
    entity_type,
    measurement_type,
    unit,
    schema_version,
)
~~~

保留 internal/external ID、ontology/database、version、measurement unit、missing-value semantics、tool/version 和 normalization history。

### SparseThetaData

- CSR/CSC 稀疏存储；
- 避免隐式 densification；
- chunked/backed I/O；
- 与 ThetaData API 一致；
- subset/aggregate 后保持 metadata 和 relations。

### MuThetaData

~~~python
MuThetaData(
    modalities={
        "taxon": taxon_data,
        "function": function_data,
        "mag": mag_data,
        "arg": arg_data,
        "mge": mge_data,
        "cazyme": cazyme_data,
    },
    entities=EntityStore,
    relations=RelationStore,
    evidence=EvidenceStore,
    provenance=ProvenanceGraph,
    schema_version="1.0",
)
~~~

建议通过组合兼容 MuData，而不是深度继承。

## 3.4 实体模型

| Entity | 描述 | 关键字段 |
| --- | --- | --- |
| Sample | 生物样本 | sample_id、metadata、batch、biome |
| Assembly | 单样本或 co-assembly | assembly_id、strategy、tool/version |
| Contig | 组装序列 | sequence_id、length、assembly_id |
| GeneLocus | contig 基因区间 | start、end、strand、contig_id |
| MAG | binning 结果 | completeness、contamination、taxonomy |
| TaxonConcept | 分类概念 | taxonomy ID、rank、database/version |
| FunctionConcept | KO/pathway/family | accession、ontology、version |
| ARGLocus | ARG 区间 | coordinate、ARG concept、score |
| ARGConcept | ARG 数据库概念 | allele/family/mechanism/drug class |
| MGERegion | MGE 区域 | coordinate、MGE type、source tool |
| MGEType | MGE 类别 | plasmid/phage/integron/ICE/IME |
| CAZymeLocus | CAZyme 区间 | family/subfamily/CGC |
| HostCandidate | 外部工具候选 | host ID、source tool、score |

## 3.5 RelationStore

~~~text
source_type
source_id
relation_type
target_type
target_id
sample_id
assembly_id
scope
evidence_id
relation_status
original_score
score_type
source_tool
provenance_id
~~~

关系包括 Sample contains Contig、Contig binned_into MAG、Gene located_on Contig、MAG classified_as Taxon、Gene annotated_as Function/ARG、MGERegion located_on Contig、ARG overlaps MGERegion、MGE predicted_host MAG/Taxon 和 Relation supported_by Evidence。

relation_status 区分 observed、imported_prediction、inferred_membership、mapped、conflicting 和 unknown。ThetaVerse 不把这些状态转换为未经验证的统一概率。

## 3.6 EvidenceStore 与 ProvenanceGraph

EvidenceStore 记录 evidence_type、assay、tool/version、database/version、parameter/input/output hash、coordinates 和 original score。未进行某种 assay 记录为 missing，而不是 negative。

ProvenanceGraph 支持：

~~~text
Result/Figure
→ analysis operation
→ object version
→ standardized artifact
→ upstream tool output
→ raw input
~~~

采用 Workflow Run RO-Crate 或兼容标准导出。

## 3.7 开放存储

~~~text
project.thetaverse/
├── manifest.yaml
├── data/*.zarr
├── entities/*.parquet
├── relations/*.parquet
├── evidence/evidence.parquet
├── provenance/ro-crate-metadata.json
└── reports/
~~~

Zarr/h5ad/h5mu 保存矩阵，Parquet 保存实体关系，DuckDB/Polars 支持 lazy query。

## 3.8 ThetaSpec 强制约束

1. 实体 ID 唯一；
2. relation 的 source/target 必须存在；
3. coordinates 不得超出 contig；
4. annotation 必须记录 database/version；
5. measurement unit 必须明确；
6. per-sample assembly 与 co-assembly 必须区分；
7. subset 后 relations 级联更新；
8. merge 保留冲突；
9. prediction 保留原始工具、分数和 evidence；
10. 无损失败时生成 loss_report；
11. 数据库升级产生新 lineage；
12. prediction 不得自动变成 observed；
13. abundance conversion 可追踪；
14. schema migration 可测试、可回滚。

## 3.9 功能模块

| 模块 | 核心功能 | 论文角色 |
| --- | --- | --- |
| core | 对象、schema、实体、关系、证据、provenance | 核心创新 |
| io | readers/writers/harmonizers | 核心支撑 |
| workflow | reference workflows、cache/resume | 核心 |
| taxon | hierarchy、aggregation、diversity、DA | 正式模块 |
| function | KO/pathway、enrichment、attribution | 正式模块 |
| mag | QC、filter、taxonomy、abundance | 正式模块 |
| arg | annotation harmonization、mechanism/drug class | 正式模块 |
| mge | plasmid/phage/integron/ICE 整理 | 正式模块 |
| cazyme | family/subfamily/CGC/MAG profile | 正式模块 |
| integrate | relation query、跨层聚合、环境关联 | 旗舰模块 |
| stats | diversity、ordination、group tests、DA | 正式模块 |
| plotting | composition、ordination、context、graph | 输出层 |

VF、BGC、defense、strain、longitudinal、cross-cohort ML、agent interface、GPU、eukMAG 和 Web 平台不作为首篇主张。

## 3.10 两条参考工作流

### Workflow A：read-based

~~~text
Manifest → FASTQ validation → fastp → host removal
→ MetaPhlAn → HUMAnN → ThetaData
→ sample alignment → MuThetaData → analysis
~~~

MetaPhlAn + HUMAnN 为 reference profile；Kraken2/Bracken 为 adapter。

### Workflow B：genome-resolved

~~~text
FASTQ → QC/host removal → MEGAHIT → mapping/coverage
→ MetaBAT2/MaxBin2/CONCOCT → DAS Tool
→ CheckM2/GUNC → GTDB-Tk → Prodigal
→ ARG/MGE/CAZyme annotation
→ entity/relation construction → MuThetaData
~~~

正式注释路径：AMRFinderPlus/RGI、geNomad/MOB-suite、dbCAN，以及选定的 HUMAnN/eggNOG/KOfamScan 路径。

ThetaVerse 不重写 assembler/binner，只负责容器化调用、typed I/O、标准化、relations、provenance、cache/resume 和下游分析。

## 3.11 执行和缓存

~~~text
typed input
→ tool + container digest + database digest + parameters
→ typed output
→ parser
→ ThetaSpec validation
→ provenance record
~~~

缓存 key：

~~~text
hash(input_checksum + tool_version + parameter_hash
     + database_hash + schema_version)
~~~

至少支持 local、Docker/Apptainer、Slurm、checkpoint/resume、cache integrity、exact replay 和 current-database replay。

## 3.12 推荐包结构

~~~text
thetaverse/
├── core/
├── io/
├── workflow/
├── taxon/
├── function/
├── mag/
├── arg/
├── mge/
├── cazyme/
├── integrate/
├── stats/
├── plotting/
├── benchmark/
├── datasets/
└── cli/
~~~

## 3.13 输入与输出

输入包括 FASTQ、成熟工具结果、h5ad/h5mu/BIOM/Zarr 和公共 catalogue。

输出包括 ThetaData/SparseThetaData/MuThetaData、开放 project bundle、TSV/CSV/Parquet、h5ad/h5mu/Zarr、图表、PlotSpec、RO-Crate、分析报告和 machine-readable capability catalogue。

---

# 4. Framework 评估

## 4.1 评估总览

| 实验 | 核心问题 | Baseline/参考实现 |
| --- | --- | --- |
| E1 Schema competence | 能否正确表达实体、关系、证据和版本 | AnnData、MuData、BIOM、外部 artifact 格式、TreeSummarizedExpression |
| E2 I/O round-trip | 是否无损导入、导出和重读 | 各工具原生输出/reader |
| E3 Numerical correctness | 统计结果是否正确 | scikit-bio、vegan 和官方方法实现 |
| E4 Workflow fidelity | adapter 是否忠实执行底层工具 | 直接 CLI、独立固定参考工作流 |
| E5 CAMI evaluation | reference workflow 在真值上表现如何 | OPAL、AMBER、直接 CLI |
| E6 Scalability | 大规模矩阵和关系查询能否扩展 | AnnData/MuData、Polars、DuckDB/Arrow |
| E7 Provenance/replay | 结果是否可追溯和重放 | 外部 provenance 标准、Workflow Run RO-Crate |
| E8 Fault recovery | 缓存、恢复、数据库漂移是否正确 | failure injection |
| E9 Usability | 非开发者能否独立完成分析 | clean-environment user test |

## 4.2 E1：Schema competence questions

必须回答：

1. 能否从样本级 ARG 结果追溯到 locus、contig、MAG 和数据库概念？
2. 能否保存同一 locus 的多个 annotation 并保留冲突？
3. subset 样本或 MAG 后，relations 是否仍然完整？
4. merge 两个 cohort 时，数据库版本和 abundance unit 是否得到验证？
5. 能否不构建巨大稠密张量而完成 MAG×ARG 或 MAG×function 查询？
6. 能否区分 same-contig、same-MAG、co-abundance 和外部 host prediction？
7. 任一图表能否追溯到原始 input 和数据库版本？

所有预定义问题必须通过，且不允许出现未报告的 dangling relations。

## 4.3 E2：Round-trip fidelity

~~~text
native format
→ ThetaVerse
→ standardized export
→ ThetaVerse reload
~~~

指标：

- ID/order/shape preservation；
- sparse type；
- numeric error；
- metadata completeness；
- taxonomy hierarchy；
- measurement unit；
- database/version；
- provenance；
- loss-report completeness。

通过标准：

- 可表达字段100%保留；
- 数值误差不高于预设浮点容差；
- 不可表达字段100%进入 loss_report；
- 禁止静默丢失。

## 4.4 E3：数值正确性

建议内部门槛：

- scalar/matrix 误差 \(\le 10^{-8}\)；
- distance matrix correlation 接近1；
- ordination Procrustes \(R^2\ge0.999\)；
- permutation P-value 落在预期 Monte Carlo 区间；
- DA simulation 报告 FDR、power 和 effect-size bias；
- 相同过滤、数据库和 normalization 设置下与参考实现一致。

## 4.5 E4：Workflow fidelity

在相同输入、参数、版本和数据库下比较：

1. 直接 CLI；
2. ThetaVerse adapter/reference workflow；
3. 使用相同底层工具的独立固定参考工作流。

检查参数传递、数据库版本、deterministic checksum、stochastic semantic equivalence、wrapper overhead、失败样本、资源超限和 parser 语义。

底层工具准确性不能被写成 ThetaVerse 自身的新算法优势。

## 4.6 E5：CAMI truth-based evaluation

### Read-based taxonomy

- precision、recall、F1；
- L1 error；
- weighted/unweighted UniFrac；
- false-positive taxa。

### Assembly/MAG

- genome fraction；
- misassembly；
- completeness；
- purity/contamination；
- ARI；
- HQ/MQ MAG 数量。

CAMI 的核心作用是证明 reference workflow 可执行、wrapper 忠实以及统一对象能正确保存分析结果。

## 4.7 E6：性能和扩展性

测试 read/write、filter/subset、aggregate、merge、relation join、sample alignment、MAG×ARG query 和 backed statistics。

指标：

- wall time；
- peak RSS；
- disk size；
- throughput；
- query latency；
- scaling exponent；
- bootstrap 95% confidence interval。

必须验证：

- 不发生意外 densification；
- backed 与 in-memory 结果一致；
- 最大规模不发生由对象设计导致的不合理 OOM；
- 明确报告更快、更慢和持平的任务。

## 4.8 E7–E8：Provenance、重放和故障恢复

执行环境：

- local；
- container；
- Slurm/HPC。

故障注入：

- 25%、50%、75%进度中断；
- 人为损坏缓存；
- 更改单个参数；
- 更改数据库版本；
- 更改 schema version。

通过标准：

- 损坏缓存检测率100%；
- stale cache 不被复用；
- 已完成有效步骤可以恢复；
- 数据库变化产生新 lineage；
- deterministic 步骤 hash 一致；
- 任一主图可追溯到 sample/MAG/contig/gene、工具、参数和数据库。

## 4.9 E9：外部可用性

至少邀请2–3名非核心开发者，在 clean environment 完成：

1. read-based tutorial；
2. assembly/MAG tutorial；
3. 外部结果导入和下游统计 tutorial。

记录安装成功率、完成率、时间、求助次数、结果一致性和错误类型。

## 4.10 成熟度分级

| 等级 | 定义 |
| --- | --- |
| L0 Planned | 仅有设计或 issue |
| L1 Import | 能读取并标准化外部结果 |
| L2 Adapter | 能调用外部工具并通过 smoke test |
| L3 Validated | 与直接 CLI/参考实现完成等价验证 |
| L4 Reference | 公开数据端到端验证、provenance、教程和案例齐全 |

主文和摘要只把 L3–L4 描述为“正式支持”；L1–L2 放入 Supplement capability inventory。

---

# 5. 实际数据问题与科学故事

## 5.1 推荐主故事

> **城市污水处理及受纳水体中，总 ARG 丰度、与 MGE 物理共定位的 ARG，以及能够通过 contig/MAG 关系关联到宿主的 ARG，是否表现出不同的环境变化规律？**

该问题同时使用 assembly/MAG、taxonomy、ARG、MGE、CAZyme/function、relations、evidence、environmental metadata 和 provenance。

## 5.2 可检验假设

### H1：总 ARG 与具有 MGE 证据的 ARG 不等价

污水处理可能降低总 ARG abundance，但不一定同比降低与 MGE 区域共定位的 ARG。

### H2：不同证据层级产生不同风险排序

abundance、same-contig、same-MAG 和 imported host prediction 可能得到不同的高优先级组合。

### H3：少数宿主谱系维持 ARG/MGE reservoir

少数高质量 MAG 可能在多个处理阶段持续关联多个 ARG 或 MGE，但必须按 evidence type 限定表述。

### H4：宿主功能可能解释环境持留

携带高优先级 ARG/MGE 关系的宿主是否具有特定 CAZyme、碳利用或环境适应功能，可作为生态解释假设。

## 5.3 分析流程

~~~text
Raw reads
→ QC/host removal
→ assembly/read mapping/binning
→ MAG QC/taxonomy/abundance
→ gene calling
→ ARG/MGE/CAZyme/function annotation
→ entity/relation/evidence construction
→ sample-level and MAG-level statistics
→ treatment-stage comparison
→ independent-cohort validation
~~~

具体步骤：

1. 建立 sample manifest 和 environmental metadata；
2. 完成 read-based taxonomy/function；
3. 完成 assembly、binning 和 MAG QC；
4. 建立 gene–contig–MAG–sample relations；
5. 导入并协调 ARG、MGE、CAZyme annotation；
6. 区分 same-contig、same-MAG、co-abundance 和 imported host prediction；
7. 比较 influent、treatment、effluent 和 receiving water；
8. 分析高优先级关系对应 MAG 的 taxonomy 和 function；
9. 在不同 MAG quality、数据库版本和 relation status 下做敏感性分析；
10. 在独立队列或公共数据中复现主要结果。

## 5.4 统计设计

- 以 sample 为主要统计单位，避免 gene/locus 伪重复；
- 控制 depth、season、site、batch 和 treatment stage；
- 多重检验采用 BH-FDR；
- compositional data 使用适当变换和模型；
- 检查 co-assembly 对独立性的影响；
- non-mobile housekeeping genes 作为负对照；
- 随机化 relations 作为网络/富集负对照；
- 报告 effect size 和 confidence interval。

## 5.5 叙事层次

### 框架层

同一对象完成 read-based、MAG-based、ARG、MGE 和 function 分析，并保证结果可追溯。

### 数据模型层

传统 abundance table 不能区分共现、共定位、bin membership 和外部 prediction；ThetaSpec 能保留差异。

### 生物学层

识别哪些 ARG/MGE/host/function 关系随处理阶段或人为影响梯度变化，并在独立数据中复现。

## 5.6 禁止过度表述

- co-occurrence ≠ co-location；
- same MAG ≠ confirmed host；
- predicted host ≠ experimentally confirmed host；
- MGE association ≠ demonstrated mobility；
- environmental association ≠ horizontal transfer。

## 5.7 GCMeta 互操作案例

目标 API：

~~~python
tv.io.read_gcmeta_catalogue(...)
tv.catalogue.compare_biomes(...)
tv.catalogue.core_prevalent_genes(...)
tv.catalogue.functional_enrichment(...)
~~~

完成至少5个 biome 导入、shared/unique MAG、core/prevalent genes、KEGG/ARG/CAZyme 分布、taxonomy-linked enrichment，以及一个页面端无法直接完成的跨模块联合分析。

该案例证明互操作和可编程分析能力，不声称复制 GCMeta 数据资源。

---

# 6. Potential applications

## 6.1 近期应用

| 应用 | 用户 | 主要输出 |
| --- | --- | --- |
| 标准宏基因组项目分析 | 生物信息学研究者 | 可重放 project bundle、报告和图表 |
| read/MAG 联合分析 | 微生物组研究者 | taxonomy/function/MAG 联合对象 |
| ARG/MGE/CAZyme 分析 | 环境与 One Health 研究者 | profile 和 genomic context |
| 软件 benchmark | 方法开发者 | CAMI、统一指标和 provenance |
| 公共资源再分析 | 数据库用户 | GCMeta/MGnify 可编程分析 |
| 数据库更新审计 | 长期项目 | database drift 和结论变化报告 |

## 6.2 中期应用

- One Health ARG/MGE 监测；
- 污水处理和受纳环境风险排序；
- 跨 cohort、跨 biome meta-analysis；
- 极端环境功能基因和宿主生态研究；
- 公共数据库与本地队列联合分析；
- 新 reader/adapter/plugin 社区；
- 团队内部可复现数据资产管理；
- 教学和标准分析课程。

## 6.3 长期应用

- ThetaVerse Atlas；
- AI-ready sample–MAG–gene–function 关系数据；
- 微生物功能和宿主关系 benchmark；
- long-read、Hi-C、virome、eukMAG 扩展；
- 宏基因组数据交换和证据表达标准；
- 自动化分析或 metagenomic agent 的可信数据后端。

长期应用不全部进入首篇论文。

---

# 7. 论文结构

## Introduction

1. 工具丰富，但输出和数据层级割裂；
2. workflow、通用对象和数据库分别解决不同问题；
3. 仍缺宏基因组原生关系语义、跨工具交换和关系级 provenance；
4. 提出 ThetaVerse 及五项贡献。

## Results

1. ThetaVerse architecture and scope；
2. ThetaSpec and relational data objects；
3. Reference workflows standardize read- and genome-resolved outputs；
4. Interoperability and numerical correctness；
5. Scalability, provenance and fault recovery；
6. Environmental multi-layer case study；
7. GCMeta interoperability（iMeta版可放 Supplement）。

## Discussion

- 与现有平台和公共数据资源的互补关系；
- 为什么不是 AnnData/MuData 简单封装；
- reader、adapter 与 biological validation 的区别；
- short-read、prokaryote-centered 限制；
- 数据库依赖、许可证和资源需求；
- long-read、Hi-C、virome、eukMAG 和插件生态。

---

# 8. 主图与 Supplement

## 主图

| Figure | 内容 |
| --- | --- |
| Figure 1 | 痛点、三种入口、分层架构和模块边界 |
| Figure 2 | ThetaSpec 实体—关系—证据模型 |
| Figure 3 | 两条 workflow、typed tasks、provenance 和 CAMI |
| Figure 4 | round-trip、数值一致性、性能、relation query、resume |
| Figure 5 | 废水—受纳水体 ARG/MGE/MAG/function 案例 |
| Figure 6 | GCMeta 多生态互操作；iMeta版可放Supplement |

## Supplement

- 完整能力矩阵和 native/reader/adapter/recipe 标签；
- L0–L4 成熟度；
- 工具、数据库、版本、许可证和引用；
- ThetaSpec 字段字典；
- relation/evidence 类型；
- 全部 round-trip、统计、CAMI、性能和故障恢复结果；
- golden fixtures、manifest、checksum 和复现命令。

---

# 9. 开发路线图

## Phase 0：冻结范围

- 冻结首篇核心模块；
- 额外能力标为 extension；
- 定义 L0–L4；
- 冻结论文主张和比较对象。

## Phase 1：ThetaSpec 1.0

- entity/relation/evidence schema；
- unit/database/provenance schema；
- validator；
- migration；
- conformance tests。

## Phase 2：统一对象

- ThetaData API；
- SparseThetaData backed mode；
- MuThetaData relations/evidence/provenance；
- h5ad/h5mu/Zarr/Parquet；
- relation-aware subset/merge；
- loss report。

## Phase 3：I/O 和正式模块

- 核心 readers；
- taxon/function/MAG/ARG/MGE/CAZyme；
- integrate/stats/plotting；
- golden fixtures；
- 数值回归测试。

## Phase 4：Reference workflows

- read-based；
- genome-resolved；
- typed task；
- container/database registry；
- cache/resume；
- provenance export。

## Phase 5：Benchmark

- round-trip；
- numerical correctness；
- CAMI；
- runtime/RAM/disk；
- relation query；
- local/container/HPC replay；
- failure injection；
- external usability。

## Phase 6：案例和论文

- wastewater/receiving-water cohort；
- GCMeta interoperability；
- figures/tables；
- tutorials；
- tagged release、DOI、submission package。

---

# 10. iMeta 投稿门槛

> 执行状态更新 2026-11-26。ThetaSpec 1.0 已冻结，见 `docs/developer/thetaspec-freeze-decision.md`。公开 API 的最终冻结仍待 owner 确认，因此下列原始清单保留，不将 schema 冻结等同于投稿条件全部完成。

- [ ] ThetaSpec 1.0 和 API 冻结；
- [ ] ThetaData/SparseThetaData/MuThetaData 稳定；
- [ ] EntityStore/RelationStore/EvidenceStore 完成；
- [ ] 核心 readers 通过 round-trip；
- [ ] 六个核心领域达到 L3；
- [ ] 两条 workflows 达到 L4；
- [ ] CAMI 和 mock 验证完成；
- [ ] 数值正确性达到阈值；
- [ ] 性能 benchmark 可复现；
- [ ] local/container/HPC 重放完成；
- [ ] cache/resume/failure injection 通过；
- [ ] 真实环境案例完成；
- [ ] GCMeta 互操作完成；
- [ ] 2–3名外部用户完成教程；
- [ ] package index/conda/container 可安装；
- [ ] DOI、CITATION、文档和 benchmark 开放。

---

# 11. 冲刺更高期刊的条件

## Genome Biology

- ThetaSpec 成为正式、公开、版本化规范；
- conformance suite 可供第三方实现；
- 至少两个外部工具或团队使用；
- Python/R 或跨语言交换；
- 大规模关系查询具有明确优势；
- 多生态系统案例；
- API/schema migration 和治理；
- 证明关系对象解决了现有多表结构难以完成的问题。

## Cell Genomics

- 在上述基础上突出 genome-resolved workflow；
- CAMI、mock、环境队列多场景验证；
- 明确新增的关系数据和队列分析能力；
- 形成 genome-to-function 完整闭环。

## 当前不建议

- Nature Methods：Framework-only 缺少新的普适推断算法；
- Nature Biotechnology：需要长期社区采用和事实标准地位；
- NAR Database Issue：除非另建持续更新的 Atlas、Web/API 和长期版本。

---

# 12. 最终交付物

## 软件

- stable release；
- ThetaSpec 1.0；
- Python API 与 CLI；
- 两条 reference workflows；
- containers 和环境锁定；
- notebooks；
- plugin template。

## 数据

- golden fixtures；
- benchmark manifest；
- CAMI/mock outputs；
- performance datasets；
- wastewater standardized objects；
- GCMeta interoperability objects。

## 文档

- installation；
- first analysis；
- read-based tutorial；
- genome-resolved tutorial；
- I/O guide；
- ThetaSpec reference；
- relation/evidence guide；
- reproducibility guide；
- capability maturity matrix。

## 论文

- 主文；
- 5–6幅主图；
- Supplementary Methods/Tables/Figures；
- Data and Code Availability；
- graphical abstract；
- 复现脚本和 archived release。

---

# 13. 摘要式叙事

宏基因组研究已经拥有丰富的 profiling、assembly、binning 和 annotation 工具，但其输出分散在不同数据层级、文件格式和数据库语义中，限制了跨工具交换、联合统计与结果重放。ThetaVerse 提出宏基因组原生的关系语义规范 ThetaSpec，并通过 ThetaData、SparseThetaData 和 MuThetaData 统一组织 sample、contig、gene、MAG、ARG、MGE、CAZyme 和 function 数据。框架提供两条可恢复参考工作流、模块化分析、开放存储、跨工具 I/O 和关系级 provenance，并通过 CAMI、mock community、数值一致性、性能、故障恢复和真实环境队列进行系统验证。ThetaVerse 的目标不是替代专业工具，而是为宏基因组分析提供一个可交换、可追溯、可扩展的数据与分析基础层。

> **ThetaVerse 不只是记录“某个 feature 有多少”，还记录“它是什么实体、位于哪里、与谁相关、由什么证据支持、由哪个工具和数据库版本产生，以及这个结论能否被完整重放”。**
