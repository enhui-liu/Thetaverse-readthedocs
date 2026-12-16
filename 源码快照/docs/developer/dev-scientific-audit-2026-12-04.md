# ThetaVerse dev 科学审计与路线修订

审计日期 2026-12-04。范围包括 Framework-only 方案、学长反馈、当前 dev 工作树、MAG tutorial、package 与网站改动，以及 2023 至 2026 年近期方法学论文。所有仓库改动保持本地未提交状态。本审计没有提交、推送、打 tag、发布 package index、部署网站或修改 DNS。

## 审计方法

本审计把证据分成五类，避免把软件可运行误写成科学成立。

| 证据类型 | 能证明什么 | 不能证明什么 |
| --- | --- | --- |
| 代码与单元测试 | 接口、契约和局部数值行为 | 真实工具等价、生物学效应 |
| 合成 fixture 与 notebook | 教学路径、对象语义、输出可复现 | 真实队列结论、外部有效性 |
| 真实工具 smoke test | 指定版本和参数下可调用 | 跨工具、跨数据库、跨队列稳健性 |
| 独立参考实现对照 | 指定输入下的数值或行为一致 | 所有边界条件和科学适用性 |
| 真实数据与独立验证 | 特定队列中的可复现模式 | 普遍因果机制或全部场景 |

方案中的 L0–L4 继续作为成熟度语言，但本审计额外区分 software contract、reference equivalence、real-data validation 和 biological validation。证据要求必须按主张拆分。schema competence、round-trip fidelity、numerical correctness、scalability、provenance 和 usability 可以成为 framework paper 的合法主结果，不需要先获得生物学验证；真实工具等价、真实队列效应和机制主张则需要对应等级的证据。

文献检索要求使用原始论文和明确标注的预印本，记录检索日期、query、venue、DOI、证据类型和限制。顶会顶刊身份只用于排序检索优先级，不替代对论文实际证据的检查。

## 结论先行

当前 dev 的 MAG-first 方向与学长要求和 Framework-only 定位一致，四本 notebook 也完成了从成熟报告到 relational project 的软件闭环。但当前工作只能证明 ThetaVerse 能够组织、查询和导出 MAG 相关证据，不能证明它已经完成 MAG 分析科学验证，也不能证明方案中的 wastewater 主案例或完整重放目标已经成立。

当前最严重的问题不是 API 不够多，而是科学对象、验证证据和论文主张之间仍有断裂。示例脚本存在 fixture 标识宇宙混用；教程主线以合成数据为主；真实工具、真实队列和外部用户证据仍未关闭；package、release 和网站继续占用了大量本应投入核心科学闭环的精力。

因此不建议继续扩张功能数量，也不建议立刻追求公开 release。下一阶段应收敛为一条可独立复现、可真实数据验证、可对外部用户验收的 MAG evidence workflow，并据此重写论文叙事和教程结构。

## 代码与教程审计

当前 dev 改动主要集中在文档、notebook、fixture、CI 和网站，没有修改 `src/thetaverse`、`pyproject.toml`、`setup.py` 或 `MANIFEST.in`。这使本轮成为一次叙事和教学重构，而不是核心科学能力闭环。

需要同时看到 baseline 和 dev delta。当前仓库已经有冻结的 ThetaSpec、广泛 readers、typed relations/evidence、integrity-checked bundle、numerical-reference tests 和 fresh-kernel notebook 检查。dev 的新增价值是 MAG-first 教学入口、统一 synthetic fixture、嵌入输出、输出比较和红色网站；它没有关闭真实工具和生物学验证缺口。

| 层级 | 已有 baseline | dev 新增 | 仍未关闭 |
| --- | --- | --- | --- |
| 数据模型 | ThetaSpec 1.0、entities/relations/evidence、loss report | tutorial 展示 relation query | 真实规模下的 schema expressiveness 与性能 |
| I/O 与 bundle | 多工具 readers、Parquet/Zarr bundle、round-trip 测试 | 一致 MAG fixture 与 output 比较 | 真实工具版本矩阵、完整 analysis artifact 交付 |
| 数值与统计 | alpha/beta/ordination/PERMANOVA/PERMDISP reference tests | sample-level MAG notebook | statistical contract、真实队列与独立验证 |
| Provenance | lineage graph、cache/resume、fault injection | run manifest 与输入 hash | RO-Crate、E7a–E7d 分开验收 |
| 教学与网站 | 旧 module-centric notebooks | MAG-first IA、嵌入输出、红色主题 | 外部用户 summative study、真实案例 |

| 严重度 | 发现 | 证据锚点 | 判断 |
| --- | --- | --- | --- |
| High | `examples/mag.py` 混用 `MAG1–MAG3` 与 Bakta `s1–s6` 两个标识宇宙 | `examples/mag.py:43-45,64-67`；`tests/test_examples.py:64-76` | 脚本可运行，但不能表示一个连贯生物项目；MAG3 排除已实现，剩余问题是跨报告 coherence |
| Medium | end-to-end bundle 默认只往返 relational project，abundance、统计结果、quality/ANI 表和 manifest 是外部产物 | `src/thetaverse/io/_bundle.py:171-179,245-260`；`docs/tutorials/mag/04-end-to-end.ipynb:363-401` | 这是范围表述问题，不是数据丢失缺陷；可收窄文案、注册 artifacts 或使用 `include_artifacts=True` |
| High | tutorial project 没有提供 sample–assembly–contig 链接 | `src/thetaverse/integrate/_builder.py:285-306`；`docs/tutorials/mag/03-annotation-relations.ipynb:600-619` | builder 已支持 per-sample/coassembly，问题在 tutorial fixture 没有提供 assemblies |
| Medium | `assign_shared_unique_genomes` 用 AF 冒充 gene fraction | `src/thetaverse/mag/_mag.py:678-681,695-706` | fallback 有文档说明，但 AF 与 gene fraction 不是独立证据，不能共享同一语义 |
| Medium | 文件式 MIMAG screening 只保留 canonical quality 列 | `docs/adr/0089-mimag-evidence-screen.md:12-26`；`src/thetaverse/mag/_mag.py:353-361`；`tests/test_mag_quality.py:102-107` | 这是 accepted design，不是未知缺陷；需要补 marker-aware 导入或明确文件式限制 |
| Medium | 数值 parity 测试是软件合同证据，不是生物学验证 | `tests/test_s3_numerical_reference.py:183-212,235-298`；`src/thetaverse/diversity/_stats.py:459-467,906-910` | 可以支持数值正确性主张，不能支持真实队列结论 |
| Medium | 真实工具、CAMI、外部用户和 wastewater 证据仍开放 | `docs/developer/dev-handoff-2026-12-03.md:54-60`；`tests/test_e4_evidence.py:98-102,338-346` | 3813 passed 不代表 L3–L4 全部成立 |

### 必须保留

- MAG-first 作为第一版教程顺序，但明确写成 preliminary。
- sample-by-MAG 方向、筛选后归一化和显式阈值。
- quality score、high screen、MIMAG evidence 和 pairwise ANI 的区分。
- typed relations、evidence status、loss report，以及 prediction 不自动升级为 observation 的规则。
- provenance graph 的诚实边界，即 lineage 不等于 exact replay。
- fresh-kernel notebook 执行和 canonical output 比较。

### 必须修正

1. 统一 `examples/mag.py` 的标识宇宙，并增加跨报告 join 断言。
2. 明确 bundle 范围。可收窄 full path 表述、注册 analysis artifacts，或在需要完整交付时使用 `include_artifacts=True`。
3. 为 tutorial project 增加 per-sample 或 co-assembly 元数据以及 sample–assembly–contig 链接。
4. 删除 `gene_frac = af` 的等价，或要求真正独立的 gene-fraction 字段。
5. 为文件式 MIMAG screening 补充 marker-aware 导入，或明确说明文件式 API 只返回 `insufficient_evidence`。
6. 丰度导出标注为 percent of retained-MAG TPM，避免被误读为原群落组成。

### 应该删除或暂停

- 在科学连贯性问题关闭前继续投入 cosmetic website 和 package 视觉 polish；clean install、pinned environment 和 OS validation 不属于可暂停项。
- 把 notebook 跑通、synthetic fixture、reader test 或 bundle round-trip 写成生物学验证或 L4。
- 在 ANI、AF 和 gene fraction 语义未区分前使用 shared/unique 作为强结论。

### 暂缓但不删除

真实 assembly/binning、CAMI/mock、wastewater、GCMeta 和外部用户研究仍是方案要求或计划证据，不能被 MAG-first 教程替代。

## 方案自身的张力

Framework-only 方案有清晰的问题意识，但当前文本把目标、假设和已完成能力混在同一层，容易在后续执行中不断抬高主张。

| 方案表述 | 当前事实 | 需要的处理 |
| --- | --- | --- |
| 核心问题包含完整重放 | 当前 provenance graph 记录 lineage，不支持 exact executable replay | 主问题改为可追溯、可审计、可复现执行；把 exact replay 标为后续研究问题 |
| 两项贡献包含两条 reference workflows | dev 第一版只有 MAG 报告到 project 的软件闭环，read-based 与真实 genome-resolved 均未达到 L4 | 第一版交付可以只包含一条，但论文范围需 owner 明确决定；不能把另一条永久删除 |
| 主故事是 wastewater 与受纳水体 | 当前没有满足条件的真实队列，合成样本不能替代 | 主案例保持待验证假设，先做公开数据或 mock community 的方法验证 |
| H1–H4 是科学假设 | 当前没有真实效应、独立队列或机制证据 | 论文中写成 hypothesis 和 analysis plan，不写成结果 |
| metagenomics-native relational analysis framework 是宣传语 | 当前缺少单细胞级别的统一表示、规模验证和生态采用证据 | 保留为长期愿景，不作为当前科学结论 |

这些张力不意味着方案必须推翻，而是意味着当前 dev 需要把目标拆成可验证的小主张。否认可执行性，但不能用否定科学边界来换取进度。

## 近期文献深读

本节是结构化 narrative review，不是 PRISMA 系统综述。检索日期为 2026-12-04，覆盖 2023-01-01 至 2026-12-04。MAG 方向使用 Europe PMC 检索并用 DOI 元数据核对；统计、provenance 和 notebook 方向使用 OpenAlex 发现并用 Crossref 核对。预印本单独标注，不作为承重证据。以下结论只表示所选文献与建议一致，不表示文献已经证明该路线最优。

### MAG、pangenome 与 long-read

| 论文 | 证据类型 | 对 ThetaVerse 的关键含义 |
| --- | --- | --- |
| Chklovski A, Parks DH, Woodcroft BJ, Tyson GW. **CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning.** *Nature Methods* 20, 2023. [DOI](https://doi.org/10.1038/s41592-023-01940-w) | 方法 benchmark 加实验验证 | CheckM2 的 completeness/contamination 是一等 QC 预测，但不是完整 MIMAG evidence；必须保留工具、模型、数据库版本和原始分数 |
| Kim J, Kim N, Cha JH, Ma J, Lee I. **Comprehensive benchmarking of metagenomic binning tools reveals key factors for improved genome recovery.** *Nature Communications* 17, 2026. [DOI](https://doi.org/10.1038/s41467-026-71521-w) | CAMI、模拟和真实数据 benchmark | binning mode、sample count、depth、chimerism 和 bin integration 必须进入 workflow profile；不能给 universal best binner 结论 |
| Han H, Wang Z, Zhu S. **Benchmarking metagenomic binning tools on real datasets across sequencing platforms and binning modes.** *Nature Communications* 16, 2025. [DOI](https://doi.org/10.1038/s41467-025-57957-6) | 真实数据跨平台 benchmark | short-read、long-read、hybrid 以及 single/co/multi-sample 模式必须分开记录和比较；预测 host/strain 不是确认生物学 |
| Alvarez Saravia D, Rosenbaum A, Straub D, et al. *Bioinformatics* 42, 2026. [DOI](https://doi.org/10.1093/bioinformatics/btag628) | 社区 workflow 软件报告 | 借鉴 pinned tool/container/database profile 和模块化 workflow，不把工具数量当贡献；pipeline 可运行不等于 accuracy 已验证 |
| Hennecart B, Belda E, de Lahondès R, Zucker JD, Prifti E. **StrainMake: reproducible hybrid metagenomics with MAG recovery and strain-level resolution.** *Bioinformatics* 42, 2026. [DOI](https://doi.org/10.1093/bioinformatics/btag212) | CAMI II strain-madness workflow 评估 | dereplication 和 per-sample strain metrics 应成为显式阶段；hybrid 提升 contiguity 不代表普遍 strain accuracy |
| Markkanen M, Putkuri H, Kičiatovas D, Mustonen V, Virta M, Karkman A. **Long-read metagenomics and methylation-based binning support the discovery of antibiotic resistance gene-host associations in complex communities.** *Genome Biology* 27, 2026. [DOI](https://doi.org/10.1186/s13059-026-04200-0) | 合成社区方法验证加真实 wastewater 分析 | long-read phasing、methylation-supported binning、locus context 和 host linkage 必须保持不同 evidence type；host association 不是水平转移证明 |
| Trinh P, Clausen DS, Willis AD. **happi: a hierarchical approach to pangenomics inference.** *Genome Biology* 24, 2023. [DOI](https://doi.org/10.1186/s13059-023-03040-6) | 模拟加已发表真实 MAG 队列 | pangenome/gene enrichment 需要 quality-aware denominator、assessed/unassessed genome set 和 QC sensitivity |
| Majernik SN, Beaver L, Bradley PH. **Small amounts of misassembly can have disproportionate effects on pangenome-based metagenomic analyses.** *mSphere* 10, 2025. [DOI](https://doi.org/10.1128/msphere.00857-24) | 真实队列 reanalysis | contamination 低于 5% 不等于 gene/pangenome 安全；需要 gene-to-species consistency 和 contamination diagnostics |

### 统计、provenance、workflow 与 notebook

| 论文 | 证据类型 | 对 ThetaVerse 的关键含义 |
| --- | --- | --- |
| Wirbel J, Essex M, Forslund SK, Zeller G. **A realistic benchmark for differential abundance testing and confounder adjustment in human microbiome studies.** *Genome Biology* 25, 2024. [DOI](https://doi.org/10.1186/s13059-024-03390-9) | 比较 benchmark | 不能只写 DA works；必须覆盖 sparsity、zeros、effect size、confounding、cohort structure 和 failure rate |
| Lin H, Peddada SD. **Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures.** *Nature Methods* 21, 2024. [DOI](https://doi.org/10.1038/s41592-023-02092-7) | 方法开发与评估 | 增加 sample-level repeated-measures contract；locus/gene 不能替代 biological experimental unit |
| Nickols WA, Kuntz T, Shen J, et al. **MaAsLin 3: refining and extending generalized multivariable linear models for meta-omic association discovery.** *Nature Methods* 23, 2026. [DOI](https://doi.org/10.1038/s41592-025-02923-9) | 方法/软件论文 | provenance 要保存 formula、normalization、offset、random effects、reference level、convergence 和软件版本，不只保存零散参数 |
| Chan LS, Li G. **Zero is not absence: censoring-based differential abundance analysis for microbiome data.** *Bioinformatics* 40, 2024. [DOI](https://doi.org/10.1093/bioinformatics/btae071) | 方法论文 | 增加 zero-policy，区分 structural zero、sampling zero、detection limit 和 missing；保留 raw 与 analyzed layers |
| Ramdas A, Barber RF, Candès EJ, Tibshirani RJ. **Permutation Tests Using Arbitrary Permutation Distributions.** *Sankhya A*, 2023. [DOI](https://doi.org/10.1007/s13171-023-00308-8) | 理论方法 | permutation 必须有正当分布和 exchangeability 说明；记录 scheme、unit、seed、count、resolution 和 Monte Carlo uncertainty |
| Leo S, Crusoe MR, Rodríguez-Navas L, et al. **Recording provenance of workflow runs with RO-Crate.** *PLOS ONE* 19, e0309210, 2024. [DOI](https://doi.org/10.1371/journal.pone.0309210) | 标准/软件贡献 | 导出 RO-Crate，但把 provenance capture、lineage query、bit-level replay 和 semantic replay 分成四个能力 |
| Patel Y, Zhu C, Yamaguchi TN, et al. *Bioinformatics* 40, 2024. [DOI](https://doi.org/10.1093/bioinformatics/btae081) | 软件论文 | workflow 测试要覆盖 parameter forwarding、expected output、failure propagation、cache invalidation 和 clean-environment execution |
| Samuel S, Mietchen D. **Computational reproducibility of Jupyter notebooks from biomedical publications.** *GigaScience* 13, 2024. [DOI](https://doi.org/10.1093/gigascience/giad113) | 实证审计 | notebook 必须 clean top-to-bottom 执行、pin 环境、archive inputs/outputs/seeds；executability 不等于科学正确或 usability |
| Nguyen T, Gill W, Gulzar MA. **Are the Majority of Public Computational Notebooks Pathologically Non-Executable?** *MSR*, 2025. [DOI](https://doi.org/10.1109/MSR66628.2025.00070) | 大规模实证软件研究 | 增加 hidden state、out-of-order、absolute path、missing data 和 stale output lint；Run all 只是最低门槛 |
| Lin Y, Yang L, Li H, Qu H, Moritz D. **InterLink: Linking Text with Code and Output in Computational Notebooks.** *CHI*, 2025. [DOI](https://doi.org/10.1145/3706598.3714104) | 交互系统与用户研究 | tutorial 应 narrative-first，每个结论连接到 producing cell、output、parameters 和 provenance |

### 文献支持的路线判断

近期文献与 ThetaVerse 的 framework-first 定位一致，但不能证明 MAG recovery、QC、gene content、strain 和 host linkage 可以合并成一个 confidence score，也不能证明 MAG 是独立生物样本。

| 路线 | 内容 | 优势 | 代价与风险 | 判断 |
| --- | --- | --- | --- | --- |
| A. Importer-first relational/evidence layer | typed importers、关系查询、round-trip、provenance | 最快达到 L1–L3，直接检验 framework 贡献 | 单独看像格式层，缺少 reference analysis | 必要架构，但不能单独成为科学贡献 |
| B. Pinned short-read MAG reference workflow | QC/host removal、assembly、一个默认 binning mode、CheckM2/GUNC、dereplication、per-sample abundance、annotation、relations；其他 mode 作为显式 profile | 最强 first-paper story，可执行、可 benchmark、可 replay | 计算和数据库维护成本高；tool/default drift；multi-mapping 与 co-assembly abundance 歧义 | 推荐作为 provisional v1 scientific slice，但必须先选定一个默认 mode |
| C. Long-read/hybrid-first | HiFi/ONT/hybrid、methylation/phasing、strain candidates、long-read host/locus links | 对 repeats、haplotypes、mobile elements 和 host linkage 分辨率更高 | 成本高、平台依赖、strain/host 需要更强验证 | v1.1 或小型验证子集，不作为默认 v1 |

建议把 A 作为架构、B 作为第一条可交付 scientific slice、C 作为 typed evidence import 和后续扩展。这个组合是当前证据下的 provisional scope，不是文献证明的唯一最优路线。ThetaSpec、schema competence、round-trip、numerical correctness、provenance 和 usability 仍是 framework paper 的主要证据，不能因为选择 B 就删除方案中的两条 workflow 目标。

## 反向证据与范围修正

独立反证检索进一步限制了上面的路线建议。以下论文都被用于修改审计，而不是给原建议背书。

| 论文 | 反向证据 | 审计修改 |
| --- | --- | --- |
| Eisenhofer R, Nesme J, Santos-Bay L, et al. **A comparison of short-read, HiFi long-read, and hybrid strategies for genome-resolved metagenomics.** *Microbiology Spectrum*, 2024. [DOI](https://doi.org/10.1128/spectrum.03590-23) | 22 个小鼠粪便提取物的比较中，没有一种策略在所有指标上最优；long-read 的 assembly 统计、40 Gbp short-read 的 refined bins、hybrid 的连续性和 mapping 各有优势 | short-read 可作为默认，但 P1 必须加入一个 hybrid/long-read validation subset，否则连续性、rare-biosphere 和 host-linkage 主张要明确排除 |
| Belliardo C, Maurice N, Pere A, et al. **Accurate MAG reconstruction from a complex soil microbiome through combined short- and HiFi long-reads metagenomics.** *Environmental Microbiome*, 2026. [DOI](https://doi.org/10.1186/s40793-026-00952-1) | 在复杂土壤群落中，short-read coverage 加入 HiFi contig binning 后 MAG recovery 提高 24%，新增 MAG 多来自低丰度、多样谱系 | 将 hybrid stress test 从 P2 提到 P1；short-read-only v1 不能声称完整覆盖 rare biosphere |
| Han H, Wang Z, Zhu S. **Benchmarking metagenomic binning tools on real datasets across sequencing platforms and binning modes.** *Nature Communications*, 2025. [DOI](https://doi.org/10.1038/s41467-025-57957-6) | 13 个 binner 的跨平台真实数据 benchmark 显示 multi-sample binning 在不同数据类型上表现更好 | 用一个 pinned workflow 不够；至少保留 short-read single-sample 与 multi-sample 两个 profile，并把 platform 和 binning mode 作为科学变量 |
| Piccinno G, Thompson KN, Manghi P, et al. **Pooled analysis of 3,741 stool metagenomes from 18 cohorts for cross-stage and strain-level reproducible microbial biomarkers of colorectal cancer.** *Nature Medicine*, 2025. [DOI](https://doi.org/10.1038/s41591-025-03693-9) | 18 个队列、3741 个 metagenome 中发现可复现的 strain-specific CRC signatures | v1 不主张 universal strain resolution，但 schema 必须保留 strain entities/evidence tiers；涉及 strain biomarker 时必须做 targeted validation |
| Keefe CR, Dillon MR, Gehret E, et al. *PLOS Computational Biology*, 2023. [DOI](https://doi.org/10.1371/journal.pcbi.1011676) | recorded provenance 转成可执行 code，不只是存储和查询 lineage | importer-first 不足以单独构成 framework 贡献；v1 至少实现一条 executable semantic replay，或明确把贡献限制在 E7a/E7b |
| Xu T, Zhu X, Lai X, et al. **Do papers tell the whole story? A benchmark and framework for uncovering hidden implementation gaps in bioinformatics.** *Briefings in Bioinformatics*, 2026. [DOI](https://doi.org/10.1093/bib/bbag509) | paper–code inconsistency 常来自作者认为不关键的实现细节，普通 code tests 不一定能发现 | 增加 specification-to-code contract tests；把问题分成 code defect、scientific underspecification 和 missing validation 三类 |
| Zhang G, Ristola P, Su H, et al. **BioArchLinux: community-driven fresh reproducible software repository for life sciences.** *Bioinformatics*, 2025. [DOI](https://doi.org/10.1093/bioinformatics/btaf106) | 可复现软件仓库、container、WSL 和非 root 环境属于科学基础设施，不只是展示层 | 暂停 cosmetic website polish，但不能暂停 clean install、pinned environment、container digest 和 OS/package validation |

因此，修订后的路线不是 A 加一条 short-read workflow，而是 A 加一个小型 B-profile matrix，再加一个 hybrid/strain stress test。这个路线仍然不主张 universal long-read 或 strain resolution，但会真实检验 ThetaVerse 的关系和证据语义是否能跨平台、跨 binning mode 和跨 evidence tier 工作。

## 修订后的科学叙事

当前叙事 MAG analysis with evidence intact 方向正确，但过宽。更准确的 v1 叙事是：

ThetaVerse is an evidence-preserving relational layer for genome-resolved metagenomics, with one pinned short-read MAG reference workflow and typed imports for heterogeneous tools.

第一版不主张最佳 MAG recovery、不主张完整 pangenome、不主张 universal strain resolution、不主张 exact replay。第一版可以同时包含 framework 结果和一条 biological reference slice。Framework 主张包括：

1. ThetaSpec 能表达并验证 heterogeneous MAG reports 的 IDs、coordinates、units、database versions、evidence type 和 loss report；
2. sample、assembly、contig、MAG、gene、function 和 annotation 可以在同一 typed project 中查询、subset、merge 和 round-trip；
3. numerical contracts、provenance capture、lineage query、scalability 和 notebook execution 可以分别通过 E1–E9 对应测试；
4. 一条 pinned short-read MAG workflow 在 CAMI、mock community 和真实队列上完成独立验证；
5. provenance、lineage、replay 和 current-database replay 被分别测试和表述；
6. tutorial 不仅可运行，还能被独立目标用户完成并 recover from errors。


## 修订后的 tutorial 信息架构

| 阶段 | 任务 | 需要新增或修正 |
| --- | --- | --- |
| 0 | 解释 MAG、assembly、sample 和 evidence 的关系 | 用图区分 catalogue MAG、biological sample、assembly scope 和 observation |
| 1 | 导入并对齐质量、taxonomy、ANI、Bakta、dbCAN、CoverM | 统一标识宇宙，增加 cross-report coherence 检查 |
| 2 | 质量、MIMAG 与 redundancy | 修复 file-based marker 丢失和 AF/gene_frac 语义；保留 raw evidence |
| 3 | 样本级丰度与统计 | 标注 percent of retained-MAG TPM；增加 statistical contract、zero policy、permutation scheme 和 effect size |
| 4 | gene–contig–MAG–sample–function 关系 | 增加 sample–assembly–contig 链接；区分 same contig、same MAG、co-abundance、imported prediction、long-read phased |
| 5 | 真实案例 | 一个 public/mock MAG workflow 加一个真实队列子集；报告失败和阴性对照 |
| 6 | 导出与复现 | bundle 包含 abundance、统计、quality/ANI、manifest；导出 RO-Crate；分别测试 capture、query、replay |
| 7 | 外部可用性 | 独立用户、clean environment、counterbalanced tasks、completion/error/help 指标和置信区间 |

当前四本 notebook 可以保留为软件入门，但不能替代阶段 5 和阶段 7。

## 统计与 benchmark 治理

### 每个分析必须携带的 statistical contract

- experimental unit 和 dependence structure；
- sample、donor、site、time、batch、co-assembly 的层级；
- zero policy、missing policy 和 detection limit；
- compositional transformation 及其适用条件；
- hypothesis family、FDR procedure 和 family identifier；
- permutation scheme、exchangeability unit、seed、count、resolution 和 Monte Carlo uncertainty；
- effect size、confidence interval 和 sensitivity analysis；
- 软件版本、公式、offset、random effects、reference level 和 convergence diagnostics。

### benchmark 必须分开的层级

1. underlying tool accuracy；
2. wrapper fidelity；
3. parser fidelity；
4. object semantics 与 round-trip；
5. relation query 与 subset/merge；
6. performance、memory、disk 和 failure recovery；
7. external usability。

CAMI 至少覆盖 low、medium、high complexity 和 strain-similarity 场景；mock community 覆盖 spike-in、低丰度、strain ambiguity、plasmid copy number 和 abundance-unit recovery；真实队列覆盖 sample-level statistics、independent-cohort replication 和小规模 culture/qPCR 或 isolate-anchored 子集。

## Provenance 与 replay 的拆分

方案中的 E7–E8 应拆成四个独立主张。

| 能力 | 验收内容 |
| --- | --- |
| E7a provenance capture | 输入、工具、容器、数据库、参数、输出和 transformation 被完整记录 |
| E7b lineage query | 可从结果反查实体、关系、证据和来源，不依赖日志文本 |
| E7c bit-level replay | 相同输入、版本和环境下得到位级一致输出 |
| E7d semantic/current-database replay | 明确数据库或环境变化后，结果差异被量化和解释 |

RO-Crate 和 queryable graph 可以支持 E7a/E7b，但不能自动证明 E7c/E7d。

## 下一轮执行任务

### P0，先关闭具体语义和教学连贯性

| 任务 | 输入 | 动作 | 产物 | 验收 |
| --- | --- | --- | --- | --- |
| 统一 MAG 示例 | 现有 example 与 fixture | 使用一个标识宇宙，增加 cross-report join 断言 | coherent example、TSV、图 | 所有报告覆盖同一 MAG/sample 集合；MAG3 排除保持有效 |
| 补 sample–assembly–contig | builder 与 tutorial | 在 tutorial 中提供 per-sample/co-assembly 元数据和显式链接 | typed project | 可从 MAG/locus 追溯到 sample 或 co-assembly contributors |
| 修 ANI 语义 | `_mag.py` | 删除 `gene_frac = af` 的等价，或把 API 明确收窄为 AF screen | API、测试、文档 | AF 与 gene fraction 不再共享语义 |
| 明确 MIMAG 文件边界 | ADR 0089 与 reader | 保留 accepted design，补 marker-aware 导入或明确文件式限制 | 文档、可选 reader、测试 | 不把缺失 marker 解释成未知缺陷，也不伪造 high-quality |
| 明确 bundle 范围 | end-to-end notebook 与 bundle | 收窄文案、注册 analysis artifacts，或按需使用 `include_artifacts=True` | 文档或 artifact registry | full path 表述与实际 reload 范围一致 |
| 最小 statistical contract | stats API 与教程 | 先固定 experimental unit、zero policy、hypothesis family、permutation scheme 和 effect size 字段 | schema、tests、notebook | 每个结果表可追溯到完整统计设定，不重写全部 stats API |
| 环境与安装复现 | 当前 package 与 constraints | 固定 Python、dependency lock、container digest、clean-install 和 OS smoke | 可复现环境记录 | 指定 OS 上从干净环境安装并完成 MAG smoke，不把网站 polish 当 package 工作 |

### P0 执行结果，2026-12-04

| 任务 | 状态 | 证据 |
| --- | --- | --- |
| 统一 MAG 示例 | 已完成 | `examples/mag.py` 只使用 `docs/tutorials/data/mag`；`tests/test_examples.py` 检查 quality、CoverM、ANI、Bakta 的 MAG 标识一致 |
| sample–assembly–contig | 已完成 | fixture 增加 `assemblies.tsv` 与 `assembly_samples.tsv`；notebook trace 到达 Assembly 和 Sample |
| ANI 语义 | 已完成 | `min_gene_frac` 默认关闭；缺少显式 `gene_frac` 时报错；新增回归 |
| MIMAG 文件边界 | 已文档化并加回归 | ADR 0089、API 文档和 docstring 明确 path-based canonical reader 行为；新增 marker 文件回归 |
| bundle 范围 | 已完成 | end-to-end bundle 包含 retained-MAG abundance assay、六个注册 artifacts 和 manifest；reload 后对账 |
| 丰度口径 | 已完成 | 输出统一为 percent of retained-MAG TPM，表格、图和 manifest 同步 |
| 最小 statistical contract | 已完成 | notebook 与 manifest 记录 experimental unit、dependence、zero policy、hypothesis family、permutation、effect size 和 uncertainty |
| 环境与安装复现 | 沿用现有 gate | 本轮未新增 container；现有 constraints、clean-install 和 CI 保留，P1a 必须补 container digest |

P0 相关回归为 ANI/MIMAG/MAG reader 37 passed、1 skipped，example 8 passed，文档快速契约 206 passed，nbmake 4 passed，output comparison 4 passed。严格 Sphinx、HTML5、本地链接和手机端 axe 均通过。P0 后完整聚合回归在 Windows legacy subprocess tests 中多次 hang；SRA 29 passed、fastp 19 passed、fault recovery 26 passed 已单独复跑。因此不把 P0 前完整套件总数冒充 P0 后新总数。

### P0 执行后的自我锐评

P0 解决了明确的语义和教学连贯性问题，但不能把它描述成科学闭环。新增检查又发现了以下限制。

| 问题 | 事实 | 影响 | 下一步 |
| --- | --- | --- | --- |
| bundle 仍有绝对路径 | 生成的 `project.thetaverse/manifest.json` 中仍有 20 个 Windows 绝对路径标记 | 文件可重载，但跨机器可移植性不完整 | 在 bundle export 中记录相对 artifact path，并把原始绝对路径放入单独的本地 provenance |
| example coherence 测试仍偏弱 | 测试检查 fixture 文件标识一致，没有检查示例输出之间的实际 join | 只能证明输入来自同一宇宙，不能证明示例构建了连贯项目 | 增加输出级 cross-report join 和 project trace 断言 |
| statistical contract 尚未成为 API 契约 | 当前只写入 tutorial JSON 和 manifest | 其他分析路径不会自动携带这些字段 | P1 先做小范围 result metadata schema，不立即改全部 stats API |
| ANI 函数名仍有误导 | `assign_shared_unique_genomes` 实际只做 hit screen | 名称可能让使用者误以为已完成 shared/unique 判定 | 增加 `screen_ani_hits` 新 API，旧名标为 deprecated alias |
| MIMAG marker-aware 导入仍缺失 | 当前只文档化 path-based 限制 | 文件式 high-quality screening 仍不可用 | P1 增加显式 marker-preserving reader，或保持明确 unsupported |
| coassembly 案例过于单一 | 只有一个 coassembly、八个 contributor | 没有覆盖 per-sample assembly、重复 contig ID、跨 assembly scope 和规模 | P1 benchmark 增加 assembly scope 矩阵 |
| 完整聚合回归未完成 | Windows legacy subprocess tests 在聚合运行中 hang，单独运行通过 | 不能声称 P0 后完整套件全绿 | 在 Linux CI 跑完整矩阵，Windows 保留分文件回归 |

因此，P0 的正确定位是 semantic and tutorial patch，不是 framework validation。开始 P1a 前应先完成 bundle 相对路径、输出级 coherence 测试和 ANI API 命名三项小修，再进入真实工具 pilot。

### P0.1 执行结果

| 任务 | 状态 | 证据 |
| --- | --- | --- |
| bundle 相对路径 | 已完成 | portable manifest 不再包含 Windows 或 POSIX 绝对路径；artifact payload 使用 bundle 内相对路径；原始路径写入 `local_provenance.json` sidecar；40 项 bundle/project 测试通过 |
| 输出级 coherence | 已完成 | 示例导出质量、CoverM、Bakta 和 ANI/AF 表按 retained MAG 对齐，测试检查百分比、阈值、排除 MAG 和 orphan keys；8 项 example 测试通过 |
| ANI API 命名 | 已完成 | 新增 `screen_ani_hits`；旧名保留为 deprecated alias；显式 `min_gene_frac` 仍需独立列 |
| P1a preflight | 已实现，当前 blocked | `tools/evidence/mag_preflight.py` 盘点两种 short-read profile；本机八种工具和两个数据库均缺失，未运行 workflow |

P0.1 仍然是软件和教学收口，不是真实工具或生物学验证。statistical contract API、MIMAG marker-aware reader、coassembly scope 矩阵和 Linux 完整回归仍未完成。

### Framework gates，与 pilot 并行但不可省略

| Gate | 验收内容 |
| --- | --- |
| E1 schema competence | 合法与非法实体、关系、证据、单位和版本输入有正反例 |
| E2 golden I/O 与 round-trip | IDs、coordinates、units、sparse structure、conflicts 和 loss report 无静默丢失 |
| E3 numerical coverage | v1 使用的每个统计函数有参考实现对照和边界条件 |
| E6 relation query 与 scaling | 真实规模队列上的查询、I/O、memory 和响应时间可复现 |
| E8 cache 与 failure recovery | 损坏缓存、失败重跑、stale database 和中断恢复有明确证据 |

这些 gate 不等于生物学验证，但它们是 Framework-only 的核心证据，不能因为推进 MAG workflow 而暂停。

### P1，分阶段建立科学闭环

| 阶段 | 任务 | 产物 | 进入下一阶段的条件 |
| --- | --- | --- | --- |
| P1a | short-read profile matrix pilot | single-sample 与 multi-sample 两个 pinned profile 的 direct CLI parity、失败产物、cache invalidation | 指定版本和数据库下可重复运行；wrapper fidelity 与 tool accuracy 分开记录 |
| P1b | hybrid/long-read stress test | 一个复杂群落的 hybrid 或 long-read 子集，比较连续性、mapping、rare-biosphere recovery 和 host/locus evidence | 明确 platform-specific 优势与限制，不推广为 universal superiority |
| P1c | benchmark 扩展 | CAMI 低中高复杂度、mock community、negative controls | 报告 genome fraction、purity、completeness、ARI、chimerism、HQ/MQ 和 abundance recovery |
| P1d | relation-rich 真实案例 | 包含 ARG/MGE/CAZyme 或 host/locus evidence 的真实队列子集；需要时加入 targeted strain validation | sample-level 统计、confounding、sensitivity 和独立验证边界清楚 |
| P1e | provenance、specification 与可用性 | RO-Crate、E7a–E7d、specification-to-code tests、外部用户任务 | 四类 provenance 能力分别验收；实现与科学契约一致；usability 有独立用户和置信区间 |

P1 不应作为一个大任务同时推进。先完成 P1a，确认工具、数据库、计算和失败模式可控，再进入 P1b/P1c。P1d 需要单独批准数据、伦理、计算和验证方案。

P1a preflight 已于 2026-12-04 实现并执行。协议为 `docs/developer/mag-p1a-preflight.md`，工具为 `tools/evidence/mag_preflight.py`。本机状态为 `blocked`，八种必需可执行文件和 GTDB-Tk、CheckM2 数据库均未发现；没有运行 workflow，也没有用 stub 冒充真实工具。

### P2，后续扩展

- 超出 P1 stress test 的完整 long-read/hybrid workflow；
- 完整 pangenome 与 strain-resolved analysis；
- read-based reference workflow；
- GCMeta interoperability；
- wastewater 主案例；
- agent、GPU、Web 和公共部署。

## 检索记录

MAG 检索使用 Europe PMC `resultType=core`，日期限制为 2023-01-01 至 2026-12-04，随后按 DOI 核对。

| 检索 strand | 代表 query | 命中量 | 用途 |
| --- | --- | --- | --- |
| MAG/binning broad | metagenomic binning OR MAG binning OR metagenome-assembled genomes | 239 | 初筛 |
| Long-read | long-read metagenomics | 118 | 选择 long-read 与 host-linkage 证据 |
| Hybrid assembly | hybrid metagenome assembly | 3 | 选择 StrainMake |
| Pangenome | pangenome AND metagenomic | 64 | 选择 happi 与 misassembly 研究 |
| Strain-resolved | strain-resolved AND metagenomic | 38 | 判断 v1 是否适合 strain 主张 |
| MAG abundance | MAG abundance | 7 | 确认样本级丰度验证缺口 |
| Genome quality | genome quality AND metagenome | 29 | 选择 CheckM2 与 QC 边界 |
| Dereplication | dereplication AND genome | 81 | 确认 dereplication 必须是显式阶段 |

统计、provenance 和 notebook 检索使用 OpenAlex 发现、Crossref 核对。

| 检索 strand | 代表 query | 命中量 | 用途 |
| --- | --- | --- | --- |
| Compositional DA | compositional microbiome differential abundance zeros ANCOM-BC LINDA | 48 | 选择 benchmark、multigroup 与 zero-policy |
| Pseudoreplication | title.search:pseudoreplication | 22 | 判断 experimental unit 审计 |
| Permutation | title.search:permutation；Bioinformatics permutation microbiome | 4997；20 | 选择理论依据，broad query 噪声较大 |
| Multiple testing | Bioinformatics multiple testing microbiome | 221 | 判断 hypothesis family 记录 |
| Provenance/replay | provenance replay lineage scientific workflows reproducibility | 1060 | 选择 RO-Crate 与 queryable provenance |
| Workflow | workflow managers and community workflow collections | 241；196；178 | 选择 NFTest 与 workflow 测试原则 |
| Notebook | title.search:notebook；narrative notebooks | 3771；644 | 选择 reproducibility、hidden state 与 narrative-link 研究 |

检索采用目的性筛选，没有做 PRISMA 式完整去重和全文双人筛选。三条最初猜测但未匹配的 DOI 已丢弃；预印本没有作为承重证据。

反向证据检索同样在 2026-12-04 进行，使用 Europe PMC REST 和 Crossref，围绕 short-read 与 HiFi/hybrid 比较、complex soil MAG recovery、binning mode、strain-level cohort biomarker、provenance replay、paper–code consistency 和可复现软件仓库等主题。共纳入 8 篇同行评议论文用于修改路线，而不是只用于支持原建议。

## 对本审计的自我锐评

独立红队审阅后，需要承认上一版审计虽然指出了真实问题，但有几处结论过重、过宽，甚至可能把项目带向新的范围漂移。

### 上一版审计的问题

1. **把 provisional delivery slice 写成了 literature-established route。** 所选文献只能说明 short-read MAG workflow 可执行、可 benchmark，不能证明它是最优 first paper。Framework-only 的核心贡献仍是 ThetaSpec、统一对象、关系语义和可复现基础设施，两条 reference workflow 是方案要求，不能被一条 MAG tutorial 永久替代。
2. **错误地把生物学验证设为所有主文主张的门槛。** schema competence、round-trip、numerical correctness、scalability、provenance 和 usability 都是合法 framework 结果。上一版“只有真实数据和生物学验证进入主文”的表述过强，已改为 claim-specific evidence rules。
3. **把 accepted design 误写成缺陷。** 文件式 MIMAG 不保留 marker 列是 ADR 0089 的明确决策，测试也固定了 `insufficient_evidence` 行为。正确任务是补 marker-aware 导入或写清限制，不是修一个不存在的未知 bug。
4. **把 tutorial 缺失误写成 builder 能力缺失。** `build_project` 已支持 per-sample 和 coassembly；问题是 notebook 没有提供 assemblies。
5. **把 bundle 范围歧义写成 High 数据丢失。** bundle 默认保留外部 artifact references，且支持 `include_artifacts=True`。首先应收窄文案或注册产物，而不是假定必须改格式。
6. **P0/P1 任务粒度过大。** 上一版把完整 statistical contract、CAMI、mock、真实队列、RO-Crate、replay 和 summative usability 塞进同一阶段，缺少 pilot gate，容易再次陷入“任务很多但没有闭环”。
7. **文献检索存在 venue 和主题偏差。** 所选记录偏重 software/workflow/notebook，对 foundational schema、生物案例和反向证据覆盖不足。因此所有路线措辞已降级为 selected literature is consistent with，而不是 literature proves。
8. **反向证据推翻了单-profile 路线。** 跨平台 benchmark 和复杂土壤群落研究说明 short-read single-profile 会遗漏连续性、rare-biosphere 和 host-linkage 信息；strain cohort 研究说明 strain evidence 不能在 schema 层完全缺席。路线已改为 small B-profile matrix 加 hybrid/strain stress test。
9. **把 package 工作整体视为 overhead 也过重。** clean install、dependency lock、container digest 和 OS validation 是 reproducibility 的科学基础设施；可暂停的是 cosmetic polish，不是环境与安装复现。

### 修订后的判断

当前最合理的做法不是立即冻结 short-read 路线，而是先完成 P0 的具体语义修正，再做 P1a 的 short-read profile matrix pilot。P1a 只验证工具 faithful execution，不承担生物学结论。随后通过 P1b hybrid/long-read stress test 和 P1d relation-rich 真实案例检验 ThetaVerse 的差异。relation-rich 案例必须包含至少一类 gene–contig–MAG–ARG/MGE/CAZyme 或 host/locus evidence，而不是只展示 QC 和 abundance。只有这类案例成立，Framework-only 的贡献才能被真实数据检验。

long-read/hybrid、pangenome 和 strain 的完整 workflow 是否进入 v1 仍未决，但 targeted stress test 和 strain-aware schema 已提前到 P1。它们不应默认删除，也不应仅因为分辨率更高就成为默认交付。决策依据应是 relation schema 能否表达其证据、真实数据是否可获得、验证成本是否可承受，以及现有平台是否已经提供同等能力。

### 仍未回答的问题

- ThetaSpec 1.0 是否足以表达 pangenome、strain haplotype、long-read phasing 和 methylation-supported binning，还是需要 migration？
- relation graph 和 bundle 在真实规模队列上的查询、I/O 和 memory 表现如何？
- 与现有 genome-resolved 平台相比，ThetaVerse 的可测量差异是否仍然是关系、证据和 provenance，而不是又一个 pipeline？
- 真实工具数据库、参考基因组和队列数据的 license 是否允许公开 benchmark 和 tutorial 再分发？
- 外部用户研究应放在 workflow 稳定之后，当前不宜提前消耗大量资源。

## 最终判断

如果现在拨掉重来，ThetaVerse 最值得坚持的是 typed entities、explicit relations、evidence status、measurement semantics、loss report 和 provenance boundary。最应该砍掉的是把工具数量、notebook 数量、网站完成度和 release 工程当作科学进展的替代指标。

MAG-first 应保留，但路线不应提前冻结。当前确定先做 importer-first evidence layer、P0 语义修正和一个 small short-read profile matrix pilot，再通过 hybrid/strain stress test 与 relation-rich 真实案例比较可验证性。long-read、pangenome、strain、read-based 和 wastewater 的完整工作流不应删除，也不应仅凭教程进度或文献热度进入 v1。
