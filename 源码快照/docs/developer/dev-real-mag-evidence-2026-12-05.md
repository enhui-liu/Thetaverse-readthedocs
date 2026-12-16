# dev 真实 MAG 证据闭环决策记录

日期 2026-12-05。范围是当前本地 `dev` 工作树，基于 `bede78f`。本轮围绕真实 MAG pilot 契约、capability contracts、preflight 与 ANI 语义修正收敛软件契约和 hardening 文档；没有提交、推送、打 tag、发布、部署或修改 DNS。本次更新只收敛现有文档，不新增审计文档。

## 决策摘要

1. 将真实 P1a 收敛为 **depth-based MetaBAT2、short-read、single-sample** 最小真实 slice，不再把完整 Workflow B 或 multi-sample coassembly 当作已实现入口。
2. 真实 pilot 必须预注册真实输入、许可、`execution_mode`、container runtime/digest、十三种工具、三个数据库、三路 argv、输出、normalization、tolerance 与 negative controls。`inventory_complete` 不等于科学证据，也不等于执行授权。
3. 采用 `blocked` / `inventory_complete` / `failed` / `passed` 状态语义和显式 `pass_scope`；blocked 时 exit 2，且不执行 positive workflow。`inventory_complete` 始终带 `execution_authorized=false`、`scientific_evidence=false`。`partial` 只是进度状态，不能冒充完成。
4. `real_workflow_pilot` 必须使用 `execution_mode="container"` 并实际经 runtime 启动；`host` 仅用于显式 `synthetic_contract_test`。只记录 digest 或执行 host subprocess 不能证明 container reproducibility。
5. 保留 12 个 MAG capability contracts，并新增 `check_capability_contract()`。`mag.validate_inputs`、`mag.qc`、`mag.relations`、`mag.bundle` 为 `enforced`，其余八项为 `declared_only`；metadata、adapter、version probe 或 synthetic pass 都不能写成真实工具验证。
6. 当前真实 P1a 保持 blocked，E4、E5、E9 保持 open，public MAG annotation case 保持 in_progress。

## 当前已确认事实

2026-12-05 扩展后的 P1a 库存为 blocked：

- 十三种必需工具全部缺失：`fastp`、`megahit`、`bowtie2-build`、`bowtie2`、`samtools`、`jgi_summarize_bam_contig_depths`、`metabat2`、`checkm2`、`drep`、`coverm`、`gtdbtk`、`prodigal`、`gunc`。
- 三个数据库全部缺失：GTDB-Tk、CheckM2、GUNC。
- 没有 container digest，没有可用 container runtime，也没有固定 independent baseline。
- 仓库内没有真实 paired-read FASTQ；只有生成 fixture。
- WSL 无法启动，Docker、Podman、Singularity 和 Apptainer 均不可用。
- `tools.evidence.mag_pilot` 是 preregistration、declared-command execution 与 evidence collection harness，不是 MAG workflow executor。真实 spec 仍验证为 blocked，没有执行 positive workflow。

`.build/mag-p1a-preflight-20261205-real-final/` 是较早的九工具 `--no-probe` 快照。`.build/mag-real-slice-preflight-20261205/` 与 `.build/mag-real-slice-pilot-20261205/` 也是 hardening 前的历史 blocked 快照。它们都不能替代当前十三工具结论，更不能作为 P1a-G0 至 P1a-G7 的执行证据。

## 证据分层

| 层级 | 当前可以证明 | 当前不能证明 |
| --- | --- | --- |
| Synthetic teaching data | reader、object、statistical、bundle 合同 | 真实工具等价或生物学结论 |
| Archived public projection | 注释重导入、relation、provenance、bundle round-trip | native annotation 重跑、assembly/binning、enzyme activity |
| Capability metadata | 12 个阶段的 input/output/dependency/failure 声明与 enforcement 边界 | 声明已被执行或 postcondition 已满足 |
| Preflight inventory | 工具、数据库、container digest、输入内容是否具备 | 全长配对、数据库结构、runtime 执行、wrapper fidelity、科学准确性 |
| Real workflow pilot | 固定真实输入下的三路执行与输出比较 | 超出 `pass_scope` 的生物学或 L3/L4 主张 |

前五本 MAG notebook 是 synthetic teaching data。第六本 archived public genome case 只验证历史注释投影。真实 P1a 没有执行，任何一层都不能替代另一层。

## 当前审计缺口

| 优先级 | 缺口 | 当前处理 |
| --- | --- | --- |
| High | 真实工具、数据库、container runtime/digest、paired reads 和 baseline 缺失 | 保持 blocked，不安装、不下载、不用 stub 冒充 |
| High | `mag_pilot` 不是 MAG workflow executor，真实环境仍 blocked | 只把它用于 preregistration、declared commands 与 evidence collection；真实执行未开始 |
| High | Container enforcement 尚无真实运行证据 | `real_workflow_pilot` 必须 container 且实际经 runtime 执行；未满足前不得声称 container reproducibility |
| High | 没有真实三路输出比较 | E4 保持 open；synthetic fastp 仅为合同证据 |
| High | 没有 CAMI/mock truth 或生物学验证 | E5 保持 open，不以 quality score 代替 |
| Medium | 全长 FASTQ 配对、数据库 version/structure_check 尚无真实样本证据 | 列入 P1a-G1；首条记录检查或非空目录不再足够 |
| Medium | Resume/tamper 的真实证据缺失 | identity 必须覆盖 spec、input、tool、database、container、execution_mode 与 artifact hashes；P1a-G6 增加 tamper control |
| Medium | Self-contained bundle 的真实 payload 迁移尚未在 MAG pilot 中验证 | P1a-G5 要求移到临时目录后 reload 并验证 integrity |
| Medium | 真实 resource recording 尚未完成 | P1a-G7 记录 wall time、`disk_usage_bytes`、peak RSS 或明确 `unavailable` |
| Medium | Linux/container 路径不可用；首次 Windows `0xC0000409` 模块未定位 | 不把 Windows 回归通过写成 Linux/container 验证 |
| Medium | Public case 缺 native files、database 与明确许可 | public case 保持 in_progress |
| Medium | 没有外部参与者证据 | E9 保持 open |

## 最小真实 slice 设计

固定一个 sample accession、R1/R2、SHA256、数据许可、layout/insert size、十三种工具身份、三个数据库版本与 structure check、container runtime/digest、参数、线程、seed、resource limits 与 independent baseline。

执行链为：

```text
fastp -> MEGAHIT -> bowtie2-build -> bowtie2 -> samtools
-> jgi_summarize_bam_contig_depths -> MetaBAT2 -> CheckM2 + GUNC
-> dRep -> CoverM -> GTDB-Tk -> Prodigal
```

三路比较必须使用相同有效阶段与固定身份：

1. direct CLI；
2. ThetaVerse component adapters；
3. 预先固定的 external reference workflow、an independent genome-resolved reference workflow 或其他 independent baseline。

Wrapper fidelity 与 tool accuracy 分开。normalization 只能涉及预声明字段；ID、membership、单位、数据库版本、阈值和缺失输出不能被归一化消失。Negative controls 必须验证拒绝理由，并确认没有 positive-workflow side effect。

### P1a-G0 至 P1a-G7 gates

这些是 pilot 执行 gates，不是 framework plan 的 G0–G5 validation-data gates。

| Gate | 验收内容 |
| --- | --- |
| P1a-G0 | 完整、不可变的 preregistration、schema、canonical contract IDs 与 `required_contract_ids` 校验 |
| P1a-G1 | 真实 paired inputs、许可、全长配对、内容 hash、工具版本、数据库 version/structure_check、container runtime/digest、baseline 与 enforced capability checks |
| P1a-G2 | 显式 `--allow-execute` 授权；`inventory_complete` 不授权执行 |
| P1a-G3 | 三路 positive workflows 的 argv、日志、退出码和 declared outputs；container 模式必须实际经 runtime 执行 |
| P1a-G4 | 三路 declared outputs 的 hash、schema、ID、unit 与预声明数值容差比较 |
| P1a-G5 | self-contained project bundle 移到临时目录后 reload，并验证 artifact integrity 与 entities/relations/evidence 一致 |
| P1a-G6 | negative controls 全部按预期 fail closed，包含 tamper-resume，且无 positive side effects |
| P1a-G7 | `pass_scope`、失败状态、wall time、peak RSS 或明确缺失、`disk_usage_bytes` 与 loss report |

只有全部适用 gates 通过才可记 `passed`。`pass_scope` 仅覆盖这一真实样本上的 P1a wrapper fidelity 与 evidence-bundle contract，且声明的 execution mode 已实际执行；不覆盖完整 Workflow B、multi-sample coassembly、tool accuracy、生物学验证、framework G2/G3、E4/E5/E9 或 L3/L4。

## 已实现的 capability contracts 与强制边界

`thetaverse.capabilities.capability_contracts()` 当前返回 12 个版本化 MAG contracts。`enforcement_status` 与 `check_capability_contract(contract_id, state)` 把“可检查的软件合同”和“仅声明”明确分开。

| Contract | Implementation status | Enforcement status | Reference profile support |
| --- | --- | --- | --- |
| `mag.validate_inputs` | `implemented` | `enforced` | true |
| `mag.assemble` | `adapter_only` | `declared_only` | true |
| `mag.map_depth` | `component_adapters` | `declared_only` | true |
| `mag.bin` | `adapter_only` | `declared_only` | true |
| `mag.qc` | `adapter_only` | `enforced` | true |
| `mag.dereplicate` | `adapter_only` | `declared_only` | **false** |
| `mag.abundance` | `adapter_only` | `declared_only` | **false** |
| `mag.taxonomy` | `adapter_only` | `declared_only` | true |
| `mag.genes` | `adapter_only` | `declared_only` | true |
| `mag.annotation` | `adapter_only` | `declared_only` | true |
| `mag.relations` | `implemented` | `enforced` | true |
| `mag.bundle` | `implemented` | `enforced` | true |

`enforced` 表示 checker 在被调用时验证 supplied state 与受支持的 postconditions，不表示外部工具已运行。`declared_only` 返回 `contract_not_enforced_declared_only`，不能解释为 pass。`mag.qc` 的 `mimag_evidence_incomplete` 是证据缺口 token，不是 completeness/contamination 阈值失败。`mag.bundle` 的 checker 验证 self-contained manifest/payload；P1a-G5 还要求临时目录迁移后的 reload。

真实 pilot preregistration 应在 `required_contract_ids` 中列出四个 enforced IDs。`mag.annotation` 属于更宽的 12-contract catalogue，但 dbCAN/hmmer 工具与数据库不在本轮十三工具 P1a slice 内。Reference B 的 `not_implemented_stages` 明确包含 dRep、CoverM 和 multi-sample coassembly；不能因 contract 存在就删除这些缺口。

## 本轮 hardening 契约

- Pilot gates 统一改名为 P1a-G0 至 P1a-G7。
- Preflight `ready` 改名为 `inventory_complete`，并始终记录 `execution_authorized=false`、`scientific_evidence=false`。
- Spec 新增 `execution_mode=host|container`。`real_workflow_pilot` 必须 container；host 仅 synthetic contract test。Container 模式必须实际经 runtime 执行，不能只记录 digest。
- 配对验证覆盖全长 FASTQ 的所有 record，包括数量、顺序、mate ID、sequence/quality 长度与截断。
- 数据库必须记录 version 与可执行的 `structure_check`；内置 filesystem structure check 不等于上游数据库兼容性验证。
- 输出记录 `disk_usage_bytes`；peak RSS 无法测量时明确记录 `unavailable`。
- P1a-G5 将 self-contained bundle 移到临时目录后 reload，并验证 artifact integrity。
- Resume 校验 spec、input、tool、database、container、`execution_mode` 与 artifact hashes；P1a-G6 增加 tamper control。
- Capability contracts 新增 `check_capability_contract()` 与 `enforced` / `declared_only` 边界。

### 审计后补强

- G1 只对真实输入执行 `mag.validate_inputs`。`mag.qc`、`mag.relations`、`mag.bundle` 是后置条件，验证阶段保持 pending，在质量表、project 与 bundle 产生后分别评估，不能把 pending 写成 passed。
- 输入 checker 重新打开文件并核对 SHA256、size、角色与配对报告，不再信任调用方自报的 hash 有效。
- Container image 引用必须包含精确 digest，启动前记录 runtime version 与 image inspect，证据路径只读挂载，执行后再次核对受保护身份。
- Resume 校验 terminal report integrity、执行记录与 artifact 清单；报告、gate 或执行记录被篡改时拒绝复用。
- Negative controls 增加 expected-reason 校验，并覆盖 missing-input、invalid-pairing、tamper-resume 与 corrupt-bundle。更宽的协议矩阵仍属真实 pilot 待证事项。
- 数据库 structure check 要求具名 regular files/directories，非空目录不再算通过；整数计数精确比较，unit/schema 声明跨三路一致。
- Moved bundle 记录源路径、临时路径和逐 artifact hash/integrity；preflight 输出目录不得落入受保护数据库或输入路径。

这些是软件与证据契约，不是真实环境已满足的事实。新增 hardening 的测试结果必须以最终工作树为准；旧报告和旧测试计数不能替代新契约验证，更不能替代真实 pilot。

## 本轮软件契约修正

- `gene_frac` 请求采用 fail-closed：`screen_ani_hits(..., min_gene_frac=...)` 要求显式 `gene_frac` 列和每行有效值，不能把 AF 静默当作 gene fraction。旧别名保留 deprecation 与历史 fallback，但不代表新 API 的科学默认值。
- Preflight 按 SHA256 内容去重。不同路径、相同内容不能形成两个 distinct inputs，也不能得到 `inventory_complete`。
- Artifact typed gate 文档与实现对齐：`Artifact.validate(expected_type=...)` 可比较单个 artifact 的精确类型；`MuThetaData.validate(require_artifact_integrity=True)` 校验路径与 SHA256/size，但不强制某个 `artifact_type`，也没有已实现的 `requires="artifact_type:..."` pipeline DSL。
- Maturity inventory 中旧 notebook 数量标为历史快照，不伪装当前统计。

## Pilot harness 边界

`tools.evidence.mag_pilot` 支持 `validate`、`run --allow-execute` 与 `run --resume`。它校验真实输入、许可、execution mode、container、十三种工具、三个数据库、三路 argv、输出声明、normalization、tolerance、negative controls 和 canonical contract IDs。G1 只执行输入契约；QC、relation 与 bundle 后置条件在对应输出产生后评估。它执行 declared commands、记录 raw logs、退出码、duration、输出 hash、`disk_usage_bytes` 与可用的 peak RSS，并比较预声明输出。Container 模式要求 digest-pinned image、runtime/image probe、只读证据挂载和执行后身份复核；resume 还校验 terminal report integrity 与执行记录。

harness 不实现 MAG stage graph，不选择科学参数，不安装工具或数据库，也不把 command success 变成生物学验证。Container mode 的实际 runtime enforcement 是 P1a-G3 的承重条件；在该路径真实执行前，不得声称 container reproducibility。当前没有真实 bundle 可执行端到端 moved-bundle 验证，也没有真实 paired reads、工具、数据库或 baseline。

## 验证结果

本轮聚焦回归为 155 passed，覆盖 pilot、preflight 与 capability contracts。完整非 slow 回归按 13 组执行，覆盖全部 127 个测试文件；对 Windows 原生进程崩溃采用逐文件、逐测试回退，最终为 4007 passed、22 skipped、19 deselected、0 failed，覆盖 4029 个选中测试。默认 Qt backend 在 PCoA 测试中因缺少 Windows platform plugin 中止，同一测试在 `MPLBACKEND=Agg` 下通过；该环境修正与原始崩溃日志均保留。

文档契约为 213 passed、19 deselected；六本 MAG notebook 均通过 fresh-kernel 执行与 canonical output 校验；mypy 检查 207 个源文件无问题；wheel/sdist、twine、package-data 与干净环境安装 smoke 通过；严格 Sphinx 与独立 website 构建通过；Ruff、format、local links 与 `git diff --check` 通过。390px 视口下首页与 real-data runbook 的 axe-core 均为 0 violations，且无横向溢出。

最终 blocked 报告位于 `.build/p1a-hardening-preflight-final-20261205/` 与 `.build/p1a-hardening-pilot-final-20261205/`，未执行 positive workflow。完整日志、分组回归摘要和浏览器检查记录位于 `.build/validation-20261205-p1a-hardening/`。

## 当前结论

真实 P1a 仍然 blocked。当前交付是真实证据契约、pilot harness、capability checkers、库存门槛和失败语义的软件实现与 hardening 文档，不是真实 MAG workflow 验证。下一步必须在可维护的 Linux/container 环境中固定真实输入、十三种工具、三个数据库、runtime/digest 和 baseline，才能讨论 P1a-G0 至 P1a-G7 是否通过。
